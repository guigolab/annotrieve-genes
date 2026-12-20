"""
Catalogue loader: Annotrieve's annotation metadata into the manifest (decision D8).

Source: ``GET {api_base}/annotations/report?selected_fields=release_date,taxon_lineage``,
a TSV streamed line by line (default columns: annotation_id, assembly_accession,
assembly_name, organism_name, taxid, database, provider, source_url, bgzip_path,
csi_path; extended: release_date, taxon_lineage as ``;``-joined taxids).

Annotrieve's report is the authority for an annotation's metadata: ``apply_catalogue``
overwrites taxid, organism, assembly accession and name, release date and lineage with the
report's values, and the GFF path with ``<files_root>/<bgzip_path>`` when a files root is
known (``load_catalogue(files_root=...)``, remembered in the manifest ``meta`` table). The
shard's own values are used only when the report leaves a field empty.

Each load also compares the new report with the previous one (``added``, ``removed``,
``changed`` in the stats). Memory is flat: rows are read one at a time and inserted in small
batches; the comparison runs in SQL. The loader never deletes shards (``gene_corpus.sync``
does, after an annotation has been missing for several weeks of syncs).
"""
from __future__ import annotations

import csv
import sqlite3
import time
import urllib.error
import urllib.request
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field

DEFAULT_API_BASE = "https://genome.crg.es/annotrieve/api/v0"
_CATEGORY_FIELD = "assembly_refseq_category"
REPORT_FIELDS = f"release_date,taxon_lineage,{_CATEGORY_FIELD}"
REQUIRED_COLUMNS = (
    "annotation_id", "assembly_accession", "assembly_name", "organism_name", "taxid",
    "database", "provider", "release_date", "taxon_lineage",
)
_BATCH = 2000


class CatalogueError(Exception):
    """The report is unreachable, malformed or lacks required columns."""


@dataclass
class CatalogueStats:
    rows: int = 0
    skipped_blank_id: int = 0
    duplicate_ids: int = 0
    matched_annotations: int = 0          # manifest rows found in the catalogue
    shard_only: list[str] = field(default_factory=list)       # in manifest, not in catalogue
    catalogue_only: int = 0               # in catalogue, no shard in the manifest
    database_mismatch: int = 0            # shard source_database != catalogue database
    lineage_rows: int = 0
    # compared with the previously loaded report (all rows count as added on the first load)
    added: int = 0
    removed: int = 0
    previous_rows: int = 0                # annotations in the previously loaded report
    changed: int = 0                      # same annotation_id, other metadata
    added_ids: list[str] = field(default_factory=list)     # first few, for the logs
    removed_ids: list[str] = field(default_factory=list)


META_FILES_ROOT = "files_root"
META_LOADED_AT = "catalogue_loaded_at"
META_ROWS = "catalogue_rows"
# Columns compared between two reports to count ``changed`` annotations.
_COMPARED = ("assembly_accession", "assembly_name", "organism_name", "taxid", "database",
             "provider", "bgzip_path", "release_date", "taxon_lineage")
_SAMPLE = 20


def report_url(api_base: str = DEFAULT_API_BASE) -> str:
    return f"{api_base.rstrip('/')}/annotations/report?selected_fields={REPORT_FIELDS}"


_READ_BLOCK = 1 << 16


def fetch_report_lines(url: str, *, timeout: float = 120.0) -> Iterator[str]:
    """Stream the report as decoded lines (no full-body buffering).

    A report that broke off must fail the fetch, never pass for a whole, shorter one (the sync
    mirrors every drop). So: read in blocks, not line by line (http.client's line reading ends
    quietly when a chunked stream breaks off; ``read`` raises ``IncompleteRead``); with a
    ``Content-Length``, every byte must arrive (``read`` returns ``b""`` quietly when the
    connection drops); and a response that is neither chunked nor sized, whose end cannot be
    told from a dropped connection, is refused. Annotrieve sends it chunked."""
    req = urllib.request.Request(url, headers={"Accept": "text/tab-separated-values",
                                               "User-Agent": "annotrieve-genes-catalogue"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            if not getattr(resp, "chunked", False) and resp.length is None:
                raise CatalogueError("the response is neither chunked nor sized: its end cannot "
                                     "be checked")
            rest = b""
            while block := resp.read(_READ_BLOCK):
                *lines, rest = (rest + block).split(b"\n")
                for raw in lines:
                    yield raw.decode("utf-8").rstrip("\r")
            if resp.length:                    # bytes still owed by Content-Length
                raise CatalogueError(f"the response ended {resp.length:,} bytes short")
            if rest:
                yield rest.decode("utf-8").rstrip("\r")
    except urllib.error.HTTPError as exc:
        if exc.code in (400, 422) and f",{_CATEGORY_FIELD}" in url:
            # An Annotrieve without the column (rolled back): load the rest, keep the stored flags.
            yield from fetch_report_lines(url.replace(f",{_CATEGORY_FIELD}", ""), timeout=timeout)
            return
        raise CatalogueError(f"cannot fetch {url}: {exc}") from exc
    except Exception as exc:
        raise CatalogueError(f"cannot fetch {url}: {exc}") from exc


def report_file_lines(path) -> Iterator[str]:
    """A saved report's rows. Split on "\n" only (as ``fetch_report_lines``): universal newlines
    would also split at a "\r" inside a field and turn one annotation into two broken rows."""
    with open(path, encoding="utf-8", newline="\n") as fh:
        for line in fh:
            yield line.rstrip("\r\n")


def _lineage_taxids(taxid: int | None, lineage: str) -> set[int]:
    out: set[int] = set()
    for part in lineage.split(";"):
        part = part.strip()
        if part.isdigit():
            out.add(int(part))
    if taxid is not None:
        out.add(taxid)           # an annotation belongs to its own taxon as well
    return out


def _int_or_none(v: str) -> int | None:
    v = (v or "").strip()
    return int(v) if v.isdigit() else None


def _set_meta(conn: sqlite3.Connection, key: str, value: str) -> None:
    conn.execute("INSERT INTO meta (key, value) VALUES (?, ?) "
                 "ON CONFLICT(key) DO UPDATE SET value=excluded.value", (key, value))


def get_meta(conn: sqlite3.Connection, key: str) -> str | None:
    row = conn.execute("SELECT value FROM meta WHERE key = ?", (key,)).fetchone()
    return row[0] if row else None


def load_catalogue(conn: sqlite3.Connection, lines: Iterable[str], *,
                   files_root: str | None = None) -> CatalogueStats:
    """
    Replace the ``catalogue`` table with the report rows, then apply it to the manifest:
    the report's metadata overwrites the shard's, ``in_catalogue`` is set and ``lineage``
    rebuilt for registered annotations. ``files_root`` (the GFF files root the report's
    ``bgzip_path`` is relative to) is stored and used for ``gff_path`` from then on.

    Annotrieve's production catalogue is mirrored as it is: a report that lost annotations is
    loaded however many it lost (``gene_corpus.sync`` warns about a large drop). Only a report
    that is clearly broken is refused and leaves the previous catalogue in place: unreachable,
    empty, without required columns, or cut short (its last row has fewer fields than the
    header, as when the stream broke off mid-row).
    """
    # A stray "\r" inside a field would end the row for csv: make it a space.
    reader = csv.reader((line.replace("\r", " ") for line in lines), delimiter="\t",
                        quoting=csv.QUOTE_NONE)
    try:
        header = next(reader)
    except StopIteration:
        raise CatalogueError("empty report") from None
    index = {name: i for i, name in enumerate(header)}
    missing = [c for c in REQUIRED_COLUMNS if c not in index]
    if missing:
        raise CatalogueError(f"report lacks columns {missing}; got {header}")

    def col(row: list[str], name: str, default: str | None = "") -> str | None:
        i = index.get(name)                   # source_url and bgzip_path are optional
        return row[i] if i is not None and i < len(row) else default

    try:
        if files_root:
            _set_meta(conn, META_FILES_ROOT, str(files_root).rstrip("/"))
        return _load(conn, reader, len(header), col)
    except CatalogueError:
        conn.rollback()           # keep the previous catalogue on a bad report
        raise


def _load(conn, reader, n_cols: int, col) -> CatalogueStats:
    stats = CatalogueStats()
    # The previous report goes to an indexed table of the manifest (NFS), in this transaction:
    # no SQLite temp table, which would spill to the host's local disk.
    conn.execute("DELETE FROM catalogue_prev")
    conn.execute("INSERT INTO catalogue_prev SELECT * FROM catalogue")
    conn.execute("DELETE FROM catalogue")
    batch: list[tuple] = []
    seen: set[str] = set()
    last: list[str] = []
    for row in reader:
        if not row:
            continue
        last = row
        stats.rows += 1
        aid = col(row, "annotation_id").strip()
        if not aid:
            stats.skipped_blank_id += 1
            continue
        if aid in seen:
            stats.duplicate_ids += 1
            continue
        seen.add(aid)
        batch.append((
            aid, col(row, "assembly_accession"), col(row, "assembly_name"),
            col(row, "organism_name"), _int_or_none(col(row, "taxid")),
            col(row, "database"), col(row, "provider"),
            col(row, "source_url"), col(row, "bgzip_path"),
            col(row, "release_date"), col(row, "taxon_lineage"),
            col(row, "assembly_refseq_category", None),   # None: the report has no such column
        ))
        if len(batch) >= _BATCH:
            conn.executemany("INSERT INTO catalogue VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", batch)
            batch.clear()
    if batch:
        conn.executemany("INSERT INTO catalogue VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", batch)
    del seen
    if stats.rows == 0:
        raise CatalogueError("report has a header but no rows")
    if len(last) < n_cols:
        raise CatalogueError(f"report looks cut short: its last row has {len(last)} of "
                             f"{n_cols} fields ({stats.rows:,} rows read)")

    _diff(conn, stats)
    stats.previous_rows = conn.execute("SELECT COUNT(*) FROM catalogue_prev").fetchone()[0]
    conn.execute("DELETE FROM catalogue_prev")
    _set_meta(conn, META_LOADED_AT, time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    _set_meta(conn, META_ROWS, str(stats.rows - stats.duplicate_ids - stats.skipped_blank_id))
    apply_catalogue(conn, stats)
    conn.commit()
    return stats


def _diff(conn: sqlite3.Connection, stats: CatalogueStats) -> None:
    """Compare the new ``catalogue`` with ``catalogue_prev`` (counts, a few ids); key lookups only."""
    new_only = ("FROM catalogue c WHERE NOT EXISTS "
                "(SELECT 1 FROM catalogue_prev p WHERE p.annotation_id = c.annotation_id)")
    old_only = ("FROM catalogue_prev p WHERE NOT EXISTS "
                "(SELECT 1 FROM catalogue c WHERE c.annotation_id = p.annotation_id)")
    stats.added = conn.execute(f"SELECT COUNT(*) {new_only}").fetchone()[0]
    stats.removed = conn.execute(f"SELECT COUNT(*) {old_only}").fetchone()[0]
    stats.added_ids = [r[0] for r in conn.execute(
        f"SELECT c.annotation_id {new_only} ORDER BY c.annotation_id LIMIT {_SAMPLE}")]
    stats.removed_ids = [r[0] for r in conn.execute(
        f"SELECT p.annotation_id {old_only} ORDER BY p.annotation_id LIMIT {_SAMPLE}")]
    differs = " OR ".join(f"c.{k} IS NOT p.{k}" for k in _COMPARED)
    stats.changed = conn.execute(
        f"SELECT COUNT(*) FROM catalogue c JOIN catalogue_prev p USING (annotation_id) "
        f"WHERE {differs}").fetchone()[0]


def apply_catalogue(conn: sqlite3.Connection, stats: CatalogueStats | None = None, *,
                    files_root: str | None = None) -> CatalogueStats:
    """
    (Re)apply the stored ``catalogue`` table to the manifest. Idempotent; run it again
    after registering new shards so they pick up their metadata and lineage (registering
    writes the shard's own values back).

    The report wins: taxid, organism, assembly accession and name, release date and, when a
    files root is known (argument, else the manifest ``meta``), ``gff_path`` =
    ``<files_root>/<bgzip_path>``. An empty report field keeps the shard's value.
    Lineage rows are written for every registered annotation present in the catalogue,
    whatever its status; the presence build filters on status.
    """
    stats = stats or CatalogueStats()
    root = (files_root or get_meta(conn, META_FILES_ROOT) or "").rstrip("/")
    conn.execute("UPDATE annotation SET in_catalogue = 0")
    conn.execute(
        "UPDATE annotation SET in_catalogue = 1 WHERE annotation_id IN "
        "(SELECT annotation_id FROM catalogue)"
    )
    def cat(column: str) -> str:
        return (f"(SELECT NULLIF(c.{column}, '') FROM catalogue c "
                f"WHERE c.annotation_id = annotation.annotation_id)")

    raw_cat = ("(SELECT c.assembly_refseq_category FROM catalogue c "
               "WHERE c.annotation_id = annotation.annotation_id)")
    gff = (f"(SELECT ? || '/' || ltrim(c.bgzip_path, '/') FROM catalogue c "
           f"WHERE c.annotation_id = annotation.annotation_id AND c.bgzip_path != '')")
    conn.execute(
        f"""
        UPDATE annotation SET
            assembly_name      = COALESCE({cat('assembly_name')}, assembly_name),
            release_date       = COALESCE({cat('release_date')}, release_date),
            taxid              = COALESCE({cat('taxid')}, taxid),
            organism_name      = COALESCE({cat('organism_name')}, organism_name),
            assembly_accession = COALESCE({cat('assembly_accession')}, assembly_accession),
            refseq_category    = CASE WHEN {raw_cat} IS NULL THEN refseq_category
                                 ELSE NULLIF({raw_cat}, '') END,
            gff_path           = CASE WHEN ? = '' THEN gff_path ELSE COALESCE({gff}, gff_path) END
        WHERE in_catalogue = 1
        """,
        (root, root),
    )
    stats.matched_annotations = conn.execute(
        "SELECT COUNT(*) FROM annotation WHERE in_catalogue = 1").fetchone()[0]
    stats.shard_only = [r[0] for r in conn.execute(
        "SELECT annotation_id FROM annotation WHERE in_catalogue = 0 ORDER BY ord LIMIT 1000")]
    stats.catalogue_only = conn.execute(
        "SELECT COUNT(*) FROM catalogue c WHERE NOT EXISTS "
        "(SELECT 1 FROM annotation a WHERE a.annotation_id = c.annotation_id)").fetchone()[0]
    stats.database_mismatch = conn.execute(
        "SELECT COUNT(*) FROM annotation a JOIN catalogue c USING (annotation_id) "
        "WHERE lower(trim(a.source_database)) != lower(trim(c.database))").fetchone()[0]

    conn.execute("DELETE FROM lineage")
    batch: list[tuple[int, int]] = []
    cur = conn.execute(
        "SELECT a.ord, a.taxid, c.taxon_lineage FROM annotation a "
        "JOIN catalogue c USING (annotation_id)"
    )
    for ord_, taxid, lineage in cur:
        for t in _lineage_taxids(taxid, lineage or ""):
            batch.append((t, ord_))
        if len(batch) >= 20000:
            conn.executemany("INSERT OR IGNORE INTO lineage VALUES (?, ?)", batch)
            stats.lineage_rows += len(batch)
            batch.clear()
    if batch:
        conn.executemany("INSERT OR IGNORE INTO lineage VALUES (?, ?)", batch)
        stats.lineage_rows += len(batch)
    return stats
