"""Genes a /sequences request refers to: from a ``query`` or from explicit ``locus_ref`` entries.

``query`` and ``loci`` read only ``presence.sqlite``, ``loci.sqlite`` and ``loci_ref.sqlite``.
``ids`` is the exception: the client's own IDs (GFF gene IDs, locus tags, transcript or protein
accessions) are not in those indexes, so they are looked up in each annotation's gene shard,
read-only, one shard open at a time and in batches.
"""
from __future__ import annotations

import sqlite3
from collections.abc import Iterator
from dataclasses import dataclass

from helpers.presence import annotation_info, annotation_paths
from helpers.strand import format_strand
from services.presence_loci import STRAND, LociQuery, build_query, estimate, iter_loci
from services.annotations import GeneCorpusUnavailable, ShardUnavailable, open_shard
from services.seq_request import LociEntry, SeqRequest


@dataclass
class Gene:
    ord: int
    annotation_id: str
    local_id: int
    organism: str
    accession: str
    taxid: int
    gff_path: str
    seqid: str
    start: int
    end: int
    strand: str
    symbol: str
    gene_id: str
    pinned: str | None = None

    @property
    def locus_ref(self) -> str:
        return f"{self.annotation_id}:{self.local_id}"


def build_loci_query(pres: sqlite3.Connection, reader, data_version: str, req: SeqRequest
                     ) -> LociQuery:
    q = req.query or {}
    return build_query(
        pres, reader.all_mask, data_version, q["names"], terms=q.get("terms") or None,
        include_taxids=q["include_taxids"], exclude_taxids=q["exclude_taxids"], alias=q["alias"],
        annotation_ids=q["annotation_ids"], case_sensitive=q["case_sensitive"], flank_bp=0)


def query_genes(pres, loci, reader, q: LociQuery) -> Iterator[Gene]:
    info = annotation_info(reader)
    paths = annotation_paths(reader)
    for row in iter_loci(pres, loci, q, None, info):
        taxid, gff_path = paths[row["ord"]]
        yield Gene(
            ord=row["ord"], annotation_id=row["annotation_id"], local_id=row["local_id"],
            organism=row["organism_name"] or "", accession=row["assembly_accession"] or "",
            taxid=taxid, gff_path=gff_path, seqid=row["seqid"], start=row["start"],
            end=row["end"], strand=row["strand"], symbol=row["symbol"] or "",
            gene_id=row["gene_id"] or "")


def ref_genes(pres, loci, ref, reader, entries: tuple[LociEntry, ...]
              ) -> Iterator[tuple[LociEntry, Gene | None, str]]:
    """For each entry: ``(entry, gene, "")`` or ``(entry, None, reason)``.

    Reasons: ``annotation_not_found`` (not in this index) and ``locus_not_found``.
    """
    info = annotation_info(reader)
    paths = annotation_paths(reader)
    ords: dict[str, int | None] = {}
    seqids: dict[tuple[int, int], str] = {}
    for entry in entries:
        if entry.annotation_id not in ords:
            row = pres.execute("SELECT ord FROM annotation WHERE annotation_id=?",
                               (entry.annotation_id,)).fetchone()
            ords[entry.annotation_id] = int(row[0]) if row else None
        ord_ = ords[entry.annotation_id]
        if ord_ is None:
            yield entry, None, "annotation_not_found"
            continue
        ref_row = ref.execute("SELECT name_id FROM ref WHERE ord=? AND local_id=?",
                              (ord_, entry.local_id)).fetchone()
        r = None if ref_row is None else loci.execute(
            "SELECT seqid_id, start, end, strand, gene_id, primary_name FROM locus "
            "WHERE name_id=? AND ord=? AND local_id=?",
            (ref_row[0], ord_, entry.local_id)).fetchone()
        if r is None:
            yield entry, None, "locus_not_found"
            continue
        sq = (ord_, r["seqid_id"])
        if sq not in seqids:
            row = loci.execute("SELECT seqid FROM seqid WHERE ord=? AND seqid_id=?", sq).fetchone()
            seqids[sq] = row[0] if row else ""
        _aid, organism, accession, _source = info[ord_]
        taxid, gff_path = paths[ord_]
        gene_id = r["gene_id"] or ""
        yield entry, Gene(
            ord=ord_, annotation_id=entry.annotation_id, local_id=entry.local_id,
            organism=organism or "", accession=accession or "", taxid=taxid, gff_path=gff_path,
            seqid=seqids[sq], start=r["start"], end=r["end"],
            strand=STRAND.get(r["strand"], "."), symbol=r["primary_name"] or gene_id,
            gene_id=gene_id, pinned=entry.transcript_id), ""


# --------------------------------------------------------------------------- client's own IDs

#: Where a client ID can match, besides the GFF gene ID itself (``gene.source_gene_id``). A match
#: through a transcript namespace also pins that transcript; the others use the request's rule.
TRANSCRIPT_NAMESPACES = ("refseq_transcript", "refseq_mrna", "ensembl_transcript",
                         "ensemblgenomes-tr", "submitter_transcript")
COMMUNITY_GENE_NAMESPACES = (
    "hgnc", "mgi", "rgd", "zfin", "vgnc", "flybase", "wormbase", "sgd", "tair", "xenbase",
    "dictybase", "vectorbase", "pombase", "rap-db", "araport", "beebase", "beetlebase", "bgd",
    "aphidbase", "cgd", "genedb", "marpolbase", "apidb_toxodb", "apidb_cryptodb", "apidb_plasmodb",
    "imgt/gene-db", "cgnc", "fungidb", "i5knal", "nasoniabase", "jgidb", "phytozome")
GENE_ID_NAMESPACES = (("locus_tag", "geneid", "ensembl", "ensemblgenomes", "protein_id",
                       "refseq_protein", "ensembl_protein", "submitter_protein", "insdc_protein",
                       "ncbi_gp") + COMMUNITY_GENE_NAMESPACES + TRANSCRIPT_NAMESPACES)
ID_PREFIXES = ("gene-", "rna-", "cds-", "gene:", "transcript:", "CDS:", "cds:")
_BATCH = 400                          # SQLite bound-variable limit is far above this


def strip_id_prefix(text: str) -> str:
    """The id without the GFF prefix RefSeq/Ensembl put on feature IDs (``rna-NM_1`` -> ``NM_1``)."""
    for prefix in ID_PREFIXES:
        if text.startswith(prefix) and len(text) > len(prefix):
            return text[len(prefix):]
    return text


def _chunks(values: list[str], size: int = _BATCH) -> Iterator[list[str]]:
    for i in range(0, len(values), size):
        yield values[i:i + size]


def _marks(n: int) -> str:
    return ",".join("?" for _ in range(n))


def _shard_hits(conn: sqlite3.Connection, wanted: list[str]) -> dict[str, dict[int, str | None]]:
    """``candidate text -> {local_id: transcript pin or None}`` for every candidate found."""
    hits: dict[str, dict[int, str | None]] = {}
    for part in _chunks(wanted):
        for row in conn.execute(
                f"SELECT local_id, source_gene_id FROM gene WHERE source_gene_id IN ({_marks(len(part))})",
                part):
            hits.setdefault(row["source_gene_id"], {})[int(row["local_id"])] = None
        for row in conn.execute(
                f"SELECT local_id, namespace, accession FROM gene_xref "
                f"WHERE namespace IN ({_marks(len(GENE_ID_NAMESPACES))}) "
                f"AND accession IN ({_marks(len(part))})",
                [*GENE_ID_NAMESPACES, *part]):
            found = hits.setdefault(row["accession"], {})
            pin = row["accession"] if row["namespace"] in TRANSCRIPT_NAMESPACES else None
            found[int(row["local_id"])] = found.get(int(row["local_id"])) or pin
    return hits


def _gene_rows(conn: sqlite3.Connection, local_ids: list[int]) -> dict[int, sqlite3.Row]:
    rows: dict[int, sqlite3.Row] = {}
    for part in _chunks(local_ids):
        for row in conn.execute(
                "SELECT local_id, source_gene_id, seqid, start, end, strand, primary_name "
                f"FROM gene WHERE local_id IN ({_marks(len(part))})", part):
            rows[int(row["local_id"])] = row
    return rows


def id_genes(pres, reader, ids: tuple[tuple[str, tuple[str, ...]], ...]
             ) -> Iterator[tuple[str, Gene | None, str]]:
    """For each client id: ``(ref, gene, "")`` or ``(ref, None, reason)``, annotation by annotation.

    ``ref`` is the gene's ``annotation_id:local_id``, or ``annotation_id:<id>`` when there is none.
    Reasons: ``annotation_not_found`` (not in the index), ``gene_shard_unavailable``,
    ``id_not_found`` and ``id_ambiguous`` (the id names more than one gene of the annotation).
    """
    info = annotation_info(reader)
    paths = annotation_paths(reader)
    for annotation_id, values in ids:
        row = pres.execute("SELECT ord FROM annotation WHERE annotation_id=?",
                           (annotation_id,)).fetchone()
        if row is None:
            for value in values:
                yield f"{annotation_id}:{value}", None, "annotation_not_found"
            continue
        ord_ = int(row[0])
        try:
            conn = open_shard(annotation_id)
        except (GeneCorpusUnavailable, ShardUnavailable):
            for value in values:
                yield f"{annotation_id}:{value}", None, "gene_shard_unavailable"
            continue
        try:
            try:
                variants = {v: (v, strip_id_prefix(v)) for v in values}
                wanted = sorted({c for pair in variants.values() for c in pair})
                hits = _shard_hits(conn, wanted)
                picked: dict[str, dict[int, str | None]] = {}
                for value, pair in variants.items():
                    merged: dict[int, str | None] = {}
                    for cand in pair:
                        for lid, pin in hits.get(cand, {}).items():
                            merged[lid] = merged.get(lid) or pin
                    picked[value] = merged
                genes = _gene_rows(conn, sorted({lid for m in picked.values() for lid in m}))
            except sqlite3.OperationalError:          # the shard's query budget ran out
                for value in values:
                    yield f"{annotation_id}:{value}", None, "gene_shard_unavailable"
                continue
        finally:
            conn.close()
        _aid, organism, accession, _source = info[ord_]
        taxid, gff_path = paths[ord_]
        for value in values:
            found = picked[value]
            if not found:
                yield f"{annotation_id}:{value}", None, "id_not_found"
            elif len(found) > 1:
                yield f"{annotation_id}:{value}", None, "id_ambiguous"
            else:
                (lid, pin), = found.items()
                g = genes[lid]
                yield f"{annotation_id}:{lid}", Gene(
                    ord=ord_, annotation_id=annotation_id, local_id=lid, organism=organism or "",
                    accession=accession or "", taxid=taxid, gff_path=gff_path, seqid=g["seqid"],
                    start=int(g["start"]), end=int(g["end"]), strand=format_strand(g["strand"]),
                    symbol=g["primary_name"] or g["source_gene_id"],
                    gene_id=g["source_gene_id"], pinned=pin), ""
