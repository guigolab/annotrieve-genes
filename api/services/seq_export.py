"""Batch export for /sequences: resolve genes, fetch genomic windows from NCBI, run gffread.

Genes are processed in small batches (``SEQUENCES_BATCH_GENES``), so memory is bounded by one
batch of NCBI windows and a request of thousands of genes reports progress. Output order is the
order of the input genes; within a gene, the order of the selected transcripts.

A gene that cannot be processed is *skipped* (``on_error=skip``): it gets one manifest row with a
reason code and the export continues. With ``on_error=fail`` the first such gene aborts the
request with a :class:`SeqError`. Conditions that hit every gene (no gffread binary, deadline) are
always fatal.
"""
from __future__ import annotations

import json
import logging
import os
import shutil
import tempfile
import time
from collections import Counter, deque
from collections.abc import Callable, Iterable, Iterator
from concurrent.futures import Future, ThreadPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from helpers.gff_slice import dedupe_gff_lines, shift_gff_lines, write_gff, write_multi_fasta
from helpers.gffread_runner import (
    GffreadError,
    SequenceAction,
    parse_fasta_records,
    run_gffread,
)
from helpers.ncbi_eutils import NcbiError, NcbiEutilsClient, get_ncbi_client
from helpers.tabix_fetch import release_memory
from helpers.windows import CoalescedWindow, GenomicWindow, coalesce_windows, slice_sequence
from services.seq_genes import Gene
from services.seq_request import QUERY_FIELDS, SeqRequest
from services.seq_resolve import GeneResolver, Resolved, SeqError
from services.seq_slots import pool as shared
from settings import settings

logger = logging.getLogger(__name__)

MANIFEST_COLUMNS = ("locus_ref", "annotation_id", "symbol", "status", "transcript_id", "rule",
                    "n_candidates", "reason", "seq_length", "message")
_STATUS_BY_REASON = {
    "transcript_not_found": 404, "gff_unavailable": 404, "annotation_not_found": 404,
    "locus_not_found": 404, "id_not_found": 404, "gene_shard_unavailable": 503,
    "ncbi_error": 502, "ncbi_sequence_truncated": 502,
}

# (locus_ref, gene or None, reason if the gene could not even be looked up)
Item = tuple[str, "Gene | None", str]
Progress = Callable[[int, "int | None", Counter], None]
#: Raises to end the export (cancelled, worker stopping); called between genes and between fetches.
Check = Callable[[], None]


@dataclass
class ExportResult:
    fasta_path: Path
    manifest_path: Path
    n_sequences: int
    n_genes: int
    n_skipped: int
    reasons: dict[str, int]


def _clean(text: str) -> str:
    out = "".join("_" if (c.isspace() or c == "|") else c for c in (text or ""))
    return out or "NA"


def _defline(res: Resolved, tid: str, buffer_bp: int) -> str:
    g, model = res.gene, res.models[tid]
    tail = f" {g.seqid}:{model.start}-{model.end}({model.strand})"
    if buffer_bp:
        tail += f" buffer={buffer_bp}"
    return "|".join((_clean(g.symbol or g.gene_id), _clean(g.organism),
                     str(g.taxid) if g.taxid else "NA", _clean(g.accession),
                     _clean(g.annotation_id), _clean(tid))) + tail


def _fasta_record(header: str, sequence: str, width: int = 70) -> bytes:
    """``>header`` and the sequence in lines of ``width`` (as gffread writes them)."""
    lines = [sequence[i:i + width] for i in range(0, len(sequence), width)]
    return (">" + header + "\n" + "\n".join(lines) + "\n").encode()


def _fatal(reason: str, message: str, locus_ref: str, **extra) -> SeqError:
    return SeqError(reason, message or reason, status=_STATUS_BY_REASON.get(reason, 422),
                    locus_ref=locus_ref, **extra)


def _submit_windows(windows: list[GenomicWindow], pool: ThreadPoolExecutor,
                    client: NcbiEutilsClient
                    ) -> tuple[dict[GenomicWindow, CoalescedWindow], dict[tuple, Future]]:
    """Queue the NCBI requests of one batch on the download's pool and return at once:
    ({window: the merged window that covers it}, {(accession, start, stop, strand): future}).
    Merging is per batch; the future gives the sequence or the ``NcbiError``."""
    coalesced = coalesce_windows(
        windows, gap_bp=int(settings.SEQUENCES_COALESCE_GAP_BP),
        max_merged_bp=min(1_000_000, int(settings.SEQUENCES_MAX_WINDOW_BP)))
    parent = {m: cw for cw in coalesced for m in cw.members}

    def one(cw: CoalescedWindow) -> "str | NcbiError":
        try:
            return client.fetch_window(
                GenomicWindow(cw.accession, cw.start, cw.stop, cw.strand),
                allow_truncation=True).sequence
        except NcbiError as exc:
            return exc

    return parent, {(cw.accession, cw.start, cw.stop, cw.strand): pool.submit(one, cw)
                    for cw in coalesced}


def _collect(futures: dict[tuple, Future], deadline: float, client: NcbiEutilsClient,
             check: Check) -> dict[tuple[str, int, int, int], "str | NcbiError"]:
    """The results of ``_submit_windows`` (waits for them, in order)."""
    fetched: dict[tuple[str, int, int, int], str | NcbiError] = {}
    for key, future in futures.items():
        value = future.result()
        check()
        if time.monotonic() > deadline:
            raise SeqError("sequences_timeout", "sequences request exceeded its deadline",
                           status=504)
        if isinstance(value, NcbiError) and value.code == "ncbi_api_key_rejected":
            # Every other request would be refused too: the download stops here.
            if client.spends_users_key:
                raise SeqError(value.code, str(value), status=value.status)
            raise SeqError("ncbi_unavailable", "NCBI refused the service's own API key; "
                           "this is a fault on our side", status=503)
        fetched[key] = value
    return fetched


def _cut(res: Resolved, parent: CoalescedWindow, fetched, buffer_bp: int
         ) -> tuple[GenomicWindow, str] | tuple[str, str]:
    """(window, sequence) for one gene, or (reason, message) when NCBI data is unusable."""
    w = res.window
    value = fetched[(parent.accession, parent.start, parent.stop, parent.strand)]
    if isinstance(value, NcbiError):
        code = value.code if value.code in ("ncbi_sequence_not_found", "ncbi_timeout") else "ncbi_error"
        return code, str(value)
    available_stop = parent.start + len(value) - 1
    slice_stop = min(w.stop, available_stop)
    if slice_stop < w.start:
        return "ncbi_sequence_truncated", "NCBI sequence does not cover the transcript window"
    if w.strand == 2:
        # A reverse-complemented window starts at its highest position and runs down.
        cut = value[available_stop - slice_stop: available_stop - w.start + 1]
    else:
        cut = slice_sequence(value, fetched_start=parent.start, slice_start=w.start,
                             slice_stop=slice_stop)
    if len(cut) < w.length:
        covered_stop = w.start + len(cut) - 1
        for tid, model in res.models.items():
            if model.start < w.start or model.end > covered_stop:
                return "ncbi_sequence_truncated", (
                    f"NCBI sequence truncated inside transcript {tid} (ends at {covered_stop})")
        if buffer_bp <= 0:
            return "ncbi_sequence_truncated", "NCBI sequence truncated without buffer flank"
    return GenomicWindow(w.accession, w.start, w.start + len(cut) - 1, w.strand), cut


@dataclass
class _Queued:
    """One batch after reading the GFFs, its NCBI requests queued on the download's pool (then
    ``_collect`` gives their results and the batch is ready for gffread)."""
    resolved: list          # (ref, gene, Resolved | None, reason, message), in request order
    parent: dict
    futures: dict


@dataclass
class _Job:
    ref: str
    gene: Gene
    res: Resolved
    window: GenomicWindow
    sequence: str
    gid: str
    buffer_bp: int          # the --w-add this gene gets (clamped to its window)


def _effective_buffer(res: Resolved, window: GenomicWindow, req: SeqRequest) -> int:
    buffer_bp = req.buffer_bp
    if buffer_bp and req.action in (SequenceAction.transcript, SequenceAction.genomic):
        tx_start = min(m.start for m in res.models.values())
        tx_end = max(m.end for m in res.models.values())
        return max(0, min(buffer_bp, tx_start - window.start, window.stop - tx_end))
    return buffer_bp


def _group_jobs(jobs: list[_Job]) -> list[list[_Job]]:
    """
    Genes of one annotation with the same buffer share one gffread call (one process start and one
    GFF/FASTA pair instead of one per gene). A transcript id seen twice starts a new group, so the
    records of a group can be told apart by id.
    """
    groups: list[list[_Job]] = []
    open_: dict[tuple, tuple[set, list[_Job]]] = {}
    for job in jobs:
        key = (job.gene.ord, job.buffer_bp)
        tids = {c.transcript_id for c in job.res.chosen}
        cur = open_.get(key)
        if cur is None or cur[0] & tids:
            cur = (set(), [])
            open_[key] = cur
            groups.append(cur[1])
        cur[0].update(tids)
        cur[1].append(job)
    return groups


def _gffread_jobs(jobs: list[_Job], req: SeqRequest, work: Path, deadline: float) -> dict[str, dict[str, tuple[bytes, int]]]:
    """One gffread call for ``jobs``: {gid: {transcript_id: (record, length)}}."""
    lines: list[str] = []
    seqs: list[tuple[str, str]] = []
    headers: dict[str, str] = {}
    expected = 0
    for job in jobs:
        mine: list[str] = []
        for cand in job.res.chosen:
            mine.extend(job.res.models[cand.transcript_id].lines)
            headers[cand.transcript_id] = _defline(job.res, cand.transcript_id, req.buffer_bp)
            expected += 1
        lines.extend(shift_gff_lines(dedupe_gff_lines(mine), new_seqid=job.gid,
                                     origin=job.window.start))
        seqs.append((job.gid, job.sequence))
    stem = jobs[0].gid
    gff, fa, raw = work / f"{stem}.gff3", work / f"{stem}.fa", work / f"{stem}.raw.fa"
    try:
        write_gff(gff, lines)
        write_multi_fasta(fa, seqs)
        with shared.gffread(deadline - time.monotonic()) as free:
            remaining = deadline - time.monotonic()
            if not free or remaining <= 0:
                raise SeqError("sequences_timeout", "sequences request exceeded its deadline",
                               status=504)
            run_gffread(gff_path=gff, fasta_path=fa, out_path=raw, action=req.action,
                        buffer_bp=jobs[0].buffer_bp, include_exon_coords=req.include_exon_coords,
                        timeout_s=min(float(settings.GFFREAD_TIMEOUT_S), max(1.0, remaining)))
        got = parse_fasta_records(raw, header_for_id=headers)
        if len(got) != expected:
            raise GffreadError("gffread_failed",
                               f"gffread returned {len(got)} records, expected {expected}")
        out = {job.gid: {c.transcript_id: got[c.transcript_id] for c in job.res.chosen}
               for job in jobs}
        return out
    finally:
        for p in (gff, fa, raw, Path(str(fa) + ".fai")):
            p.unlink(missing_ok=True)


def _run_group(jobs: list[_Job], req: SeqRequest, work: Path, deadline: float
               ) -> dict[str, "dict | GffreadError"]:
    """Run a group; if gffread fails on it, retry the genes one by one so only the bad one is lost."""
    try:
        return _gffread_jobs(jobs, req, work, deadline)
    except GffreadError as exc:
        if len(jobs) == 1 or exc.code == "gffread_unavailable":
            return {job.gid: exc for job in jobs}
    out: dict[str, dict | GffreadError] = {}
    for job in jobs:
        try:
            out.update(_gffread_jobs([job], req, work, deadline))
        except GffreadError as exc:
            out[job.gid] = exc
    return out


@dataclass
class PlanCount:
    """What a request would give, from the GFF slices only."""
    n_sequences: int
    n_skipped: int
    reasons: dict[str, int]
    #: False when the count stopped early (above the limit, or out of time): the numbers are
    #: lower bounds.
    complete: bool
    #: True when it stopped because its time budget ran out (not because of the limit).
    timed_out: bool = False


class PooledResolver:
    """``GeneResolver`` for the request handlers (the sequence count of ``POST /downloads``,
    ``/transcripts``): each gene borrows an open index from the pool shared with the running
    downloads (``seq_slots``), so these requests open no indexes of their own. Get one from
    ``plan_resolver``."""

    def __init__(self, req: SeqRequest, deadline: float | None = None,
                 wait_s: float | None = None) -> None:
        self.inner = GeneResolver(req.action.value, req.rule, req.buffer_bp, trim_on_evict=False)
        self._own = self.inner.tabix          # never opens anything: the borrowed one is used
        self.deadline = deadline
        self.wait_s = wait_s

    def resolve(self, gene: Gene) -> Resolved:
        """Raises ``TimeoutError`` when no index came free by the deadline, or within ``wait_s``
        for this gene."""
        deadline = self.deadline
        if self.wait_s is not None:
            mine = time.monotonic() + self.wait_s
            deadline = mine if deadline is None else min(deadline, mine)
        with shared.index(("plan", id(self)), deadline) as tabix:
            self.inner.tabix = tabix
            try:
                return self.inner.resolve(gene)
            finally:
                self.inner.tabix = self._own


@contextmanager
def plan_resolver(req: SeqRequest, deadline: float | None = None,
                  wait_s: float | None = None) -> Iterator[PooledResolver]:
    with shared.running():
        resolver = PooledResolver(req, deadline, wait_s)
        try:
            yield resolver
        finally:
            resolver.inner.close()
            release_memory()


def count_plan(req: SeqRequest, items: Iterable[Item], limit: int,
               budget_s: float | None = None) -> PlanCount:
    """
    Sequences the request would give and genes it would skip (with the reason), from the GFF
    slices only (no network). Stops once the sequence count is above ``limit``, or after
    ``budget_s`` seconds (``timed_out``; the export counts again as it runs). A gene that cannot
    be resolved gives none and is counted as skipped, as the export does later.
    """
    deadline = None if budget_s is None else time.monotonic() + budget_s
    total = skipped = 0
    reasons: Counter = Counter()
    complete, timed_out = True, False
    with plan_resolver(req, deadline) as resolver:
        for _ref, gene, reason in items:
            if deadline is not None and time.monotonic() > deadline:
                complete, timed_out = False, True
                break
            if gene is None:
                skipped += 1
                reasons[reason or "unresolved"] += 1
                continue
            try:
                res = resolver.resolve(gene)
            except TimeoutError:
                complete, timed_out = False, True
                break
            if res.ok:
                total += len(res.chosen)
                if total > limit:
                    complete = False
                    break
            else:
                skipped += 1
                reasons[res.reason or "unresolved"] += 1
    return PlanCount(total, skipped, dict(reasons), complete, timed_out)


def _row(*cols) -> str:
    return "\t".join(str(c).replace("\t", " ").replace("\n", " ") for c in cols) + "\n"


_LIST_SHOWN = 20             # entries of a long list written out in the report's header
_JSON_MAX_CHARS = 4000       # the request as JSON is written whole only up to this size


def _one_line(value) -> str:
    """Text for one ``#`` line: no tab, no line break, no other control character."""
    return "".join(" " if (c.isspace() or ord(c) < 32) else c for c in str(value)).strip()


def _listed(value) -> str:
    """``a,b,c`` (at most ``_LIST_SHOWN`` entries, then ``(+N more)``); ``-`` when empty."""
    if value is None or value == "" or value == [] or value == ():
        return "-"
    if isinstance(value, (list, tuple)):
        shown = ",".join(_one_line(v) for v in value[:_LIST_SHOWN])
        return shown + (f" (+{len(value) - _LIST_SHOWN} more)" if len(value) > _LIST_SHOWN else "")
    return _one_line(value)


def report_header(req: SeqRequest, *, download_id: str, data_version: str | None,
                  catalogue_date: str | None, n_genes: int, n_sequences: int, n_skipped: int,
                  reasons: dict[str, int], finished: datetime | None = None) -> str:
    """The ``#`` lines at the top of the report TSV: what was asked and what came out, enough to
    ask for the same download again. Never holds the client's NCBI key or address."""
    norm = req.normalised()
    rule = norm["transcript"]
    when = (finished or datetime.now(timezone.utc)).strftime("%Y-%m-%dT%H:%M:%SZ")
    lines = [
        "annotrieve-genes download report",
        f"generated: {when}",
        f"download_id: {download_id}",
        f"data_version: {data_version or '-'}",
        f"catalogue_date: {catalogue_date or '-'}",
        f"action: {norm['action']}",
        f"transcript_rule: {rule if isinstance(rule, str) else json.dumps(rule, sort_keys=True)}",
        f"flank_bp: {norm['buffer_bp']}",
        f"exon_coords: {str(norm['exon_coords']).lower()}",
        f"on_error: {norm['on_error']}",
        f"max_genes: {norm['max_genes']}",
    ]
    if req.query is not None:
        lines.append("genes_from: query")
        for key in QUERY_FIELDS:
            val = req.query.get(key)
            if isinstance(val, bool):
                val = str(val).lower()
            elif isinstance(val, (list, tuple)) and val and isinstance(val[0], dict):
                val = [json.dumps(v, sort_keys=True) for v in val]
            lines.append(f"query.{key}: {_listed(val)}")
    elif req.ids is not None:
        lines.append("genes_from: ids")
        lines.append(f"ids: {len(req.ids)} annotation(s), "
                     f"{sum(len(i) for _a, i in req.ids)} id(s); annotations: "
                     f"{_listed([a for a, _i in req.ids])}")
    else:
        lines.append("genes_from: loci")
        loci = req.loci or ()
        lines.append(f"loci: {len(loci)} entries; first: "
                     f"{_listed([e.locus_ref + (':' + e.transcript_id if e.transcript_id else '') for e in loci])}")
    lines += [
        f"genes: {n_genes}",
        f"sequences: {n_sequences}",
        f"skipped_genes: {n_skipped}"
        + (" (" + ", ".join(f"{k} {v}" for k, v in sorted(reasons.items())) + ")" if reasons else ""),
        "fasta_record: >symbol|organism|taxid|assembly|annotation_id|transcript_id "
        "seqid:start-end(strand)" + (" buffer=<flank_bp>" if norm["buffer_bp"] else ""),
        # '|' separates the fields of a record, so an id that holds one is written with '_' there.
        "fasta_spelling: in a FASTA record a '|' or a space inside a field is written as '_'; "
        "the transcript_id column below keeps the spelling of the GFF",
        "row_key: locus_ref identifies a row; transcript_id may repeat (a gene split in several "
        "pieces under one transcript id gives records that differ only in their coordinates)",
    ]
    blob = json.dumps(norm, sort_keys=True, separators=(",", ":"))
    lines.append("request_json: " + (blob if len(blob) <= _JSON_MAX_CHARS
                                      else f"(not written: {len(blob):,} characters)"))
    return "".join(f"# {_one_line(line)}\n" for line in lines)


def _prepend(header: str, rows: Path, dest: Path) -> None:
    """``dest`` = ``header`` + the rows of ``rows`` (copied in blocks, not read whole)."""
    tmp = dest.with_name(dest.name + ".hdr")
    with open(tmp, "w", encoding="utf-8") as out, open(rows, encoding="utf-8") as src:
        out.write(header)
        shutil.copyfileobj(src, out, 1 << 20)
    os.replace(tmp, dest)
    rows.unlink(missing_ok=True)


def run_export(req: SeqRequest, items: Iterable[Item], *, out_dir: Path,
               total: int | None = None, progress: Progress | None = None,
               deadline: float | None = None, client: NcbiEutilsClient | None = None,
               fetch_threads: int | None = None, check: Check | None = None,
               data_version: str | None = None, catalogue_date: str | None = None) -> ExportResult:
    """
    Four stages per batch of genes: *resolve* (read the GFFs; one batch at a time, ahead of the rest),
    *fetch* (the batch's NCBI windows are queued on the download's one pool of ``fetch_threads``
    threads as soon as the batch is resolved, so the requests of several batches are in flight
    together and the NCBI rate, not our batch edges, is the limit), *process* (gffread, a few groups
    at a time) and *write* (in request order, whatever order the windows arrive in).
    ``SEQUENCES_FETCH_BATCHES`` batches are kept ahead of the one being written.

    Memory: up to ``SEQUENCES_FETCH_BATCHES`` + 1 batches of NCBI windows per download (a batch ends
    at ``SEQUENCES_BATCH_GENES`` genes or ``SEQUENCES_BATCH_BP``); open GFF indexes and gffread
    children are shared by all running downloads (see ``seq_slots``).

    ``client`` is the NCBI client to spend (default: the service's own key). ``data_version`` and
    ``catalogue_date`` go into the ``#`` header of the report (``report_header``).
    """
    with shared.running():
        return _run_export(req, items, out_dir=out_dir, total=total, progress=progress,
                           deadline=deadline, client=client or get_ncbi_client(),
                           fetch_threads=fetch_threads or int(settings.NCBI_WORKERS),
                           check=check or (lambda: None),
                           data_version=data_version, catalogue_date=catalogue_date)


def _run_export(req: SeqRequest, items: Iterable[Item], *, out_dir: Path, total: int | None,
                progress: Progress | None, deadline: float | None, client: NcbiEutilsClient,
                fetch_threads: int, check: Check, data_version: str | None = None,
                catalogue_date: str | None = None) -> ExportResult:
    deadline = deadline if deadline is not None else (time.monotonic() + float(settings.SEQUENCES_DEADLINE_S))
    out_dir.mkdir(parents=True, exist_ok=True)
    n_resolvers = max(1, int(settings.SEQUENCES_RESOLVE_WORKERS))
    n_gffread = max(1, int(settings.SEQUENCES_GFFREAD_WORKERS))
    depth = max(1, int(settings.SEQUENCES_FETCH_BATCHES))
    resolvers = [GeneResolver(req.action.value, req.rule, req.buffer_bp, trim_on_evict=False)
                 for _ in range(n_resolvers)]
    fasta_part, manifest_part = out_dir / "result.fa.part", out_dir / "manifest.tsv.part"
    counts: Counter = Counter()
    reasons: Counter = Counter()
    n_genes = n_seq = 0
    gene_counter = 0
    work_root = Path(tempfile.mkdtemp(prefix="seq-", dir=out_dir))
    fetch_pool = ThreadPoolExecutor(max(1, fetch_threads), thread_name_prefix="seq-fetch")
    pending: deque[tuple[Future, int]] = deque()      # resolved batches, oldest first

    def skip(manifest, ref: str, gene: Gene | None, reason: str, message: str,
             res: Resolved | None = None) -> None:
        if req.on_error == "fail":
            raise _fatal(reason, message, ref)
        counts["skipped"] += 1
        reasons[reason] += 1
        manifest.write(_row(ref, gene.annotation_id if gene else ref.rpartition(":")[0],
                            gene.symbol if gene else "", "skipped", "",
                            res.rule if res else "", res.n_candidates if res else 0,
                            reason, 0, message))

    def prepare(batch: list[Item], rpool: ThreadPoolExecutor) -> _Queued:
        """Resolve one batch in the GFFs and queue its NCBI windows."""
        if time.monotonic() > deadline:
            raise SeqError("sequences_timeout", "sequences request exceeded its deadline",
                           status=504)
        slots: list = [None] * len(batch)
        buckets: list[list[int]] = [[] for _ in resolvers]
        for i, (ref, gene, reason) in enumerate(batch):
            if gene is None:
                slots[i] = (ref, None, None, reason, reason.replace("_", " "))
            else:
                # The same annotation always goes to the same resolver, which keeps its index open.
                buckets[gene.ord % len(resolvers)].append(i)

        def work(k: int) -> None:
            own = resolvers[k].tabix
            with shared.index((id(resolvers), k)) as tabix:
                resolvers[k].tabix = tabix
                try:
                    for i in sorted(buckets[k], key=lambda i: (batch[i][1].ord, i)):
                        ref, gene, _reason = batch[i]
                        check()
                        res = resolvers[k].resolve(gene)
                        slots[i] = (ref, gene, res, res.reason, res.message)
                finally:
                    resolvers[k].tabix = own

        active = [k for k in range(len(resolvers)) if buckets[k]]
        if len(active) <= 1:
            for k in active:
                work(k)
        else:
            list(rpool.map(work, active))
        release_memory()

        ok = [r for _, _, r, reason, _ in slots if r is not None and not reason]
        parent, futures = _submit_windows([r.window for r in ok], fetch_pool, client) if ok else ({}, {})
        return _Queued(slots, parent, futures)

    try:
        with open(fasta_part, "wb") as fasta, open(manifest_part, "w", encoding="utf-8") as manifest, \
                ThreadPoolExecutor(1, thread_name_prefix="seq-resolve-ahead") as resolving, \
                ThreadPoolExecutor(n_resolvers, thread_name_prefix="seq-resolve") as rpool, \
                ThreadPoolExecutor(n_gffread, thread_name_prefix="seq-gffread") as gpool:
            manifest.write("\t".join(MANIFEST_COLUMNS) + "\n")

            def process(prep: _Queued, fetched: dict) -> None:
                nonlocal n_seq, gene_counter
                if time.monotonic() > deadline:
                    raise SeqError("sequences_timeout", "sequences request exceeded its deadline",
                                   status=504)
                limit = int(settings.SEQUENCES_MAX_SEQUENCES)
                if n_seq + sum(len(r.chosen) for _, _, r, reason, _ in prep.resolved
                               if r is not None and not reason) > limit:
                    raise SeqError("too_many_sequences", f"the request gives more than {limit} "
                                   "sequences; narrow it or choose one transcript per gene",
                                   status=413)
                plan: list = []                       # a skip tuple or a _Job, in request order
                jobs: list[_Job] = []
                results: dict[str, dict | GffreadError] = {}
                for ref, gene, res, reason, message in prep.resolved:
                    if reason or res is None:
                        plan.append((ref, gene, reason, message, res))
                        continue
                    cut = _cut(res, prep.parent[res.window], fetched, req.buffer_bp)
                    if isinstance(cut[0], str):
                        plan.append((ref, gene, cut[0], cut[1], res))
                        continue
                    window, sequence = cut
                    gene_counter += 1
                    job = _Job(ref, gene, res, window, sequence, f"g{gene_counter}",
                               _effective_buffer(res, window, req))
                    plan.append(job)
                    if req.action is SequenceAction.genomic:
                        # The whole gene is the NCBI sequence as fetched (already on the gene's strand).
                        tid = res.chosen[0].transcript_id
                        results[job.gid] = {tid: (_fasta_record(_defline(res, tid, req.buffer_bp),
                                                                sequence), len(sequence))}
                    else:
                        jobs.append(job)

                groups = _group_jobs(jobs)
                if len(groups) <= 1:
                    for g in groups:
                        results.update(_run_group(g, req, work_root, deadline))
                else:
                    for out in gpool.map(lambda g: _run_group(g, req, work_root, deadline),
                                         groups):
                        results.update(out)

                for entry in plan:
                    if isinstance(entry, tuple):
                        ref, gene, reason, message, res = entry
                        skip(manifest, ref, gene, reason, message, res)
                        continue
                    got = results[entry.gid]
                    if isinstance(got, GffreadError):
                        if got.code == "gffread_unavailable":
                            raise SeqError(got.code, str(got), status=503) from got
                        skip(manifest, entry.ref, entry.gene, "gffread_failed", str(got), entry.res)
                        continue
                    counts["ok"] += 1
                    for cand in entry.res.chosen:
                        record, length = got[cand.transcript_id]
                        fasta.write(record)
                        n_seq += 1
                        manifest.write(_row(entry.ref, entry.gene.annotation_id, entry.gene.symbol,
                                            "ok", cand.transcript_id, entry.res.rule,
                                            entry.res.n_candidates, "", length, ""))

            def finish() -> None:
                nonlocal n_genes
                fut, size = pending.popleft()
                queued = fut.result()
                fetched = _collect(queued.futures, deadline, client, check)
                process(queued, fetched)
                n_genes += size
                if progress:
                    progress(n_genes, total, counts)

            def submit(batch: list[Item]) -> None:
                pending.append((resolving.submit(prepare, batch, rpool), len(batch)))
                while len(pending) > depth:
                    finish()

            try:
                batch: list[Item] = []
                batch_bp = 0
                for item in items:
                    batch.append(item)
                    if item[1] is not None:
                        batch_bp += item[1].end - item[1].start + 1 + 2 * req.buffer_bp
                    if (len(batch) >= int(settings.SEQUENCES_BATCH_GENES)
                            or batch_bp >= int(settings.SEQUENCES_BATCH_BP)):
                        submit(batch)
                        batch, batch_bp = [], 0
                if batch:
                    submit(batch)
                while pending:
                    finish()
            finally:
                # On a stop, a cancel or an error: batches not yet read and requests not yet sent
                # are dropped, not waited for (the executors below wait for whatever is running).
                for fut, _ in pending:
                    fut.cancel()
                fetch_pool.shutdown(wait=False, cancel_futures=True)
    except BaseException:
        fasta_part.unlink(missing_ok=True)
        manifest_part.unlink(missing_ok=True)
        raise
    finally:
        fetch_pool.shutdown(wait=True)             # requests already sent end before the client does
        for r in resolvers:
            r.close()
        shutil.rmtree(work_root, ignore_errors=True)

    fasta_path, manifest_path = out_dir / "result.fa", out_dir / "manifest.tsv"
    os.replace(fasta_part, fasta_path)
    _prepend(report_header(req, download_id=out_dir.name, data_version=data_version,
                           catalogue_date=catalogue_date, n_genes=n_genes, n_sequences=n_seq,
                           n_skipped=counts["skipped"], reasons=dict(reasons)),
             manifest_part, manifest_path)
    return ExportResult(fasta_path, manifest_path, n_seq, n_genes, counts["skipped"],
                        dict(reasons))
