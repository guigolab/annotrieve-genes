"""
Harvest CLI: annotation report → per-GFF genes.sqlite shards.

    python -m gene_corpus.harvest \\
        --gff-mode local --files-root /data/files \\
        --work-dir /data/gene_corpus_build \\
        [--annotation-id ID ...]
"""
from __future__ import annotations

import argparse
import json
import multiprocessing
import resource
import sqlite3
import sys
from collections import Counter, deque
from multiprocessing.connection import wait
from pathlib import Path

from gene_corpus.catalog import DEFAULT_API_BASE, AnnotationJob, load_report_rows
from gene_corpus.lock import add_lock_args
from gene_corpus.resolve import resolve_jobs
from gene_corpus.sql.per_gff import shard_sqlite_path, tier_a_counts_n
from gene_corpus.stream.harvest import harvest_annotation


def prepare_job(job: AnnotationJob) -> AnnotationJob:
    """Validate job is ready for harvest."""
    if job.gate is None:
        raise ValueError(f"job missing gate: {job.annotation_id}")
    if job.gff_mode == "local" and not job.resolved_path:
        raise ValueError(f"job missing resolved_path: {job.annotation_id}")
    if job.gff_mode == "url" and not job.resolved_url:
        raise ValueError(f"job missing resolved_url: {job.annotation_id}")
    return job


def _counts_from_shard(job: AnnotationJob, per_gff_root: str) -> tuple[int, str]:
    """Read Tier A pair count from an existing shard (skip path)."""
    shard = shard_sqlite_path(Path(per_gff_root), job.annotation_id)
    conn = sqlite3.connect(str(shard))
    try:
        n_pairs = tier_a_counts_n(conn)
    finally:
        conn.close()
    return n_pairs, job.annotation_id


def _harvest_one(
    job: AnnotationJob, per_gff_root: str, memory_flush_units: int | None = None
) -> tuple[int, str]:
    """Worker entry: returns (n_pairs, annotation_id)."""
    kwargs = {} if memory_flush_units is None else {"memory_flush_units": memory_flush_units}
    n_pairs = harvest_annotation(job, per_gff_root=Path(per_gff_root), **kwargs)
    return n_pairs, job.annotation_id


def process_one(
    job: AnnotationJob,
    per_gff_root: str,
    *,
    force: bool = False,
    memory_flush_units: int | None = None,
) -> tuple[int, str, bool]:
    """
    Harvest or skip if ``genes.sqlite`` already exists (unless ``force``).

    ``force`` means do not skip; the previous shard is kept until harvest
    atomically replaces it on success.

    Returns ``(n_pairs, annotation_id, skipped_existing)``.
    """
    shard = shard_sqlite_path(Path(per_gff_root), job.annotation_id)
    if shard.is_file() and not force:
        n_pairs, ann_id = _counts_from_shard(job, per_gff_root)
        return n_pairs, ann_id, True
    n_pairs, ann_id = _harvest_one(job, per_gff_root, memory_flush_units)
    return n_pairs, ann_id, False


# Address-space cap of each harvest child (RLIMIT_AS): a GFF that needs more fails alone with
# MemoryError instead of pushing the container into the OOM killer. Typical peak: ~250 MB RSS,
# ~350 MB address space.
DEFAULT_MAX_MEMORY_MB = 1200
STEP_BUDGET_MB = 2000          # CLAUDE.md: any job step under about 2 GB, all workers together


def worker_cap_mb(max_memory_mb: int, workers: int) -> int:
    """Each harvest process's cap: ``max_memory_mb``, lowered so that ``workers`` of them stay
    within the step budget (2 workers: 1000 MB each). 0 (no cap) stays 0."""
    if max_memory_mb <= 0:
        return 0
    return min(max_memory_mb, STEP_BUDGET_MB // max(1, workers))


def _child(conn, job: AnnotationJob, per_gff_root: str, force: bool,
           memory_flush_units: int | None, max_memory_mb: int) -> None:
    """Runs in a fresh process per GFF; sends ``("ok", result)`` or ``("err", message)``."""
    try:
        if max_memory_mb:
            cap = max_memory_mb * 1024 * 1024
            resource.setrlimit(resource.RLIMIT_AS, (cap, cap))
        msg = ("ok", process_one(job, per_gff_root, force=force,
                                 memory_flush_units=memory_flush_units))
    except BaseException as exc:  # noqa: BLE001 - reported by the parent
        msg = ("err", f"{type(exc).__name__}: {exc}")
    try:
        conn.send(msg)
    finally:
        conn.close()


def run_jobs(jobs: list[AnnotationJob], per_gff_root: str, *, workers: int, force: bool,
             memory_flush_units: int | None, max_memory_mb: int):
    """Harvest each job in its own child process, ``workers`` at a time. Yields
    ``(job, result, error)``: ``result`` is ``process_one``'s tuple, or ``error`` a message (also
    when the child died without answering, e.g. killed)."""
    ctx = multiprocessing.get_context("fork")
    todo = deque(jobs)
    running: dict = {}                       # sentinel -> (process, connection, job)
    while todo or running:
        while todo and len(running) < workers:
            job = todo.popleft()
            recv, send = ctx.Pipe(duplex=False)
            proc = ctx.Process(target=_child, args=(send, job, per_gff_root, force,
                                                    memory_flush_units, max_memory_mb))
            proc.start()
            send.close()
            running[proc.sentinel] = (proc, recv, job)
        for sentinel in wait(list(running)):
            proc, recv, job = running.pop(sentinel)
            try:
                msg = recv.recv() if recv.poll() else None
            except (EOFError, OSError):
                msg = None
            recv.close()
            proc.join()
            if msg is None:
                yield job, None, f"harvest process died (exit code {proc.exitcode})"
            elif msg[0] == "ok":
                yield job, msg[1], None
            else:
                yield job, None, msg[1]


def _write_jobs_jsonl(path: Path, jobs: list[AnnotationJob]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for job in jobs:
            handle.write(json.dumps(job.to_dict(), ensure_ascii=False) + "\n")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Download/filter the annotation report and harvest per-GFF "
            "genes.sqlite shards (no global merge)."
        )
    )
    parser.add_argument(
        "--api-base",
        default=DEFAULT_API_BASE,
        help=f"Annotrieve API root (default: {DEFAULT_API_BASE})",
    )
    parser.add_argument(
        "--report",
        type=Path,
        default=None,
        help="local annotation report TSV (skip download)",
    )
    parser.add_argument(
        "--download-timeout",
        type=float,
        default=600.0,
        help="timeout seconds for report download",
    )
    parser.add_argument(
        "--gff-mode",
        choices=("local", "url"),
        default="local",
        help="local: files-root + bgzip_path (required to write shards)",
    )
    parser.add_argument(
        "--files-root",
        type=Path,
        default=None,
        help="host mount of annotations volume (required for --gff-mode local)",
    )
    parser.add_argument(
        "--annotation-id",
        action="append",
        default=None,
        metavar="ID",
        help="harvest only these annotation_ids (repeatable; default: all)",
    )
    parser.add_argument(
        "--annotation-ids-file",
        type=Path,
        default=None,
        help=(
            "file with annotation_ids (one per line, or a TSV whose first column is the id; "
            "a header line 'annotation_id' and blank lines are ignored). "
            "Added to --annotation-id."
        ),
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="process pool size (1 or 2; default: 1)",
    )
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=Path("tmp/gene_corpus_build"),
        help="output root (writes per_gff/ and jobs.jsonl)",
    )
    parser.add_argument(
        "--memory-flush-units",
        type=int,
        default=None,
        help=(
            "flush the open-locus window at this size (default 2,000,000). "
            "Lower it (for example 200000) for huge annotations to cut memory."
        ),
    )
    parser.add_argument(
        "--max-memory-mb",
        type=int,
        default=DEFAULT_MAX_MEMORY_MB,
        help=(f"address-space cap of each GFF's harvest process (default "
              f"{DEFAULT_MAX_MEMORY_MB}; 0 = no cap). With --workers 2, each is held to "
              f"{STEP_BUDGET_MB // 2} so both stay within the {STEP_BUDGET_MB} MB step budget. "
              "A GFF over it fails alone."),
    )
    add_lock_args(parser)
    parser.add_argument(
        "--force",
        action="store_true",
        help="re-harvest even when genes.sqlite already exists",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    from gene_corpus.lock import EXIT_BUSY, Busy, work_lock

    args = build_parser().parse_args(argv)
    try:
        with work_lock(args.lock_file, wait=args.wait):        # one writer at a time with the sync
            return _run(args)
    except Busy as exc:
        print(str(exc), file=sys.stderr)
        return EXIT_BUSY


def _run(args) -> int:
    from gene_corpus.scratch import default_scratch, use_scratch_dir

    # The report download and SQLite's index sorts of big shards: NFS work area, not local disk.
    use_scratch_dir(default_scratch(args.work_dir))

    if args.gff_mode == "local" and args.files_root is None:
        print("--files-root is required for --gff-mode local", file=sys.stderr)
        return 2
    if args.gff_mode != "local":
        print(
            "harvest requires --gff-mode local (shards need a local GFF path)",
            file=sys.stderr,
        )
        return 2
    if args.workers < 1 or args.workers > 2:
        print("--workers must be 1 or 2", file=sys.stderr)
        return 2

    annotation_ids = list(args.annotation_id) if args.annotation_id else []
    if args.annotation_ids_file:
        for line in args.annotation_ids_file.read_text(encoding="utf-8").splitlines():
            first = line.split("\t", 1)[0].strip()
            if first and first != "annotation_id" and not first.startswith("#"):
                annotation_ids.append(first)
    annotation_ids = list(dict.fromkeys(annotation_ids)) or None

    try:
        rows = load_report_rows(
            api_base=None if args.report else args.api_base,
            report=args.report,
            annotation_ids=annotation_ids,
            timeout=args.download_timeout,
        )
    except (FileNotFoundError, RuntimeError, ValueError) as exc:
        print(str(exc), file=sys.stderr)
        return 1

    print(f"report rows (Ensembl/GenBank/RefSeq): {len(rows)}", file=sys.stderr)

    if annotation_ids:
        got = {r.annotation_id for r in rows}
        missing = sorted(set(annotation_ids) - got)
        if missing:
            # Annotrieve changed since the caller read its report, or its source filter disagrees:
            # skip those, harvest the rest (the next sync tries the missing ones again).
            shown = ", ".join(missing[:20]) + (" ..." if len(missing) > 20 else "")
            print(f"warning: {len(missing)} annotation-id(s) not in the report, skipped: {shown}",
                  file=sys.stderr)
        if not rows:
            print("none of the requested annotation-ids is in the report", file=sys.stderr)
            return 1
        print(f"filtered to {len(rows)} annotation_id(s)", file=sys.stderr)

    selected = rows

    jobs, stats = resolve_jobs(
        selected,
        gff_mode=args.gff_mode,
        files_root=args.files_root,
    )
    print(
        f"resolve: ready={stats.ready} "
        f"skipped_missing={stats.skipped_missing} "
        f"skipped_no_url={stats.skipped_no_url} "
        f"skipped_no_profile={stats.skipped_no_profile}",
        file=sys.stderr,
    )

    if not jobs:
        print("no jobs ready", file=sys.stderr)
        return 1

    prepared = [prepare_job(job) for job in jobs]
    # A report row listed twice would run twice, in parallel with --workers 2, on one shard file.
    by_id = {}
    for job in prepared:
        by_id.setdefault(job.annotation_id, job)
    if len(by_id) < len(prepared):
        print(f"warning: {len(prepared) - len(by_id)} duplicate report row(s) ignored "
              "(first row of each annotation_id kept)", file=sys.stderr)
        prepared = list(by_id.values())
    work_dir: Path = args.work_dir
    work_dir.mkdir(parents=True, exist_ok=True)
    per_gff_root = work_dir / "per_gff"
    per_gff_root.mkdir(parents=True, exist_ok=True)
    jobs_path = work_dir / "jobs.jsonl"
    _write_jobs_jsonl(jobs_path, prepared)

    by_db = Counter(j.database for j in prepared)
    total = len(prepared)
    print(f"jobs written: {total} → {jobs_path}", file=sys.stderr)
    print(f"per-db: {dict(by_db)}", file=sys.stderr)

    harvested = 0
    skipped_existing = 0
    errors = 0
    done = 0
    force = bool(args.force)
    progress_every = 50

    def _on_complete() -> None:
        nonlocal done
        done += 1
        if done % progress_every == 0 or done == total:
            print(
                f"harvest progress: {done}/{total} "
                f"(ok={harvested} skipped={skipped_existing} errors={errors})",
                file=sys.stderr,
                flush=True,
            )

    # Each GFF in its own process: memory is returned after every annotation, and one that
    # blows the cap (or crashes) fails alone.
    cap_mb = worker_cap_mb(args.max_memory_mb, args.workers)
    if cap_mb != args.max_memory_mb:
        print(f"harvest: {args.workers} workers: each process capped at {cap_mb} MB "
              f"(the step budget is {STEP_BUDGET_MB} MB)", file=sys.stderr, flush=True)
    for job, result, error in run_jobs(prepared, str(per_gff_root), workers=args.workers,
                                       force=force, memory_flush_units=args.memory_flush_units,
                                       max_memory_mb=cap_mb):
        if error is not None:
            errors += 1
            print(f"harvest fail {job.annotation_id}: {error}", file=sys.stderr)
        else:
            n_pairs, ann_id, skipped = result
            if skipped:
                skipped_existing += 1
            else:
                harvested += 1
            if n_pairs == 0:
                print(f"harvest empty {ann_id}: 0 xref pairs", file=sys.stderr)
        _on_complete()

    print(
        f"harvested: ok={harvested} skipped_existing={skipped_existing} "
        f"errors={errors} per_gff={per_gff_root}",
        file=sys.stderr,
    )
    return 1 if errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
