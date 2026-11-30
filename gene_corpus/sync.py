"""
Weekly sync: mirror Annotrieve's catalogue into the served index and publish it once.

    PYTHONPATH=. python3 -m gene_corpus.sync --work-dir /data/annotrieve/gene_corpus \\
        --files-root /data/annotrieve/files

Run by the ``annotrieve-xrefs-sync.timer`` systemd timer (``deploy/systemd/``) every Monday
01:00 Europe/Madrid, after Annotrieve's weekend jobs (import Saturday 00:00, record and file
updates Sunday 03:00). Steps, each logged to stderr:

1. catalogue  Fetch Annotrieve's report (kept as ``serve/sync/report.tsv``) and load it: the
              report wins for taxid, organism, assembly, release date, lineage and GFF path.
              Added / removed / changed are counted against last week's report.
2. harvest    New annotations only: catalogue ids of an indexed source (Ensembl, GenBank,
              RefSeq) with no shard on disk. Failures are logged and retried next week.
3. sidecars   Incremental over all shards (only new or changed shards are rewritten); it
              re-applies the catalogue at the end.
4. absence    ``missing_syncs`` + 1 for every annotation not in the catalogue, 0 for the others.
5. predict    The ``data_version`` of the inputs. Equal to the published one: nothing to build
              (outcome ``unchanged``; missing loci files of the current version are built).
6. stage      ``build --no-publish``, ``loci`` and ``loci-ref`` into ``serve/v<data_version>/``.
7. publish    Check the three files agree, then switch ``serve/current`` once.
8. cleanup    Shards missing from ``--remove-after`` syncs in a row (default 4) are deleted and
              their rows marked ``removed`` (the ordinal is kept). After a publish, version
              directories other than the new current and the one it replaced are deleted.

Annotations that left the catalogue are out of the index at once (the build only takes
``in_catalogue`` rows); only their files wait the grace period.

A failed step leaves ``current`` untouched, deletes the staged directory and exits 1. Each
run writes ``serve/sync/<UTC time>.json`` and ``serve/sync_status.json`` (the latest
outcome, shown by the API's ``/health``). One run at a time: an exclusive lock on
``--lock-file``. The heavy steps run as child processes, each within the memory budget of
``CLAUDE.md``; this process holds only id lists (tens of thousands of short strings).
"""
from __future__ import annotations

import argparse
import fcntl
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import time
import traceback
from collections.abc import Callable
from pathlib import Path

from gene_corpus.sql.catalogue import (
    DEFAULT_API_BASE,
    CatalogueError,
    fetch_report_lines,
    load_catalogue,
    report_url,
)
from gene_corpus.sql.manifest import STATUS_REMOVED, classify_source, open_manifest
from gene_corpus.sql.per_gff import shard_dir, shard_sqlite_path
from gene_corpus.sql.presence_from_sidecars import predict_data_version
from gene_corpus.sql.publish import check_version_dir
from gene_corpus.sql.serve_presence import BuildError, current_version_dir, switch_current

REPO_ROOT = Path(__file__).resolve().parents[1]
STATUS_FILE = "sync_status.json"
VERSION_DIR_RE = re.compile(r"^v[0-9a-f]{16}$")


class SyncError(Exception):
    """A step failed; ``current`` was left as it was."""


def _log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] sync: {msg}", file=sys.stderr, flush=True)


def _utc() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def run_module(module: str, args: list[str]) -> int:
    """Run ``python -m module args`` from the repository root; its output goes to our stderr."""
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(p for p in (str(REPO_ROOT), env.get("PYTHONPATH")) if p)
    cmd = [sys.executable, "-m", module, *args]
    _log("run " + " ".join(cmd[2:]))
    return subprocess.run(cmd, cwd=REPO_ROOT, env=env, stdout=sys.stderr, check=False).returncode


# --------------------------------------------------------------------------
# steps
# --------------------------------------------------------------------------
def fetch_report(api_base: str, dest: Path, timeout: float) -> Path:
    """Stream the report to ``dest`` (written whole, then renamed)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(".part")
    url = report_url(api_base)
    _log(f"fetching {url}")
    with part.open("w", encoding="utf-8") as fh:
        for line in fetch_report_lines(url, timeout=timeout):
            fh.write(line + "\n")
    os.replace(part, dest)
    return dest


def load_report(conn: sqlite3.Connection, report: Path, files_root: str) -> dict:
    with report.open(encoding="utf-8") as fh:
        st = load_catalogue(conn, (line.rstrip("\r\n") for line in fh), files_root=files_root)
    return {"rows": st.rows, "added": st.added, "removed": st.removed, "changed": st.changed,
            "added_ids": st.added_ids, "removed_ids": st.removed_ids,
            "matched_annotations": st.matched_annotations, "catalogue_only": st.catalogue_only,
            "database_mismatch": st.database_mismatch}


def ids_to_harvest(conn: sqlite3.Connection, per_gff: Path) -> list[str]:
    """Catalogue ids of an indexed source that have no shard on disk (new, or removed before)."""
    out = []
    for aid, database in conn.execute(
            "SELECT c.annotation_id, c.database FROM catalogue c "
            "LEFT JOIN annotation a USING (annotation_id) "
            "WHERE a.annotation_id IS NULL OR a.status = ? ORDER BY c.annotation_id",
            (STATUS_REMOVED,)):
        if classify_source(database) is None and not shard_sqlite_path(per_gff, aid).is_file():
            out.append(aid)
    return out


def record_absence(conn: sqlite3.Connection, today: str) -> int:
    """Count one more sync without each annotation the catalogue lacks; return how many."""
    conn.execute("UPDATE annotation SET missing_syncs = 0, missing_since = NULL WHERE in_catalogue = 1")
    cur = conn.execute(
        "UPDATE annotation SET missing_syncs = missing_syncs + 1, "
        "missing_since = COALESCE(missing_since, ?) WHERE in_catalogue = 0 AND status != ?",
        (today, STATUS_REMOVED))
    conn.commit()
    return cur.rowcount


def remove_absent_shards(conn: sqlite3.Connection, per_gff: Path, remove_after: int) -> list[str]:
    """Delete the shards missing from ``remove_after`` syncs in a row; mark the rows removed."""
    removed = []
    rows = conn.execute(
        "SELECT ord, annotation_id FROM annotation WHERE in_catalogue = 0 AND status != ? "
        "AND missing_syncs >= ? ORDER BY ord", (STATUS_REMOVED, remove_after)).fetchall()
    root = per_gff.resolve()
    for ord_, aid in rows:
        d = shard_dir(per_gff, aid)
        if d.is_symlink() or d.resolve().parent != root:
            _log(f"not removing {d}: not a plain directory under {per_gff}")
            continue
        if d.is_dir():
            shutil.rmtree(d)
        conn.execute("UPDATE annotation SET status = ?, shard_fingerprint = NULL, "
                     "sidecar_fingerprint = NULL WHERE ord = ?", (STATUS_REMOVED, ord_))
        removed.append(aid)
    conn.commit()
    return removed


def prune_versions(out_dir: Path, keep: set[str]) -> list[str]:
    """Delete ``v<16 hex>`` directories whose names are not in ``keep``."""
    gone = []
    for d in sorted(out_dir.iterdir()):
        if d.name in keep or d.is_symlink() or not d.is_dir() or not VERSION_DIR_RE.match(d.name):
            continue
        shutil.rmtree(d)
        gone.append(d.name)
    return gone


def _write_json(path: Path, data: dict) -> None:
    tmp = path.with_name(f".{path.name}.tmp")
    tmp.write_text(json.dumps(data, indent=2))
    os.replace(tmp, path)


def _keep_last_reports(sync_dir: Path, keep: int) -> None:
    reports = sorted(p for p in sync_dir.glob("20*.json"))
    for p in reports[:-keep] if keep > 0 else []:
        p.unlink(missing_ok=True)


# --------------------------------------------------------------------------
# the run
# --------------------------------------------------------------------------
def sync(args, run: Callable[[str, list[str]], int] = run_module) -> dict:
    # Child processes run from the repository root: every path they get must be absolute.
    work: Path = args.work_dir.resolve()
    args.files_root = Path(os.path.abspath(args.files_root))
    if args.report_file is not None:
        args.report_file = args.report_file.resolve()
    per_gff = work / "per_gff"
    out_dir = work / "serve"
    sync_dir = out_dir / "sync"
    sync_dir.mkdir(parents=True, exist_ok=True)
    manifest = out_dir / "manifest.sqlite"
    w = ["--work-dir", str(work)]
    report: dict = {"started_at": _utc(), "outcome": None, "steps": {}}
    step_name = "start"

    def step(name: str) -> None:
        nonlocal step_name
        step_name = name
        report["steps"][name] = {"started_at": _utc()}
        _log(f"step {name}")

    staged: Path | None = None
    try:
        # 1. catalogue
        step("catalogue")
        rep_file = args.report_file or fetch_report(args.api_base, sync_dir / "report.tsv", args.timeout)
        conn = open_manifest(manifest)
        try:
            report["catalogue"] = load_report(conn, rep_file, str(args.files_root))
            cat = report["catalogue"]
            _log(f"catalogue: {cat['rows']:,} rows; added {cat['added']:,}, removed {cat['removed']:,}, "
                 f"changed {cat['changed']:,}")

            # 2. harvest
            step("harvest")
            new_ids = ids_to_harvest(conn, per_gff)
        finally:
            conn.close()
        h: dict = {"requested": len(new_ids)}
        if new_ids:
            ids_file = sync_dir / "harvest_ids.txt"
            ids_file.write_text("".join(f"{i}\n" for i in new_ids), encoding="utf-8")
            h["exit_code"] = run("gene_corpus.harvest", [
                "--gff-mode", "local", "--files-root", str(args.files_root), *w,
                "--api-base", args.api_base, "--annotation-ids-file", str(ids_file),
                "--workers", str(args.harvest_workers),
                "--memory-flush-units", str(args.memory_flush_units)])
            h["shards_written"] = sum(shard_sqlite_path(per_gff, i).is_file() for i in new_ids)
            if h["shards_written"] < len(new_ids):
                _log(f"harvest: {len(new_ids) - h['shards_written']} of {len(new_ids)} not harvested "
                     "(see the harvest log above); they are tried again next week")
        report["harvest"] = h

        # 3. sidecars (re-applies the catalogue)
        step("sidecars")
        code = run("gene_corpus.serve_build", ["sidecars", *w, "--workers", str(args.sidecar_workers)])
        report["sidecars"] = {"exit_code": code}
        if code not in (0, 1):            # 1 = some shards failed: they stay out of the index
            raise SyncError(f"sidecars exited {code}")

        # 4. absence
        step("absence")
        conn = open_manifest(manifest)
        try:
            report["absent_annotations"] = record_absence(conn, time.strftime("%Y-%m-%d"))
        finally:
            conn.close()

        # 5. predict
        step("predict")
        dv = predict_data_version(manifest)
        if dv is None:
            raise SyncError("no indexed, in-catalogue annotations to build")
        live = current_version_dir(out_dir)
        report["data_version"] = dv
        report["previous_version"] = live.name[1:] if live else None
        if live is not None and live.name == f"v{dv}":
            step("loci")
            try:
                check_version_dir(live)
            except BuildError:
                _log("current version lacks its loci files: building them")
                if run("gene_corpus.serve_build", ["loci", *w]) != 0:
                    raise SyncError("loci build for the current version failed")
            report["outcome"] = "unchanged"
            _log(f"nothing changed: v{dv} stays published")
        else:
            # 6. stage
            step("stage")
            staged = out_dir / f"v{dv}"
            if run("gene_corpus.serve_build", ["build", *w, "--no-publish"]) != 0:
                raise SyncError("presence build failed")
            if not (staged / "presence.sqlite").is_file():
                raise SyncError(f"the build did not stage {staged.name} (manifest changed meanwhile?)")
            if run("gene_corpus.serve_build", ["loci", *w, "--version-dir", str(staged)]) != 0:
                raise SyncError("loci / loci-ref build failed")

            # 7. publish
            step("publish")
            try:
                meta = check_version_dir(staged)
            except BuildError as exc:
                raise SyncError(f"staged version refused: {exc}") from exc
            switch_current(out_dir, staged)
            staged = None
            report["outcome"] = "published"
            report["n_annotations"] = int(meta["n_annotations"])
            report["n_names"] = int(meta["n_names"])
            _log(f"published v{dv} ({meta['n_annotations']} annotations); was "
                 f"{live.name if live else 'nothing'}")

        # 8. cleanup
        step("cleanup")
        conn = open_manifest(manifest)
        try:
            report["removed_shards"] = remove_absent_shards(conn, per_gff, args.remove_after)
        finally:
            conn.close()
        # Only after a publish: an unchanged week keeps the version a rollback would use.
        report["removed_versions"] = (
            prune_versions(out_dir, {f"v{dv}"} | ({live.name} if live else set()))
            if report["outcome"] == "published" else [])
        _log(f"cleanup: {len(report['removed_shards'])} shards, versions {report['removed_versions'] or 'none'}")
    except (SyncError, CatalogueError, BuildError, OSError, sqlite3.Error) as exc:
        report["outcome"] = "failed"
        report["failed_step"] = step_name
        report["error"] = f"{type(exc).__name__}: {exc}"
        _log(f"FAILED at {step_name}: {exc}")
        if not isinstance(exc, (SyncError, CatalogueError)):
            traceback.print_exc()
        if staged is not None and staged.is_dir() and current_version_dir(out_dir) != staged.resolve():
            shutil.rmtree(staged, ignore_errors=True)
            _log(f"removed the staged {staged.name}; current unchanged")
    finally:
        report["finished_at"] = _utc()
        for name, s in report["steps"].items():
            s.setdefault("finished_at", report["finished_at"])
        stamp = report["started_at"].replace(":", "").replace("-", "")
        _write_json(sync_dir / f"{stamp}.json", report)
        _keep_last_reports(sync_dir, args.keep_reports)
        status = {k: report.get(k) for k in ("started_at", "finished_at", "outcome", "failed_step",
                                               "error", "data_version", "previous_version")}
        if "catalogue" in report:
            status["catalogue"] = {k: report["catalogue"][k] for k in ("rows", "added", "removed", "changed")}
        _write_json(out_dir / STATUS_FILE, status)
    return report


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="gene_corpus.sync", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work-dir", type=Path, required=True, help="corpus root (per_gff/, serve/)")
    ap.add_argument("--files-root", type=Path, required=True,
                    help="Annotrieve's GFF files root (the report's bgzip_path is relative to it)")
    ap.add_argument("--api-base", default=DEFAULT_API_BASE)
    ap.add_argument("--report-file", type=Path, default=None,
                    help="use a saved report instead of fetching one (testing, replays)")
    ap.add_argument("--timeout", type=float, default=600.0, help="report download timeout (s)")
    ap.add_argument("--remove-after", type=int, default=4,
                    help="delete a shard after this many syncs in a row without it (default 4)")
    ap.add_argument("--harvest-workers", type=int, default=1, choices=(1, 2))
    ap.add_argument("--memory-flush-units", type=int, default=200_000,
                    help="harvest locus window (lower = less memory; default 200000)")
    ap.add_argument("--sidecar-workers", type=int, default=2)
    ap.add_argument("--keep-reports", type=int, default=26, help="sync reports kept (default 26)")
    ap.add_argument("--lock-file", type=Path, default=Path("/tmp/annotrieve-xrefs-sync.lock"),
                    help="one run at a time (local disk; default /tmp/annotrieve-xrefs-sync.lock)")
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.remove_after < 1:
        print("--remove-after must be at least 1", file=sys.stderr)
        return 2
    args.lock_file.parent.mkdir(parents=True, exist_ok=True)
    with open(args.lock_file, "w") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print(f"another sync holds {args.lock_file}", file=sys.stderr)
            return 75
        report = sync(args)
    return 0 if report["outcome"] in ("published", "unchanged") else 1


if __name__ == "__main__":
    raise SystemExit(main())
