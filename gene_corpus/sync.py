"""
Daily sync: mirror Annotrieve's production catalogue into the served index and publish it once.

    python -m gene_corpus.sync --work-dir /data/gene_corpus --files-root /data/annotations
    python -m gene_corpus.sync --daily --work-dir ... --files-root ...   # the scheduler

What Annotrieve serves is what xrefs serves: an annotation Annotrieve dropped leaves the
index at the next sync, however many were dropped at once. If Annotrieve was wrong, it is
fixed there and the next sync follows it.

The ``annotrieve-genes-sync`` compose service runs it with ``--daily``: a long-running loop
that starts one sync (a child process) every day at 07:00 Europe/Madrid, after Annotrieve's
nightly and weekly jobs (import Saturday 00:00, record and file updates Sunday 03:00 and
04:00, the monthly prune of annotations whose source is gone on a Monday at 05:00). A day
without changes in Annotrieve does little: the report is read, nothing is harvested, and the
published version stays (outcome ``unchanged``). ``--weekly`` (``--weekday``) runs it once a
week instead. If the last recorded sync started before the latest scheduled time (the
container was down then), it runs at once; with no sync recorded yet it waits for the next
slot. Paths are the
container's: the corpus ``/data/gene_corpus`` (host ``/data/annotrieve/gene_corpus``) and the
GFF files ``/data/annotations``, the names the API container uses, so the stored GFF paths
open directly in the API. Steps of one sync, each logged to stderr:

1. catalogue  Fetch Annotrieve's report (kept as ``serve/sync/report.tsv``) and load it: the
              report wins for taxid, organism, assembly, release date, lineage and GFF path.
              Added / removed / changed are counted against the previous report. Removals are
              mirrored however many there are; more than ``--warn-drop`` (10%) of the previous
              report adds a warning. Only a broken report is refused (unreachable, empty, no
              required columns, or cut short): the sync fails here and nothing changes.
2. harvest    Catalogue annotations of an indexed source (Ensembl, GenBank, RefSeq) whose
              shard file is missing: new ones, ones removed earlier and come back, and any
              whose shard was lost. Failures are logged and retried at the next sync.
3. sidecars   Only the shards that need one: harvested in this run, registered but not
              ``indexed`` (pending or failed: retried), or ``indexed`` without a sidecar file.
              Shards never change after harvest (the id is the md5 of the GFF), so the others
              are not re-read. A manual ``harvest --force`` needs a manual ``sidecars`` run.
              The catalogue is re-applied at the end.
4. absence    ``missing_syncs`` + 1 (once per ISO week, however many syncs run in it) for every
              annotation not in the catalogue, 0 for the others.
5. predict    The ``data_version`` of the inputs. Equal to the published one: nothing to build
              (outcome ``unchanged``; missing loci files of the current version are built).
6. stage      ``build --no-publish``, ``loci`` and ``loci-ref`` into ``serve/v<data_version>/``.
              A complete ``v<data_version>`` of an earlier sync (back to an earlier catalogue)
              is published again without a rebuild.
7. publish    Check the three files agree, then switch ``serve/current`` once.
8. cleanup    Shard files missing for ``--remove-after`` weeks (default 4: 28 days since the first
              sync without them) are deleted and
              their rows marked ``removed`` (the ordinal is kept). After a publish, version
              directories other than the new current and the one it replaced are deleted.

Annotations that left the catalogue are out of the index at once (the build only takes
``in_catalogue`` rows): searches, loci and downloads no longer return them. Only their shard
files wait the grace period, on disk and never served, so an annotation Annotrieve brings back
within it is served again without a new harvest.

Temporary files of this process and of every step go to ``<work-dir>/serve/tmp`` on the NFS
work area, never to the host's local ``/tmp`` or ``/var/tmp`` (``gene_corpus.scratch``); only
the empty lock file is local (flock is unreliable on NFS).

Any failure (an error, SIGTERM from ``docker stop``, Ctrl-C) leaves ``current`` untouched, deletes the
staged directory and half-written build files and exits 1. Each
run writes ``serve/sync/<UTC time>.json`` and ``serve/sync_status.json`` (the latest
outcome, shown by the API's ``/health``). One run at a time: an exclusive lock on
``--lock-file``. The heavy steps run as child processes, each within the memory budget of
``CLAUDE.md``; this process holds only id lists (tens of thousands of short strings).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import signal
import sqlite3
import subprocess
import sys
import threading
import time
import traceback
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

from gene_corpus.lock import DEFAULT_LOCK_FILE, EXIT_BUSY, Busy, work_lock
from gene_corpus.scratch import default_scratch, use_scratch_dir
from gene_corpus.serve_backfill_cli import EXIT_SOME_FAILED
from gene_corpus.sql.catalogue import (
    DEFAULT_API_BASE,
    CatalogueError,
    fetch_report_lines,
    load_catalogue,
    report_file_lines,
    report_url,
)
from gene_corpus.sql.manifest import (
    STATUS_INDEXED,
    STATUS_REMOVED,
    STATUS_SKIPPED_COMMUNITY,
    classify_source,
    open_manifest,
)
from gene_corpus.sql.per_gff import shard_dir, shard_sqlite_path
from gene_corpus.sql.presence_from_sidecars import predict_data_version
from gene_corpus.sql.publish import check_version_dir
from gene_corpus.sql.serve_presence import BuildError, current_version_dir, switch_current
from gene_corpus.sql.sidecar import sidecar_path_for

REPO_ROOT = Path(__file__).resolve().parents[1]
STATUS_FILE = "sync_status.json"
VERSION_DIR_RE = re.compile(r"^v[0-9a-f]{16}$")


class SyncError(Exception):
    """A step failed; ``current`` was left as it was."""


class Interrupted(Exception):
    """SIGTERM (docker stop) or Ctrl-C: handled like a failed step."""


def _on_signal(signum, _frame):
    raise Interrupted(f"stopped by signal {signal.Signals(signum).name}")


def _log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] sync: {msg}", file=sys.stderr, flush=True)


def _utc() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


STEP_STOP_GRACE_S = 120.0   # a step asked to stop gets this long to clean up (compose gives 5 min)


def _kill_group(pgid: int, sig: int) -> None:
    try:
        os.killpg(pgid, sig)
    except (ProcessLookupError, PermissionError):
        pass


def stop_step(proc: subprocess.Popen, grace_s: float = STEP_STOP_GRACE_S) -> None:
    """Stop a running step and everything it started.

    SIGINT reaches the step and its pool workers as KeyboardInterrupt, so its own clean-up runs
    (half-written files, scratch runs); whatever still lives after ``grace_s`` is killed. A second
    stop signal meanwhile does not cut this short.
    """
    main = threading.current_thread() is threading.main_thread()
    old = signal.signal(signal.SIGTERM, signal.SIG_IGN) if main else None
    try:
        _kill_group(proc.pid, signal.SIGINT)
        try:
            proc.wait(timeout=grace_s)
        except subprocess.TimeoutExpired:
            _log(f"step pid {proc.pid} did not stop in {grace_s:.0f} s: killed")
        _kill_group(proc.pid, signal.SIGKILL)
        proc.wait()
    finally:
        if main:
            signal.signal(signal.SIGTERM, old)


def run_module(module: str, args: list[str]) -> int:
    """Run ``python -m module args`` from the repository root; its output goes to our stderr.

    The step runs in a process group of its own: when the sync is stopped, the step is asked to stop
    (and given time to clean up) instead of being killed, and no pool worker of it is left behind.
    """
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(p for p in (str(REPO_ROOT), env.get("PYTHONPATH")) if p)
    cmd = [sys.executable, "-m", module, *args]
    _log("run " + " ".join(cmd[2:]))
    proc = subprocess.Popen(cmd, cwd=REPO_ROOT, env=env, stdout=sys.stderr,
                            start_new_session=True)
    try:
        code = proc.wait()
    except BaseException:
        stop_step(proc)
        raise
    _kill_group(proc.pid, signal.SIGKILL)   # workers of a step that crashed would otherwise linger
    return code


def clear_scratch(path: Path) -> list[str]:
    """Empty the scratch directory: what is there was left by a step that was stopped or killed.

    Call it holding the sync lock (manual build commands take the same lock, ``lock.py``)."""
    gone = []
    for p in path.iterdir():
        if p.is_dir() and not p.is_symlink():
            shutil.rmtree(p, ignore_errors=True)
        else:
            p.unlink(missing_ok=True)
        gone.append(p.name)
    return gone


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
    st = load_catalogue(conn, report_file_lines(report), files_root=files_root)
    return {"rows": st.rows, "added": st.added, "removed": st.removed, "changed": st.changed,
            "previous_rows": st.previous_rows,
            "added_ids": st.added_ids, "removed_ids": st.removed_ids,
            "matched_annotations": st.matched_annotations, "catalogue_only": st.catalogue_only,
            "database_mismatch": st.database_mismatch}


META_PENDING_DROP = "pending_large_drop"   # manifest meta: a large drop no run has published yet


def large_drop_warning(cat: dict, max_drop: float) -> str | None:
    """A warning when the report lost more than ``max_drop`` of the previous one's annotations.
    The drop is mirrored all the same: Annotrieve's production catalogue is the authority."""
    before = cat.get("previous_rows") or 0
    if before and cat["removed"] > max_drop * before:
        return (f"the report lost {cat['removed']:,} of the previous {before:,} annotations "
                f"({cat['removed'] / before:.0%}, more than {max_drop:.0%}); mirrored as it is "
                f"(first ids: {', '.join(cat['removed_ids'][:5])})")
    return None


def plan_shards(conn: sqlite3.Connection, per_gff: Path) -> tuple[list[str], list[str]]:
    """
    For every catalogue annotation of an indexed source: ``(to_harvest, to_sidecar)``.
    ``to_harvest``: its shard file is missing. ``to_sidecar``: it has a shard but no manifest
    row, a row that is not ``indexed``, or an ``indexed`` row without a sidecar file or without
    its fingerprints and name count (an older run marked it indexed but lost its result). One
    or two ``stat`` calls per annotation; the lists hold ids only.
    """
    to_harvest: list[str] = []
    to_sidecar: list[str] = []
    for aid, database, status, complete in conn.execute(
            "SELECT c.annotation_id, c.database, a.status, "
            "a.shard_fingerprint IS NOT NULL AND a.sidecar_fingerprint IS NOT NULL "
            "AND a.n_name_rows IS NOT NULL FROM catalogue c "
            "LEFT JOIN annotation a USING (annotation_id) ORDER BY c.annotation_id"):
        if classify_source(database) is not None or status == STATUS_SKIPPED_COMMUNITY:
            continue
        shard = shard_sqlite_path(per_gff, aid)
        if not shard.is_file():
            to_harvest.append(aid)
        elif (status != STATUS_INDEXED or not complete
              or not sidecar_path_for(shard).is_file()):
            to_sidecar.append(aid)
    return to_harvest, to_sidecar


def remove_building_files(out_dir: Path) -> list[str]:
    """Half-written outputs of a stopped build step (``serve/.<name>.building.sqlite``)."""
    gone = []
    for p in out_dir.glob(".*.building.sqlite"):
        p.unlink(missing_ok=True)
        gone.append(p.name)
    return gone


def local_today() -> str:
    """``2026-12-07``: the day a sync records absence on (``missing_since``)."""
    return time.strftime("%Y-%m-%d")


def iso_week(t: float | None = None) -> str:
    """``2026-W50``: absence is counted at most once per week, however many syncs run in it."""
    y, w, _ = datetime.fromtimestamp(time.time() if t is None else t, timezone.utc).isocalendar()
    return f"{y}-W{w:02d}"


def record_absence(conn: sqlite3.Connection, today: str, week: str | None = None) -> int:
    """Count one more week without each annotation the catalogue lacks (``missing_syncs``, for
    the logs: the daily syncs, retries and manual runs of a week count once) and keep the day
    the first sync missed it (``missing_since``, which the shard removal goes by); return how
    many lack it."""
    week = week or iso_week()
    conn.execute("UPDATE annotation SET missing_syncs = 0, missing_since = NULL, "
                 "missing_week = NULL WHERE in_catalogue = 1")
    conn.execute(
        "UPDATE annotation SET missing_syncs = missing_syncs + 1, "
        "missing_since = COALESCE(missing_since, ?), missing_week = ? "
        "WHERE in_catalogue = 0 AND status != ? AND missing_week IS NOT ?",
        (today, week, STATUS_REMOVED, week))
    conn.commit()
    return conn.execute("SELECT COUNT(*) FROM annotation WHERE in_catalogue = 0 AND status != ?",
                        (STATUS_REMOVED,)).fetchone()[0]


def remove_absent_shards(conn: sqlite3.Connection, per_gff: Path, remove_after: int,
                         errors: list[str] | None = None, today: str | None = None) -> list[str]:
    """Delete the shards of annotations missing for ``remove_after`` whole weeks: the first sync
    without one was at least ``7 * remove_after`` days before ``today``. Mark the rows removed.
    A shard that cannot be deleted is left as it is (tried again at the next sync) and noted in
    ``errors``."""
    removed = []
    rows = conn.execute(
        "SELECT ord, annotation_id FROM annotation WHERE in_catalogue = 0 AND status != ? "
        "AND missing_since IS NOT NULL AND julianday(?) - julianday(missing_since) >= ? "
        "ORDER BY ord",
        (STATUS_REMOVED, today or local_today(), 7 * remove_after)).fetchall()
    root = per_gff.resolve()
    for ord_, aid in rows:
        d = shard_dir(per_gff, aid)
        if d.is_symlink() or d.resolve().parent != root:
            _log(f"not removing {d}: not a plain directory under {per_gff}")
            continue
        if d.is_dir():
            try:
                shutil.rmtree(d)
            except OSError as exc:
                if errors is None:
                    raise
                errors.append(f"shard {aid}: {exc}")
                continue
        conn.execute("UPDATE annotation SET status = ?, shard_fingerprint = NULL, "
                     "sidecar_fingerprint = NULL WHERE ord = ?", (STATUS_REMOVED, ord_))
        removed.append(aid)
    conn.commit()
    return removed


def prune_versions(out_dir: Path, keep: set[str], errors: list[str] | None = None) -> list[str]:
    """Delete ``v<16 hex>`` directories whose names are not in ``keep``. One that cannot be
    deleted (say NFS ``.nfs*`` files of a database the API still has open) is noted in
    ``errors`` and tried again at the next publish."""
    gone = []
    for d in sorted(out_dir.iterdir()):
        if d.name in keep or d.is_symlink() or not d.is_dir() or not VERSION_DIR_RE.match(d.name):
            continue
        try:
            shutil.rmtree(d)
        except OSError as exc:
            if errors is None:
                raise
            errors.append(f"version {d.name}: {exc}")
            continue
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
    warnings: list[str] = []
    try:
        # Inside the try: an unreachable work area (NFS gone) is a failed run with a report.
        # Before any SQLite or temp-file use; child steps inherit TMPDIR / SQLITE_TMPDIR.
        scratch = use_scratch_dir(default_scratch(work))
        left = clear_scratch(scratch)
        if left:
            _log(f"removed {len(left)} scratch leftovers of an earlier stopped run: "
                 f"{', '.join(sorted(left)[:10])}{' ...' if len(left) > 10 else ''}")
        sync_dir.mkdir(parents=True, exist_ok=True)

        # 1. catalogue
        step("catalogue")
        rep_file = args.report_file or fetch_report(args.api_base, sync_dir / "report.tsv", args.timeout)
        conn = open_manifest(manifest)
        try:
            report["catalogue"] = load_report(conn, rep_file, str(args.files_root))
            cat = report["catalogue"]
            _log(f"catalogue: {cat['rows']:,} rows; added {cat['added']:,}, removed {cat['removed']:,}, "
                 f"changed {cat['changed']:,}")
            drop = large_drop_warning(cat, args.warn_drop)
            if drop:
                pending = {"removed": cat["removed"], "previous": cat["previous_rows"],
                           "warning": drop}
                conn.execute("INSERT INTO meta (key, value) VALUES (?, ?) ON CONFLICT(key) "
                             "DO UPDATE SET value=excluded.value",
                             (META_PENDING_DROP, json.dumps(pending)))
                conn.commit()
            else:
                # A run after the drop compares with the already loaded report: the drop is
                # kept from the run that saw it until one publishes.
                pending = _pending_drop(conn)
            if pending:
                report["large_drop"] = {"removed": pending["removed"],
                                        "previous": pending["previous"]}
                warnings.append(pending["warning"])
                _log(f"warning: {pending['warning']}")

            # 2. harvest
            step("harvest")
            new_ids, to_sidecar = plan_shards(conn, per_gff)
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
                     "(see the harvest log above); they are tried again at the next sync")
        report["harvest"] = h

        # 3. sidecars (re-applies the catalogue)
        step("sidecars")
        harvested = [i for i in new_ids if shard_sqlite_path(per_gff, i).is_file()]
        sidecar_ids = sorted(set(to_sidecar) | set(harvested))
        report["sidecars"] = {"requested": len(sidecar_ids)}
        if sidecar_ids:
            ids_file = sync_dir / "sidecar_ids.txt"
            ids_file.write_text("".join(f"{shard_dir(per_gff, i).name}\n" for i in sidecar_ids),
                                encoding="utf-8")
            code = run("gene_corpus.serve_build", ["sidecars", *w, "--ids", str(ids_file),
                                                   "--workers", str(args.sidecar_workers)])
            report["sidecars"]["exit_code"] = code
            if code not in (0, EXIT_SOME_FAILED):   # some shards failed: they stay out
                raise SyncError(f"sidecars exited {code}")

        # 4. absence
        step("absence")
        conn = open_manifest(manifest)
        try:
            today = local_today()
            report["absent_annotations"] = record_absence(conn, today, iso_week())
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
            target = out_dir / f"v{dv}"
            # Back to an earlier catalogue (A -> B -> A): its version, usually the rollback one,
            # is complete already. Rebuilding would first delete its loci files, and a failure
            # would then remove the rollback version itself.
            reuse = False
            if target.is_dir():
                try:
                    check_version_dir(target)
                    reuse = True
                except BuildError:
                    pass
            if reuse:
                report["reused_version"] = True
                _log(f"{target.name} is built already (an earlier sync): publishing it again")
            else:
                staged = target
                if run("gene_corpus.serve_build", ["build", *w, "--no-publish"]) != 0:
                    raise SyncError("presence build failed")
                if not (staged / "presence.sqlite").is_file():
                    raise SyncError(f"the build did not stage {staged.name} (manifest changed meanwhile?)")
                if run("gene_corpus.serve_build", ["loci", *w, "--version-dir", str(staged)]) != 0:
                    raise SyncError("loci / loci-ref build failed")

            # 7. publish
            step("publish")
            try:
                meta = check_version_dir(target)
            except BuildError as exc:
                raise SyncError(f"staged version refused: {exc}") from exc
            switch_current(out_dir, target)
            staged = None
            report["outcome"] = "published"
            report["n_annotations"] = int(meta["n_annotations"])
            report["n_names"] = int(meta["n_names"])
            _log(f"published v{dv} ({meta['n_annotations']} annotations); was "
                 f"{live.name if live else 'nothing'}")

        # 8. cleanup. The new version is live already: any failure here, a stop included, is
        # a warning, not a failed sync (what is left is tried again next time).
        step("cleanup")
        n_before = len(warnings)
        report["removed_shards"], report["removed_versions"] = [], []
        try:
            conn = open_manifest(manifest)
            try:
                if "large_drop" in report:        # this run serves the drop: no longer pending
                    conn.execute("DELETE FROM meta WHERE key = ?", (META_PENDING_DROP,))
                    conn.commit()
                report["removed_shards"] = remove_absent_shards(conn, per_gff, args.remove_after,
                                                                warnings, today)
            finally:
                conn.close()
            # Only after a publish: an unchanged sync keeps the version a rollback would use.
            if report["outcome"] == "published":
                report["removed_versions"] = prune_versions(
                    out_dir, {f"v{dv}"} | ({live.name} if live else set()), warnings)
        except (Exception, KeyboardInterrupt) as exc:
            warnings.append(f"cleanup stopped: {type(exc).__name__}: {exc}")
        for w_ in warnings[n_before:]:
            _log(f"cleanup warning: {w_}")
        _log(f"cleanup: {len(report['removed_shards'])} shards, versions {report['removed_versions'] or 'none'}")
    except (Exception, KeyboardInterrupt) as exc:   # any failure: report it, clean up, exit 1
        report["outcome"] = "failed"
        report["failed_step"] = step_name
        report["error"] = f"{type(exc).__name__}: {exc}"
        _log(f"FAILED at {step_name}: {exc}")
        if not isinstance(exc, (SyncError, CatalogueError, Interrupted, KeyboardInterrupt)):
            traceback.print_exc()
        try:
            if staged is not None and staged.is_dir() and current_version_dir(out_dir) != staged.resolve():
                shutil.rmtree(staged, ignore_errors=True)
                _log(f"removed the staged {staged.name}; current unchanged")
            gone = remove_building_files(out_dir)
            if gone:
                _log(f"removed half-written {', '.join(gone)}")
        except OSError as cleanup_exc:
            _log(f"cleanup after the failure did not finish: {cleanup_exc}")
    finally:
        if warnings:
            report["warnings"] = warnings
        report["finished_at"] = _utc()
        for name, s in report["steps"].items():
            s.setdefault("finished_at", report["finished_at"])
        try:
            write_run_report(out_dir, report, args.keep_reports)
        except OSError as exc:      # the scheduler notices the missing report (no fast relaunch)
            report["report_error"] = f"{type(exc).__name__}: {exc}"
            _log(f"could not write the run's report: {exc}")
    return report


def _pending_drop(conn: sqlite3.Connection) -> dict | None:
    row = conn.execute("SELECT value FROM meta WHERE key = ?", (META_PENDING_DROP,)).fetchone()
    try:
        data = json.loads(row[0]) if row else None
    except ValueError:
        return None
    return data if isinstance(data, dict) and {"removed", "previous", "warning"} <= data.keys() else None


def write_run_report(out_dir: Path, report: dict, keep_reports: int) -> None:
    """``serve/sync/<UTC time>.json`` (the last ``keep_reports`` kept) and ``sync_status.json``."""
    sync_dir = out_dir / "sync"
    sync_dir.mkdir(parents=True, exist_ok=True)
    stamp = report["started_at"].replace(":", "").replace("-", "")
    _write_json(sync_dir / f"{stamp}.json", report)
    _keep_last_reports(sync_dir, keep_reports)
    status = {k: report.get(k) for k in ("started_at", "finished_at", "outcome", "failed_step",
                                           "error", "warnings", "large_drop", "data_version",
                                           "previous_version")}
    if "catalogue" in report:
        status["catalogue"] = {k: report["catalogue"][k] for k in ("rows", "added", "removed", "changed")}
    _write_json(out_dir / STATUS_FILE, status)


# --------------------------------------------------------------------------
# --daily / --weekly: the scheduler loop
# --------------------------------------------------------------------------
WEEKDAYS = ("mon", "tue", "wed", "thu", "fri", "sat", "sun")
_LOOP_FLAGS = {"--daily": 0, "--weekly": 0, "--weekday": 1, "--at": 1, "--timezone": 1}


def latest_slot(now: datetime, weekday: int | None, hour: int, minute: int) -> datetime:
    """The most recent scheduled time at or before ``now`` (``now`` is zone-aware).
    ``weekday`` None: every day."""
    period = 1 if weekday is None else 7
    back = 0 if weekday is None else (now.weekday() - weekday) % 7
    day = now.date() - timedelta(days=back)
    slot = datetime(day.year, day.month, day.day, hour, minute, tzinfo=now.tzinfo)
    return slot if slot <= now else slot - timedelta(days=period)


def next_slot(now: datetime, weekday: int | None, hour: int, minute: int) -> datetime:
    """The first scheduled time after ``now``. Wall-clock arithmetic: DST changes keep the hour."""
    slot = latest_slot(now, weekday, hour, minute)
    period = 1 if weekday is None else 7
    return datetime(slot.year, slot.month, slot.day, hour, minute,
                    tzinfo=now.tzinfo) + timedelta(days=period)


RETRY_AFTER = timedelta(hours=6)   # a failed sync is tried again this long after it ended
MAX_RETRIES = 3                    # at most this many tries after the slot's first run


def _when(raw) -> datetime | None:
    try:
        return datetime.strptime(raw, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
    except (ValueError, TypeError):
        return None


def _last_status(out_dir: Path) -> dict | None:
    try:
        raw = json.loads((out_dir / STATUS_FILE).read_text())
    except (OSError, ValueError):
        return None
    return raw if isinstance(raw, dict) and _when(raw.get("started_at")) else None


def _runs_since(out_dir: Path, since: datetime) -> int:
    """Syncs started at or after ``since`` (from the kept reports, ``serve/sync/*.json``)."""
    n = 0
    for p in (out_dir / "sync").glob("20*.json"):
        try:
            started = _when(json.loads(p.read_text()).get("started_at"))
        except (OSError, ValueError, AttributeError):
            continue
        if started is not None and started >= since:
            n += 1
    return n


@dataclass(frozen=True)
class Attempt:
    """A sync the scheduler started that left no report (killed, or the work area unwritable)."""
    started: datetime
    finished: datetime
    failed: bool


def next_run(now: datetime, out_dir: Path, weekday: int | None, hour: int,
             minute: int, unreported: Sequence[Attempt] = ()) -> datetime:
    """When the scheduler starts its next sync (``now`` or earlier: at once).

    The slot's sync runs at the slot, or at once if the container was down then. A sync that failed
    (Annotrieve unreachable, a redeploy, a crashed step) is tried again ``RETRY_AFTER`` after it
    ended, up to ``MAX_RETRIES`` times before the next slot. With no sync on record, the next slot.
    ``unreported``: this scheduler's runs that wrote no report count as runs too, so a sync
    that dies before writing one is not started again at once, over and over.
    """
    slot = latest_slot(now, weekday, hour, minute)
    upcoming = next_slot(now, weekday, hour, minute)
    attempts = list(unreported)
    last = _last_status(out_dir)
    if last is not None:
        started = _when(last["started_at"])
        attempts.append(Attempt(started, _when(last.get("finished_at")) or started,
                                last.get("outcome") == "failed"))
    if not attempts:
        return upcoming
    latest = max(attempts, key=lambda a: a.started)
    if latest.started < slot:
        return now                                            # missed the slot
    tries = _runs_since(out_dir, slot) + sum(a.started >= slot for a in unreported)
    if latest.failed and tries <= MAX_RETRIES:
        retry = latest.finished + RETRY_AFTER
        if retry < upcoming:
            return max(now, retry.astimezone(now.tzinfo))
    return upcoming


def child_argv(argv: list[str]) -> list[str]:
    """``argv`` without the scheduler's own options (``--at 01:00`` and ``--at=01:00`` forms)."""
    out, skip = [], 0
    for a in argv:
        if skip:
            skip -= 1
            continue
        name = a.split("=", 1)[0]
        if name in _LOOP_FLAGS:
            skip = _LOOP_FLAGS[name] if "=" not in a else 0
            continue
        out.append(a)
    return out


def schedule_loop(args, argv: list[str], *, clock: Callable[[], float] = time.time,
                  sleep: Callable[[float], None] = time.sleep,
                  launch: Callable[[list[str]], subprocess.Popen] | None = None,
                  max_runs: int | None = None) -> int:
    """Run one sync per scheduled slot (every day with ``--daily``, one weekday with
    ``--weekly``), forever (or ``max_runs`` times, for tests)."""
    tz = ZoneInfo(args.timezone)
    weekday = None if args.daily else WEEKDAYS.index(args.weekday)
    every = "daily" if weekday is None else f"weekly {args.weekday}"
    hour, minute = (int(x) for x in args.at.split(":"))
    out_dir = args.work_dir / "serve"
    child = child_argv(argv)
    state: dict = {"stop": False, "proc": None}

    def on_term(signum, _frame):
        state["stop"] = True
        if state["proc"] is not None and state["proc"].poll() is None:
            state["proc"].send_signal(signal.SIGTERM)     # the sync cleans up and exits 1

    signal.signal(signal.SIGTERM, on_term)
    signal.signal(signal.SIGINT, on_term)
    if launch is None:
        def launch(a: list[str]) -> subprocess.Popen:
            env = dict(os.environ)
            env["PYTHONPATH"] = os.pathsep.join(p for p in (str(REPO_ROOT), env.get("PYTHONPATH")) if p)
            # --wait: a manual command holding the lock delays the run (exiting 75 would leave no
            # report, and the loop would start it again at once, over and over).
            return subprocess.Popen([sys.executable, "-m", "gene_corpus.sync", "--wait", *a],
                                    cwd=REPO_ROOT, env=env)

    last = _last_status(out_dir)
    _log(f"schedule: {every} {args.at} {args.timezone}; last sync "
         + (f"{last['started_at']} ({last.get('outcome')})" if last else "none recorded"))
    runs = 0
    unreported: list[Attempt] = []
    while not state["stop"]:
        now = datetime.fromtimestamp(clock(), tz)
        week_ago = now - timedelta(days=8)
        unreported = [a for a in unreported if a.started >= week_ago]
        target = next_run(now, out_dir, weekday, hour, minute, unreported)
        if target > now:
            _log(f"schedule: next sync {target.isoformat()}")
            while not state["stop"] and clock() < target.timestamp():
                sleep(min(1.0, max(0.0, target.timestamp() - clock())))   # docker stop: quick exit
            if state["stop"]:
                break
        else:
            _log("schedule: running now (missed slot or retry due)")
        started = datetime.fromtimestamp(int(clock()), timezone.utc)   # reports have whole seconds
        state["proc"] = launch(child)
        code = state["proc"].wait()
        state["proc"] = None
        _log(f"schedule: sync exited {code}")
        last = _last_status(out_dir)
        if last is None or _when(last["started_at"]) < started:
            finished = datetime.fromtimestamp(clock(), timezone.utc)
            _log("schedule: the sync wrote no report")
            if not _report_lost_run(out_dir, started, finished, code, args.keep_reports):
                unreported.append(Attempt(started, finished, code != 0))
        runs += 1
        if max_runs is not None and runs >= max_runs:
            break
    _log("schedule: stopped")
    return 0


def _report_lost_run(out_dir: Path, started: datetime, finished: datetime, code: int,
                     keep: int) -> bool:
    """Write the report a sync that died could not write (so ``/health`` shows it). False when
    that fails too; a run that succeeded without a report is left to the in-memory record."""
    if code == 0:
        return False
    fmt = "%Y-%m-%dT%H:%M:%SZ"
    try:
        write_run_report(out_dir, {
            "started_at": started.strftime(fmt), "finished_at": finished.strftime(fmt),
            "outcome": "failed", "failed_step": "start", "steps": {},
            "error": f"the sync exited {code} without writing its report (killed, or the work "
                     "area could not be written)"}, keep)
        return True
    except OSError as exc:
        _log(f"schedule: cannot write a report either ({exc}); next try in "
             f"{RETRY_AFTER.total_seconds() / 3600:g} h")
        return False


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
                    help="delete a shard once its annotation has been missing this many weeks: "
                         "7 x N days since the first sync without it (default 4, 28 days)")
    ap.add_argument("--warn-drop", type=float, default=0.10,
                    help="warn (in sync_status.json) when the report lost more than this "
                         "share of the previous report's annotations; the drop is mirrored all "
                         "the same (default 0.10)")
    ap.add_argument("--harvest-workers", type=int, default=2, choices=(1, 2),
                    help="GFFs harvested at once, each in a process of its own capped at "
                         "2000 / workers MB (default 2: 1000 MB each, 2 GB step budget)")
    ap.add_argument("--memory-flush-units", type=int, default=200_000,
                    help="harvest locus window (lower = less memory; default 200000)")
    ap.add_argument("--sidecar-workers", type=int, default=2)
    ap.add_argument("--keep-reports", type=int, default=26, help="sync reports kept (default 26)")
    ap.add_argument("--lock-file", type=Path, default=DEFAULT_LOCK_FILE,
                    help=f"one run at a time, shared with the manual build commands (local disk; "
                         f"default {DEFAULT_LOCK_FILE})")
    ap.add_argument("--wait", action="store_true",
                    help="wait while the lock is held instead of exiting 75 (the scheduler "
                         "waits for a manual command to finish)")
    loop = ap.add_mutually_exclusive_group()
    loop.add_argument("--daily", action="store_true",
                      help="keep running and start one sync per day (the compose service)")
    loop.add_argument("--weekly", action="store_true",
                      help="keep running and start one sync per week (--weekday)")
    ap.add_argument("--weekday", choices=WEEKDAYS, default="mon", help="with --weekly (default mon)")
    ap.add_argument("--at", default="07:00",
                    help="with --daily / --weekly: HH:MM local time (default 07:00)")
    ap.add_argument("--timezone", default="Europe/Madrid",
                    help="with --daily / --weekly (default Europe/Madrid)")
    return ap


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    args = build_parser().parse_args(argv)
    if args.remove_after < 1:
        print("--remove-after must be at least 1", file=sys.stderr)
        return 2
    if args.daily or args.weekly:
        try:
            ZoneInfo(args.timezone)
            hour, minute = (int(x) for x in args.at.split(":"))
            if not (0 <= hour < 24 and 0 <= minute < 60):
                raise ValueError
        except Exception:
            print(f"bad --at {args.at!r} or --timezone {args.timezone!r}", file=sys.stderr)
            return 2
        return schedule_loop(args, argv)
    try:
        with work_lock(args.lock_file, wait=args.wait):
            signal.signal(signal.SIGTERM, _on_signal)
            report = sync(args)
    except Busy:
        print(f"another sync or a manual build command holds {args.lock_file}", file=sys.stderr)
        return EXIT_BUSY
    return 0 if report["outcome"] in ("published", "unchanged") else 1


if __name__ == "__main__":
    raise SystemExit(main())
