"""The queue runner of ``/downloads``.

Every gunicorn worker starts one runner thread. A file lock (``DOWNLOADS_LOCK_FILE``, on the
container's own disk: all workers share the container) lets only one of them be the runner. It runs
several downloads at once, each in a thread, in two groups of slots: ``DOWNLOADS_SERVER_SLOTS`` on
the service's NCBI key (they share its request budget) and ``DOWNLOADS_KEY_SLOTS`` on keys users
brought (each key has its own budget and runs one download at a time). What costs memory is shared
between the running downloads (see ``seq_slots``). The lock is held while anything runs.

Stopping and crashing. A runner that is asked to stop (worker shutdown) puts the running download
back in the queue at its old place. A worker that dies without that chance (kill, out of memory)
leaves a ``running`` status behind; the next runner to take the lock sees it as an orphan, because
nobody else can be running a download then, and queues it again at once instead of waiting for it
to look stale. A download that was orphaned ``MAX_ATTEMPTS`` times is failed (``download_lost``):
it probably kills its worker.

A failure that cannot be recorded (the status file cannot be written: full disk) is counted per
download. The download is held back with a growing delay, and after ``MAX_STRIKES`` it is removed,
so one broken download never keeps the runner busy in a two-second loop.
"""
from __future__ import annotations

import fcntl
import gzip
import json
import logging
import os
import shutil
import tempfile
import threading
import time
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from helpers.cgroup_mem import memory_fraction
from helpers.cursor import QueryError
from helpers.ncbi_eutils import get_ncbi_client
from services import seq_keys
from services.seq_export import run_export
from services.seq_request import parse_request
from services.seq_resolve import SeqError
from services.seq_results import (
    SERVER,
    Gone,
    USER_KEY,
    admission_lock,
    entries,
    fasta_path,
    lane_of,
    next_queued,
    record_usage,
    purge_expired,
    refund_quota,
    read_status,
    remove,
    result_dir,
    running_ids,
    write_status,
)
from services.seq_source import Source
from settings import settings

logger = logging.getLogger(__name__)

_thread: threading.Thread | None = None
_stop = threading.Event()


PURGE_EVERY_S = 60.0
MAX_ATTEMPTS = 3            # runs that ended with the worker dying before a download is given up
MAX_STRIKES = 5             # times recording the outcome of a download failed before it is removed
HOLD_MAX_S = 300.0          # longest wait before a download with a strike is tried again
STOP_WAIT_S = 20.0          # how long stop_runner waits for the running download to step aside

_strikes: dict[str, int] = {}
_held_until: dict[str, float] = {}      # id -> time.monotonic() before which it is not taken
_active: set[str] = set()               # downloads running in this process
_active_lock = threading.Lock()


class Cancelled(Exception):
    pass


class Interrupted(Exception):
    """The worker is stopping: the download goes back to the queue and is done later."""


def _lock_path() -> Path:
    raw = (settings.DOWNLOADS_LOCK_FILE or "").strip()
    return Path(raw) if raw else Path(tempfile.gettempdir()) / "annotrieve-downloads.lock"


def _gzip_fasta(d: Path) -> int:
    """result.fa -> result.fa.gz in blocks (memory flat); returns the compressed size."""
    src, dst = d / "result.fa", d / "result.fa.gz"
    tmp = d / "result.fa.gz.part"
    # No name and no time in the gzip header: `gunzip -N` and desktop unzip tools would otherwise
    # name the output after the temp file ("result.fa.gz.part") instead of after the download.
    with open(src, "rb") as fin, open(tmp, "wb") as raw, \
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=6, mtime=0) as fout:
        shutil.copyfileobj(fin, fout, 1024 * 1024)
    os.replace(tmp, dst)
    src.unlink()
    return dst.stat().st_size


def _record_failure(rid: str, error: dict) -> None:
    """Write the ``failed`` status. If the disk refuses, free the download's files and try once more."""
    d = result_dir(rid)
    try:
        write_status(rid, state="failed", error=error)
    except OSError:
        logger.exception("download %s: cannot write the failed status; dropping its files", rid)
        _drop_files(d)
        write_status(rid, state="failed", error=error)
    _drop_files(d)
    # Our fault (5xx), not the client's request and not a download that ran out of time: no daily place used.
    if int(error.get("status") or 0) >= 500 and error.get("code") != "sequences_timeout":
        try:
            refund_quota(rid)
        except Exception:                                           # noqa: BLE001
            logger.exception("download %s: cannot give back its daily place", rid)


def claim(rid: str) -> dict | None:
    """Mark a queued download as running and return the status it had; None if it is not queued
    any more. Under the admission lock, so no request changes the download half-way."""
    with admission_lock():
        st = read_status(rid, _raw=True)
        if not st or st.get("state") != "queued":
            return None
        write_status(rid, state="running", started=time.time(),
                     attempts=int(st.get("attempts") or 0) + 1, shutdown_at=None)
        return st


def run_download(rid: str, *, interruptible: bool = False, claimed: dict | None = None) -> None:
    """Run one queued download to the end; its status tells how it went.

    With ``interruptible`` a stop request (:func:`stop_runner`) ends the run within a few requests and puts the download back in the queue. ``claimed`` is what :func:`claim` returned.
    """
    first = claimed if claimed is not None else claim(rid)
    if first is None:
        return
    d = result_dir(rid)
    t0 = time.monotonic()
    owner, charge = first.get("owner"), True  # runner time is charged to the client, unless cancelled
    keep_key = False
    share = None
    try:
        waited = max(0.0, time.time() - float(first.get("created") or time.time()))
        attempts = int(first.get("attempts") or 0)
        body = json.loads((d / "request.json").read_text())
        req = parse_request(body)
        client, threads = get_ncbi_client(), int(settings.NCBI_WORKERS)
        if lane_of(first) == USER_KEY:
            api_key = seq_keys.load(rid)
            if api_key is None:
                raise SeqError("ncbi_key_lost", "the server restarted and no longer holds your NCBI "
                               "API key; ask for the download again with the key", status=409)
            client, threads = client.with_key(api_key), int(settings.NCBI_USER_KEY_WORKERS)
        else:
            # The downloads running on the service's key split its request budget equally.
            share = client.share_group()
            client = client.with_share(share)
            share.join()
        src = None
        try:
            src = Source(req)
            total = (read_status(rid) or {}).get("total")

            def check() -> None:
                if (d / "cancel").exists():
                    raise Cancelled()
                if interruptible and _stop.is_set():
                    raise Interrupted()

            def progress(done: int, total_: int | None, counts: Counter) -> None:
                check()
                write_status(rid, state="running", done=done, total=total_ or total,
                             n_ok=counts.get("ok", 0), n_skipped=counts.get("skipped", 0))

            result = run_export(req, src.items(), out_dir=d, total=total, progress=progress,
                                client=client, fetch_threads=threads, check=check,
                                data_version=src.data_version,
                                catalogue_date=src.catalogue_date)
            data_version = src.data_version
        finally:
            if share is not None:
                share.leave()
            if src is not None:
                src.close()
            if client is not get_ncbi_client():
                client.close()
        size = _gzip_fasta(d)
        # Under the admission lock, like DELETE: a cancel asked for until now wins, and a DELETE
        # after this sees the download done and removes its file.
        with admission_lock():
            if (d / "cancel").exists():
                raise Cancelled()
            write_status(rid, state="done", n_sequences=result.n_sequences,
                         n_genes=result.n_genes, n_skipped=result.n_skipped,
                         reasons=result.reasons, size_bytes=size, data_version=data_version,
                         done=result.n_genes, error=None)
        logger.info("download %s owner=%s lane=%s genes=%d seqs=%d skipped=%d bytes=%d wall_s=%.1f "
                    "waited_s=%.0f", rid, owner, lane_of(first), result.n_genes, result.n_sequences,
                    result.n_skipped, size, time.monotonic() - t0, waited)
    except Cancelled:
        charge = False
        shutil.rmtree(d, ignore_errors=True)
        logger.info("download %s cancelled", rid)
    except Gone:
        charge = False
        shutil.rmtree(d, ignore_errors=True)       # output the run wrote after the delete
        logger.info("download %s deleted while it ran", rid)
    except Interrupted:
        charge, keep_key = False, True
        # Not the download's fault: give the attempt back and keep its place in the queue.
        if _requeue(rid, d, attempts):
            logger.info("download %s put back in the queue: the worker is stopping", rid)
    except (SeqError, QueryError) as exc:
        code = getattr(exc, "code", "download_failed")
        _record_failure(rid, {"code": code, "message": str(exc),
                              "status": getattr(exc, "status", 422)})
    except Exception as exc:                                        # noqa: BLE001
        if interruptible and _stop.is_set():
            # Whatever broke while the worker stops (a client closed under us, a pool shut down)
            # is the shutdown's doing, not the download's: queue it again.
            charge, keep_key = False, True
            if _requeue(rid, d, attempts):
                logger.info("download %s put back in the queue: the worker is stopping (%s: %s)",
                            rid, type(exc).__name__, exc)
            return
        logger.exception("download %s failed", rid)
        # The cause stays in the log: the status is shown to whoever holds the download id.
        _record_failure(rid, {
            "code": "download_failed", "status": 500,
            "message": "the download failed unexpectedly; ask for it again, or narrow the request"})
    finally:
        if not keep_key:
            seq_keys.drop(rid)
        if charge:
            try:
                record_usage(owner, time.monotonic() - t0)
            except Exception:                                       # noqa: BLE001
                logger.exception("download %s: cannot record its runner time", rid)


def _requeue(rid: str, d: Path, attempts: int) -> bool:
    """Queue a download again that a stopping worker interrupted. Under the admission lock, like
    DELETE: a cancel asked for until now wins (the download is removed, False), and a DELETE
    after this finds it queued and removes it."""
    with admission_lock():
        if (d / "cancel").exists() or read_status(rid, _raw=True) is None:
            shutil.rmtree(d, ignore_errors=True)
            logger.info("download %s cancelled while its worker stopped", rid)
            return False
        _drop_files(d)
        write_status(rid, state="queued", attempts=attempts, done=0, error=None)
    return True


def _drop_files(d: Path) -> None:
    for p in d.iterdir():
        if p.name not in ("status.json", "request.json", "cancel"):
            if p.is_dir():
                shutil.rmtree(p, ignore_errors=True)
            else:
                p.unlink(missing_ok=True)


def recover_orphans() -> int:
    """Queue again the downloads a stopped worker left ``running``. Call it holding the lock.

    A download that was cancelled meanwhile is removed; one that already used ``MAX_ATTEMPTS``
    runs is failed. Returns how many were queued again.
    """
    queued = 0
    for rid in running_ids():
        try:
            d = result_dir(rid)
            st = read_status(rid, _raw=True) or {}
            attempts = int(st.get("attempts") or 0)
            if st.get("shutdown_at"):
                attempts = max(0, attempts - 1)    # stopped on purpose: not the download's fault
            if (d / "cancel").exists():
                shutil.rmtree(d, ignore_errors=True)
            elif attempts >= MAX_ATTEMPTS:
                logger.error("download %s was running when its worker stopped %d times: failed",
                             rid, MAX_ATTEMPTS)
                _record_failure(rid, {"code": "download_lost", "status": 500,
                                      "message": "the worker running this download stopped "
                                                 f"{MAX_ATTEMPTS} times; narrow the request"})
            else:
                _drop_files(d)                     # partial output of the lost run
                write_status(rid, state="queued", done=0, error=None, attempts=attempts,
                             shutdown_at=None)
                logger.warning("download %s was left running by a stopped worker: queued again",
                               rid)
                queued += 1
        except Exception:                                           # noqa: BLE001
            logger.exception("download %s: cannot recover it", rid)
    return queued


def _strike(rid: str) -> None:
    """A download whose outcome could not be recorded: hold it back, and remove it in the end."""
    n = _strikes[rid] = _strikes.get(rid, 0) + 1
    wait = min(float(settings.DOWNLOADS_POLL_S) * 2 ** n, HOLD_MAX_S)
    _held_until[rid] = time.monotonic() + wait
    if n >= MAX_STRIKES:
        logger.error("download %s failed %d times and its status cannot be written: removed",
                     rid, n)
        remove(rid)
        if result_dir(rid).exists():                  # even that failed: leave it alone for good
            _held_until[rid] = float("inf")
        else:
            _strikes.pop(rid, None)
            _held_until.pop(rid, None)
    else:
        logger.error("download %s: strike %d, next try in %.0f s", rid, n, wait)


def _held() -> set[str]:
    now = time.monotonic()
    return {rid for rid, t in _held_until.items() if t > now}


@dataclass
class _Running:
    thread: threading.Thread
    lane: str
    key_id: str | None


def _slots(lane: str) -> int:
    return max(0, int(settings.DOWNLOADS_KEY_SLOTS if lane == USER_KEY
                      else settings.DOWNLOADS_SERVER_SLOTS))


def _run_one(rid: str, first: dict, stoppable: bool, finished: threading.Event) -> None:
    with _active_lock:
        _active.add(rid)
    try:
        run_download(rid, interruptible=stoppable, claimed=first)
    except Gone:                                            # deleted: nothing left to record
        shutil.rmtree(result_dir(rid), ignore_errors=True)
    except Exception:                                       # noqa: BLE001
        logger.exception("download %s: cannot record its outcome", rid)
        _strike(rid)
    else:
        _strikes.pop(rid, None)
        _held_until.pop(rid, None)
    finally:
        with _active_lock:
            _active.discard(rid)
        finished.set()


_held_for_memory = False


def _memory_tight() -> bool:
    """True when the container is nearly full: the next download waits in the queue."""
    global _held_for_memory
    limit = int(settings.DOWNLOADS_START_BELOW_MEM_PCT)
    used = memory_fraction() if limit > 0 else None
    tight = used is not None and used * 100 > limit
    if tight != _held_for_memory:                   # log the change, not every pass
        _held_for_memory = tight
        logger.warning("downloads: %s (memory %.0f%% of the limit, threshold %d%%)",
                       "no new download starts" if tight else "starting downloads again",
                       100 * (used or 0.0), limit)
    return tight


def _fill(running: dict[str, _Running], stoppable: bool, finished: threading.Event,
          passed: set[str]) -> int:
    """Start queued downloads while their group has a free slot; returns how many were started.
    With others running and memory nearly full, none starts (it stays queued).

    shortcut: several can start in one pass before any has used memory; the shared pools
    (``seq_slots``) bound what they use. Upgrade when that is not enough."""
    started = 0
    ents = None           # one scan of the queue for this pass (it reads every status on NFS)
    for lane in (SERVER, USER_KEY):
        while sum(r.lane == lane for r in running.values()) < _slots(lane):
            if stoppable and _stop.is_set():
                return started
            if running and _memory_tight():
                return started
            if ents is None:
                ents = entries()
            busy = {r.key_id for r in running.values() if r.key_id}
            rid = next_queued(exclude=_held() | passed | set(running), lane=lane, busy_keys=busy,
                              ents=ents)
            if rid is None:
                break
            try:
                first = claim(rid)
            except Exception:                               # noqa: BLE001
                logger.exception("download %s: cannot start it", rid)
                _strike(rid)
                passed.add(rid)
                continue
            if first is None:                               # cancelled or changed meanwhile
                passed.add(rid)
                continue
            if lane_of(first) != lane:                      # it changed group just now: next look
                write_status(rid, state="queued", attempts=int(first.get("attempts") or 0))
                passed.add(rid)
                continue
            thread = threading.Thread(target=_run_one, args=(rid, first, stoppable, finished),
                                      name=f"download-{rid[:8]}", daemon=True)
            running[rid] = _Running(thread, lane, first.get("key_id"))
            thread.start()
            started += 1
    return started


def run_pending_once(*, stoppable: bool = False) -> int:
    """Take the lock and run queued downloads, filling the slots of both groups (least-served client
    first), until nothing runs and nothing can start. Returns how many were run.

    With ``stoppable`` the call is the runner thread's: it ends when :func:`stop_runner` is called,
    and puts the downloads it is running back in the queue.
    """
    path = _lock_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    ran = 0
    with open(path, "a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            return 0                                    # another worker is the runner right now
        running: dict[str, _Running] = {}
        finished = threading.Event()
        try:
            recover_orphans()
            last_purge = time.monotonic()
            passed: set[str] = set()
            while True:
                finished.clear()
                for rid in [r for r, job in running.items() if not job.thread.is_alive()]:
                    del running[rid]
                ran += _fill(running, stoppable, finished, passed)
                passed.clear()
                if not running:
                    break
                finished.wait(float(settings.DOWNLOADS_POLL_S))
                if time.monotonic() - last_purge > PURGE_EVERY_S:
                    purge_expired()
                    last_purge = time.monotonic()
        finally:
            # Never give up the lock while a download of ours still runs: the next runner would
            # take it for an orphan.
            for job in running.values():
                job.thread.join()
            fcntl.flock(lock, fcntl.LOCK_UN)
    return ran


def _loop() -> None:
    last_purge = 0.0
    poll = float(settings.DOWNLOADS_POLL_S)
    delay = poll
    while not _stop.is_set():
        try:
            run_pending_once(stoppable=True)
            if time.monotonic() - last_purge > 60:
                purge_expired()
                last_purge = time.monotonic()
            delay = poll
        except Exception:                                           # noqa: BLE001
            logger.exception("downloads runner error")
            delay = min(delay * 2, HOLD_MAX_S)          # a persistent fault (disk) is not retried hot
        _stop.wait(delay)


def start_runner() -> None:
    global _thread
    if _thread is not None and _thread.is_alive():
        return
    _stop.clear()
    _thread = threading.Thread(target=_loop, name="downloads-runner", daemon=True)
    _thread.start()


def request_stop() -> None:
    """Ask the running downloads to step aside now (from a signal handler: no waiting here)."""
    _stop.set()


def stop_runner() -> bool:
    """Stop the runner thread; True when it ended (nothing of ours runs any more).

    A download still running after ``STOP_WAIT_S`` is marked ``shutdown_at``: the process is about
    to end, and the next runner then queues it again without counting the attempt against it.
    """
    global _thread
    _stop.set()
    stopped = True
    if _thread is not None:
        _thread.join(timeout=STOP_WAIT_S)
        stopped = not _thread.is_alive()
    with _active_lock:
        left = sorted(_active)
    for rid in left:
        try:
            write_status(rid, shutdown_at=time.time())
        except Exception:                                           # noqa: BLE001
            logger.exception("download %s: cannot mark it as stopped by the shutdown", rid)
    if left:
        logger.warning("downloads still running at shutdown, queued again by the next runner: %s",
                       ", ".join(left))
    _thread = None
    return stopped and not left
