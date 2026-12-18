"""On-disk downloads (``/downloads``): request, status, queue order, daily quota and clean-up.

Layout: ``<root>/<id>/{request.json, status.json, result.fa.gz, manifest.tsv}`` and
``<root>/.quota/<owner>.json``. ``id`` identifies a request (normalised body + data version), so an
equal request reuses one download. Files are written atomically, so every API worker sees the same
state. The queue is the set of ``queued`` statuses ordered by ``seq``; one runner at a time takes
the oldest (see ``seq_runner``).

How long files stay: ``DOWNLOAD_KEEP_AFTER_FETCH_S`` after the first complete download,
``DOWNLOAD_KEEP_UNFETCHED_S`` if never fetched, ``DOWNLOAD_KEEP_FAILED_S`` for a failed one.
"""
from __future__ import annotations

import fcntl
import json
import os
import re
import shutil
import tempfile
import threading
import time
from collections.abc import Collection, Iterator
from contextlib import contextmanager
from pathlib import Path

from services import seq_keys
from settings import settings

_ID = re.compile(r"^[0-9a-f]{20}$")
DAY_S = 24 * 3600
SERVER, USER_KEY = "server", "user_key"          # the two groups of runner slots


def stale_after_s() -> float:
    """A running download that has not updated its status for this long is lost."""
    return float(settings.SEQUENCES_DEADLINE_S) + 60.0


def results_root() -> Path:
    root = Path(settings.SEQUENCES_RESULTS_DIR) if settings.SEQUENCES_RESULTS_DIR else (
        Path(tempfile.gettempdir()) / "annotrieve-sequences")
    root.mkdir(parents=True, exist_ok=True)
    return root


def valid_id(result_id: str) -> bool:
    return bool(_ID.match(result_id or ""))


def result_dir(result_id: str) -> Path:
    if not valid_id(result_id):
        raise ValueError("invalid download id")
    return results_root() / result_id


def _write_atomic(path: Path, text: str) -> None:
    """Write ``path`` through a temp file of its own (two writers never share one) and rename it."""
    tmp = path.with_name(f"{path.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    try:
        tmp.write_text(text)
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


class Gone(Exception):
    """The download was deleted (its folder or status is gone): nothing more is written for it."""


def write_status(result_id: str, *, create: bool = False, **fields) -> dict:
    """Merge ``fields`` into the status. Only ``create`` (a new download) may start a status: a
    download deleted meanwhile raises :class:`Gone` instead of coming back as a status-only
    folder that nothing owns or expires."""
    d = result_dir(result_id)
    if create:
        d.mkdir(parents=True, exist_ok=True)
    cur = read_status(result_id, _raw=True)
    if cur is None:
        if not create:
            raise Gone(result_id)
        cur = {}
    cur.update(fields)
    cur["updated"] = time.time()
    _write_atomic(d / "status.json", json.dumps(cur))
    forget_snapshot()
    return cur


def read_status(result_id: str, *, _raw: bool = False) -> dict | None:
    if not valid_id(result_id):
        return None
    try:
        status = json.loads((result_dir(result_id) / "status.json").read_text())
    except (OSError, ValueError):
        return None
    if (not _raw and status.get("state") == "running"
            and time.time() - status.get("updated", 0) > stale_after_s()):
        status["state"] = "failed"
        status["error"] = {"code": "download_lost", "message": "the worker running this download "
                           "stopped", "status": 500}
    return status


def fasta_path(result_id: str) -> Path:
    return result_dir(result_id) / "result.fa.gz"


def lane_of(status: dict | None) -> str:
    return USER_KEY if status and status.get("lane") == USER_KEY else SERVER


def remove(result_id: str) -> None:
    seq_keys.drop(result_id)
    shutil.rmtree(result_dir(result_id), ignore_errors=True)
    forget_snapshot()


def mark_downloaded(result_id: str) -> None:
    """Called once a client has received the whole file: starts the short keep-time."""
    try:
        write_status(result_id, downloaded_at=time.time())
    except Gone:
        pass                                 # deleted or expired meanwhile: nothing to keep


# --- daily quota (rolling 24 h per client; one small file per owner) --------------------------------

def _quota_file(owner: str) -> Path:
    d = results_root() / ".quota"
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{re.sub(r'[^0-9a-f]', '', owner)[:32] or 'unknown'}.json"


def _quota_times(owner: str, now: float) -> list[float]:
    try:
        raw = json.loads(_quota_file(owner).read_text())
    except (OSError, ValueError):
        return []
    return sorted(t for t in raw if isinstance(t, (int, float)) and now - t < DAY_S)


def quota_status(owner: str) -> dict:
    """Used and remaining downloads in the last 24 h, and when the oldest one stops counting."""
    now = time.time()
    times = _quota_times(owner, now)
    limit = int(settings.DOWNLOADS_PER_DAY)
    return {"limit": limit, "used": len(times),
            "remaining": max(limit - len(times), 0) if limit > 0 else None,
            "window_hours": 24,
            "resets_at": (times[0] + DAY_S) if times and limit > 0 and len(times) >= limit else None}


def _quota_take(owner: str) -> float:
    now = time.time()
    times = _quota_times(owner, now) + [now]
    _write_atomic(_quota_file(owner), json.dumps(times))
    return now


def refund_quota(result_id: str) -> None:
    """Give back the daily place a download took, when it failed for a reason on our side. Once:
    the time it took is forgotten in the status."""
    st = read_status(result_id, _raw=True) or {}
    owner, at = st.get("owner"), st.get("quota_at")
    if not (owner and at):
        return
    with admission_lock():
        times = _quota_times(owner, time.time())
        if at in times:
            times.remove(at)
            _write_atomic(_quota_file(owner), json.dumps(times))
    write_status(result_id, quota_at=None)


# --- clean-up, capacity and admission ----------------------------------------------------------------

def purge_expired() -> int:
    now = time.time()
    removed = 0
    for d in results_root().iterdir():
        if not (d.is_dir() and valid_id(d.name)):
            continue
        st = read_status(d.name, _raw=True)
        if st is None:                       # directory without status: leftover of a crash
            try:
                if now - d.stat().st_mtime > 3600:
                    shutil.rmtree(d, ignore_errors=True)
                    removed += 1
            except OSError:
                pass
            continue
        state, upd = st.get("state"), st.get("updated", 0)
        if state == "done":
            if st.get("downloaded_at"):
                old = now - st["downloaded_at"] > int(settings.DOWNLOAD_KEEP_AFTER_FETCH_S)
            else:
                old = now - upd > int(settings.DOWNLOAD_KEEP_UNFETCHED_S)
        elif state == "failed":
            old = now - upd > int(settings.DOWNLOAD_KEEP_FAILED_S)
        else:                                # queued or running: never expire (lost ones show failed)
            old = state == "running" and now - upd > stale_after_s() + int(settings.DOWNLOAD_KEEP_FAILED_S)
        if old:
            shutil.rmtree(d, ignore_errors=True)
            removed += 1
    global _ledgers_checked
    if now - _ledgers_checked > LEDGER_PURGE_EVERY_S:      # one stat per client IP: not on every admission
        _ledgers_checked = now
        _drop_old_ledgers(now)
    _drop_unused_keys()
    if removed:
        forget_snapshot()
    return removed


LEDGER_PURGE_EVERY_S = 3600.0
_ledgers_checked = 0.0


def _drop_old_ledgers(now: float) -> None:
    """Delete the per-client quota and runner-time files (one per IP, for ever) that were not
    written for 24 h and hold no time inside their window."""
    for name, window in ((".quota", DAY_S), (".usage", float(settings.DOWNLOADS_FAIR_WINDOW_S))):
        for f in (results_root() / name).glob("*.json"):
            try:
                if now - f.stat().st_mtime <= DAY_S:
                    continue
                raw = json.loads(f.read_text())
                if any(now - (e[0] if isinstance(e, list) else e) < window for e in raw):
                    continue
                f.unlink()      # shortcut: a write racing this unlink can lose one entry; harmless
            except (OSError, ValueError, TypeError, IndexError):
                pass


def _drop_unused_keys() -> None:
    """Forget keys whose download is gone or over (normally the runner has done it already)."""
    for rid in seq_keys.stored_ids():
        st = read_status(rid, _raw=True)
        if st is None or st.get("state") not in ("queued", "running"):
            # A key is stored just before its status is written: give a new one a minute.
            try:
                if time.time() - (seq_keys.key_dir() / rid).stat().st_mtime > 60:
                    seq_keys.drop(rid)
            except OSError:
                pass


class Refused(Exception):
    """A request the service will not start now (capacity or per-client limits)."""

    def __init__(self, status: int, code: str, message: str, retry_after: int, **extra) -> None:
        super().__init__(message)
        self.status, self.code, self.retry_after, self.extra = status, code, retry_after, extra


def entries() -> list[tuple[Path, dict | None]]:
    """Every download folder with its status, read now (one NFS read per download)."""
    out = []
    for d in results_root().iterdir():
        if d.is_dir() and valid_id(d.name):
            out.append((d, read_status(d.name)))
    return out


SNAPSHOT_MAX_AGE_S = 1.0
_snapshot: tuple[float, Path, list] | None = None
_snapshot_lock = threading.Lock()


def forget_snapshot() -> None:
    """A change made by this process: the next ``recent_entries`` reads again (changes made by
    the other workers show within ``SNAPSHOT_MAX_AGE_S``)."""
    global _snapshot
    _snapshot = None


def recent_entries(max_age_s: float | None = None) -> list[tuple[Path, dict | None]]:
    """``entries()`` at most ``max_age_s`` old, shared by this process's requests. For what is
    only shown (queue position while polling, the quota page): never for admission or the runner,
    which decide on what they read."""
    global _snapshot
    max_age_s = SNAPSHOT_MAX_AGE_S if max_age_s is None else max_age_s
    root = results_root()
    with _snapshot_lock:
        snap = _snapshot
        if snap is not None and snap[1] == root and time.monotonic() - snap[0] <= max_age_s:
            return snap[2]
        ents = entries()
        _snapshot = (time.monotonic(), root, ents)
        return ents


def queue_position(result_id: str) -> int | None:
    """1 = next to run in its group of slots. None when the download is not waiting."""
    me = read_status(result_id)
    if not me or me.get("state") != "queued":
        return None
    usage = _usage_cache()
    mine = (_pick_key(me, result_id, usage), result_id)
    # Counted, not looked up: the runner may start this download while the others are being read.
    return 1 + sum((_pick_key(st, d.name, usage), d.name) < mine for d, st in recent_entries()
                   if st and st.get("state") == "queued" and lane_of(st) == lane_of(me))


@contextmanager
def admission_lock() -> Iterator[None]:
    """One admission at a time for the whole container (every worker).

    The per-client limits and the queue size are counted from the files on disk, so two requests
    that are checked at the same moment would both pass. The lock file is on the container's own
    disk, next to the runner's lock (``flock`` is unreliable on the network drive).
    """
    raw = (settings.DOWNLOADS_LOCK_FILE or "").strip()
    base = Path(raw) if raw else Path(tempfile.gettempdir()) / "annotrieve-downloads.lock"
    path = base.with_name(base.name + ".admit")
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)


def active_downloads(owner: str, lane: str, ents=None) -> int:
    return sum(1 for _d, st in (entries() if ents is None else ents)
               if st and st.get("owner") == owner and st.get("state") in ("queued", "running")
               and lane_of(st) == lane)


def running_downloads(lane: str, ents=None) -> int:
    """Downloads of the group that are running now (they share the group's NCBI budget)."""
    return sum(1 for _d, st in (entries() if ents is None else ents)
               if st and st.get("state") == "running" and lane_of(st) == lane)


def max_active(lane: str) -> int:
    return int(settings.DOWNLOADS_KEY_IP_MAX_ACTIVE if lane == USER_KEY
               else settings.SEQUENCES_IP_MAX_ACTIVE)


def check_active(owner: str, lane: str, ents=None) -> None:
    """Raise :class:`Refused` when the client has its share of this group waiting or running."""
    limit = max_active(lane)
    if limit <= 0:
        return
    active = active_downloads(owner, lane, ents)
    if active >= limit:
        which = "with your own NCBI key" if lane == USER_KEY else "without an NCBI key of your own"
        raise Refused(429, "too_many_active_downloads",
                      f"you already have {active} downloads {which} waiting or running; wait for "
                      "one to finish", retry_after=30, active=active, limit=limit, lane=lane)


def admit(owner: str, size: int = 0, lane: str = SERVER) -> float | None:
    """Check the client's limits and the capacity before a new download; raises :class:`Refused`.

    A download that is admitted uses one place of the client's daily quota, unless it runs on the
    client's own NCBI key or is small (``size`` genes or sequences, at most
    ``DOWNLOADS_FREE_MAX_GENES``). Call it under :func:`admission_lock`, together with
    :func:`enqueue`, so the counts it reads stay true. Returns the time that was taken from the
    quota (give it to :func:`enqueue`), or None when the download is free.
    """
    purge_expired()
    ents = entries()

    check_active(owner, lane, ents)
    free = lane == USER_KEY or 0 < size <= int(settings.DOWNLOADS_FREE_MAX_GENES)
    q = quota_status(owner)
    if not free and q["limit"] > 0 and q["used"] >= q["limit"]:
        wait = int(max(1, (q["resets_at"] or time.time() + DAY_S) - time.time()))
        raise Refused(429, "daily_quota_exceeded",
                      f"at most {q['limit']} new downloads per 24 hours per client; the next one is "
                      f"free in {wait} s", retry_after=wait, quota=q)

    max_queued = int(settings.DOWNLOADS_MAX_QUEUED)
    if max_queued > 0:
        queued = sum(1 for _d, st in ents if st and st.get("state") == "queued")
        if queued >= max_queued:
            raise Refused(503, "downloads_queue_full",
                          f"{queued} downloads are waiting; retry later", retry_after=300,
                          queued=queued, max_queued=max_queued)
    cap = int(settings.SEQUENCES_MAX_RESULTS)
    if cap > 0 and len(ents) >= cap:
        raise Refused(503, "downloads_capacity",
                      f"{cap} downloads are stored; retry once some have been fetched or expired",
                      retry_after=300, max_results=cap)
    return None if free else _quota_take(owner)


def enqueue(result_id: str, body: dict, *, owner: str, total: int, data_version: str,
            api_key: str | None = None, api_key_id: str | None = None,
            quota_at: float | None = None) -> dict:
    """Store the request and put the download at the end of the queue; with ``api_key`` in the
    queue of the users' own keys (the key goes to RAM only, see ``seq_keys``)."""
    d = result_dir(result_id)
    d.mkdir(parents=True, exist_ok=True)
    _write_atomic(d / "request.json", json.dumps(body))
    if api_key:
        seq_keys.store(result_id, api_key)
    else:
        seq_keys.drop(result_id)
    return write_status(result_id, create=True, state="queued", seq=time.time_ns(), created=time.time(),
                        owner=owner, done=0, total=total, data_version=data_version, error=None,
                        downloaded_at=None, attempts=0,
                        lane=USER_KEY if api_key else SERVER,
                        key_id=api_key_id if api_key else None, quota_at=quota_at)


def move_to_own_key(result_id: str, api_key: str, api_key_id: str) -> dict:
    """A waiting download whose owner now brought a key: it changes queue. Call it under
    :func:`admission_lock` after :func:`check_active`."""
    seq_keys.store(result_id, api_key)
    return write_status(result_id, lane=USER_KEY, key_id=api_key_id)


def running_ids() -> list[str]:
    """Downloads whose status says ``running``, as written (not the ``download_lost`` view).

    Only the runner holding the downloads lock may call this to find orphans: while it holds the
    lock, no other process runs a download, so a ``running`` status is the leftover of a worker
    that stopped.
    """
    out = []
    for d in results_root().iterdir():
        if d.is_dir() and valid_id(d.name):
            st = read_status(d.name, _raw=True)
            if st and st.get("state") == "running":
                out.append(d.name)
    return out


def next_queued(exclude: Collection[str] = (), lane: str | None = None,
                busy_keys: Collection[str] = (), ents=None) -> str | None:
    """The queued download to run next, skipping the ids in ``exclude``; with ``lane``, of that
    group of slots only; never one whose key (``busy_keys``) is already running a download.

    Fair order: the client that used the least runner time recently goes first; among equals the
    lowest ``seq`` (oldest). With ``DOWNLOADS_FAIR_WINDOW_S`` = 0 it is plain oldest first.
    ``ents``: a scan the caller already made (``claim`` checks the chosen one again).
    """
    usage = _usage_cache()
    best: tuple | None = None
    for d, st in (entries() if ents is None else ents):
        if (st and st.get("state") == "queued" and d.name not in exclude
                and (lane is None or lane_of(st) == lane)
                and not (st.get("key_id") and st["key_id"] in busy_keys)):
            key = (_pick_key(st, d.name, usage), d.name)
            if best is None or key < best:
                best = key
    return best[1] if best else None


# --- runner time used per client (for the fair queue) ------------------------------------------------

def _usage_file(owner: str) -> Path:
    d = results_root() / ".usage"
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{re.sub(r'[^0-9a-f]', '', owner)[:32] or 'unknown'}.json"


def _usage_seconds(owner: str, now: float) -> float:
    """Runner seconds this client used inside the fair window."""
    window = float(settings.DOWNLOADS_FAIR_WINDOW_S)
    if window <= 0 or not owner:
        return 0.0
    try:
        raw = json.loads(_usage_file(owner).read_text())
    except (OSError, ValueError):
        return 0.0
    return sum(float(sec) for t, sec in raw
               if isinstance(t, (int, float)) and isinstance(sec, (int, float)) and now - t < window)


def record_usage(owner: str | None, seconds: float) -> None:
    """Charge ``seconds`` of runner time to a client; entries outside the window are dropped."""
    window = float(settings.DOWNLOADS_FAIR_WINDOW_S)
    if window <= 0 or not owner:
        return
    now = time.time()
    try:
        raw = json.loads(_usage_file(owner).read_text())
    except (OSError, ValueError):
        raw = []
    kept = [[t, sec] for t, sec in raw
            if isinstance(t, (int, float)) and isinstance(sec, (int, float)) and now - t < window]
    kept.append([now, round(float(seconds), 3)])
    _write_atomic(_usage_file(owner), json.dumps(kept))


class _usage_cache(dict):
    """Usage per owner, read once per queue scan."""

    def of(self, owner: str) -> float:
        if owner not in self:
            self[owner] = _usage_seconds(owner, time.time())
        return self[owner]


def _pick_key(st: dict, name: str, usage: "_usage_cache") -> tuple[float, int]:
    return (usage.of(st.get("owner") or ""), int(st.get("seq", 0)))
