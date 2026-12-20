"""Is NCBI answering? One shared answer for every worker, refreshed on demand (no scheduler).

``current()`` reads a small JSON file. When it is older than ``NCBI_STATUS_TTL_S``, the first caller
(a file lock lets one through) sends one tiny request to NCBI and rewrites it; the others read the
old answer. Two failed probes in a row mean ``down``, one means ``degraded``, a 429 is ``degraded``
(NCBI is limiting us, not away). Real traffic helps: a run of failed windows marks ``degraded`` at
once, and the next ``current()`` checks with a probe.
"""
from __future__ import annotations

import fcntl
import json
import logging
import os
import threading
import time
from collections.abc import Callable
from pathlib import Path

from settings import settings

logger = logging.getLogger(__name__)

DOWN_AFTER_FAILED_PROBES = 2
TRAFFIC_FAILS = 10                 # failed windows in a row ...
TRAFFIC_ACCESSIONS = 3             # ... on at least this many different accessions
STALE_FAILS_AFTER_TTLS = 3         # a failed probe older than this many TTLs is not "in a row" with a new one
# Not NCBI being away: it limits us, or refuses the service's own key (a fault of ours, and keys
# users bring still work).
NOT_AN_OUTAGE = ("rate_limited", "api_key_rejected")
OUTAGE_REASONS = ("timeout", "connection", "server_error", "bad_response")

_lock = threading.Lock()
_run = {"fails": 0, "accessions": set()}      # this process's failed windows since the last good one


def _path() -> Path:
    from helpers.ncbi_eutils import default_state_file
    return default_state_file().with_name(".ncbi-status")


def _read(path: Path) -> dict | None:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) and data.get("status") else None


def _write(path: Path, state: dict) -> None:
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(state), encoding="utf-8")
    os.replace(tmp, path)


def _iso(t: float | None) -> str | None:
    return None if not t else time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t))


def public(state: dict | None) -> dict:
    """The answer the API gives: what the page needs to show a banner."""
    s = state or {}
    status = s.get("status") or "unknown"
    return {"status": status, "reason": s.get("reason"), "checked_at": _iso(s.get("checked_at")),
            "since": _iso(s.get("since")),
            "retry_after_s": int(settings.NCBI_STATUS_TTL_S) if status in ("degraded", "down") else None,
            "affects": ["downloads"]}


def _after_probe(old: dict | None, reason: str | None, now: float) -> dict:
    old = old or {}
    checked = float(old.get("checked_at") or 0)
    fresh = checked <= 0 or now - checked < STALE_FAILS_AFTER_TTLS * float(settings.NCBI_STATUS_TTL_S)
    before = int(old.get("fails") or 0) if fresh else 0       # checked_at 0: window traffic asked for this probe
    fails = 0 if reason is None or reason in NOT_AN_OUTAGE else before + 1
    status = ("ok" if reason is None else "degraded" if reason in NOT_AN_OUTAGE
              else "down" if fails >= DOWN_AFTER_FAILED_PROBES else "degraded")
    # "since" = start of the current good or bad period (ok vs degraded/down), not of each label.
    same_side = (old.get("status") == "ok") == (status == "ok")
    since = old.get("since") if old.get("status") and same_side else now
    return {"status": status, "reason": reason, "checked_at": now, "since": since, "fails": fails}


def _fresh(state: dict, now: float, ttl: float) -> bool:
    """Checked less than ``ttl`` ago. A time in the future (the clock stepped back) is not fresh."""
    return 0 <= now - float(state.get("checked_at") or 0) < ttl


def _log_change(old: dict | None, new: dict) -> None:
    """One line each time the status or its reason changes, so an outage can be explained later."""
    if (old or {}).get("status") == new["status"] and (old or {}).get("reason") == new["reason"]:
        return
    logger.warning("NCBI status %s -> %s (reason: %s, failed probes in a row: %s)",
                   (old or {}).get("status", "unknown"), new["status"], new["reason"], new.get("fails", 0))


def current(probe: Callable[[], str | None]) -> dict:
    """The status now, probing first when the stored one is older than the TTL.
    ``probe()`` returns None when NCBI answered, else a short reason."""
    ttl = float(settings.NCBI_STATUS_TTL_S)
    if ttl <= 0:
        return public(None)
    path = _path()
    state = _read(path)
    now = time.time()
    if state and _fresh(state, now, ttl):
        return public(state)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path.with_name(path.name + ".lock"), "a") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError:
                return public(state)                      # another process is probing
            state = _read(path)                           # it may have refreshed it just now
            if state and _fresh(state, time.time(), ttl):
                return public(state)
            try:
                reason = probe()
            except Exception:                             # a bug in the probe must not break the routes that read the status
                logger.exception("NCBI status probe failed")
                reason = "connection"
            old, state = state, _after_probe(state, reason, time.time())
            _log_change(old, state)
            _write(path, state)
    except OSError:
        return public(state)                              # a file that cannot be written: no status
    return public(state)


def reason_of(exc) -> str | None:
    """Outage-type reason for a failed NCBI window (an ``NcbiError``), else None (not an outage:
    sequence not found, key rejected, rate limited)."""
    code = getattr(exc, "code", "")
    if code == "ncbi_timeout":
        return "timeout"
    if code == "ncbi_error":
        http = (getattr(exc, "extra", None) or {}).get("http_status")
        return "server_error" if http and http >= 500 else "connection" if not http else None
    return None


def note_window(accession: str, reason: str | None) -> None:
    """A real NCBI request ended: ``reason`` is None when it worked, else why it failed. A run of
    outage-type failures marks ``degraded`` and makes the next ``current()`` probe."""
    if float(settings.NCBI_STATUS_TTL_S) <= 0:
        return
    with _lock:
        if reason is None:
            _run["fails"], _run["accessions"] = 0, set()
            return
        if reason not in OUTAGE_REASONS:
            return
        _run["fails"] += 1
        _run["accessions"].add(accession)
        if _run["fails"] < TRAFFIC_FAILS or len(_run["accessions"]) < TRAFFIC_ACCESSIONS:
            return
        _run["fails"], _run["accessions"] = 0, set()
    path = _path()
    try:
        state = _read(path) or {}
        if state.get("status") in ("degraded", "down"):
            return
        now = time.time()
        marked = {"status": "degraded", "reason": reason, "checked_at": 0, "since": now,
                  "fails": int(state.get("fails") or 0)}
        _log_change(state, marked)
        _write(path, marked)
    except OSError:
        pass
