"""Health check route: reports what the search API can actually serve."""
from __future__ import annotations

import json
import sqlite3

from fastapi import APIRouter
from fastapi.responses import JSONResponse

from helpers.presence import (
    LOCI_FILE,
    open_request_connections,
    presence_enabled,
    presence_reader,
)
from settings import presence_dir

router = APIRouter()

# Written by the daily sync (gene_corpus/sync.py) next to the ``current`` link.
SYNC_STATUS_FILE = "sync_status.json"
_SYNC_KEYS = ("started_at", "finished_at", "outcome", "failed_step", "data_version")


def _build_dates(conn: sqlite3.Connection) -> dict:
    """When the published index was built, and when the Annotrieve catalogue it mirrors was read."""
    rows = dict(conn.execute(
        "SELECT key, value FROM meta WHERE key IN ('built_at', 'catalogue_loaded_at')"
    ).fetchall())
    out = {}
    if rows.get("built_at"):
        out["built_at"] = rows["built_at"]
    if rows.get("catalogue_loaded_at"):
        out["catalogue_date"] = rows["catalogue_loaded_at"]
    return out


def _last_sync() -> dict | None:
    """The latest sync's outcome, or None when no sync has run (or its file is unreadable)."""
    root = presence_dir()
    if root is None:
        return None
    path = root / SYNC_STATUS_FILE
    try:
        if path.stat().st_size > 65536:
            return None
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(data, dict):
        return None
    out = {k: data[k] for k in _SYNC_KEYS if data.get(k) is not None}
    # Public: counts only, never the warning or error text (it can hold server paths).
    warnings = data.get("warnings")
    if isinstance(warnings, list) and warnings:
        out["n_warnings"] = len(warnings)
    drop = data.get("large_drop")
    if (isinstance(drop, dict) and isinstance(drop.get("removed"), int)
            and isinstance(drop.get("previous"), int)):
        out["large_drop"] = {"removed": drop["removed"], "previous": drop["previous"]}
    return out


def _corpus_counts(conn: sqlite3.Connection) -> dict | None:
    """How many indexed annotations carry gene names, from the build's ``meta`` table.

    Older builds do not record it; then the key is left out rather than guessed.
    """
    rows = dict(conn.execute(
        "SELECT key, value FROM meta WHERE key IN ('n_annotations', 'n_annotations_with_names')"
    ).fetchall())
    try:
        total = int(rows["n_annotations"])
        named = int(rows["n_annotations_with_names"])
    except (KeyError, TypeError, ValueError):
        return None
    if total <= 0 or named < 0 or named > total:
        return None
    return {"n_annotations": total, "n_annotations_with_names": named}


def _check_presence() -> dict:
    """Open the published index, run a test lookup, and check loci.sqlite matches it."""
    out: dict = {}
    reader = presence_reader()  # 503 HTTPException when nothing is published
    out["data_version"] = reader.data_version
    out["index"] = "ram" if reader.db_path != reader.path else "disk"
    row = reader.conn.execute("SELECT name FROM name_dict LIMIT 1").fetchone()
    out["lookup"] = "ok" if row is not None else "empty"
    corpus = _corpus_counts(reader.conn)
    if corpus is not None:
        out["corpus"] = corpus
    out.update(_build_dates(reader.conn))
    sync = _last_sync()
    if sync is not None:
        out["sync"] = sync
    if not (reader.path.parent / LOCI_FILE).is_file():
        out["loci"] = "unpublished"
        return out
    pres, loci, _ = open_request_connections()  # 503 on version mismatch
    try:
        loci.execute("SELECT 1 FROM sqlite_master LIMIT 1").fetchone()
        out["loci"] = "ok"
    finally:
        pres.close()
        loci.close()
    return out


@router.get("/health", include_in_schema=False)
def health():
    if not presence_enabled():
        return {"status": "ok"}
    try:
        checks = _check_presence()
    except Exception as exc:  # any failure means "do not send traffic here"
        detail = getattr(exc, "detail", None)
        reason = (detail.get("code") if isinstance(detail, dict) else None) or type(exc).__name__
        return JSONResponse(status_code=503, content={"status": "unavailable", "reason": reason})
    status = "ok" if checks["lookup"] == "ok" else "degraded"
    return {"status": status, **checks}
