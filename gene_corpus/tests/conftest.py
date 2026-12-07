"""Shared test setup for gene_corpus."""
from __future__ import annotations

import os
import signal
import sqlite3
import tempfile

import pytest

# The manual build commands take the sync's lock (gene_corpus.lock): a private file per test run,
# never the machine's real /tmp/annotrieve-xrefs-sync.lock.
os.environ.setdefault("ANNOTRIEVE_XREFS_LOCK_FILE",
                      os.path.join(tempfile.mkdtemp(prefix="xrefs-lock-"), "sync.lock"))


@pytest.fixture(autouse=True)
def _restore_scratch_settings():
    """Commands change process-wide state: TMPDIR, SQLITE_TMPDIR and SQLite's temp directory
    (``gene_corpus.scratch``) and, for the sync, the SIGTERM / SIGINT handlers. Put them back so
    one test never leaks into the next."""
    saved = {k: os.environ.get(k) for k in ("TMPDIR", "SQLITE_TMPDIR")}
    saved_tempdir = tempfile.tempdir
    saved_signals = {s: signal.getsignal(s) for s in (signal.SIGTERM, signal.SIGINT)}
    yield
    for s, handler in saved_signals.items():
        signal.signal(s, handler)
    for k, v in saved.items():
        if v is None:
            os.environ.pop(k, None)
        else:
            os.environ[k] = v
    tempfile.tempdir = saved_tempdir
    conn = sqlite3.connect(":memory:")
    try:
        conn.execute("PRAGMA temp_store_directory = ''")
    except sqlite3.Error:
        pass
    finally:
        conn.close()
