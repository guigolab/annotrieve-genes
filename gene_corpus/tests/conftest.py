"""Shared test setup for gene_corpus."""
from __future__ import annotations

import os
import sqlite3
import tempfile

import pytest


@pytest.fixture(autouse=True)
def _restore_scratch_settings():
    """Commands point TMPDIR, SQLITE_TMPDIR and SQLite's temp directory at their work dir
    (``gene_corpus.scratch``); put them back so one test's directory never leaks into the next."""
    saved = {k: os.environ.get(k) for k in ("TMPDIR", "SQLITE_TMPDIR")}
    saved_tempdir = tempfile.tempdir
    yield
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
