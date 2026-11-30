"""
Scratch files on the NFS work area, never on the host's small local disk.

SQLite writes its temporary files (sorts that do not fit the page cache, temp tables,
automatic indexes) to ``SQLITE_TMPDIR`` / ``TMPDIR``, else ``/var/tmp`` or ``/tmp``; Python's
``tempfile`` uses ``TMPDIR``, else ``/tmp``. SQLite reads those variables only once, when
the library starts, so setting them inside a running process changes nothing for it.

``use_scratch_dir(path)`` therefore does three things, as early as possible in a command:

* sets ``TMPDIR`` and ``SQLITE_TMPDIR`` (child processes start with them),
* sets ``tempfile.tempdir`` (this process's Python temp files),
* sets SQLite's process-wide ``temp_store_directory`` (this process's SQLite, already
  started). That pragma is deprecated and may be compiled out; then a warning is printed
  and only the first two hold, so the scheduled sync also exports the variables before
  Python starts (the compose service sets TMPDIR and SQLITE_TMPDIR).
"""
from __future__ import annotations

import os
import sqlite3
import sys
import tempfile
from pathlib import Path


def default_scratch(work_dir: Path) -> Path:
    """The scratch directory of a corpus: ``<work-dir>/serve/tmp`` (where builds already put runs)."""
    return Path(work_dir) / "serve" / "tmp"


def use_scratch_dir(path: Path) -> Path:
    """Send this process's and its children's temporary files to ``path``; return it absolute."""
    path = Path(os.path.abspath(path))
    path.mkdir(parents=True, exist_ok=True)
    os.environ["TMPDIR"] = os.environ["SQLITE_TMPDIR"] = str(path)
    tempfile.tempdir = str(path)
    conn = sqlite3.connect(":memory:")
    try:
        quoted = str(path).replace("'", "''")
        conn.execute(f"PRAGMA temp_store_directory = '{quoted}'")
        got = conn.execute("PRAGMA temp_store_directory").fetchone()
    except sqlite3.Error:
        got = None
    finally:
        conn.close()
    if not got or got[0] != str(path):
        print(f"warning: this SQLite ignores temp_store_directory; its temporary files follow "
              f"SQLITE_TMPDIR only if it was set before Python started (wanted {path})",
              file=sys.stderr, flush=True)
    return path
