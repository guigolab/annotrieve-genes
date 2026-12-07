"""A stand-in build step for the sync tests: starts a pool worker, then waits to be stopped.

``python -m gene_corpus.tests._slow_step <dir>`` writes ``<dir>/worker.pid`` and
``<dir>/ready``; on KeyboardInterrupt (SIGINT) it writes ``<dir>/cleaned`` and exits 130.
"""
from __future__ import annotations

import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path


def _sleep_forever(_):
    (Path(sys.argv[1]) / "worker.pid").write_text(str(os.getpid()))
    while True:
        time.sleep(1)


def main() -> int:
    out = Path(sys.argv[1])
    ex = ProcessPoolExecutor(max_workers=1)
    ex.submit(_sleep_forever, 0)
    try:
        while not (out / "worker.pid").exists():
            time.sleep(0.05)
        (out / "ready").write_text("1")
        while True:
            time.sleep(0.1)
    except KeyboardInterrupt:
        (out / "cleaned").write_text("1")
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
