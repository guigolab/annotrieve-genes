"""
One writer at a time on the work area: the scheduled sync and the manual commands that change it
(``serve_build`` catalogue/sidecars/build/loci/loci-ref/publish, ``harvest``,
``tools/free_disk.py --apply``) share an exclusive lock on a local file (flock is unreliable on
NFS). A manual command refuses at once with exit 75 while a sync runs, or waits with ``--wait``.

The holder exports ``HELD_ENV``, so the steps a sync runs as child processes do not lock again.
``ANNOTRIEVE_XREFS_LOCK_FILE`` changes the default lock file (tests).

    python -m gene_corpus.lock --check   # exit 0: free, 75: held
    python -m gene_corpus.lock --hold [--wait]   # take it, print "held", keep it until stdin ends
                                                 # (tools/free_disk.py --apply from the host)
"""
from __future__ import annotations

import argparse
import fcntl
import os
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

DEFAULT_LOCK_FILE = Path(os.environ.get("ANNOTRIEVE_XREFS_LOCK_FILE")
                         or "/tmp/annotrieve-xrefs-sync.lock")
EXIT_BUSY = 75
HELD_ENV = "ANNOTRIEVE_XREFS_LOCK_HELD"


class Busy(Exception):
    """The lock is held by another process (a sync, or a manual command)."""


def _log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


@contextmanager
def work_lock(path: Path = DEFAULT_LOCK_FILE, *, wait: bool = False) -> Iterator[None]:
    """Hold the lock for the block. Raises ``Busy`` when it is taken, unless ``wait``."""
    path = Path(path)
    if os.environ.get(HELD_ENV):                       # a step of the process holding it
        yield
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a") as fh:
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            if not wait:
                raise Busy(f"a sync is running (lock {path}); try again later, or add --wait") \
                    from None
            _log(f"a sync is running (lock {path}): waiting for it to finish")
            fcntl.flock(fh, fcntl.LOCK_EX)
            _log("lock taken")
        before = os.environ.get(HELD_ENV)
        os.environ[HELD_ENV] = str(path)
        try:
            yield
        finally:
            if before is None:
                os.environ.pop(HELD_ENV, None)
            else:
                os.environ[HELD_ENV] = before


def is_held(path: Path = DEFAULT_LOCK_FILE) -> bool:
    """True when another process holds the lock now."""
    try:
        with work_lock(path):
            return False
    except Busy:
        return True


def add_lock_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--wait", action="store_true",
                   help="while a sync runs, wait for it instead of exiting 75")
    p.add_argument("--lock-file", type=Path, default=DEFAULT_LOCK_FILE,
                   help=f"the sync's lock (local disk; default {DEFAULT_LOCK_FILE})")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="gene_corpus.lock", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    what = ap.add_mutually_exclusive_group(required=True)
    what.add_argument("--check", action="store_true",
                      help="exit 0 when the lock is free, 75 when it is held")
    what.add_argument("--hold", action="store_true",
                      help='take the lock, print "held", and keep it until stdin is closed '
                           "(exit 75 when it is held, unless --wait)")
    ap.add_argument("--wait", action="store_true", help="with --hold: wait for the lock")
    ap.add_argument("--lock-file", type=Path, default=DEFAULT_LOCK_FILE)
    args = ap.parse_args(argv)
    if args.check:
        return EXIT_BUSY if is_held(args.lock_file) else 0
    try:
        with work_lock(args.lock_file, wait=args.wait):
            print("held", flush=True)
            sys.stdin.read()                           # until the caller closes it (or dies)
    except Busy as exc:
        _log(str(exc))
        return EXIT_BUSY
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
