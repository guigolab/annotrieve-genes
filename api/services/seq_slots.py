"""What the running downloads share, so that several at once need no more memory than one did.

GFF resolving: ``SEQUENCES_RESOLVE_WORKERS`` open tabix indexes for all downloads together. A
download borrows one for the genes of a batch and gives it back; the file stays open for whoever
borrows it next, and all are closed when no download is running.

gffread: ``SEQUENCES_GFFREAD_WORKERS`` children at once for all downloads together.
"""
from __future__ import annotations

import threading
import time
from collections.abc import Iterator
from contextlib import contextmanager

from helpers.tabix_fetch import TabixCache
from settings import settings


class _Pool:
    def __init__(self) -> None:
        self._cond = threading.Condition()
        self._users = 0
        self._idle: list[tuple[object, TabixCache]] = []      # (who used it last, open files)
        self._indexes = 0
        self._gffread: threading.BoundedSemaphore | None = None

    @contextmanager
    def running(self) -> Iterator[None]:
        """Held by each download while it runs."""
        with self._cond:
            if self._users == 0:                      # sizes are read when the first one starts
                self._indexes = max(1, int(settings.SEQUENCES_RESOLVE_WORKERS))
                self._idle = [(None, TabixCache(max_handles=1, trim_on_evict=False))
                              for _ in range(self._indexes)]
                self._gffread = threading.BoundedSemaphore(
                    max(1, int(settings.SEQUENCES_GFFREAD_WORKERS)))
            self._users += 1
        try:
            yield
        finally:
            with self._cond:
                self._users -= 1
                if self._users == 0:
                    for _who, cache in self._idle:
                        cache.close()

    @contextmanager
    def index(self, who: object, deadline: float | None = None) -> Iterator[TabixCache]:
        """One of the shared open-index places; ``who`` gets back its own when it is free.
        ``deadline`` (``time.monotonic``): raise ``TimeoutError`` if none is free by then."""
        with self._cond:
            while not self._idle:
                if deadline is None:
                    self._cond.wait()
                    continue
                left = deadline - time.monotonic()
                if left <= 0:
                    raise TimeoutError("no open-index place came free in time")
                self._cond.wait(left)
            at = next((i for i, (last, _c) in enumerate(self._idle) if last == who), 0)
            _last, cache = self._idle.pop(at)
        try:
            yield cache
        finally:
            with self._cond:
                self._idle.append((who, cache))
                self._cond.notify()

    @contextmanager
    def gffread(self, timeout_s: float) -> Iterator[bool]:
        """A place for one gffread child; yields False when none came free in time."""
        gate = self._gffread
        got = gate.acquire(timeout=max(0.0, timeout_s))
        try:
            yield got
        finally:
            if got:
                gate.release()


pool = _Pool()
