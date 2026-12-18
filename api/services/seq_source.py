"""Open the index connections for a /sequences request and produce its genes."""
from __future__ import annotations

import sqlite3
import time
from collections.abc import Iterator
from dataclasses import dataclass
from typing import TYPE_CHECKING

from helpers.cursor import QueryError
from helpers.presence import (
    open_ref_connection,
    open_request_connections,
    presence_enabled,
    presence_reader,
)
from services.seq_genes import build_loci_query, id_genes, query_genes, ref_genes
from services.seq_request import SeqRequest
from services.seq_resolve import SeqError
from services.terms import term_echo

if TYPE_CHECKING:        # the export module needs the NCBI client; keep it out of read-only tools
    from services.seq_export import Item


def _convert(exc: Exception) -> SeqError:
    """The helpers raise FastAPI HTTPExceptions; services stay framework-free."""
    detail = getattr(exc, "detail", None)
    code = detail.get("code", "index_unavailable") if isinstance(detail, dict) else "index_unavailable"
    message = detail.get("message", str(exc)) if isinstance(detail, dict) else str(exc)
    return SeqError(code, message, status=getattr(exc, "status_code", 503))


@dataclass
class Counted:
    n_genes: int
    complete: bool           # False when counting stopped at the cap
    bp_upper_bound: int | None     # None: not counted (ids mode: out of time, over the cap or skipped)
    n_annotations: int | None = None


class Source:
    """Connections + gene stream of one request. Always call :meth:`close`."""

    def __init__(self, req: SeqRequest) -> None:
        if not presence_enabled():
            raise SeqError("sequences_unavailable", "The presence/loci index is not enabled",
                           status=503)
        self.req = req
        self.pres = self.loci = self.ref = None
        try:
            self.reader = presence_reader()
            self.pres, self.loci, self.data_version = open_request_connections()
            self.catalogue_date = self._catalogue_date()
            self.q = None
            if req.query is not None:
                try:
                    self.q = build_loci_query(self.pres, self.reader, self.data_version, req)
                except QueryError:
                    raise
            elif req.ids is None:
                self.ref = open_ref_connection()
        except SeqError:
            self.close()
            raise
        except QueryError:
            self.close()
            raise
        except Exception as exc:                          # HTTPException from the helpers
            self.close()
            raise _convert(exc) from exc

    def _catalogue_date(self) -> str | None:
        """When the Annotrieve report this index mirrors was read (for the report's header)."""
        try:
            row = self.pres.execute(
                "SELECT value FROM meta WHERE key = 'catalogue_loaded_at'").fetchone()
        except sqlite3.Error:
            return None
        return row[0] if row else None

    def close(self) -> None:
        for conn in (self.pres, self.loci, self.ref):
            if isinstance(conn, sqlite3.Connection):
                conn.close()
        self.pres = self.loci = self.ref = None

    def terms(self) -> list[dict]:
        if self.q is None:
            return []
        return [term_echo(t) for t in self.q.terms]

    def items(self) -> "Iterator[Item]":
        if self.q is not None:
            for gene in query_genes(self.pres, self.loci, self.reader, self.q):
                yield gene.locus_ref, gene, ""
        elif self.req.ids is not None:
            yield from id_genes(self.pres, self.reader, self.req.ids)
        else:
            for entry, gene, reason in ref_genes(self.pres, self.loci, self.ref, self.reader,
                                                 self.req.loci):
                yield entry.locus_ref, gene, reason

    def count(self, cap: int, *, with_bp: bool = True, budget_s: float | None = None) -> Counted:
        """Count genes up to ``cap`` (+1 to detect overflow); cheap compared with the export.

        ``ids`` mode gives exactly one item per named id (the ids are de-duplicated), so the count
        is read from the request and no gene shard is opened; only the base-pair bound needs the
        shards, and that is read when ``with_bp`` is set, within ``budget_s`` (else it is None).
        """
        if self.req.ids is not None:
            n = min(sum(len(values) for _aid, values in self.req.ids), cap + 1)
            bp = self._ids_bp(budget_s) if with_bp and n <= cap else None
            return Counted(n, n <= cap, bp)
        n = bp = 0
        for _ref, gene, _reason in self.items():
            n += 1
            if gene is not None:
                bp += max(0, gene.end - gene.start + 1)
            if n > cap:
                return Counted(n, False, bp)
        return Counted(n, True, bp)

    def _ids_bp(self, budget_s: float | None) -> int | None:
        deadline = None if budget_s is None else time.monotonic() + budget_s
        bp = 0
        for _ref, gene, _reason in self.items():
            if gene is not None:
                bp += max(0, gene.end - gene.start + 1)
            if deadline is not None and time.monotonic() > deadline:
                return None
        return bp
