"""Annotrieve-genes FastAPI application."""
from __future__ import annotations

import logging
import os
import sqlite3
from contextlib import asynccontextmanager

from fastapi import FastAPI, Request
from fastapi.exceptions import RequestValidationError
from fastapi.middleware.cors import CORSMiddleware
from fastapi.openapi.docs import get_redoc_html, get_swagger_ui_html
from fastapi.responses import HTMLResponse, JSONResponse

from helpers.errors import error_detail
from helpers.http_cache import DataVersionCache
from helpers.logging_config import configure_logging
from helpers.ncbi_eutils import close_ncbi_client
from routers import api_router
from settings import settings

_LOG = logging.getLogger(__name__)
_TRANSIENT_SQLITE = ("disk i/o error", "unable to open database file", "database is locked")

# Before create_app / worker serve: INFO must reach stderr for ``docker logs``.
configure_logging()


def _stop_downloads_on_signal() -> None:
    """Start stopping the downloads as soon as the worker is told to stop.

    The server finishes its open responses before the lifespan shutdown runs, which can take longer
    than the time the worker is given; the downloads use that time to step aside instead.
    """
    import signal
    import threading
    if threading.current_thread() is not threading.main_thread():
        return
    from services.seq_runner import request_stop
    for sig in (signal.SIGTERM, signal.SIGINT):        # SIGQUIT is the quick stop: no grace
        prev = signal.getsignal(sig)
        if getattr(prev, "_stops_downloads", False):
            continue

        def handler(signum, frame, prev=prev):
            request_stop()
            if callable(prev):
                prev(signum, frame)
            elif prev == signal.SIG_DFL:
                signal.signal(signum, signal.SIG_DFL)
                signal.raise_signal(signum)

        handler._stops_downloads = True
        signal.signal(sig, handler)


@asynccontextmanager
async def lifespan(_app: FastAPI):
    # Re-run after worker boot — gunicorn may have reconfigured logging.
    configure_logging()
    import anyio.to_thread
    anyio.to_thread.current_default_thread_limiter().total_tokens = max(4, settings.THREADPOOL_SIZE)
    # Scratch directory on the network drive (compose sets TMPDIR/SQLITE_TMPDIR there): make sure it exists.
    for var in ("TMPDIR", "SQLITE_TMPDIR"):
        if os.getenv(var):
            try:
                os.makedirs(os.environ[var], exist_ok=True)
            except OSError:
                pass
    # Open the published index now, so its data version is known before the first request.
    from starlette.concurrency import run_in_threadpool
    from helpers.presence import presence_enabled, presence_reader
    if presence_enabled():
        try:
            await run_in_threadpool(presence_reader)
        except Exception:  # not published yet: /health reports it
            pass
    from helpers.presence import start_version_watcher, stop_version_watcher
    if presence_enabled():
        start_version_watcher()      # the HTTP cache's 304s never wait for a request thread
    from services.seq_runner import start_runner, stop_runner
    if settings.SEQUENCES_RESULTS_DIR:
        start_runner()               # this worker's share of the one downloads queue
        _stop_downloads_on_signal()
    yield
    stop_version_watcher()
    if stop_runner():
        close_ncbi_client()
    # else a download thread still uses the shared client: closing it would fail that download
    # instead of letting the next runner queue it again; the process ends anyway.


def _validation_message(errors: list[dict]) -> str:
    """Short human-readable summary from the first validation error."""
    if not errors:
        return "Invalid request"
    first = errors[0]
    loc = ".".join(str(part) for part in first.get("loc", ()))
    msg = first.get("msg") or "Invalid request"
    if loc:
        return f"{msg}: {loc}"
    return msg


def _compact_validation_errors(exc: RequestValidationError) -> list[dict]:
    """Keep loc / type / msg only (JSON-safe, no pydantic ctx objects)."""
    compact: list[dict] = []
    for err in exc.errors():
        compact.append(
            {
                "loc": list(err.get("loc", ())),
                "type": err.get("type"),
                "msg": err.get("msg"),
            }
        )
    return compact


def create_app() -> FastAPI:
    configure_logging()
    app = FastAPI(
        title="Annotrieve Genes API",
        description=(
            "Annotrieve Genes finds genes across the genome annotations in Annotrieve. Give it "
            "gene names (symbols or synonyms) and it tells you which annotations contain them, "
            "where the genes are, how long they are across clades, and gives you their sequences "
            "as FASTA. It also serves per-annotation gene cards and cross-references. It reads the "
            "same GFF3 annotations as the Annotrieve API (base URL https://genome.crg.es/annotrieve/api/v0), is "
            "refreshed every day, and powers the Genes page of the portal. It is public and "
            "read-only, and needs no authentication. FASTA downloads are queued and run a few at a "
            "time; a request that brings its own NCBI API key waits in a separate queue and does "
            "not use the daily quota."
        ),
        openapi_tags=[
            {"name": "search", "description": "Find annotations by gene name: expand a prefix into names, and list the annotations that contain exact names."},
            {"name": "loci", "description": "Gene coordinates: one row per gene, as JSON, TSV or NDJSON."},
            {"name": "distributions", "description": "Gene length per annotation, summarised by clade or as one dot per annotation."},
            {"name": "downloads", "description": "Queued FASTA downloads (CDS, transcript, protein or genomic), the daily quota, whether NCBI is answering, and which transcripts a request would pick."},
            {"name": "genes", "description": "Gene cards and cross-references (xrefs) of one annotation or one gene."},
        ],
        version="1.1.0",
        lifespan=lifespan,
        # The public URL (behind nginx the API lives under this prefix and never sees it).
        servers=[{"url": "https://genome.crg.es/annotrieve-genes/api/v1", "description": "Production server"}],
        # Built-in docs load the schema from "/openapi.json", the host root: replaced below.
        docs_url=None,
        redoc_url=None,
    )

    # The pages load "openapi.json" relative to themselves: right under any prefix and locally.
    @app.get("/docs", include_in_schema=False)
    def swagger_docs() -> HTMLResponse:
        return get_swagger_ui_html(openapi_url="openapi.json", title=f"{app.title} - Swagger UI")

    @app.get("/redoc", include_in_schema=False)
    def redoc_docs() -> HTMLResponse:
        return get_redoc_html(openapi_url="openapi.json", title=f"{app.title} - ReDoc")

    # FastAPI's own `contact=` needs the email-validator package (a warning at every start without it).
    _openapi = app.openapi

    def openapi_with_contact() -> dict:
        schema = _openapi()
        schema["info"].setdefault("contact", {"email": "emilio.righi@crg.eu"})
        return schema

    app.openapi = openapi_with_contact  # type: ignore[method-assign]

    app.add_middleware(DataVersionCache)

    allowed_origins_env = os.getenv("CORS_ALLOWED_ORIGINS", "")
    if allowed_origins_env:
        allowed_origins = [
            origin.strip()
            for origin in allowed_origins_env.split(",")
            if origin.strip()
        ]
    else:
        allowed_origins = ["*"]

    app.add_middleware(
        CORSMiddleware,
        allow_origins=allowed_origins,
        allow_credentials=False,
        allow_methods=["GET", "POST", "DELETE", "OPTIONS", "HEAD"],
        allow_headers=["Content-Type", "Accept", "Cache-Control", "X-NCBI-API-Key"],
        expose_headers=[
            "Content-Length",
            "Content-Type",
            "Cache-Control",
            "Content-Disposition",
            "X-Sequence-Count",
            "X-Skipped-Count",
            "X-Gene-Count",
            "X-Download-Id",
            "X-Data-Version",
            "Location",
            "Retry-After",
        ],
        max_age=86400,
    )

    @app.exception_handler(sqlite3.DatabaseError)
    async def sqlite_error_handler(request: Request, exc: sqlite3.DatabaseError) -> JSONResponse:
        text = str(exc)
        if "interrupted" in text:  # query time budget (services.annotations.open_shard)
            return JSONResponse(
                status_code=503,
                content={"detail": error_detail(
                    "query_too_slow", "the query took too long; narrow it or retry later")},
                headers={"Retry-After": "5"},
            )
        _LOG.error("sqlite error on %s %s: %s", request.method, request.url.path, text, exc_info=exc)
        if any(marker in text.lower() for marker in _TRANSIENT_SQLITE):
            # The index sits on a network drive: a hiccup there is worth a retry, not a bug report.
            return JSONResponse(
                status_code=503,
                content={"detail": error_detail("index_unavailable",
                                                "the index could not be read; retry shortly")},
                headers={"Retry-After": "5"},
            )
        return JSONResponse(
            status_code=500,
            content={"detail": error_detail("internal_error", "Internal Server Error")})

    @app.exception_handler(Exception)
    async def unhandled_error_handler(request: Request, exc: Exception) -> JSONResponse:
        # Answers with the documented error shape; the server error middleware still logs the
        # traceback after this handler has run.
        _LOG.error("unhandled %s on %s %s", type(exc).__name__, request.method, request.url.path)
        return JSONResponse(
            status_code=500,
            content={"detail": error_detail("internal_error", "Internal Server Error")})

    @app.exception_handler(RequestValidationError)
    async def validation_error_handler(
        _request: Request, exc: RequestValidationError
    ) -> JSONResponse:
        errors = _compact_validation_errors(exc)
        return JSONResponse(
            status_code=422,
            content={
                "detail": error_detail(
                    "validation_error",
                    _validation_message(errors),
                    errors=errors,
                )
            },
        )

    app.include_router(api_router)
    return app


app = create_app()
