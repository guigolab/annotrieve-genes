"""Gene-name presence search (``/hits``)."""
from __future__ import annotations

from fastapi import APIRouter, HTTPException, Query, Request
from fastapi.responses import JSONResponse, Response, StreamingResponse
from pydantic import BaseModel, ConfigDict, Field

from helpers.concurrency import BusyError, GuardedBody, acquire_hits_slot, release_hits_slot
from helpers.cursor import QueryError
from helpers.errors import error_detail, http_for_query_error
from helpers.presence import presence_reader
from helpers.pagination import MAX_NAMES_GET, MAX_NAMES_POST
from helpers.strict import reject_unknown_params
from services.hits_formats import stream_hits_tsv
from services.presence_hits import hits_records, render_hits_json

router = APIRouter()

_FORMATS = ("json", "tsv")
_GET_PARAMS = ("names", "include_taxids", "exclude_taxids", "alias", "sources", "min_matched",
               "shape", "format")


class HitsSearchBody(BaseModel):
    """JSON body for ``POST /hits``.

    Cap is enforced in ``parse_name_list`` (casefold-deduped) so GET and POST
    share ``too_many_names`` — do not use list ``max_length`` here.
    """

    model_config = ConfigDict(extra="forbid")

    names: list[str] | None = Field(None, description="exact names or prefixes (seleno*)")
    terms: list[str | dict] | None = Field(
        None, description="terms as strings or objects {q, exclude, categories, split} "
                          "(options apply to prefix terms)")
    include_taxids: list[int] | None = None
    exclude_taxids: list[int] | None = None
    alias: str | None = None
    sources: list[str] | str | None = Field(
        None, description="Ensembl, GenBank and/or RefSeq; omit for all")
    min_matched: int | None = Field(
        None, description="keep annotations that match at least this many terms (symbol hits)")
    shape: str | None = Field(None, description="compact (default) | records")
    format: str | None = Field(None, description="json (default) | tsv (implies records)")


def _busy_response() -> JSONResponse:
    return JSONResponse(
        status_code=503,
        content={
            "detail": error_detail(
                "hits_busy",
                "too many concurrent search requests; retry shortly",
            )
        },
        headers={"Retry-After": "1"},
    )


def _run(*, names, terms=None, include_taxids, exclude_taxids, alias, sources, min_matched, shape, fmt, max_names,
         on_stream_end=None):
    """One search for GET and POST; returns a JSON response or a streaming TSV response.

    ``on_stream_end`` runs once a TSV stream is over (read to the end, failed, or dropped)."""
    fmt = (fmt or "json").strip().lower()
    if fmt not in _FORMATS:
        raise QueryError("format must be json or tsv", code="invalid_format", value=fmt)
    if fmt == "tsv" and shape and shape.strip().lower() != "records":
        raise QueryError("format=tsv is always one row per annotation: use shape=records or omit shape",
                         code="invalid_combination", format=fmt, shape=shape)
    reader = presence_reader()
    args = dict(include_taxids=include_taxids, exclude_taxids=exclude_taxids, alias=alias,
                max_names=max_names, sources=sources, min_matched=min_matched)
    if fmt != "tsv":
        # JSON is joined from pieces written once per data version: little memory, little CPU.
        return Response(render_hits_json(reader, names, terms=terms, shape=shape, **args),
                        media_type="application/json")
    head, records = hits_records(reader, names, terms=terms, **args)
    body = stream_hits_tsv(head, records)
    if on_stream_end is not None:
        body = GuardedBody(body, on_stream_end)
    return StreamingResponse(
        body, media_type="text/tab-separated-values; charset=utf-8",
        headers={"X-Data-Version": str(head["data_version"]),
                 "Content-Disposition": 'attachment; filename="annotrieve-hits.tsv"'})


def _gated(**kwargs):
    """Run one search holding a /hits slot; a TSV answer keeps it until its stream ends."""
    try:
        acquire_hits_slot()
    except BusyError:
        return _busy_response()
    handed_off = False
    try:
        # A TSV search result stays in memory while the client reads: it stays in flight.
        resp = _run(on_stream_end=release_hits_slot, **kwargs)
        handed_off = isinstance(resp, StreamingResponse)
        return resp
    except QueryError as exc:
        raise http_for_query_error(exc) from exc
    finally:
        if not handed_off:
            release_hits_slot()


@router.get("/hits", summary="Find annotations that contain gene names")
def get_hits(
    request: Request,
    names: str = Query(
        ...,
        description=(
            "Comma-separated gene names, each matched by symbol or synonym; a trailing `*` makes a "
            "prefix term (`seleno*`, at least 3 characters, expanded by the server and echoed in `terms`)."
        ),
        examples=["TP53,BRCA1"],
    ),
    include_taxids: str | None = Query(
        None,
        description="Comma-separated NCBI taxids to include (lineage OR)",
    ),
    exclude_taxids: str | None = Query(
        None,
        description="Comma-separated NCBI taxids to exclude (lineage)",
    ),
    alias: str = Query(
        "suggest",
        description=(
            "off | suggest | include. suggest (default) counts symbol hits as matches and "
            "lists alias-only annotations as `alias_only`; include restores the union. "
            "Only applies when the presence index is enabled (PRESENCE_DIR)."
        ),
    ),
    sources: str | None = Query(
        None, description="Comma-separated Ensembl, GenBank, RefSeq; omit for all"),
    min_matched: int | None = Query(
        None, ge=1, description="Keep annotations that match at least this many terms"),
    shape: str | None = Query(
        None, description="compact (default for json: positional fields/rows) | records (one "
                          "object per annotation; always used by format=tsv)"),
    format: str = Query(
        "json", description="json | tsv (a table with # provenance lines; implies records)"),
):
    """
    Returns the annotations that contain the gene names you give. A name matches a gene by its
    symbol or its synonyms (aliases). A trailing `*` makes a prefix term such as `hox*`: the server
    expands it into names (at most 5,000 per prefix) and `terms` echoes the result, with `n_names`
    (how many names it expanded to) and `truncated` (true when only the first 200 are listed).
    `GET /names` lists all of them, in pages.

    With `shape=compact` (default) the answer is a table: `terms` lists the names as the server
    resolved them, `fields` names the columns and `rows` has one array per annotation, with the
    indexes of the matched terms. With `shape=records` it is a list of objects (`results`) with
    `n_matched`, `n_terms`, `missing` and `download_url`. Both carry `facets`, the number of
    annotations per source before the `sources` filter is applied.

    Each annotation also says whether its assembly is the species' reference genome (NCBI
    `refseq_category` is "reference genome"): the last field, `is_reference_genome`, is `true` or
    `false`, and `null` while the index was built before the field existed.

    The answer is never paged: it lists every matching annotation, at most one row each (about
    18,000 rows or 9 MB in the worst case).
    """
    reject_unknown_params(request, _GET_PARAMS)
    return _gated(names=names, include_taxids=include_taxids, exclude_taxids=exclude_taxids,
                  alias=alias, sources=sources, min_matched=min_matched, shape=shape,
                  fmt=format, max_names=MAX_NAMES_GET)


@router.post("/hits", summary="Find annotations that contain gene names (POST)")
def post_hits(body: HitsSearchBody):
    """Same as `GET /hits`, with the gene names and filters in a JSON body instead of the query
    string. Use it when the list is longer than about 200 names, which would make the URL too long."""
    return _gated(names=body.names, terms=body.terms, include_taxids=body.include_taxids,
                  exclude_taxids=body.exclude_taxids, alias=body.alias, sources=body.sources,
                  min_matched=body.min_matched, shape=body.shape, fmt=body.format,
                  max_names=MAX_NAMES_POST)
