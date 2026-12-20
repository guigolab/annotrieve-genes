"""Gene-name prefix discovery (``/names``)."""
from __future__ import annotations

from fastapi import APIRouter, Depends, Query, Request

from helpers.concurrency import names_slot
from helpers.cursor import QueryError
from helpers.errors import http_for_query_error
from helpers.pagination import NAMES_PAGE_DEFAULT, NAMES_PAGE_MAX
from helpers.strict import reject_unknown_params
from helpers.presence import presence_reader
from services.presence_hits import list_names_by_prefix_presence

router = APIRouter()



_GET_PARAMS = ("prefix", "include_taxids", "exclude_taxids", "alias", "sources", "limit", "offset")


@router.get("/names", summary="Expand a prefix into gene names", dependencies=[Depends(names_slot)],
            responses={503: {"description": "names_busy: too many /names requests at once (Retry-After)"}})
def get_names(
    request: Request,
    prefix: str = Query(
        ...,
        description=(
            "Gene-name prefix stem (symbol∪alias); no wildcard character; "
            "at least 3 characters"
        ),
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
            "off | suggest | include. n_annotations counts symbol annotations; "
            "n_alias_extra counts annotations reachable only through an alias. "
            "Only applies when the presence index is enabled (PRESENCE_DIR)."
        ),
    ),
    sources: str | None = Query(
        None, description="Comma-separated Ensembl, GenBank, RefSeq; counts only those annotations"),
    limit: int = Query(NAMES_PAGE_DEFAULT, ge=1, le=NAMES_PAGE_MAX,
                       description="Names per page (most annotations first)"),
    offset: int = Query(0, ge=0, description="Names to skip; `next_offset` in the answer is the next page"),
):
    """
    Expands a prefix (for example `hox`, without `*`, at least 3 characters) into the gene names
    that start with it, grouped by kind (`exact`, `numbered`, `homeolog`, `pseudogene`, `predicted`,
    `other`). Each name comes with the number of annotations that carry it in the scope you set.

    The answer is one page of names, most annotations first. `total` is the number of names;
    follow `next_offset` (use it as `offset`) until it is `null`. Use the names you pick with
    `GET /hits`.
    """
    reject_unknown_params(request, _GET_PARAMS)
    try:
        return list_names_by_prefix_presence(
            presence_reader(), prefix, include_taxids=include_taxids,
            exclude_taxids=exclude_taxids, alias=alias, sources=sources, limit=limit, offset=offset)
    except QueryError as exc:
        raise http_for_query_error(exc) from exc
