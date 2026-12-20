"""Per-annotation gene and xref routes (shard-backed)."""
from __future__ import annotations

from fastapi import APIRouter, Depends, HTTPException, Path, Query

from helpers.concurrency import annotations_slot
from helpers.cursor import QueryError
from helpers.deps import annotation_shard
from helpers.errors import error_detail, http_error, http_for_query_error
from helpers.match import MATCH_ANY
from helpers.pagination import (
    DEFAULT_LIMIT,
    MAX_LIMIT,
    MAX_OFFSET,
    resolve_offset,
)

from services.annotations import (
    get_gene,
    list_annotation_genes,
    list_annotation_namespaces,
    list_feature_types,
    list_gene_xrefs,
    list_namespace_accessions,
    resolve_path_namespace,
)

router = APIRouter(dependencies=[Depends(annotations_slot)])

_MATCH_DESC = "any (union over terms, default) or all (intersection over terms)"


_LOCAL_ID_DESC = "Gene number inside the annotation (the `local_id` of a gene card, or the part of a `locus_ref` after the last `:`)."


def _locus_ref():
    return Path(..., description="Gene reference in the form `annotation_id:local_id`, as returned by `GET /loci`.")


def _ann_id():
    return Path(..., description="Annotation identifier, as returned by `GET /hits` and `GET /loci`.")


def _one_prefix(q: str | None, prefix: str | None) -> str | None:
    """``q`` and ``prefix`` are the same filter; giving both with different values is an error."""
    if q and prefix and q != prefix:
        raise QueryError("q and prefix are the same filter: give one", code="invalid_combination",
                         q=q, prefix=prefix)
    return prefix or q


@router.get("/annotations/{annotation_id}/namespaces",
            summary="List the databases a gene's identifiers come from in one annotation")
def get_annotation_namespaces(annotation_id: str = _ann_id()):
    """Lists the databases (namespaces) that the identifiers of this annotation's genes come from,
    with the number of distinct accessions of each. The list is never paged. Use one of them in
    `GET /annotations/{annotation_id}/namespaces/{namespace}/accessions` to browse it. `symbol` and
    `alias` are not databases: they are the two kinds of gene name that `GET /hits` searches.
    """
    conn = annotation_shard(annotation_id)
    try:
        return list_annotation_namespaces(conn, annotation_id)
    finally:
        conn.close()


@router.get(
    "/annotations/{annotation_id}/namespaces/{namespace:path}/accessions",
    summary="List the accessions of one database in one annotation",
)
def get_annotation_namespace_accessions(
    annotation_id: str = _ann_id(),
    namespace: str = Path(
        ...,
        description=(
            "The `slug` from the namespaces list (imgt-gene-db), the stored name (imgt/gene-db, "
            "literal or percent-encoded %2F) or a public short prefix (swiss-prot)."
        ),
    ),
    q: str | None = Query(
        None,
        description=(
            "Optional accession prefix (min 3 characters when set); "
            "omit to browse all. Alias of `prefix`."
        ),
    ),
    prefix: str | None = Query(
        None, description="Optional accession prefix (min 3 characters); same as `q`"),
    limit: int = Query(DEFAULT_LIMIT, ge=1, le=MAX_LIMIT, description="Maximum number of results per page (default 100, at most 200)."),
    offset: int = Query(0, ge=0, le=MAX_OFFSET, description="Number of results to skip (at most 10,000); use `cursor` to go deeper."),
    cursor: str | None = Query(
        None, description="`next_cursor` of the previous page; use it instead of `offset`"),
):
    """Lists the accessions of one database (namespace) in this annotation, one page at a time.
    Filter by prefix with `q` or `prefix`. Follow `next_cursor` for the next page."""
    try:
        q = _one_prefix(q, prefix)
        offset = resolve_offset(cursor, offset)
    except QueryError as exc:
        raise http_for_query_error(exc) from exc
    stored_ns = resolve_path_namespace(namespace)
    if stored_ns is None:
        raise http_error(
            404,
            "namespace_not_found",
            f"Namespace {namespace!r} not found in {annotation_id}",
        )
    conn = annotation_shard(annotation_id)
    try:
        try:
            page = list_namespace_accessions(
                conn,
                annotation_id,
                stored_ns,
                q=q,
                limit=limit,
                offset=offset,
            )
        except QueryError as exc:
            raise http_for_query_error(exc) from exc
        except ValueError as exc:
            raise HTTPException(
                status_code=422,
                detail=error_detail("invalid_offset", str(exc)),
            ) from exc
    finally:
        conn.close()
    if page is None:
        raise http_error(
            404,
            "namespace_not_found",
            f"Namespace {stored_ns!r} not found in {annotation_id}",
        )
    return page


@router.get("/annotations/{annotation_id}/genes", summary="List the genes of one annotation")
def get_annotation_genes(
    annotation_id: str = _ann_id(),
    names: str | None = Query(
        None,
        description=(
            "Comma-separated exact gene names (symbol∪alias). "
            "Wildcards are not supported. Mutually exclusive with curies."
        ),
    ),
    curies: str | None = Query(
        None,
        description=(
            "Comma-separated CURIEs (ns:accession) for exact xref resolve. "
            "Mutually exclusive with names."
        ),
    ),
    prefix: str | None = Query(
        None,
        description=(
            "One casefolded stem, no `*`, at least 3 characters: genes with a symbol or alias "
            "starting with it. Mutually exclusive with names and curies."
        ),
    ),
    match: str = Query(MATCH_ANY, description=_MATCH_DESC),
    feature_type: str | None = Query(
        None,
        description=(
            "Comma-separated feature types to keep, such as `gene,pseudogene`; the annotation's "
            "types are listed at `/annotations/{id}/feature-types`. Rows of other types "
            "(alignment records like `cDNA_match`, for one) are left out of the list and its total."
        ),
    ),
    limit: int = Query(DEFAULT_LIMIT, ge=1, le=MAX_LIMIT, description="Maximum number of results per page (default 100, at most 200)."),
    offset: int = Query(0, ge=0, le=MAX_OFFSET, description="Number of results to skip (at most 10,000); use `cursor` to go deeper."),
    cursor: str | None = Query(
        None, description="`next_cursor` of the previous page; use it instead of `offset`"),
):
    """Lists the genes of one annotation as gene cards, one page at a time. Without a filter it
    lists them all; filter with one of `names` (exact gene names), `curies` (cross-references such as
    `namespace:accession`) or `prefix`. Follow `next_cursor` for the next page."""
    try:
        offset = resolve_offset(cursor, offset)
    except QueryError as exc:
        raise http_for_query_error(exc) from exc
    conn = annotation_shard(annotation_id)
    try:
        try:
            return list_annotation_genes(
                conn,
                annotation_id,
                names=names,
                curies=curies,
                prefix=prefix,
                match=match,
                feature_type=feature_type,
                limit=limit,
                offset=offset,
            )
        except QueryError as exc:
            raise http_for_query_error(exc) from exc
        except ValueError as exc:
            raise HTTPException(
                status_code=422,
                detail=error_detail("invalid_offset", str(exc)),
            ) from exc
    finally:
        conn.close()


@router.get("/annotations/{annotation_id}/feature-types",
            summary="List the feature types of one annotation's genes")
def get_annotation_feature_types(annotation_id: str = _ann_id()):
    """Lists the feature types in this annotation's gene list, with the number of rows of each. Use
    it to see what `GET /annotations/{annotation_id}/genes` holds beyond genes (alignment records
    such as `cDNA_match`), and pass the ones you want as `feature_type`. The list is never paged.
    """
    conn = annotation_shard(annotation_id)
    try:
        return list_feature_types(conn, annotation_id)
    finally:
        conn.close()


@router.get("/annotations/{annotation_id}/genes/{local_id}/xrefs",
            summary="List the cross-references of one gene of an annotation")
def get_annotation_gene_xrefs(
    annotation_id: str = _ann_id(),
    local_id: int = Path(..., ge=0, le=2**63 - 1, description=_LOCAL_ID_DESC),
    limit: int = Query(DEFAULT_LIMIT, ge=1, le=MAX_LIMIT, description="Maximum number of results per page (default 100, at most 200)."),
    offset: int = Query(0, ge=0, le=MAX_OFFSET, description="Number of results to skip (at most 10,000); use `cursor` to go deeper."),
    cursor: str | None = Query(
        None, description="`next_cursor` of the previous page; use it instead of `offset`"),
    namespace: str | None = Query(
        None,
        description=(
            "Only this namespace: the `slug` from the namespaces list, the stored name or a public "
            "short prefix. `namespaces` in the answer still covers the whole gene."
        ),
    ),
    level: int | None = Query(
        None, ge=0, le=2, description="Only xrefs found at this level: 0 gene, 1 transcript, 2 CDS."),
):
    """Lists the cross-references (xrefs) of one gene of this annotation, one page at a time, with a
    summary per database (namespace). Same as `GET /genes/{locus_ref}/xrefs`, with the annotation and
    the gene in the path."""
    try:
        offset = resolve_offset(cursor, offset)
    except QueryError as exc:
        raise http_for_query_error(exc) from exc
    stored_ns = None
    if namespace is not None:
        stored_ns = resolve_path_namespace(namespace)
        if stored_ns is None:
            raise http_error(404, "namespace_not_found", f"Namespace {namespace!r} not found")
    conn = annotation_shard(annotation_id)
    try:
        try:
            page = list_gene_xrefs(
                conn,
                annotation_id,
                local_id,
                limit=limit,
                offset=offset,
                namespace=stored_ns,
                level=level,
            )
        except ValueError as exc:
            raise HTTPException(
                status_code=422,
                detail=error_detail("invalid_offset", str(exc)),
            ) from exc
    finally:
        conn.close()
    if page is None:
        raise http_error(
            404,
            "gene_not_found",
            f"Gene local_id {local_id} not found in {annotation_id}",
        )
    return page


@router.get("/annotations/{annotation_id}/genes/{local_id}", summary="Get one gene of an annotation")
def get_annotation_gene(
    annotation_id: str = _ann_id(),
    local_id: int = Path(..., ge=0, le=2**63 - 1, description=_LOCAL_ID_DESC),
):
    """Returns one gene card from this annotation. Same as `GET /genes/{locus_ref}`, with the
    annotation and the gene in the path."""
    conn = annotation_shard(annotation_id)
    try:
        row = get_gene(conn, local_id, annotation_id)
    finally:
        conn.close()
    if row is None:
        raise http_error(
            404,
            "gene_not_found",
            f"Gene local_id {local_id} not found in {annotation_id}",
        )
    return row


def _split_locus_ref(locus_ref: str) -> tuple[str, int]:
    annotation_id, _, local = locus_ref.rpartition(":")
    if not annotation_id or not (local.isascii() and local.isdigit()) or int(local) > 2**63 - 1:
        raise http_for_query_error(QueryError(
            "locus_ref must look like 'annotation_id:local_id'", code="invalid_locus_ref",
            value=locus_ref))
    return annotation_id, int(local)


@router.get("/genes/{locus_ref}", summary="Get one gene by its locus reference")
def get_gene_by_locus_ref(locus_ref: str = _locus_ref()):
    """Returns one gene card, found by its `locus_ref`. Same as
    `GET /annotations/{annotation_id}/genes/{local_id}`, with the reference in one path segment."""
    annotation_id, local_id = _split_locus_ref(locus_ref)
    return get_annotation_gene(annotation_id, local_id)


@router.get("/genes/{locus_ref}/xrefs", summary="List the cross-references of one gene by its locus reference")
def get_gene_xrefs_by_locus_ref(
    locus_ref: str = _locus_ref(),
    limit: int = Query(DEFAULT_LIMIT, ge=1, le=MAX_LIMIT, description="Maximum number of results per page (default 100, at most 200)."),
    offset: int = Query(0, ge=0, le=MAX_OFFSET, description="Number of results to skip (at most 10,000); use `cursor` to go deeper."),
    cursor: str | None = Query(
        None, description="`next_cursor` of the previous page; use it instead of `offset`"),
    namespace: str | None = Query(None, description="Only this namespace (see the nested route)."),
    level: int | None = Query(None, ge=0, le=2, description="Only this level: 0 gene, 1 transcript, 2 CDS."),
):
    """Lists the cross-references (xrefs) of one gene, found by its `locus_ref`. Same answer as
    `GET /annotations/{annotation_id}/genes/{local_id}/xrefs`."""
    annotation_id, local_id = _split_locus_ref(locus_ref)
    return get_annotation_gene_xrefs(annotation_id, local_id, limit, offset, cursor, namespace, level)
