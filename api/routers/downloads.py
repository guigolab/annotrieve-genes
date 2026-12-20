"""FASTA downloads (``/downloads``) and transcript choice (``/transcripts``, ``/genes/{ref}/transcripts``).

``POST /downloads`` puts a request in the queue and answers 202 with a link; a runner (one for the
whole container, several downloads at once, see ``seq_runner``) produces a gzipped FASTA and a
report. A caller may bring an NCBI API key (header ``X-NCBI-API-Key``): the download then waits in
the queue of users' keys, spends that key's request budget and does not use the daily quota. The id of
a download is a hash of the normalised request and the data version: an equal request finds the
download that exists instead of making a second one.
"""
from __future__ import annotations

import logging
import os
from collections.abc import Iterator
from typing import Any

from fastapi import APIRouter, Header, HTTPException, Path, Query, Request
from fastapi.responses import FileResponse, JSONResponse, StreamingResponse
from pydantic import BaseModel, ConfigDict, Field

from helpers.client_ip import client_ip, owner_key
from helpers.concurrency import plan_slot
from helpers.cursor import QueryError
from helpers.errors import error_detail, http_for_query_error
from helpers.ncbi_eutils import NcbiError, get_ncbi_client, key_id
from routers.ncbi import current_status
from services import seq_keys
from services.seq_export import PlanCount, count_plan, plan_resolver, run_export
from services.seq_request import SeqRequest, parse_request
from services.seq_resolve import SeqError
from services.seq_results import (
    SERVER,
    USER_KEY,
    Refused,
    active_downloads,
    admission_lock,
    admit,
    check_active,
    recent_entries,
    running_downloads,
    lane_of,
    max_active,
    move_to_own_key,
    enqueue,
    fasta_path,
    mark_downloaded,
    quota_status,
    queue_position,
    read_status,
    remove,
    result_dir,
    valid_id,
)
from services.seq_source import Source
from settings import settings

router = APIRouter()

_ERR = {"description": "Error: `detail` is `{code, message, ...}`."}


def _download_id():
    return Path(..., description="Download identifier, as returned by `POST /downloads`.")
_FASTA_HEADERS = {
    "X-Sequence-Count": {"description": "Sequences in the FASTA", "schema": {"type": "integer"}},
    "X-Skipped-Count": {"description": "Genes skipped (see the report)", "schema": {"type": "integer"}},
    "X-Gene-Count": {"description": "Genes processed", "schema": {"type": "integer"}},
    "X-Download-Id": {"description": "Identifier of this download", "schema": {"type": "string"}},
    "X-Data-Version": {"description": "Index version used", "schema": {"type": "string"}},
}
POST_RESPONSES = {
    200: {"description": "`dry_run=true`: the estimate. Otherwise the finished download already "
                         "stored for an equal request (same body as GET /downloads/{id})."},
    202: {"description": "Queued (or already queued/running for an equal request). "
                         "`Location` is the status URL; poll it with `Retry-After`."},
    404: {**_ERR, "description": "`no_genes_matched`, or a pinned/unknown locus or ID (loci and ids "
                                 "modes, on_error=fail)"},
    413: {**_ERR, "description": "`too_many_genes` or `too_many_sequences` (over the limit of one download)"},
    422: {**_ERR, "description": "Invalid request (`validation_error`, `exactly_one_source`, "
                                 "`unknown_rank_key`, `invalid_locus_ref`, `invalid_ncbi_api_key`, `id_ambiguous`, "
                                 "...)"},
    429: {**_ERR, "description": "`too_many_active_downloads` or `daily_quota_exceeded` for this "
                                 "client IP (see `Retry-After` and GET /downloads/quota)"},
    503: {**_ERR, "description": "`ncbi_unavailable` (NCBI is down: see GET /ncbi/status), `downloads_queue_full`, `downloads_capacity`, "
                                 "`annotations_unavailable`, `locus_ref_index_unavailable`, "
                                 "`plan_busy` (too many GFF-reading requests at once; see Retry-After)"},
}


logger = logging.getLogger(__name__)


class PlanTranscript(BaseModel):
    model_config = ConfigDict(extra="allow")

    transcript_id: str
    selected: bool
    coding: bool
    cds_len: int
    spliced_len: int
    span: int
    n_exons: int
    utr_len: int
    biotype: str | None = None
    tags: list[str] = []


class PlanGene(BaseModel):
    model_config = ConfigDict(extra="allow")

    locus_ref: str
    status: str = Field(description="ok | skipped")
    reason: str = Field("", description="skip reason code when status is skipped")
    message: str = ""
    n_candidates: int = Field(
        0, description="transcripts the rule chose from; for genomic 1, the whole gene, whose `transcripts` list is empty")
    transcripts: list[PlanTranscript] = []


class PlanLocus(BaseModel):
    locus_ref: str
    transcript_id: str | None = Field(None, description="the transcript to write; null for genomic (the whole gene)")


class TranscriptPlan(BaseModel):
    """The transcripts a request would extract, with the metrics behind the choice."""

    data_version: str
    action: str
    n_genes: int
    n_skipped: int
    genes: list[PlanGene]
    loci: list[PlanLocus] = Field(description="the selection, ready to post to /downloads as `loci`")


class DownloadBody(BaseModel):
    """Exactly one of ``query``, ``loci``, ``items`` or ``ids`` selects the genes."""

    model_config = ConfigDict(
        extra="forbid",     # a typo'd field is an error, not silently ignored
        json_schema_extra={"examples": [
            {"action": "cds", "query": {"names": ["TP53", "BRCA1"], "include_taxids": [9606]}}]})

    action: str | None = Field(None, description="cds | transcript | protein | genomic (the whole gene, one record per gene)")
    query: dict[str, Any] | None = Field(
        None, description="names, include_taxids, exclude_taxids, alias, annotation_ids, "
                          "case_sensitive (same meaning as /loci)")
    loci: list[Any] | None = Field(
        None, description="'annotation_id:local_id' strings or {locus_ref, transcript_id} objects "
                          "(a transcript_id is ignored for genomic)")
    items: list[Any] | None = Field(
        None, description="legacy: {annotation_id, local_id, transcript_id} objects "
                          "(a transcript_id is ignored for genomic)")
    ids: dict[str, list[str]] | None = Field(
        None, description=(
            "your own IDs, grouped by annotation: {annotation_id: [id, ...]}. An ID is a GFF gene "
            "ID, a locus tag, or a gene, transcript or protein accession of that annotation; it is "
            "looked up in the annotation's gene shard, so the gene need not have a name. A "
            "transcript accession also picks that transcript (ignored for genomic, which writes the "
            "whole gene). An ID that names no gene "
            "(`id_not_found`) or several (`id_ambiguous`) is reported per ID, and fails the "
            "request unless `on_error` is `skip`. At most 5000 IDs."))
    transcript: str | dict[str, Any] | None = Field(
        None, description="which transcripts of a gene to write, for cds, transcript and protein "
                          "(ignored for genomic): preset (longest, longest_spliced, longest_cds, "
                          "shortest_cds, most_exons, fewest_exons, all) or {rank_by, require, keep}")
    buffer_bp: int = Field(
        0, description="bases of flank on each side, 0 to 10,000; only for transcript and genomic. "
                       "For genomic it is the whole gene plus this flank, cut where the sequence ends; "
                       "the header shows `buffer=N`")
    include_exon_coords: bool = Field(
        False, description="write the exon coordinates in the FASTA header of cds, transcript and "
                           "protein records (`gffread -W`); no effect for genomic")
    on_error: str | None = Field(None, description="skip (default for query) | fail (default for loci)")
    max_genes: int | None = Field(
        None, description="most genes the request may select, at most the service limit (the default). "
                          "Over it the request is refused (`too_many_genes`), never cut")


def _http(exc: SeqError) -> HTTPException:
    headers = {"Retry-After": str(exc.retry_after)} if exc.retry_after is not None else None
    return HTTPException(status_code=exc.status,
                         detail=error_detail(exc.code, str(exc), **exc.extra), headers=headers)


def _parse(body: DownloadBody, *, default_action: str | None = None) -> SeqRequest:
    data = body.model_dump(exclude_none=True)
    if default_action and "action" not in data:
        data["action"] = default_action
    try:
        return parse_request(data)
    except QueryError as exc:
        raise http_for_query_error(exc) from exc


def _base(request: Request) -> str:
    return (settings.PUBLIC_BASE_URL or str(request.base_url)).rstrip("/")


def _open_source(req: SeqRequest) -> Source:
    try:
        return Source(req)
    except SeqError as exc:
        raise _http(exc) from exc
    except QueryError as exc:
        raise http_for_query_error(exc) from exc


def _count(src: Source, req: SeqRequest, *, dry_run: bool = False):
    """Genes of the request. ``ids`` mode is counted from the request; only the dry run's base-pair
    bound reads the gene shards, so that read takes a plan slot (503 ``plan_busy``) and a time budget."""
    try:
        if req.ids is not None and dry_run:
            with plan_slot():
                return src.count(req.max_genes,
                                 budget_s=float(settings.SEQUENCES_PRECOUNT_BUDGET_S))
        return src.count(req.max_genes, with_bp=False)
    except QueryError as exc:
        raise http_for_query_error(exc) from exc


def _count_plan(src: Source, req: SeqRequest, counted) -> "PlanCount | None":
    """The dry run's sequence count; None when it cannot be given cheaply or right now."""
    if not counted.complete or counted.n_genes == 0:
        return None
    if counted.n_genes > int(settings.SEQUENCES_PRECOUNT_MAX_GENES):
        return None
    try:
        with plan_slot():
            return count_plan(req, src.items(), int(settings.SEQUENCES_MAX_SEQUENCES),
                              budget_s=float(settings.SEQUENCES_PRECOUNT_BUDGET_S))
    except HTTPException as exc:
        if exc.status_code == 503:        # readers busy: the estimate still has the gene count
            return None
        raise
    except SeqError:
        return None


def _count_note(req: SeqRequest, counted, plan: "PlanCount | None") -> str | None:
    """Why the dry run has no sequence count, when that matters (a gene can give several sequences)."""
    if plan and plan.timed_out:
        return (f"the sequence count stopped after {settings.SEQUENCES_PRECOUNT_BUDGET_S:g} s; a "
                "download is still queued and counts as it runs")
    if (plan is None and counted.complete and req.can_give_several_per_gene
            and counted.n_genes > int(settings.SEQUENCES_PRECOUNT_MAX_GENES)):
        return (f"the sequences were not counted: the request has more than "
                f"{int(settings.SEQUENCES_PRECOUNT_MAX_GENES)} genes and one gene can give several "
                f"sequences, so the size is unknown; a download over "
                f"{int(settings.SEQUENCES_MAX_SEQUENCES)} sequences is refused once it has started")
    return None


def _payload(request: Request, rid: str, st: dict) -> dict:
    """The status of a download, as every route shows it."""
    base = f"{_base(request)}/downloads/{rid}"
    state = st.get("state")
    links = {"self": base}
    if state == "done":
        links.update(fasta=f"{base}/fasta", report=f"{base}/report")
    out: dict[str, Any] = {
        "id": rid, "output": "fasta", "state": state,
        "created_at": st.get("created"),
        "own_ncbi_key": lane_of(st) == USER_KEY,
        "queue_position": queue_position(rid) if state == "queued" else None,
        "progress": {"genes_done": st.get("done", 0), "genes_total": st.get("total")},
        "n_sequences": st.get("n_sequences"), "n_genes": st.get("n_genes"),
        "n_skipped": st.get("n_skipped"), "reasons": st.get("reasons"),
        "size_bytes": st.get("size_bytes"), "data_version": st.get("data_version"),
        "error": st.get("error"), "links": links,
    }
    if state == "done":
        keep = (int(settings.DOWNLOAD_KEEP_AFTER_FETCH_S) if st.get("downloaded_at")
                else int(settings.DOWNLOAD_KEEP_UNFETCHED_S))
        out["expires_at"] = (st.get("downloaded_at") or st.get("updated", 0)) + keep
    return out


def _reply(request: Request, rid: str, st: dict, status_code: int) -> JSONResponse:
    headers = {"Location": f"{_base(request)}/downloads/{rid}"}
    if st.get("state") in ("queued", "running"):
        headers["Retry-After"] = "5"
    return JSONResponse(_payload(request, rid, st), status_code=status_code, headers=headers)


def _stored_file(rid: str) -> bool:
    return fasta_path(rid).is_file()


@router.get("/downloads/quota", summary="Get the downloads left for this client today",
            responses={200: {"description": "Rolling 24-hour quota of the calling IP."}})
def get_download_quota(request: Request):
    """Returns the new downloads this client used and has left in the last 24 hours (an equal
    request is free), and the downloads of this client that are waiting or running now. `active`
    and `max_active` are those on the service's NCBI key; `own_key` those on a key the client
    brings, which have no daily quota. `ncbi` is the same status as `GET /ncbi/status`."""
    owner = owner_key(client_ip(request))
    q = quota_status(owner)
    ents = recent_entries()
    return {**q, "active": active_downloads(owner, SERVER, ents), "max_active": max_active(SERVER),
            "free_max_genes": int(settings.DOWNLOADS_FREE_MAX_GENES),
            "requests_per_s": _rate(get_ncbi_client(), _sharers(ents)),
            "slots": int(settings.DOWNLOADS_SERVER_SLOTS),
            "ncbi": current_status(),
            "own_key": {"active": active_downloads(owner, USER_KEY, ents),
                        "max_active": max_active(USER_KEY),
                        "slots": int(settings.DOWNLOADS_KEY_SLOTS),
                        "requests_per_s": float(settings.NCBI_USER_KEY_RATE_PER_S)}}


def _sharers(ents) -> int:
    """Downloads that would share the service key's budget with one asked for now: the running
    ones plus it, never more than the slots (a queued one waits for a slot)."""
    return max(1, min(running_downloads(SERVER, ents) + 1, int(settings.DOWNLOADS_SERVER_SLOTS)))


def _rate(client, sharers: int = 1) -> float | None:
    """Requests per second a download asked for now can expect: the budget split equally."""
    interval = client.rate_interval
    return round(1.0 / (interval * sharers), 1) if interval > 0 else None


def _refused(exc: Refused) -> HTTPException:
    return HTTPException(status_code=exc.status,
                         detail=error_detail(exc.code, str(exc), **exc.extra),
                         headers={"Retry-After": str(exc.retry_after)})


def _refuse_when_ncbi_is_down() -> None:
    """A new download would only fill its file with skipped genes: say so now (503) instead."""
    st = current_status()
    if st["status"] == "down":
        raise HTTPException(status_code=503, detail=error_detail(
            "ncbi_unavailable", "NCBI is not answering; the sequences cannot be fetched now. "
            "Try again later (GET /ncbi/status tells when it is back)", ncbi=st),
            headers={"Retry-After": str(st["retry_after_s"] or 30)})


def _own_key(raw: str | None) -> str | None:
    """The caller's NCBI key from the header, or None; its shape is checked before anything else."""
    key = (raw or "").strip()
    if not key:
        return None
    if int(settings.DOWNLOADS_KEY_SLOTS) <= 0:
        raise HTTPException(status_code=503, detail=error_detail(
            "own_keys_disabled", "downloads with your own NCBI API key are switched off"))
    if not seq_keys.well_formed(key):
        raise HTTPException(status_code=422, detail=error_detail(
            "invalid_ncbi_api_key", "this does not look like an NCBI API key"))
    return key


def _check_with_ncbi(key: str) -> None:
    """Ask NCBI whether the key works, so that a made-up key cannot skip the daily quota."""
    client = get_ncbi_client().with_key(key, unchecked=True)    # no state file for a key NCBI has not accepted
    try:
        client.check_key()
    except NcbiError as exc:
        if exc.code == "ncbi_api_key_rejected":
            raise HTTPException(status_code=422, detail=error_detail(
                "invalid_ncbi_api_key", "NCBI did not accept this API key")) from None
        if exc.code == "ncbi_rate_limited":
            raise HTTPException(status_code=429, detail=error_detail(
                "ncbi_key_rate_limited", "this NCBI API key is over its request limit; retry shortly"),
                headers={"Retry-After": "30"}) from None
        raise HTTPException(status_code=503, detail=error_detail(
            "ncbi_unreachable", "the NCBI API key could not be checked; retry shortly"),
            headers={"Retry-After": "30"}) from None
    finally:
        client.close()


def _use_own_key(request: Request, rid: str, key: str) -> JSONResponse | None:
    """An equal download is waiting without a key and its owner now brings one: move it to the
    queue of users' keys. Anyone else just gets the download as it is."""
    st = read_status(rid)
    owner = owner_key(client_ip(request))
    if not (st and st.get("state") == "queued" and lane_of(st) == SERVER
            and st.get("owner") == owner):
        return None
    _check_with_ncbi(key)
    with admission_lock():
        st = read_status(rid)
        if not (st and st.get("state") == "queued" and lane_of(st) == SERVER):
            return None
        try:
            check_active(owner, USER_KEY)
        except Refused as exc:
            raise _refused(exc) from exc
        st = move_to_own_key(rid, key, key_id(key))
    return _reply(request, rid, st, 202)


@router.post("/downloads", responses=POST_RESPONSES, summary="Ask for a FASTA download",
             response_model=None)
def create_download(body: DownloadBody, request: Request,
                    dry_run: bool = Query(False, description="only count and estimate; nothing is "
                                                             "queued and no quota is used"),
                    ncbi_api_key: str | None = Header(
                        None, alias=seq_keys.HEADER,
                        description="your own NCBI API key (optional): the download waits in its "
                                    "own queue, uses that key's request budget and no daily quota. "
                                    "Held in memory until the download ends.")):
    """Queues a FASTA download of CDS, transcript, protein or genomic sequences for the genes of a
    query or an explicit list. `genomic` is the whole gene (start to end, introns included), one
    record per gene, on the gene's strand (a minus-strand gene is written as its reverse complement)
    and with the flank `buffer_bp`; the other actions write the transcripts chosen by `transcript`.

    A few downloads run at once and share the service's NCBI request budget; with your own key
    (header `X-NCBI-API-Key`) a download uses a second group of places and your key's budget. The
    answer is `202` with the status; poll `GET /downloads/{download_id}` and fetch
    `GET /downloads/{download_id}/fasta` when `state` is `done`. An equal request returns the
    download that exists. While NCBI is down (see `GET /ncbi/status`) a new download is refused with
    `503` `ncbi_unavailable`. With `dry_run=true` it only counts and estimates; `note` says when the
    sequences were not counted (a large request where one gene can give several sequences).
    """
    req = _parse(body, default_action="cds" if dry_run else None)
    key = None if dry_run else _own_key(ncbi_api_key)
    src = _open_source(req)
    try:
        rid = req.result_id(src.data_version)
        status = read_status(rid)
        if dry_run:
            counted = _count(src, req, dry_run=True)
            plan = _count_plan(src, req, counted)
            return {
                "data_version": src.data_version, "id": rid,
                "n_genes": counted.n_genes if counted.complete else None,
                "n_genes_at_least": counted.n_genes, "complete": counted.complete,
                # What the FASTA would hold, from the GFFs: sequences given by the transcript choice
                # and the genes skipped (for example no CDS). Null when it was not counted (more
                # genes than SEQUENCES_PRECOUNT_MAX_GENES, the GFF readers are busy, or the count
                # ran out of time: see "note").
                "n_sequences": plan.n_sequences if plan and plan.complete else None,
                "n_sequences_at_least": plan.n_sequences if plan else None,
                "n_skipped": plan.n_skipped if plan and plan.complete else None,
                "skip_reasons": plan.reasons if plan and plan.complete else None,
                "est_bp_upper_bound": counted.bp_upper_bound, "max_genes": req.max_genes,
                "over_limit": (not counted.complete) or bool(plan and not plan.complete
                                                              and not plan.timed_out),
                "note": _count_note(req, counted, plan),
                "max_sequences": int(settings.SEQUENCES_MAX_SEQUENCES),
                "cached": bool(status and status["state"] == "done" and _stored_file(rid)),
                "terms": src.terms(),
            }
        if status and status["state"] == "done" and _stored_file(rid):
            return _reply(request, rid, status, 200)
        if status and status["state"] in ("queued", "running"):
            moved = _use_own_key(request, rid, key) if key else None
            return moved or _reply(request, rid, status, 202)

        _refuse_when_ncbi_is_down()                    # before the counting work a retry would repeat
        counted = _count(src, req)
        if not counted.complete:
            raise HTTPException(status_code=413, detail=error_detail(
                "too_many_genes", f"the request matches more than {req.max_genes} genes; narrow "
                "it or lower max_genes", n_genes_at_least=counted.n_genes, max_genes=req.max_genes))
        if counted.n_genes == 0:
            raise HTTPException(status_code=404, detail=error_detail(
                "no_genes_matched", "no gene matches the request", terms=src.terms()))
        size = counted.n_genes
        if req.can_give_several_per_gene and counted.n_genes <= int(
                settings.SEQUENCES_PRECOUNT_MAX_GENES):
            # One gene can give several sequences: count them (local GFF reads, no network) and
            # refuse before queueing.
            limit = int(settings.SEQUENCES_MAX_SEQUENCES)
            with plan_slot():
                plan = count_plan(req, src.items(), limit,
                                  budget_s=float(settings.SEQUENCES_PRECOUNT_BUDGET_S))
            n_seq = plan.n_sequences
            if plan.timed_out:
                # Too slow to count inside the request: queue it; the runner refuses it if it
                # goes over the limit.
                logger.info("download %s: sequence count out of time after %d sequences; queued "
                         "uncounted", rid, n_seq)
            if n_seq > limit:
                raise HTTPException(status_code=413, detail=error_detail(
                    "too_many_sequences", f"the request gives more than {limit} sequences; narrow it "
                    "or choose one transcript per gene", n_sequences_at_least=n_seq,
                    max_sequences=limit))
            size = max(size, n_seq)

        owner = owner_key(client_ip(request))
        lane = USER_KEY if key else SERVER
        if key:
            try:
                check_active(owner, lane)              # before asking NCBI about the key
            except Refused as exc:
                raise _refused(exc) from exc
            _check_with_ncbi(key)
        with admission_lock():
            # Look again now that no other request can change the state: an equal request that
            # arrived while this one was counting must not be queued twice or charged twice.
            status = read_status(rid)
            if status and status["state"] == "done" and _stored_file(rid):
                return _reply(request, rid, status, 200)
            if status and status["state"] in ("queued", "running"):
                return _reply(request, rid, status, 202)
            try:
                quota_at = admit(owner, size, lane)
            except Refused as exc:
                raise _refused(exc) from exc
            stored = enqueue(rid, body.model_dump(exclude_none=True) | {"action": req.action.value},
                             owner=owner, total=counted.n_genes, data_version=src.data_version,
                             api_key=key, api_key_id=key_id(key) if key else None,
                             quota_at=quota_at)
        return _reply(request, rid, stored, 202)
    finally:
        src.close()


def _build_plan(req: SeqRequest, src: Source, *, cap: int) -> dict:
    counted = _count_cap(src, cap)
    if not counted.complete:
        raise HTTPException(status_code=413, detail=error_detail(
            "plan_too_large", f"this covers at most {cap} genes; narrow the request",
            n_genes_at_least=counted.n_genes, max_genes=cap))
    genes, loci_out = [], []
    try:
        with plan_resolver(req, wait_s=float(settings.SEQUENCES_PLAN_INDEX_WAIT_S)) as resolver:
            _plan_genes(src, resolver, genes, loci_out)
    except TimeoutError:
        # Every shared index is busy with running downloads: do not hold the request past nginx.
        raise HTTPException(status_code=503, headers={"Retry-After": "5"}, detail=error_detail(
            "plan_busy", "the GFF readers are busy with running downloads; retry shortly")) from None
    return {"data_version": src.data_version, "action": req.action.value,
            "n_genes": len(genes), "n_skipped": sum(g["status"] == "skipped" for g in genes),
            "genes": genes, "loci": loci_out}


def _plan_genes(src: Source, resolver, genes: list, loci_out: list) -> None:
    for ref, gene, reason in src.items():
        if gene is None:
            genes.append({"locus_ref": ref, "status": "skipped", "reason": reason,
                          "message": reason.replace("_", " "), "transcripts": []})
            continue
        try:
            res = resolver.resolve(gene)
        except SeqError as exc:
            raise _http(exc) from exc
        whole_gene = res.rule == "gene"           # genomic: no transcript is listed or picked (a pin is null)
        chosen = {c.transcript_id for c in res.chosen}
        genes.append({
            "locus_ref": ref, "annotation_id": gene.annotation_id, "symbol": gene.symbol,
            "organism_name": gene.organism, "assembly_accession": gene.accession,
            "seqid": gene.seqid, "start": gene.start, "end": gene.end, "strand": gene.strand,
            "status": "ok" if res.ok else "skipped", "reason": res.reason,
            "message": res.message, "rule": res.rule, "n_candidates": res.n_candidates,
            "transcripts": [] if whole_gene else [
                {"transcript_id": c.transcript_id, "selected": c.transcript_id in chosen, **c.metrics()}
                for c in res.candidates]})
        loci_out += [{"locus_ref": ref, "transcript_id": None if whole_gene else t}
                     for t in sorted(chosen)]


@router.post("/transcripts", response_model=TranscriptPlan,
             summary="List the transcripts a request would pick",
             responses={413: _ERR, 422: _ERR, 503: _ERR})
def list_transcripts(body: DownloadBody):
    """Returns the candidate transcripts of every gene of the request, with the metrics behind the
    choice and the ones the rule selects. It takes the same body as `POST /downloads`. For `genomic`
    the transcript lists are empty and `loci` has no transcript (`transcript_id` is null).

    It reads the GFF slices (no network, nothing stored). A client can change the selection and post
    the resulting `loci` to `POST /downloads`.
    """
    req = _parse(body)
    src = _open_source(req)
    try:
        with plan_slot():
            return _build_plan(req, src, cap=min(req.max_genes, int(settings.SEQUENCES_PLAN_MAX_GENES)))
    finally:
        src.close()


@router.get("/genes/{locus_ref}/transcripts", response_model=PlanGene,
            summary="List the transcripts of one gene", responses={404: _ERR, 422: _ERR, 503: _ERR})
def get_gene_transcripts(
    locus_ref: str = Path(..., description="Gene reference in the form `annotation_id:local_id`, as returned by `GET /loci`."),
    action: str = Query("cds", description="cds | transcript | protein | genomic: decides which transcripts "
                                           "are eligible (`cds`/`protein` need a CDS)"),
    transcript: str | None = Query(None, description="selection preset (default `longest`)"),
):
    """Returns every transcript of one gene with its metrics, and which one the `transcript`
    preset would select. For `genomic` the list is empty: the whole gene is written, so no
    transcript is picked (`rule` is `gene`)."""
    data: dict[str, Any] = {"action": action, "loci": [locus_ref]}
    if transcript:
        data["transcript"] = transcript
    try:
        req = parse_request(data)
    except QueryError as exc:
        raise http_for_query_error(exc) from exc
    src = _open_source(req)
    try:
        with plan_slot():
            gene = _build_plan(req, src, cap=1)["genes"][0]
    finally:
        src.close()
    if gene["status"] == "skipped" and gene["reason"] in ("annotation_not_found", "locus_not_found"):
        raise HTTPException(status_code=404, detail=error_detail(gene["reason"], gene["message"]))
    return gene


def _count_cap(src: Source, cap: int):
    try:
        return src.count(cap, with_bp=False)
    except QueryError as exc:
        raise http_for_query_error(exc) from exc


def _known(rid: str) -> dict:
    st = read_status(rid) if valid_id(rid) else None
    if st is None:
        raise HTTPException(status_code=404, detail=error_detail(
            "download_not_found", "no such download (downloads are removed after a while)"))
    return st


@router.get("/downloads/{download_id}", summary="Get the status of a download",
            responses={404: _ERR})
def get_download(request: Request, download_id: str = _download_id()):
    """Returns the status of a download. `state` is `queued`, `running`, `done` or `failed`. While
    waiting, `queue_position` tells how many downloads are ahead; while running, `progress` counts
    genes. The `Retry-After` header says when to ask again."""
    st = _known(download_id)
    headers = {"Retry-After": "5"} if st.get("state") in ("queued", "running") else None
    return JSONResponse(_payload(request, download_id, st), headers=headers)


def _ready(rid: str) -> dict:
    st = _known(rid)
    if st["state"] == "failed":
        err = st.get("error") or {}
        raise HTTPException(status_code=int(err.get("status", 500)), detail=error_detail(
            err.get("code", "download_failed"), err.get("message", "the download failed")))
    if st["state"] != "done":
        raise HTTPException(status_code=409, detail=error_detail(
            "download_not_ready", "the download has not finished", state=st["state"],
            queue_position=queue_position(rid), done=st.get("done"), total=st.get("total")),
            headers={"Retry-After": "5"})
    if not _stored_file(rid):
        raise HTTPException(status_code=404, detail=error_detail(
            "download_not_found", "this download has been removed; ask for it again"))
    return st


def _stream(fh, rid: str) -> Iterator[bytes]:
    """The open file in blocks; once all of it has been sent the short keep-time starts."""
    with fh:
        while block := fh.read(1024 * 1024):
            yield block
    mark_downloaded(rid)


@router.get("/downloads/{download_id}/fasta", summary="Download the FASTA of a finished download",
            responses={200: {"description": "gzip-compressed FASTA (`application/gzip`). "
                                            "Removed 10 minutes after the first complete download.",
                             "headers": _FASTA_HEADERS,
                             "content": {"application/gzip": {"schema": {"type": "string",
                                                                          "format": "binary"}}}},
                       404: _ERR, 409: {**_ERR, "description": "`download_not_ready`"}})
def get_download_fasta(download_id: str = _download_id()):
    """Returns the gzipped FASTA of a finished download. It answers `409` `download_not_ready`
    (with a `Retry-After` header) while `state` is not `done`, `404` when the download is unknown or
    has been removed, and the error of the download when `state` is `failed`."""
    st = _ready(download_id)
    try:
        fh = open(fasta_path(download_id), "rb")        # opened now: a purge cannot unlink it half-way
    except FileNotFoundError:
        raise HTTPException(status_code=404, detail=error_detail(
            "download_not_found", "this download has been removed; ask for it again")) from None
    size = os.fstat(fh.fileno()).st_size
    return StreamingResponse(
        _stream(fh, download_id), media_type="application/gzip",
        headers={"Content-Disposition": f'attachment; filename="annotrieve-{download_id[:8]}.fa.gz"',
                 "Content-Length": str(size), "Cache-Control": "no-store",
                 "X-Sequence-Count": str(st.get("n_sequences", 0)),
                 "X-Skipped-Count": str(st.get("n_skipped", 0)),
                 "X-Gene-Count": str(st.get("n_genes", 0)),
                 "X-Download-Id": download_id, "X-Data-Version": str(st.get("data_version", ""))})


@router.get("/downloads/{download_id}/report", summary="Download the per-gene report of a finished download",
            responses={200: {"description": "tsv", "content": {"text/tab-separated-values": {
                "schema": {"type": "string"}}}}, 404: _ERR, 409: _ERR})
def get_download_report(download_id: str = _download_id()):
    """Returns a tab-separated table with one row per gene and what happened to it: `ok` (with the
    transcript used, or the gene for `genomic`) or `skipped` (with the reason). It starts with `#` lines that describe the
    request. It answers `409` while the download is not `done`, like `GET /downloads/{download_id}/fasta`."""
    _ready(download_id)
    manifest = result_dir(download_id) / "manifest.tsv"
    if not manifest.is_file():
        raise HTTPException(status_code=404, detail=error_detail(
            "download_not_found", "this download has been removed; ask for it again"))
    return FileResponse(manifest,
                        media_type="text/tab-separated-values",
                        filename=f"annotrieve-{download_id[:8]}-report.tsv",
                        headers={"Cache-Control": "no-store"})


@router.delete("/downloads/{download_id}", status_code=204, summary="Cancel or delete a download",
               responses={404: _ERR})
def delete_download(request: Request, download_id: str = _download_id()):
    """Takes the download out of the queue, stops it if it is running (at the next batch), or deletes
    its files. Only the client that asked for it may delete it."""
    st = _known(download_id)
    if st.get("owner") != owner_key(client_ip(request)):
        raise HTTPException(status_code=403, detail=error_detail(
            "not_your_download", "only the client that asked for this download can delete it"))
    # Decided under the admission lock, where the runner also claims a queued download and
    # records a finished one: what is removed is never just being started, and a running one
    # that finishes now still sees the cancel. 204 always means the download is gone or going.
    with admission_lock():
        st = read_status(download_id, _raw=True)
        if st is not None:
            if st.get("state") == "running":
                (result_dir(download_id) / "cancel").touch()
            else:
                remove(download_id)
    from fastapi import Response
    return Response(status_code=204)
