"""Is NCBI answering? Downloads need it; searches do not."""
from __future__ import annotations

from fastapi import APIRouter, Response

from helpers import ncbi_status
from helpers.ncbi_eutils import get_ncbi_client

router = APIRouter()


def current_status() -> dict:
    return ncbi_status.current(lambda: get_ncbi_client().probe())


@router.get("/ncbi/status", summary="Check whether NCBI is answering",
            responses={200: {"description": "`status` is `ok`, `degraded` (slow, failing now and "
                            "then, or limiting us), `down` (two probes in a row failed; new downloads "
                            "are refused with 503 `ncbi_unavailable`) or `unknown` (not checked yet, "
                            "or checking is switched off). `reason`: `timeout`, `connection`, "
                            "`server_error`, `rate_limited`, `api_key_rejected` or `bad_response`. "
                            "`retry_after_s` is when to ask again. Searches never need NCBI."}})
def get_ncbi_status(response: Response):
    """Says whether NCBI, which FASTA downloads need, is answering right now. Searches, gene
    coordinates and distributions never need NCBI. While the status is `down`, a new `POST /downloads`
    is refused with `503` `ncbi_unavailable`. The answer is at most 30 seconds old and is shared by
    all callers, so it is cheap to poll while a download page is open. `GET /downloads/quota`
    carries the same status as `ncbi`."""
    response.headers["Cache-Control"] = "no-store"
    return current_status()
