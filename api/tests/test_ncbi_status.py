"""Is NCBI answering: the shared status file, the probe, GET /ncbi/status and the 503 for new downloads."""
from __future__ import annotations

import time

import httpx
import pytest

import settings as settings_mod
from helpers import ncbi_status
from helpers.ncbi_eutils import NcbiError, NcbiEutilsClient, close_ncbi_client, reset_ncbi_client
from tests.test_sequences_api import TP53, limits, seq_client  # noqa: F401


@pytest.fixture()
def on(tmp_path, monkeypatch):
    """Status checking on, with a private state file; the "NCBI" it asks is ``answer["now"]``."""
    st = settings_mod.settings
    monkeypatch.setattr(st, "NCBI_STATUS_TTL_S", 30.0)
    monkeypatch.setattr(st, "NCBI_RATE_STATE_FILE", str(tmp_path / "rate"))
    monkeypatch.setattr(st, "NCBI_API_KEY", "")
    answer = {"now": 200, "calls": 0}

    def handler(request: httpx.Request) -> httpx.Response:
        answer["calls"] += 1
        code = answer["now"]
        if code == "timeout":
            raise httpx.ReadTimeout("slow", request=request)
        return httpx.Response(code, text=">NC_000017.11\nA\n" if code == 200 else "no")

    reset_ncbi_client(NcbiEutilsClient(rate_per_sec=1000, cache_mb=0, transport=httpx.MockTransport(handler)))
    yield answer
    close_ncbi_client()


def test_the_probe_names_why_ncbi_did_not_answer(on):
    from helpers.ncbi_eutils import get_ncbi_client
    probe = get_ncbi_client().probe
    for code, reason in ((200, None), (503, "server_error"), (429, "rate_limited"),
                         ("timeout", "timeout"), (200, None)):
        on["now"] = code
        assert probe() == reason


def test_two_failed_probes_make_it_down_and_one_good_one_makes_it_ok(on, monkeypatch):
    from routers.ncbi import current_status
    clock = {"t": 1_000_000.0}
    monkeypatch.setattr("helpers.ncbi_status.time.time", lambda: clock["t"])

    def at(seconds, now):
        clock["t"] += seconds
        on["now"] = now
        return current_status()

    assert at(0, 200)["status"] == "ok"
    first = at(31, 503)
    assert (first["status"], first["reason"]) == ("degraded", "server_error")
    down = at(31, 503)
    assert down["status"] == "down" and down["retry_after_s"] == 30
    assert down["since"] == first["since"]                       # one outage, one start
    assert at(31, 200)["status"] == "ok"


def test_a_429_is_degraded_never_down(on, monkeypatch):
    from routers.ncbi import current_status
    clock = {"t": 2_000_000.0}
    monkeypatch.setattr("helpers.ncbi_status.time.time", lambda: clock["t"])
    on["now"] = 429
    for _ in range(4):
        clock["t"] += 31
        assert current_status()["status"] == "degraded"


def test_a_fresh_answer_is_read_without_asking_ncbi_again(on):
    from routers.ncbi import current_status
    current_status(); current_status(); current_status()
    assert on["calls"] == 1


def test_a_run_of_failed_windows_marks_degraded_and_forces_a_probe(on):
    from routers.ncbi import current_status
    assert current_status()["status"] == "ok" and on["calls"] == 1
    for i in range(9):
        ncbi_status.note_window(f"NC_{i}", "timeout")
    assert current_status()["status"] == "ok"                    # 9 are not enough
    ncbi_status.note_window("NC_9", "timeout")
    on["now"] = 503
    assert current_status()["status"] == "degraded" and on["calls"] == 2   # the probe ran at once


def test_failures_that_are_not_an_outage_are_not_counted(on):
    for i in range(30):
        ncbi_status.note_window(f"NC_{i}", ncbi_status.reason_of(NcbiError("ncbi_sequence_not_found", "x")))
    assert ncbi_status.reason_of(NcbiError("ncbi_error", "x", http_status=500)) == "server_error"
    assert ncbi_status.reason_of(NcbiError("ncbi_error", "x")) == "connection"
    assert ncbi_status.reason_of(NcbiError("ncbi_rate_limited", "x")) is None
    from routers.ncbi import current_status
    assert current_status()["status"] == "ok"


def test_status_is_unknown_when_checking_is_off(seq_client):
    client, _ = seq_client
    st = client.get("/ncbi/status").json()
    assert st["status"] == "unknown" and st["retry_after_s"] is None and st["affects"] == ["downloads"]
    assert client.get("/ncbi/status").headers["cache-control"] == "no-store"


def test_new_downloads_are_refused_while_ncbi_is_down_but_stored_ones_and_searches_work(
        seq_client, limits, on, monkeypatch):
    client, _ = seq_client
    first = client.post("/downloads", json=TP53)                    # NCBI is up: queued
    assert first.status_code in (200, 202), first.text
    clock = {"t": time.time()}   # after the status the first POST stored
    monkeypatch.setattr("helpers.ncbi_status.time.time", lambda: clock["t"])
    on["now"] = 503
    for _ in range(2):                                              # two failed probes in a row
        clock["t"] += 31
        client.get("/ncbi/status")
    assert client.get("/ncbi/status").json()["status"] == "down"

    other = client.post("/downloads", json=dict(TP53, action="transcript"))
    assert other.status_code == 503, other.text
    detail = other.json()["detail"]
    assert detail["code"] == "ncbi_unavailable" and detail["ncbi"]["status"] == "down"
    assert other.headers["retry-after"] == "30"
    # An equal request still gets the download that exists; quota shows the status; searches and
    # dry runs never need NCBI.
    assert client.post("/downloads", json=TP53).status_code in (200, 202)
    assert client.get("/downloads/quota").json()["ncbi"]["status"] == "down"
    assert client.get("/hits", params={"names": "tp53"}).status_code == 200
    assert client.post("/downloads", json=dict(TP53, action="transcript"),
                       params={"dry_run": "true"}).status_code == 200
    on["now"] = 200
    clock["t"] += 31
    assert client.post("/downloads", json=dict(TP53, action="transcript")).status_code in (200, 202)


def _clock(monkeypatch, t):
    clock = {"t": t}
    monkeypatch.setattr("helpers.ncbi_status.time.time", lambda: clock["t"])
    return clock


def test_a_rejected_service_key_is_degraded_never_down(on, monkeypatch):
    from routers.ncbi import current_status
    clock = _clock(monkeypatch, time.time())
    from helpers.ncbi_eutils import get_ncbi_client
    monkeypatch.setattr(get_ncbi_client(), "probe", lambda: "api_key_rejected")
    for _ in range(4):
        clock["t"] += 31
        st = current_status()
        assert (st["status"], st["reason"]) == ("degraded", "api_key_rejected")


def test_one_failed_probe_after_a_long_quiet_time_is_not_down(on, monkeypatch):
    from routers.ncbi import current_status
    clock = _clock(monkeypatch, time.time())
    on["now"] = 503
    clock["t"] += 31
    assert current_status()["status"] == "degraded"          # fails=1
    on["now"] = 200
    clock["t"] += 3 * 3600                                    # nobody asked for three hours
    on["now"] = 503
    assert current_status()["status"] == "degraded"           # a blip, not "two in a row"
    clock["t"] += 31
    assert current_status()["status"] == "down"               # a second one in a row is


def test_a_probe_that_crashes_does_not_break_the_status(on, monkeypatch):
    from helpers.ncbi_eutils import get_ncbi_client
    from routers.ncbi import current_status
    monkeypatch.setattr(get_ncbi_client(), "probe", lambda: 1 / 0)
    st = current_status()
    assert st["status"] == "degraded" and st["reason"] == "connection"


def test_the_probe_does_not_wait_for_a_request_slot(on):
    from helpers.ncbi_eutils import get_ncbi_client
    client = get_ncbi_client()
    client._bucket.penalize(30)                               # NCBI said 429 a moment ago
    t = time.time()
    assert client.probe() is None
    assert time.time() - t < 2


def test_only_real_requests_count_as_traffic(on, monkeypatch):
    from helpers.ncbi_eutils import get_ncbi_client
    from helpers.windows import GenomicWindow
    seen = []
    monkeypatch.setattr(ncbi_status, "note_window", lambda acc, reason: None)
    monkeypatch.setattr("helpers.ncbi_eutils.note_window", lambda acc, reason: seen.append((acc, reason)))
    reset_ncbi_client(NcbiEutilsClient(rate_per_sec=1000, cache_mb=8, transport=httpx.MockTransport(
        lambda r: httpx.Response(200, text=">x\nACGT\n"))))
    c = get_ncbi_client()
    w = GenomicWindow("NC_1", 1, 4)
    c.fetch_window(w); c.fetch_window(w)                      # the second one is a cache hit
    assert seen == [("NC_1", None)]


def test_a_down_ncbi_is_refused_before_any_counting_work(seq_client, limits, on, monkeypatch):
    client, _ = seq_client
    clock = _clock(monkeypatch, time.time())
    on["now"] = 503
    for _ in range(2):
        clock["t"] += 31
        client.get("/ncbi/status")
    import routers.downloads as dls

    def boom(*a, **k):
        raise AssertionError("counted before refusing")
    monkeypatch.setattr(dls, "_count", boom)
    r = client.post("/downloads", json=dict(TP53, action="protein"))
    assert r.status_code == 503 and r.json()["detail"]["code"] == "ncbi_unavailable"


def test_a_status_stamped_in_the_future_is_probed_again(on, monkeypatch):
    """The clock stepped back: a stored time that lies ahead must not keep the old answer forever."""
    from helpers.ncbi_eutils import get_ncbi_client
    path = ncbi_status._path()
    ncbi_status._write(path, {"status": "down", "reason": "timeout", "checked_at": time.time() + 3600,
                              "since": time.time(), "fails": 2})
    assert ncbi_status.current(get_ncbi_client().probe)["status"] == "ok"
    assert on["calls"] == 1


def test_a_change_of_status_is_logged_with_its_reason(on, caplog):
    from helpers.ncbi_eutils import get_ncbi_client
    probe = get_ncbi_client().probe
    path = ncbi_status._path()
    on["now"] = "timeout"
    with caplog.at_level("WARNING", logger="helpers.ncbi_status"):
        ncbi_status.current(probe)
    assert any("unknown -> degraded" in r.message and "timeout" in r.message for r in caplog.records)
    caplog.clear()
    ncbi_status._write(path, {**ncbi_status._read(path), "checked_at": time.time() - 40})
    with caplog.at_level("WARNING", logger="helpers.ncbi_status"):
        ncbi_status.current(probe)            # same bad answer again: still degraded->down, a change
        ncbi_status._write(path, {**ncbi_status._read(path), "checked_at": time.time() - 40})
        ncbi_status.current(probe)            # down stays down: no new line
    assert [r.message.split(" (")[0] for r in caplog.records] == ["NCBI status degraded -> down"]
