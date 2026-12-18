"""Parallel runner slots and downloads on a user's own NCBI key."""
from __future__ import annotations

import logging
import threading
import time
from pathlib import Path
from urllib.parse import parse_qsl

import httpx
import pytest

import settings as settings_mod
from helpers.ncbi_eutils import NcbiError, NcbiEutilsClient, key_id, reset_ncbi_client
from helpers.windows import GenomicWindow
from services import seq_keys
from services.seq_results import USER_KEY, admission_lock, read_status, results_root, write_status
from services.seq_runner import run_pending_once, stop_runner
from services.seq_slots import pool
from tests.test_sequences_api import TP53, _variant, dl, limits, seq_client  # noqa: F401

KEY_A, KEY_B, BAD = "a" * 36, "b" * 36, "0" * 36
HEADER = seq_keys.HEADER


class Ncbi:
    """A stand-in for NCBI that remembers which key and method each request used."""

    def __init__(self) -> None:
        self.seen: list[tuple[str, str, str]] = []       # (method, key, url)
        self.refuse: set[str] = {BAD}
        self.hold = threading.Event()
        self.hold.set()
        self.active, self.peak = 0, 0
        self._lock = threading.Lock()

    def __call__(self, request: httpx.Request) -> httpx.Response:
        p = dict(parse_qsl(request.content.decode()))
        key = p.get("api_key", "")
        self.seen.append((request.method, key, str(request.url)))
        if key in self.refuse:
            return httpx.Response(400, text=f'{{"error":"API key invalid","api-key":"{key}"}}')
        n = int(p["seq_stop"]) - int(p["seq_start"]) + 1
        if n > 1:                                       # a real fetch, not the key check
            with self._lock:
                self.active += 1
                self.peak = max(self.peak, self.active)
            self.hold.wait(10)
            with self._lock:
                self.active -= 1
        return httpx.Response(200, text=">chr1\n" + ("ACGT" * (n // 4 + 1))[:n] + "\n")


@pytest.fixture()
def keyed(seq_client, limits, monkeypatch):
    client, work = seq_client
    ncbi = Ncbi()
    monkeypatch.setattr(settings_mod.settings, "NCBI_API_KEY", "")
    reset_ncbi_client(NcbiEutilsClient(rate_per_sec=1000, cache_mb=0,
                                       transport=httpx.MockTransport(ncbi)))
    yield client, ncbi, limits
    ncbi.hold.set()


def post(client, body, key=None, **headers):
    if key:
        headers[HEADER] = key
    return client.post("/downloads", json=body, headers=headers)


def files_containing(text: str) -> list[Path]:
    return [p for p in results_root().rglob("*") if p.is_file() and text.encode() in p.read_bytes()]


def test_a_download_on_the_users_key_spends_that_key_and_forgets_it(keyed, caplog):
    client, ncbi, _ = keyed
    caplog.set_level(logging.DEBUG)
    r = dl(client, TP53, headers={HEADER: KEY_A})
    assert r.status_code == 200, r.text
    assert {key for _m, key, _u in ncbi.seen} == {KEY_A}
    assert all(method == "POST" and KEY_A not in url for method, _k, url in ncbi.seen)
    assert client.get(f"/downloads/{r.id}").json()["own_ncbi_key"] is True
    assert seq_keys.stored_ids() == [] and files_containing(KEY_A) == []
    assert KEY_A not in caplog.text


def test_while_waiting_the_key_is_only_in_the_key_folder(keyed):
    client, _ncbi, _ = keyed
    stop_runner()
    rid = post(client, TP53, KEY_A).json()["id"]
    assert seq_keys.load(rid) == KEY_A and files_containing(KEY_A) == []
    assert oct((seq_keys.key_dir() / rid).stat().st_mode & 0o777) == "0o600"
    assert client.delete(f"/downloads/{rid}").status_code == 204
    assert seq_keys.stored_ids() == []


@pytest.mark.parametrize("key", ["short", "x y" * 12, BAD])
def test_a_key_that_ncbi_would_not_take_is_refused_without_being_repeated(keyed, key):
    client, _ncbi, _ = keyed
    r = post(client, TP53, key)
    assert r.status_code == 422 and r.json()["detail"]["code"] == "invalid_ncbi_api_key"
    assert key not in r.text and seq_keys.stored_ids() == []


def test_a_made_up_key_leaves_no_rate_state_file_and_a_good_one_only_when_its_download_runs(
        keyed, tmp_path):
    client, ncbi, _ = keyed
    state = tmp_path / "rate" / ".ncbi-rate"
    reset_ncbi_client(NcbiEutilsClient(rate_per_sec=1000, cache_mb=0, state_file=state,
                                       transport=httpx.MockTransport(ncbi)))
    stop_runner()
    assert post(client, TP53, BAD).status_code == 422
    assert list(state.parent.glob(".ncbi-rate-*")) == []     # NCBI said no: nothing was created
    rid = post(client, TP53, KEY_A).json()["id"]               # accepted, waiting
    assert list(state.parent.glob(".ncbi-rate-*")) == []
    assert run_pending_once() == 1
    assert client.get(f"/downloads/{rid}").json()["state"] == "done"
    assert [p.name for p in state.parent.glob(".ncbi-rate-*")] == [f".ncbi-rate-{key_id(KEY_A)}"]


def test_a_rejected_key_never_appears_in_an_error(keyed):
    client, ncbi, _ = keyed
    stop_runner()
    rid = post(client, TP53, KEY_A).json()["id"]
    ncbi.refuse.add(KEY_A)                                  # revoked while waiting
    assert run_pending_once() == 1
    st = client.get(f"/downloads/{rid}").json()
    assert st["state"] == "failed" and st["error"]["code"] == "ncbi_api_key_rejected"
    assert KEY_A not in str(st) and files_containing(KEY_A) == [] and seq_keys.stored_ids() == []
    client_a = NcbiEutilsClient(rate_per_sec=1000, transport=httpx.MockTransport(
        lambda r: httpx.Response(418, text=f"teapot {KEY_A}"))).with_key(KEY_A)
    with pytest.raises(NcbiError) as info:
        client_a.fetch_window(GenomicWindow("NC_1.1", 1, 4))
    assert KEY_A not in str(info.value) and "***" in str(info.value)


def test_a_key_lost_in_a_restart_fails_the_download_with_its_own_code(keyed):
    client, _ncbi, _ = keyed
    stop_runner()
    rid = post(client, TP53, KEY_A).json()["id"]
    seq_keys.drop(rid)
    run_pending_once()
    assert client.get(f"/downloads/{rid}").json()["error"]["code"] == "ncbi_key_lost"
    again = post(client, TP53, KEY_A)                       # asked again, it runs
    assert again.status_code == 202
    run_pending_once()
    assert client.get(f"/downloads/{rid}").json()["state"] == "done"


def test_own_key_downloads_have_no_daily_quota_but_their_own_active_limit(keyed):
    client, _ncbi, limits = keyed
    stop_runner()
    limits.DOWNLOADS_PER_DAY, limits.SEQUENCES_IP_MAX_ACTIVE = 1, 2
    assert post(client, _variant(0)).status_code == 202
    assert post(client, _variant(1)).json()["detail"]["code"] == "daily_quota_exceeded"
    for i in (1, 2, 3):
        assert post(client, _variant(i), KEY_A).status_code == 202
    r = post(client, _variant(4), KEY_A)
    assert r.status_code == 429 and r.json()["detail"]["code"] == "too_many_active_downloads"
    assert r.json()["detail"]["lane"] == USER_KEY
    q = client.get("/downloads/quota").json()
    assert (q["used"], q["active"], q["own_key"]["active"], q["own_key"]["max_active"]) == (1, 1, 3, 3)


def test_queue_positions_are_per_group(keyed):
    client, _ncbi, limits = keyed
    stop_runner()
    limits.SEQUENCES_IP_MAX_ACTIVE = 0
    a = post(client, _variant(0)).json()
    b = post(client, _variant(1), KEY_A).json()
    c = post(client, _variant(2)).json()
    assert [a["queue_position"], b["queue_position"], c["queue_position"]] == [1, 1, 2]


def test_the_owner_can_move_a_waiting_download_to_their_key(keyed):
    client, ncbi, limits = keyed
    stop_runner()
    rid = post(client, TP53).json()["id"]
    other = post(client, TP53, KEY_B, **{"x-forwarded-for": "203.0.113.9"}).json()
    assert other["id"] == rid and other["own_ncbi_key"] is False and seq_keys.stored_ids() == []
    mine = post(client, TP53, KEY_A).json()
    assert mine["id"] == rid and mine["own_ncbi_key"] is True
    run_pending_once()
    assert {key for _m, key, _u in ncbi.seen} == {KEY_A}


def wait_for(condition, seconds: float = 10.0) -> None:
    end = time.time() + seconds
    while not condition():
        assert time.time() < end, "timed out"
        time.sleep(0.01)


def test_each_group_runs_side_by_side_and_one_download_per_key(keyed, monkeypatch):
    client, ncbi, limits = keyed
    stop_runner()
    limits.SEQUENCES_IP_MAX_ACTIVE = 0
    monkeypatch.setattr(settings_mod.settings, "DOWNLOADS_KEY_IP_MAX_ACTIVE", 0)
    monkeypatch.setattr(settings_mod.settings, "DOWNLOADS_SERVER_SLOTS", 2)
    monkeypatch.setattr(settings_mod.settings, "DOWNLOADS_KEY_SLOTS", 2)
    server = [post(client, _variant(i)).json()["id"] for i in range(3)]
    mine = [post(client, {**_variant(i), "action": "transcript"}, KEY_A).json()["id"]
            for i in range(2)]
    theirs = post(client, {**TP53, "action": "protein"}, KEY_B).json()["id"]
    ncbi.hold.clear()
    ran: list[int] = []
    runner = threading.Thread(target=lambda: ran.append(run_pending_once()))
    runner.start()

    def running():
        return {i for i in server + mine + [theirs] if read_status(i)["state"] == "running"}

    wait_for(lambda: len(running()) == 4)
    time.sleep(0.2)
    assert running() == {server[0], server[1], mine[0], theirs}    # mine[1] waits for its key
    ncbi.hold.set()
    runner.join(20)
    assert ran == [6]
    assert all(read_status(i)["state"] == "done" for i in server + mine + [theirs])
    assert ncbi.peak >= 2 and seq_keys.stored_ids() == []
    assert read_status(mine[1])["started"] >= read_status(mine[0])["started"]


def test_a_stopping_worker_keeps_the_key_with_the_requeued_download(keyed):
    from services import seq_runner
    client, ncbi, _ = keyed
    stop_runner()
    rid = post(client, TP53, KEY_A).json()["id"]
    ncbi.hold.clear()
    runner = threading.Thread(target=lambda: seq_runner.run_pending_once(stoppable=True))
    seq_runner._stop.clear()
    runner.start()
    wait_for(lambda: ncbi.active > 0)
    seq_runner._stop.set()
    ncbi.hold.set()
    runner.join(20)
    seq_runner._stop.clear()
    assert read_status(rid)["state"] == "queued" and seq_keys.load(rid) == KEY_A
    assert run_pending_once() == 1 and read_status(rid)["state"] == "done"


def test_users_keys_get_a_budget_each(tmp_path, monkeypatch):
    monkeypatch.setattr(settings_mod.settings, "NCBI_RATE_PER_S", 27.0)
    monkeypatch.setattr(settings_mod.settings, "NCBI_USER_KEY_RATE_PER_S", 9.0)
    base = NcbiEutilsClient(state_file=tmp_path / "rate", rate_per_sec=27.0)
    a, b = base.with_key(KEY_A), base.with_key(KEY_B)
    assert abs(a.rate_interval - 1 / 9) < 1e-9 and abs(base.rate_interval - 1 / 27) < 1e-9
    assert a._bucket._path != b._bucket._path != base._bucket._path
    assert a._bucket._path.name.endswith(key_id(KEY_A)) and KEY_A not in str(a._bucket._path)
    a.close()
    base._bucket.acquire()                                  # still usable after a key client closed
    base.close()


def test_open_indexes_are_shared_by_all_downloads(monkeypatch):
    monkeypatch.setattr(settings_mod.settings, "SEQUENCES_RESOLVE_WORKERS", 2)
    inside, peak, lock = [0], [0], threading.Lock()

    def work(who):
        with pool.running():
            for _ in range(20):
                with pool.index(who):
                    with lock:
                        inside[0] += 1
                        peak[0] = max(peak[0], inside[0])
                    time.sleep(0.001)
                    with lock:
                        inside[0] -= 1

    threads = [threading.Thread(target=work, args=(i,)) for i in range(6)]
    for t in threads:
        t.start()
    for t in threads:
        t.join(10)
    assert peak[0] == 2


def test_the_browser_may_send_the_key_header(keyed):
    client, _ncbi, _ = keyed
    r = client.options("/downloads", headers={
        "Origin": "https://example.org", "Access-Control-Request-Method": "POST",
        "Access-Control-Request-Headers": HEADER})
    assert r.status_code == 200 and HEADER.lower() in r.headers["access-control-allow-headers"].lower()


def test_a_download_that_starts_while_its_position_is_read_is_not_an_error(keyed, monkeypatch):
    from services import seq_results
    client, _ncbi, _ = keyed
    stop_runner()
    rid = post(client, TP53).json()["id"]
    real = seq_results.entries

    def started_meanwhile():
        seq_results.write_status(rid, state="running")
        return real()

    monkeypatch.setattr(seq_results, "entries", started_meanwhile)
    assert seq_results.queue_position(rid) == 1


@pytest.mark.parametrize("stopper", ["cancel", "stop"])
def test_a_cancel_or_stop_does_not_wait_for_the_rest_of_the_batch(tmp_path, stopper):
    from concurrent.futures import ThreadPoolExecutor

    from services.seq_export import _collect, _submit_windows
    sent = []

    def handler(request):
        sent.append(1)
        time.sleep(0.02)
        return httpx.Response(200, text=">x\nACGT\n")

    client = NcbiEutilsClient(rate_per_sec=1000, cache_mb=0, transport=httpx.MockTransport(handler))

    class Stop(Exception):
        pass

    def check():
        raise Stop()

    windows = [GenomicWindow(f"NC_{i}.1", 1, 4) for i in range(60)]
    pool = ThreadPoolExecutor(2)
    try:
        _, futures = _submit_windows(windows, pool, client)
        with pytest.raises(Stop):
            _collect(futures, time.monotonic() + 30, client, check)
    finally:
        pool.shutdown(wait=True, cancel_futures=True)       # what the export does on a stop
    assert len(sent) < 10
    client.close()


def test_a_cancelled_running_download_stops_between_fetches(keyed):
    client, ncbi, _ = keyed
    stop_runner()
    rid = post(client, TP53).json()["id"]
    ncbi.hold.clear()
    runner = threading.Thread(target=run_pending_once)
    runner.start()
    wait_for(lambda: ncbi.active > 0)
    assert client.delete(f"/downloads/{rid}").status_code == 204
    ncbi.hold.set()
    runner.join(20)
    assert not runner.is_alive() and client.get(f"/downloads/{rid}").status_code == 404


def test_a_refused_service_key_is_not_blamed_on_the_user(keyed, monkeypatch):
    client, ncbi, _ = keyed
    stop_runner()
    monkeypatch.setattr(settings_mod.settings, "NCBI_API_KEY", KEY_B)
    reset_ncbi_client(NcbiEutilsClient(rate_per_sec=1000, cache_mb=0,
                                       transport=httpx.MockTransport(ncbi)))
    ncbi.refuse.add(KEY_B)
    rid = post(client, TP53).json()["id"]
    run_pending_once()
    st = client.get(f"/downloads/{rid}").json()
    assert st["error"]["code"] == "ncbi_unavailable" and KEY_B not in str(st)


def test_downloads_on_the_service_key_split_its_budget_while_they_run(keyed, monkeypatch):
    from helpers.ncbi_eutils import get_ncbi_client
    client, ncbi, limits = keyed
    stop_runner()
    limits.SEQUENCES_IP_MAX_ACTIVE = 0
    monkeypatch.setattr(settings_mod.settings, "DOWNLOADS_SERVER_SLOTS", 2)
    ids = [post(client, _variant(i)).json()["id"] for i in range(2)]
    group = get_ncbi_client().share_group()
    ncbi.hold.clear()
    runner = threading.Thread(target=run_pending_once)
    runner.start()
    wait_for(lambda: all(read_status(i)["state"] == "running" for i in ids))
    wait_for(lambda: group.members == 2)                         # two running: half the budget each
    ncbi.hold.set()
    runner.join(20)
    assert all(read_status(i)["state"] == "done" for i in ids)
    assert group.members == 0                                    # and they gave it back


def test_quota_rate_is_the_share_a_download_asked_for_now_would_get(monkeypatch):
    """requests_per_s is the budget split with the downloads running now, not the whole pool."""
    import routers.downloads as dl

    class Pool:                                    # a 27 req/s budget
        rate_interval = 1 / 27

    def running(n, lane="server"):
        return [(None, {"state": "running", "lane": lane}) for _ in range(n)]

    monkeypatch.setattr(settings_mod.settings, "DOWNLOADS_SERVER_SLOTS", 3)
    rate = lambda ents: dl._rate(Pool(), dl._sharers(ents))  # noqa: E731
    assert rate([]) == 27.0                                        # nothing running: all of it
    assert rate(running(1)) == 13.5                                # one running: half each
    assert rate(running(2)) == 9.0
    assert rate(running(3)) == 9.0                                 # full: a queued one waits for a slot
    assert rate(running(2, "user_key")) == 27.0                    # own-key downloads use their own budget
    assert rate([(None, {"state": "queued"})]) == 27.0             # queued ones do not share yet
    assert dl._rate(type("Off", (), {"rate_interval": 0.0})(), 3) is None


def test_quota_route_reports_the_share_of_the_running_downloads(keyed):
    client, _ncbi, limits = keyed
    stop_runner()
    limits.SEQUENCES_IP_MAX_ACTIVE = 0
    rid = post(client, _variant(0)).json()["id"]
    assert client.get("/downloads/quota").json()["requests_per_s"] == 1000.0     # queued: shares nothing yet
    write_status(rid, state="running")
    assert client.get("/downloads/quota").json()["requests_per_s"] == 500.0      # one running: half


def test_a_full_container_makes_the_next_download_wait_in_the_queue(keyed, monkeypatch):
    import services.seq_runner as runner_mod
    client, ncbi, limits = keyed
    stop_runner()
    limits.SEQUENCES_IP_MAX_ACTIVE = 0
    monkeypatch.setattr(settings_mod.settings, "DOWNLOADS_SERVER_SLOTS", 2)
    monkeypatch.setattr(runner_mod, "memory_fraction", lambda: 0.9)       # above the 75% default
    ids = [post(client, _variant(i)).json()["id"] for i in range(2)]
    ncbi.hold.clear()
    runner = threading.Thread(target=run_pending_once)
    runner.start()
    wait_for(lambda: any(read_status(i)["state"] == "running" for i in ids))
    time.sleep(0.5)
    states = [read_status(i)["state"] for i in ids]
    assert sorted(states) == ["queued", "running"], states                # one runs, one waits
    monkeypatch.setattr(runner_mod, "memory_fraction", lambda: 0.2)       # memory is free again
    wait_for(lambda: all(read_status(i)["state"] == "running" for i in ids))
    ncbi.hold.set()
    runner.join(20)
    assert all(read_status(i)["state"] == "done" for i in ids)             # nobody was dropped


def test_memory_fraction_reads_the_container_limit(tmp_path, monkeypatch):
    import helpers.cgroup_mem as cg

    def files(current, limit, stat):
        (tmp_path / "cur").write_text(str(current))
        (tmp_path / "lim").write_text(str(limit))
        (tmp_path / "stat").write_text(stat)
        return (str(tmp_path / "cur"), str(tmp_path / "lim"), str(tmp_path / "stat"))

    gone = ("/nonexistent/a", "/nonexistent/b", "/nonexistent/c", "x")
    v2 = files(3000, 4000, "anon 1\ninactive_file 1000\n") + ("inactive_file",)
    monkeypatch.setattr(cg, "_V2", v2)
    monkeypatch.setattr(cg, "_V1", gone)
    assert cg.memory_fraction() == 0.5                    # 3000 used, 1000 of it droppable cache
    monkeypatch.setattr(cg, "_V2", files(3000, "max", "") + ("inactive_file",))
    assert cg.memory_fraction() is None                   # no limit set
    monkeypatch.setattr(cg, "_V2", gone)
    monkeypatch.setattr(cg, "_V1", files(900, 1000, "total_inactive_file 100\n") + ("total_inactive_file",))
    assert cg.memory_fraction() == 0.8                    # cgroup v1
    monkeypatch.setattr(cg, "_V1", gone)
    assert cg.memory_fraction() is None                   # not in a container
