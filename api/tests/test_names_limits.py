"""Concurrency gate of /names: N at once per worker, then 503 names_busy."""
from __future__ import annotations

from fastapi.testclient import TestClient

import helpers.concurrency as conc
from main import create_app


def test_names_gate_refuses_when_all_slots_are_taken_and_frees_them(monkeypatch):
    sem = conc.threading.Semaphore(1)
    monkeypatch.setattr(conc, "_NAMES_SEMAPHORE", sem)
    with TestClient(create_app()) as client:
        sem.acquire()
        r = client.get("/names", params={"prefix": "tp5"})
        sem.release()
        assert r.status_code == 503 and r.headers["retry-after"] == "2"
        assert r.json()["detail"]["code"] == "names_busy"
        for _ in range(3):                    # the slot is given back after every request
            r = client.get("/names", params={"prefix": "tp5"})
            assert r.json().get("detail", {}).get("code") != "names_busy"
    assert sem.acquire(blocking=False)


def test_default_is_four_per_worker():
    from settings import settings
    assert settings.NAMES_MAX_INFLIGHT == 4
