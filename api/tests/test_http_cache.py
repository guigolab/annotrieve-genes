"""ETag/Cache-Control by data version, and the gffread child limit."""
from __future__ import annotations

import subprocess
import sys

import helpers.gffread_runner as gr
import helpers.presence as presence_mod
import settings as settings_mod
from tests.test_presence_api import presence_client  # noqa: F401


def test_etag_cache_control_and_304(presence_client):  # noqa: F811
    client, _ = presence_client
    r = client.get("/hits", params={"names": "tp53"})
    assert r.status_code == 200
    assert r.headers["etag"] == 'W/"abc123"'
    assert r.headers["cache-control"] == "public, max-age=300"
    again = client.get("/hits", params={"names": "tp53"}, headers={"If-None-Match": r.headers["etag"]})
    assert again.status_code == 304 and again.content == b""
    assert again.headers["etag"] == r.headers["etag"]
    other = client.get("/hits", params={"names": "tp53"}, headers={"If-None-Match": 'W/"old"'})
    assert other.status_code == 200


def test_coverage_is_cached_by_data_version(presence_client):  # noqa: F811
    client, _ = presence_client
    r = client.get("/coverage", params={"taxids": "40674"})
    assert r.status_code == 200
    assert r.headers["etag"] == 'W/"abc123"'
    assert r.headers["cache-control"] == "public, max-age=300"
    again = client.get("/coverage", params={"taxids": "40674"}, headers={"If-None-Match": 'W/"abc123"'})
    assert again.status_code == 304


def test_revalidation_notices_a_newly_published_version(presence_client, monkeypatch):  # noqa: F811
    """A worker that only gets ``If-None-Match`` requests must not keep answering 304 forever."""
    import os
    import shutil
    import sqlite3

    client, root = presence_client
    monkeypatch.setattr(settings_mod.settings, "PRESENCE_RECHECK_S", 3600.0)
    first = client.get("/hits", params={"names": "tp53"})
    assert first.headers["etag"] == 'W/"abc123"'
    (root / "v2").mkdir()
    shutil.copy(root / "v1" / "presence.sqlite", root / "v2" / "presence.sqlite")
    conn = sqlite3.connect(root / "v2" / "presence.sqlite")
    conn.execute("UPDATE meta SET value='def456' WHERE key='data_version'")
    conn.commit()
    conn.close()
    (root / "next").symlink_to("v2")
    os.replace(root / "next", root / "current")            # atomic switch, as the publisher does
    presence_mod._VERSION_CHECKED = 0.0                    # the periodic look is due
    again = client.get("/hits", params={"names": "tp53"}, headers={"If-None-Match": first.headers["etag"]})
    assert again.status_code == 200
    assert again.headers["etag"] == 'W/"def456"' and again.json()["data_version"] == "def456"


def test_no_cache_headers_on_errors_health_and_other_methods(presence_client):  # noqa: F811
    client, _ = presence_client
    bad = client.get("/hits", params={"names": "tp53", "shape": "nope"})
    assert bad.status_code >= 400 and "etag" not in bad.headers
    assert "etag" not in client.get("/health").headers
    assert client.post("/hits", json={"names": ["tp53"]}).headers.get("etag") is None


def test_version_change_during_request_is_not_cached(presence_client, monkeypatch):  # noqa: F811
    client, _ = presence_client
    client.get("/health")
    seen = iter(["abc123", "newer"])
    import helpers.http_cache as hc
    monkeypatch.setattr(hc, "current_data_version", lambda: next(seen, "newer"))
    r = client.get("/hits", params={"names": "tp53"})
    assert r.headers["cache-control"] == "no-store" and "etag" not in r.headers


def test_max_age_zero_disables_cache_control(presence_client, monkeypatch):  # noqa: F811
    client, _ = presence_client
    monkeypatch.setattr(settings_mod.settings, "HTTP_CACHE_MAX_AGE_S", 0)
    r = client.get("/hits", params={"names": "tp53"})
    assert "cache-control" not in r.headers and r.headers["etag"]


def test_gffread_child_is_limited(monkeypatch):
    monkeypatch.setattr(settings_mod.settings, "GFFREAD_MAX_DATA_MB", 64)
    ok = subprocess.run([sys.executable, "-c", "x = bytearray(8 * 1024 * 1024)"],
                        preexec_fn=gr.limit_child, capture_output=True)
    assert ok.returncode == 0
    big = subprocess.run([sys.executable, "-c", "x = bytearray(400 * 1024 * 1024)"],
                         preexec_fn=gr.limit_child, capture_output=True)
    assert big.returncode != 0 and b"MemoryError" in big.stderr


def test_the_watcher_thread_keeps_the_version_fresh_and_304s_need_no_request_thread(
        presence_client, monkeypatch):  # noqa: F811
    import os
    import shutil
    import sqlite3
    import time

    import helpers.http_cache as hc
    client, root = presence_client
    assert presence_mod.version_watcher_running()                 # started by the lifespan
    monkeypatch.setattr(presence_mod, "VERSION_REFRESH_S", 0.05)
    etag = client.get("/hits", params={"names": "tp53"}).headers["etag"]

    def no_thread(*a, **k):
        raise AssertionError("a request thread was used for the version check")

    monkeypatch.setattr(hc, "run_in_threadpool", no_thread)
    time.sleep(0.2)
    for _ in range(5):
        assert client.get("/hits", params={"names": "tp53"},
                          headers={"If-None-Match": etag}).status_code == 304
    (root / "v2").mkdir()
    shutil.copy(root / "v1" / "presence.sqlite", root / "v2" / "presence.sqlite")
    conn = sqlite3.connect(root / "v2" / "presence.sqlite")
    conn.execute("UPDATE meta SET value='def456' WHERE key='data_version'")
    conn.commit()
    conn.close()
    (root / "next").symlink_to("v2")
    os.replace(root / "next", root / "current")
    deadline = time.monotonic() + 5
    while presence_mod.current_data_version() != "def456" and time.monotonic() < deadline:
        time.sleep(0.05)
    assert presence_mod.current_data_version() == "def456"        # no request needed
