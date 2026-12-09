"""tools/check_ncbi_rate.py against a local fake of NCBI: finds the rate where refusals begin."""
from __future__ import annotations

import collections
import http.server
import importlib.util
import sys
import threading
import time
from pathlib import Path

import pytest

SPEC = importlib.util.spec_from_file_location(
    "check_ncbi_rate", Path(__file__).resolve().parents[2] / "tools" / "check_ncbi_rate.py")
tool = importlib.util.module_from_spec(SPEC)
sys.modules["check_ncbi_rate"] = tool
SPEC.loader.exec_module(tool)

KEY = "k3y-FAKE-0123456789"


def fake_ncbi(limit: int, style: str = "429"):
    """Refuses a request when more than ``limit`` came in during the last second."""
    seen: collections.deque = collections.deque()
    lock = threading.Lock()

    class H(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def do_GET(self):
            now = time.monotonic()
            with lock:
                seen.append(now)
                while seen and seen[0] < now - 1.0:
                    seen.popleft()
                over = len(seen) > limit
            if over and style == "429":
                body, code = b'{"error":"API rate limit exceeded","api-key":"%s"}' % KEY.encode(), 429
            elif over:
                body, code = b'{"error":"API rate limit exceeded","api-key":"%s"}' % KEY.encode(), 200
            else:
                body, code = b'{"header":{"type":"einfo"}}', 200
            self.send_response(code)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *a):
            pass

    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_port}"


def run(monkeypatch, capsys, limit, style="429", extra=()):
    srv, base = fake_ncbi(limit, style)
    monkeypatch.setenv("NCBI_API_KEY", KEY)
    try:
        code = tool.main(["--base-url", base, "--seconds", "1.2", "--pause", "1.1",
                         *(extra or ["--min-rate", "10"])])
    finally:
        srv.shutdown()
    out = capsys.readouterr()
    assert KEY not in out.out + out.err                  # never printed, nor NCBI's echo of it
    return code, out.out


@pytest.mark.parametrize("style", ["429", "200"])
def test_it_finds_the_highest_clean_rate(monkeypatch, capsys, style):
    code, out = run(monkeypatch, capsys, limit=22, style=style)
    assert code == 0
    assert "highest rate with no refusal: 20/s (refused at 25/s)" in out
    assert "NCBI_RATE_PER_S=18" in out


def test_a_key_at_the_default_limit_is_told_to_keep_the_default(monkeypatch, capsys):
    code, out = run(monkeypatch, capsys, limit=11)
    assert code == 0 and "highest rate with no refusal: 10/s (refused at 12/s)" in out
    assert "default limit of about 10/s: keep NCBI_RATE_PER_S unset" in out


def test_refusals_right_at_10_with_clean_lower_rates_mean_the_default_limit(monkeypatch, capsys):
    """The server's real run: 5 of 50 refused at 10/s. Lower rates tell it from a smaller limit."""
    code, out = run(monkeypatch, capsys, limit=9, extra=["--max-rate", "10"])
    assert code == 0 and "highest rate with no refusal: 8/s (refused at 10/s)" in out
    assert "default limit of about 10/s" in out


def test_a_key_in_use_elsewhere_is_told_so(monkeypatch, capsys):
    code, out = run(monkeypatch, capsys, limit=3, extra=["--max-rate", "10"])
    assert code == 1 and "refused already at 6/s" in out


def test_it_stops_at_the_ceiling_it_was_given(monkeypatch, capsys):
    code, out = run(monkeypatch, capsys, limit=10_000, extra=["--max-rate", "20"])
    assert code == 0 and "highest rate with no refusal: 20/s (the 20/s ceiling" in out
    assert "25/s" not in out


def test_without_a_key_it_sends_nothing(monkeypatch, capsys):
    monkeypatch.delenv("NCBI_API_KEY", raising=False)
    assert tool.main(["--base-url", "http://127.0.0.1:9"]) == 2
    assert "NCBI_API_KEY is not set" in capsys.readouterr().err
