#!/usr/bin/env python3
"""Find out how many requests per second an NCBI E-utilities API key really allows.

NCBI's default for a key is 10 requests per second; more is granted per key on request, and
nothing in the key says which limit it has. This sends a cheap request (``einfo``) at rising
rates, 5 seconds per rate, and stops at the first rate that NCBI refuses:

    set -a; . ./.env; set +a          # NCBI_API_KEY (and NCBI_EMAIL, NCBI_TOOL) from the .env
    python3 tools/check_ncbi_rate.py  # standard library only, nothing to install

The key comes from the environment only: never as an argument (it would show in ``ps``), and it
is never printed (NCBI's error replies echo it, so replies are not printed either).

It uses the key's whole budget for about 40 seconds. Anything else that uses the same key
(production downloads, including other machines) gets refused meanwhile, so run it when quiet.
It sends at most ``--max-rate`` requests per second (default 35) and stops at the first refusal.

The answer is the highest rate with no refusal at all. Use about 90% of it for
``NCBI_RATE_PER_S`` in the server's .env (27 for a key that is clean at 30). At 10 or less the
key has the default limit: leave ``NCBI_RATE_PER_S`` unset.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

DEFAULT_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
STEPS = (10, 15, 20, 25, 30, 35, 40)


def one_request(url: str, timeout: float) -> str:
    """"ok", "refused" (HTTP 429, or NCBI's rate-limit message in a 200 reply) or "error"."""
    req = urllib.request.Request(url, headers={"User-Agent": "annotrieve-xrefs-rate-check"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = resp.read(65536).decode("utf-8", "replace")
    except urllib.error.HTTPError as exc:
        return "refused" if exc.code == 429 else "error"
    except (urllib.error.URLError, OSError, TimeoutError):
        return "error"
    if "rate limit exceeded" in body.lower():     # old-style refusal: a 200 with an error body
        return "refused"
    try:
        json.loads(body)
    except ValueError:
        return "error"
    return "ok"


def run_step(url: str, rate: int, seconds: float, timeout: float) -> dict[str, int]:
    """Send ``rate`` requests per second, evenly spaced, for ``seconds``."""
    counts = {"ok": 0, "refused": 0, "error": 0}
    lock = threading.Lock()

    def job() -> None:
        result = one_request(url, timeout)
        with lock:
            counts[result] += 1

    n = int(rate * seconds)
    t0 = time.monotonic()
    with ThreadPoolExecutor(max_workers=max(8, rate)) as pool:
        for i in range(n):
            wait = t0 + i / rate - time.monotonic()
            if wait > 0:
                time.sleep(wait)
            pool.submit(job)
    return counts


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--max-rate", type=int, default=35, help="never send faster than this (default 35)")
    ap.add_argument("--seconds", type=float, default=5.0, help="seconds per rate (default 5)")
    ap.add_argument("--pause", type=float, default=3.0, help="seconds between rates (default 3)")
    ap.add_argument("--timeout", type=float, default=15.0)
    ap.add_argument("--base-url", default=DEFAULT_BASE, help=argparse.SUPPRESS)   # tests
    args = ap.parse_args(argv)

    key = os.environ.get("NCBI_API_KEY", "").strip()
    if not key:
        print("NCBI_API_KEY is not set in the environment (see the top of this file)",
              file=sys.stderr)
        return 2
    query = {"db": "nuccore", "retmode": "json", "api_key": key,
             "tool": os.environ.get("NCBI_TOOL", "annotrieve") or "annotrieve"}
    if os.environ.get("NCBI_EMAIL"):
        query["email"] = os.environ["NCBI_EMAIL"]
    url = f"{args.base_url.rstrip('/')}/einfo.fcgi?{urllib.parse.urlencode(query)}"

    clean = 0
    first_refused = None
    steps = [r for r in STEPS if r <= args.max_rate]
    print(f"key found; testing {steps} requests/s, {args.seconds:g} s each")
    for n, rate in enumerate(steps):
        if n:
            time.sleep(args.pause)                       # let NCBI's window empty
        c = run_step(url, rate, args.seconds, args.timeout)
        print(f"{rate:>3}/s: {c['ok']} ok, {c['refused']} refused, {c['error']} other errors")
        if c["refused"]:
            first_refused = rate
            break
        if c["error"]:
            print("network errors: the result would not be reliable; stopping", file=sys.stderr)
            return 1
        clean = rate
    if clean == 0:
        print("\nrefused already at the first rate: this key is limited below 10/s, or in use "
              "elsewhere right now")
        return 1
    print(f"\nhighest rate with no refusal: {clean}/s"
          + (f" (refused at {first_refused}/s)" if first_refused else f" (the {steps[-1]}/s "
                                                                      "ceiling of this run)"))
    if clean > 10:
        print(f"suggestion: NCBI_RATE_PER_S={int(clean * 0.9)} in the server's .env")
    else:
        print("this key behaves like the default 10/s: keep NCBI_RATE_PER_S unset (9/s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
