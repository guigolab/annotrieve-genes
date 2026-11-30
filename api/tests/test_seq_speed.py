"""Speed-up pieces of the FASTA export: prlimit wrapper, in-memory record parsing, grouping."""
from __future__ import annotations

import subprocess
import sys
from types import SimpleNamespace

import pytest

import settings as settings_mod
from helpers import gffread_runner as gr
from helpers.gffread_runner import GffreadError, parse_fasta_records
from services.seq_export import _group_jobs


def test_limited_child_keeps_the_data_limit(monkeypatch):
    monkeypatch.setattr(settings_mod.settings, "GFFREAD_MAX_DATA_MB", 64)
    cmd, preexec = gr._limited([sys.executable, "-c", "x = bytearray(400 * 1024 * 1024)"])
    if preexec:
        pytest.skip("prlimit is not installed")
    big = subprocess.run(cmd, capture_output=True)
    assert big.returncode != 0 and b"MemoryError" in big.stderr
    cmd, _ = gr._limited([sys.executable, "-c", "x = bytearray(8 * 1024 * 1024)"])
    assert subprocess.run(cmd, capture_output=True).returncode == 0


def test_limited_child_gets_oom_score(monkeypatch):
    monkeypatch.setattr(settings_mod.settings, "GFFREAD_MAX_DATA_MB", 0)
    cmd, preexec = gr._limited(["cat", "/proc/self/oom_score_adj"])
    if preexec:
        pytest.skip("prlimit is not installed")
    assert subprocess.run(cmd, capture_output=True, text=True).stdout.strip() == "1000"


def test_limited_without_prlimit_falls_back(monkeypatch):
    monkeypatch.setattr(gr.shutil, "which", lambda _name: None)
    assert gr._limited(["gffread"]) == (["gffread"], True)


def test_parse_fasta_records(tmp_path):
    f = tmp_path / "raw.fa"
    f.write_bytes(b">t1 CDS=1-8\nACGT\nAC\n>t2\nTT\n")
    got = parse_fasta_records(f, header_for_id={"t1": "A|t1", "t2": "A|t2"})
    assert got == {"t1": (b">A|t1\nACGT\nAC\n", 6), "t2": (b">A|t2\nTT\n", 2)}


def test_parse_fasta_records_rejects_unknown_and_duplicates(tmp_path):
    f = tmp_path / "raw.fa"
    f.write_bytes(b">zzz\nAC\n")
    with pytest.raises(GffreadError):
        parse_fasta_records(f, header_for_id={"t1": "x"})
    f.write_bytes(b">t1\nAC\n>t1\nAC\n")
    with pytest.raises(GffreadError):
        parse_fasta_records(f, header_for_id={"t1": "x"})


def job(ord_, tids, buffer_bp=0):
    chosen = [SimpleNamespace(transcript_id=t) for t in tids]
    return SimpleNamespace(gene=SimpleNamespace(ord=ord_), res=SimpleNamespace(chosen=chosen),
                           buffer_bp=buffer_bp)


def test_group_by_annotation_and_buffer():
    a, b, c, d = job(1, ["a"]), job(2, ["b"]), job(1, ["c"]), job(1, ["d"], buffer_bp=50)
    groups = _group_jobs([a, b, c, d])
    assert [[j for j in g] for g in groups] == [[a, c], [b], [d]]


def test_repeated_transcript_id_starts_a_new_group():
    a, b, c = job(1, ["t1"]), job(1, ["t2"]), job(1, ["t1"])
    assert _group_jobs([a, b, c]) == [[a, b], [c]]


def test_group_failure_retries_each_gene(monkeypatch):
    from services import seq_export as se

    calls = []

    def fake(jobs, req, work, deadline, tm):
        calls.append(len(jobs))
        if len(jobs) > 1:
            raise GffreadError("gffread_failed", "bad gene in the group")
        if jobs[0].gid == "g2":
            raise GffreadError("gffread_failed", "bad gene")
        return {jobs[0].gid: {"ok": (b"", 0)}}

    monkeypatch.setattr(se, "_gffread_jobs", fake)
    jobs = [SimpleNamespace(gid=f"g{i}") for i in (1, 2, 3)]
    out = se._run_group(jobs, None, None, 0, None)
    assert calls == [3, 1, 1, 1]
    assert isinstance(out["g2"], GffreadError) and out["g1"] == {"ok": (b"", 0)} and "g3" in out


def test_unavailable_gffread_is_not_retried(monkeypatch):
    from services import seq_export as se

    def fake(jobs, *_a):
        raise GffreadError("gffread_unavailable", "no gffread")

    monkeypatch.setattr(se, "_gffread_jobs", fake)
    out = se._run_group([SimpleNamespace(gid="g1"), SimpleNamespace(gid="g2")], None, None, 0, None)
    assert all(isinstance(v, GffreadError) for v in out.values())


from tests.test_sequences_api import TP53, dl, seq_client  # noqa: E402,F401


def test_download_reports_timings(seq_client):
    client, _ = seq_client
    r = dl(client, TP53)
    assert r.status_code == 200
    st = client.get(f"/downloads/{r.id}").json()
    t = st["timings"]
    assert {"resolve_s", "fetch_s", "gffread_s", "files_s", "write_s", "wait_s", "total_s"} <= set(t)
    assert t["total_s"] >= t["resolve_s"] >= 0
