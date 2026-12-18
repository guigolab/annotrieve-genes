"""Speed-up pieces of the FASTA export: prlimit wrapper, in-memory record parsing, grouping."""
from __future__ import annotations

import subprocess
import sys
import time
from types import SimpleNamespace

import pytest

import settings as settings_mod
from helpers import gffread_runner as gr
from helpers.gffread_runner import GffreadError, parse_fasta_records
from services.seq_export import _group_jobs
from tests.test_sequences_api import seq_client  # noqa: F401  (fixture)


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

    def fake(jobs, req, work, deadline):
        calls.append(len(jobs))
        if len(jobs) > 1:
            raise GffreadError("gffread_failed", "bad gene in the group")
        if jobs[0].gid == "g2":
            raise GffreadError("gffread_failed", "bad gene")
        return {jobs[0].gid: {"ok": (b"", 0)}}

    monkeypatch.setattr(se, "_gffread_jobs", fake)
    jobs = [SimpleNamespace(gid=f"g{i}") for i in (1, 2, 3)]
    out = se._run_group(jobs, None, None, 0)
    assert calls == [3, 1, 1, 1]
    assert isinstance(out["g2"], GffreadError) and out["g1"] == {"ok": (b"", 0)} and "g3" in out


def test_unavailable_gffread_is_not_retried(monkeypatch):
    from services import seq_export as se

    def fake(jobs, *_a):
        raise GffreadError("gffread_unavailable", "no gffread")

    monkeypatch.setattr(se, "_gffread_jobs", fake)
    out = se._run_group([SimpleNamespace(gid="g1"), SimpleNamespace(gid="g2")], None, None, 0)
    assert all(isinstance(v, GffreadError) for v in out.values())



# --- fair queue --------------------------------------------------------------------------------------

def _queue(tmp_path, monkeypatch, jobs, window=3600):
    """jobs: [(id, owner, seq)] written as queued downloads."""
    from services import seq_results as sr
    monkeypatch.setattr(settings_mod.settings, "SEQUENCES_RESULTS_DIR", str(tmp_path))
    monkeypatch.setattr(settings_mod.settings, "DOWNLOADS_FAIR_WINDOW_S", window)
    for rid, owner, seq in jobs:
        sr.write_status(rid, create=True, state="queued", owner=owner, seq=seq)
    return sr


A, B = "a" * 16, "b" * 16
ID1, ID2, ID3, ID4 = ("0" * 19 + str(i) for i in (1, 2, 3, 4))


def test_without_usage_the_oldest_goes_first(tmp_path, monkeypatch):
    sr = _queue(tmp_path, monkeypatch, [(ID1, A, 1), (ID2, B, 2)])
    assert sr.next_queued() == ID1


def test_the_least_served_client_goes_first(tmp_path, monkeypatch):
    sr = _queue(tmp_path, monkeypatch, [(ID1, A, 1), (ID2, A, 2), (ID3, B, 3)])
    sr.record_usage(A, 200.0)
    assert sr.next_queued() == ID3                      # B has used nothing, A used 200 s
    assert sr.next_queued(exclude={ID3}) == ID1         # then A's oldest
    assert [sr.queue_position(i) for i in (ID3, ID1, ID2)] == [1, 2, 3]


def test_old_usage_stops_counting(tmp_path, monkeypatch):
    sr = _queue(tmp_path, monkeypatch, [(ID1, A, 1), (ID2, B, 2)], window=1)
    sr.record_usage(A, 500.0)
    import time
    time.sleep(1.1)
    assert sr.next_queued() == ID1                      # the window passed: back to oldest first


def test_window_zero_is_first_come_first_served(tmp_path, monkeypatch):
    sr = _queue(tmp_path, monkeypatch, [(ID1, A, 1), (ID2, B, 2)], window=0)
    sr.record_usage(A, 500.0)
    assert sr.next_queued() == ID1


def test_runner_charges_the_client(seq_client):
    from tests.test_sequences_api import TP53, dl
    from services import seq_results as sr
    client, _ = seq_client
    r = dl(client, TP53)
    assert r.status_code == 200
    owner = sr.read_status(r.id)["owner"]
    assert sr._usage_seconds(owner, __import__("time").time()) > 0


# --- genomic action (gffread -u) ---------------------------------------------------------------------

def test_genomic_runs_gffread_u_with_flank_and_without_exon_coords(monkeypatch, tmp_path):
    seen = {}

    class Done:
        returncode, stderr, stdout = 0, "", ""

    def fake_run(cmd, **_kw):
        seen["cmd"] = cmd
        (tmp_path / "out.fa").write_text(">t1\nACGT\n")
        return Done()

    monkeypatch.setattr(gr, "gffread_bin", lambda: "gffread")
    monkeypatch.setattr(gr.subprocess, "run", fake_run)
    gr.run_gffread(gff_path=tmp_path / "a.gff3", fasta_path=tmp_path / "g.fa", out_path=tmp_path / "out.fa",
                   action=gr.SequenceAction.genomic, buffer_bp=200, include_exon_coords=True)
    cmd = seen["cmd"]
    tail = cmd[cmd.index("gffread"):]
    assert "-u" in tail and "--w-add" in tail and tail[tail.index("--w-add") + 1] == "200"
    assert "-W" not in tail and "-x" not in tail and "-w" not in tail


def test_flank_is_refused_for_cds_but_allowed_for_genomic(tmp_path):
    with pytest.raises(GffreadError):
        gr.run_gffread(gff_path=tmp_path / "a", fasta_path=tmp_path / "g", out_path=tmp_path / "o",
                       action=gr.SequenceAction.cds, buffer_bp=5)


def test_a_genomic_download_with_flank_is_accepted(seq_client):
    from tests.test_sequences_api import TP53, dl, estimate
    client, _ = seq_client
    body = {**TP53, "action": "genomic", "buffer_bp": 50}
    assert estimate(client, body).status_code == 200
    r = dl(client, body)
    assert r.status_code == 200 and "buffer=50" in r.text


# --- the export fetches several batches of NCBI windows at once -------------------------------

TP53 = {"action": "cds", "query": {"names": ["tp53"], "alias": "off"}}


def _export(tmp_path, *, depth, threads=8, batch_genes=1, fetch=None, check=None):
    """run_export of the fixture's tp53 genes, one gene per batch; returns (result, out_dir)."""
    from helpers.ncbi_eutils import get_ncbi_client
    from services import seq_export as se
    from services.seq_request import parse_request
    from services.seq_source import Source

    s = settings_mod.settings
    s.SEQUENCES_FETCH_BATCHES, s.SEQUENCES_BATCH_GENES = depth, batch_genes
    req = parse_request(dict(TP53))
    src = Source(req)
    out = tmp_path / f"out-{depth}"
    try:
        result = se.run_export(req, src.items(), out_dir=out, total=None, progress=None,
                               client=get_ncbi_client(), fetch_threads=threads,
                               check=check or (lambda: None), data_version=src.data_version,
                               catalogue_date=src.catalogue_date)
        return result, out
    finally:
        src.close()


@pytest.fixture()
def fetch_batches(seq_client):
    saved = settings_mod.settings.SEQUENCES_FETCH_BATCHES
    yield
    settings_mod.settings.SEQUENCES_FETCH_BATCHES = saved


def test_the_result_does_not_depend_on_how_many_batches_are_fetched_at_once(
        seq_client, fetch_batches, tmp_path):
    outputs = {}
    for depth in (1, 2, 4):
        result, out = _export(tmp_path, depth=depth)
        assert result.n_genes >= 3                      # several batches, so they can overlap
        outputs[depth] = ((out / "result.fa").read_bytes(), result.n_sequences)
    assert outputs[2] == outputs[1] and outputs[4] == outputs[1]


def test_batches_are_fetched_together_each_with_its_share_of_the_threads(
        seq_client, fetch_batches, tmp_path, monkeypatch):
    import threading

    from services import seq_export as se

    real, lock = se._fetch_windows, threading.Lock()
    state = {"now": 0, "max": 0, "threads": set()}

    def slow(windows, deadline, client, threads, check):
        with lock:
            state["now"] += 1
            state["max"] = max(state["max"], state["now"])
            state["threads"].add(threads)
        time.sleep(0.15)
        try:
            return real(windows, deadline, client, threads, check)
        finally:
            with lock:
                state["now"] -= 1

    monkeypatch.setattr(se, "_fetch_windows", slow)
    for depth, expected_threads in ((1, 8), (2, 4)):
        state.update(now=0, max=0, threads=set())
        _export(tmp_path, depth=depth, threads=8)
        assert state["max"] == depth and state["threads"] == {expected_threads}, depth


def test_a_failed_fetch_ends_the_export_and_leaves_no_partial_files(
        seq_client, fetch_batches, tmp_path, monkeypatch):
    from services import seq_export as se
    from services.seq_resolve import SeqError

    real, calls = se._fetch_windows, []

    def failing(windows, deadline, client, threads, check):
        calls.append(1)
        if len(calls) == 2:
            raise SeqError("ncbi_unavailable", "NCBI refused the key", status=503)
        return real(windows, deadline, client, threads, check)

    monkeypatch.setattr(se, "_fetch_windows", failing)
    with pytest.raises(SeqError, match="refused"):
        _export(tmp_path, depth=2)
    assert sorted(p.name for p in (tmp_path / "out-2").iterdir()) == []


def test_a_cancel_between_fetches_stops_the_export(seq_client, fetch_batches, tmp_path):
    class Cancelled(Exception):
        pass

    seen = []

    def check():
        seen.append(1)
        if len(seen) > 3:
            raise Cancelled()

    with pytest.raises(Cancelled):
        _export(tmp_path, depth=2, check=check)
    assert sorted(p.name for p in (tmp_path / "out-2").iterdir()) == []
