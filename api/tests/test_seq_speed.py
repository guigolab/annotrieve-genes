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


# --- the export queues the NCBI windows of several batches on one pool --------------------------

TP53 = {"action": "cds", "query": {"names": ["tp53"], "alias": "off"}}


def _export(tmp_path, *, depth, threads=8, batch_genes=1, check=None, name=None):
    """run_export of the fixture's tp53 genes, one gene per batch; returns (result, out_dir)."""
    from helpers.ncbi_eutils import get_ncbi_client
    from services import seq_export as se
    from services.seq_request import parse_request
    from services.seq_source import Source

    s = settings_mod.settings
    s.SEQUENCES_FETCH_BATCHES, s.SEQUENCES_BATCH_GENES = depth, batch_genes
    req = parse_request(dict(TP53))
    src = Source(req)
    out = tmp_path / (name or f"out-{depth}")
    try:
        result = se.run_export(req, src.items(), out_dir=out, total=None, progress=None,
                               client=get_ncbi_client(), fetch_threads=threads,
                               check=check or (lambda: None), data_version=src.data_version,
                               catalogue_date=src.catalogue_date)
        return result, out
    finally:
        src.close()


def _no_export_threads():
    import threading
    return [t.name for t in threading.enumerate() if t.name.startswith("seq-")] == []


@pytest.fixture()
def fetch_batches(seq_client):
    s = settings_mod.settings
    saved = s.SEQUENCES_FETCH_BATCHES
    yield
    s.SEQUENCES_FETCH_BATCHES = saved


def test_the_result_does_not_depend_on_how_many_batches_are_kept_ahead(
        seq_client, fetch_batches, tmp_path):
    outputs = {}
    for depth in (1, 2, 4):
        result, out = _export(tmp_path, depth=depth)
        assert result.n_genes >= 4                      # several batches, so they can overlap
        outputs[depth] = ((out / "result.fa").read_bytes(),
                          (out / "manifest.tsv").read_text().splitlines()[-result.n_genes:])
    assert outputs[2] == outputs[1] and outputs[4] == outputs[1]
    assert _no_export_threads()


def test_windows_arriving_out_of_order_are_still_written_in_request_order(
        seq_client, fetch_batches, tmp_path, monkeypatch):
    import threading

    from helpers.ncbi_eutils import NcbiEutilsClient

    _, out = _export(tmp_path, depth=3, name="plain")
    plain = (out / "result.fa").read_bytes()

    real, lock, n = NcbiEutilsClient.fetch_window, threading.Lock(), [0]

    def late_first(self, window, **kw):
        with lock:
            n[0] += 1
            mine = n[0]
        time.sleep(max(0.0, 0.25 - 0.04 * mine))         # the first requests answer last
        return real(self, window, **kw)

    monkeypatch.setattr(NcbiEutilsClient, "fetch_window", late_first)
    _, out = _export(tmp_path, depth=3, name="shuffled")
    assert (out / "result.fa").read_bytes() == plain and n[0] >= 4


def test_batches_are_queued_ahead_but_only_as_far_as_the_setting_allows(
        seq_client, fetch_batches, tmp_path, monkeypatch):
    import threading

    from helpers.ncbi_eutils import NcbiEutilsClient
    from services import seq_export as se
    from tests.test_sequences_api import fake_gffread

    lock = threading.Lock()
    state = {"fetched": 0, "written": 0, "ahead": 0, "together": 0, "now": 0}
    real = NcbiEutilsClient.fetch_window

    def counted(self, window, **kw):
        with lock:
            state["fetched"] += 1
            state["now"] += 1
            state["together"] = max(state["together"], state["now"])
            state["ahead"] = max(state["ahead"], state["fetched"] - state["written"])
        time.sleep(0.05)
        try:
            return real(self, window, **kw)
        finally:
            with lock:
                state["now"] -= 1

    def slow_gffread(**kw):
        time.sleep(0.1)                                   # writing is slower than fetching
        fake_gffread(**kw)
        with lock:
            state["written"] += 1

    monkeypatch.setattr(NcbiEutilsClient, "fetch_window", counted)
    monkeypatch.setattr(se, "run_gffread", slow_gffread)
    ahead = {}
    for depth in (1, 3):
        state.update(fetched=0, written=0, ahead=0, together=0, now=0)
        result, _ = _export(tmp_path, depth=depth)
        ahead[depth] = (state["ahead"], state["together"])
        assert state["fetched"] == result.n_genes
    # the batch being written plus the setting's batches ahead, never more
    assert ahead[1][0] <= 2 and ahead[1][0] < ahead[3][0] <= 4
    assert ahead[3][1] >= 2                               # requests of several batches overlap


def test_a_refused_key_ends_the_export_and_leaves_no_files_or_threads(
        seq_client, fetch_batches, tmp_path, monkeypatch):
    from helpers.ncbi_eutils import NcbiError, NcbiEutilsClient
    from services.seq_resolve import SeqError

    real, calls = NcbiEutilsClient.fetch_window, []

    def refusing(self, window, **kw):
        calls.append(1)
        if len(calls) == 2:
            raise NcbiError("ncbi_api_key_rejected", "key refused", status=401)
        return real(self, window, **kw)

    monkeypatch.setattr(NcbiEutilsClient, "fetch_window", refusing)
    with pytest.raises(SeqError) as exc:
        _export(tmp_path, depth=3)
    assert exc.value.code == "ncbi_unavailable"
    assert list((tmp_path / "out-3").iterdir()) == [] and _no_export_threads()


def test_a_cancel_stops_the_export_and_leaves_no_files_or_threads(
        seq_client, fetch_batches, tmp_path):
    class Cancelled(Exception):
        pass

    seen = []

    def check():
        seen.append(1)
        if len(seen) > 3:
            raise Cancelled()

    with pytest.raises(Cancelled):
        _export(tmp_path, depth=3, check=check)
    assert list((tmp_path / "out-3").iterdir()) == [] and _no_export_threads()


def test_a_file_that_cannot_be_opened_is_reported_as_it_is_and_cleaned_up(
        seq_client, fetch_batches, tmp_path, monkeypatch):
    import builtins

    real_open = builtins.open

    def failing_open(file, *a, **kw):
        if str(file).endswith("manifest.tsv.part"):
            raise OSError(28, "No space left on device")
        return real_open(file, *a, **kw)

    with monkeypatch.context() as m:
        m.setattr(builtins, "open", failing_open)
        with pytest.raises(OSError, match="No space"):
            _export(tmp_path, depth=3)
    assert list((tmp_path / "out-3").iterdir()) == [] and _no_export_threads()
