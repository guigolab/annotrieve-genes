"""/downloads (queue, quota, gzip FASTA), /transcripts (new index only)."""
from __future__ import annotations

import gzip
import sqlite3
import time
from pathlib import Path
from unittest.mock import patch
from urllib.parse import parse_qsl

import httpx
import pysam
import pytest
from fastapi.testclient import TestClient

from gene_corpus.serve_build_cli import main as serve_build_main
from gene_corpus.tests.test_presence_from_sidecars import corpus
from helpers.gffread_runner import SequenceAction
from helpers.ncbi_eutils import NcbiEutilsClient, close_ncbi_client, reset_ncbi_client

# Gene 1 (chr1:100-150): tx1a exon 100-150, CDS 110-150 (spliced 51, CDS 41, 1 exon);
#                        tx1b exons 100-120 + 130-150, CDS 100-120 + 130-140 (spliced 42, CDS 32, 2 exons).
GENE1 = """\
chr1	s	gene	100	150	.	+	.	ID=gene-1
chr1	s	mRNA	100	150	.	+	.	ID=tx1a;Parent=gene-1
chr1	s	exon	100	150	.	+	.	Parent=tx1a
chr1	s	CDS	110	150	.	+	0	Parent=tx1a
chr1	s	mRNA	100	150	.	+	.	ID=tx1b;Parent=gene-1
chr1	s	exon	100	120	.	+	.	Parent=tx1b
chr1	s	exon	130	150	.	+	.	Parent=tx1b
chr1	s	CDS	100	120	.	+	0	Parent=tx1b
chr1	s	CDS	130	140	.	+	0	Parent=tx1b
"""
# Gene 2 (indexed as chr1:200-250) is coding and its transcript reaches 300, beyond the gene.
GENE2_CODING = """\
chr1	s	gene	200	250	.	+	.	ID=gene-2
chr1	s	mRNA	200	300	.	+	.	ID=tx2;Parent=gene-2
chr1	s	exon	200	250	.	+	.	Parent=tx2
chr1	s	exon	270	300	.	+	.	Parent=tx2
chr1	s	CDS	210	250	.	+	0	Parent=tx2
chr1	s	CDS	270	290	.	+	0	Parent=tx2
"""
GENE2_NONCODING = """\
chr1	s	gene	200	250	.	+	.	ID=gene-2
chr1	s	lnc_RNA	200	250	.	+	.	ID=tx2;Parent=gene-2
chr1	s	exon	200	250	.	+	.	Parent=tx2
"""


def write_tabix(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = sorted((ln.split("\t") for ln in text.splitlines() if ln.strip()),
                  key=lambda c: (c[0], int(c[3])))
    plain = path.with_suffix(".gff")
    plain.write_text("\n".join("\t".join(c) for c in rows) + "\n")
    pysam.tabix_compress(str(plain), str(path), force=True)
    pysam.tabix_index(str(path), preset="gff", force=True)
    plain.unlink()


def fake_gffread(*, gff_path, fasta_path, out_path, action, buffer_bp=0,
                 include_exon_coords=False, timeout_s=None):
    fake_gffread.calls += 1
    ids = []
    for line in Path(gff_path).read_text().splitlines():
        cols = line.split("\t")
        if len(cols) >= 9 and cols[2] in {"mRNA", "transcript", "lnc_RNA"}:
            ids.append(dict(p.split("=", 1) for p in cols[8].split(";") if "=" in p)["ID"])
    with open(out_path, "w") as fh:
        for tid in ids:
            fh.write(f">{tid}\nACGTACGT\n")


fake_gffread.calls = 0


def mock_ncbi() -> NcbiEutilsClient:
    def handler(request: httpx.Request) -> httpx.Response:
        p = dict(parse_qsl(request.content.decode()))
        n = int(p["seq_stop"]) - int(p["seq_start"]) + 1
        return httpx.Response(200, text=">chr1\n" + ("ACGT" * (n // 4 + 1))[:n] + "\n")
    return NcbiEutilsClient(rate_per_sec=1000, cache_mb=0, transport=httpx.MockTransport(handler))


@pytest.fixture()
def seq_client(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    import settings as settings_mod
    from helpers import presence as presence_mod
    from main import create_app

    work = corpus(tmp_path)
    assert serve_build_main(["build", "--work-dir", str(work)]) == 0
    assert serve_build_main(["loci", "--work-dir", str(work)]) == 0
    version = (work / "serve" / "current").resolve()
    ann_root = tmp_path / "annotations"
    conn = sqlite3.connect(version / "presence.sqlite")
    for aid, in conn.execute("SELECT annotation_id FROM annotation").fetchall():
        gene2 = GENE2_NONCODING if aid == "ann1" else GENE2_CODING
        write_tabix(ann_root / "9606" / "GCF_000001405.40" / f"{aid}.gff.gz", GENE1 + gene2)
        conn.execute("UPDATE annotation SET gff_path=? WHERE annotation_id=?",
                     (f"/gff/{aid}.gff.gz", aid))
    conn.commit()
    conn.close()

    s = settings_mod.settings
    saved = {k: getattr(s, k) for k in ("PRESENCE_DIR", "ANNOTATIONS_DIR", "SEQUENCES_RESULTS_DIR",
                                        "SEQUENCES_MAX_SEQUENCES", "SEQUENCES_BATCH_GENES",
                                        "NCBI_WORKERS", "SEQUENCES_DEADLINE_S", "DOWNLOADS_PER_DAY",
                                        "DOWNLOADS_POLL_S", "DOWNLOADS_LOCK_FILE",
                                        "DOWNLOADS_KEY_DIR",
                                        "SEQUENCES_MAX_GENES")}
    s.PRESENCE_DIR = str(work / "serve")
    s.ANNOTATIONS_DIR = str(ann_root)
    s.SEQUENCES_RESULTS_DIR = str(tmp_path / "results")
    s.SEQUENCES_MAX_SEQUENCES = 200
    s.SEQUENCES_BATCH_GENES = 3
    s.NCBI_WORKERS = 1
    s.SEQUENCES_DEADLINE_S = 60.0
    s.SEQUENCES_MAX_GENES = 200
    s.DOWNLOADS_PER_DAY = 0                      # the quota has its own tests
    s.DOWNLOADS_POLL_S = 0.02
    s.DOWNLOADS_LOCK_FILE = str(tmp_path / "downloads.lock")
    s.DOWNLOADS_KEY_DIR = str(tmp_path / "keys")
    presence_mod.close_presence()
    close_ncbi_client()
    reset_ncbi_client(mock_ncbi())
    fake_gffread.calls = 0
    with patch("services.seq_export.run_gffread", side_effect=fake_gffread):
        with TestClient(create_app()) as client:
            yield client, work
    close_ncbi_client()
    presence_mod.close_presence()
    for k, v in saved.items():
        setattr(s, k, v)


def headers(fasta: str) -> list[str]:
    return [ln[1:] for ln in fasta.splitlines() if ln.startswith(">")]


class Reply:
    """A finished download seen as one reply: the FASTA text and its headers."""

    def __init__(self, resp, text: str) -> None:
        self.status_code, self.headers, self.text = 200, resp.headers, text
        self.id = resp.headers["X-Download-Id"]


def dl(client, body, headers=None, wait: float = 30.0):
    """POST /downloads, wait for the queue, fetch the FASTA. A refusal or failure is returned as is."""
    r = client.post("/downloads", json=body, headers=headers or {})
    if r.status_code not in (200, 202):
        return r
    st = r.json()
    end = time.time() + wait
    while st["state"] in ("queued", "running") and time.time() < end:
        time.sleep(0.02)
        st = client.get(f"/downloads/{st['id']}").json()
    f = client.get(f"/downloads/{st['id']}/fasta")
    if f.status_code != 200:
        return f
    assert f.headers["content-type"] == "application/gzip"
    return Reply(f, gzip.decompress(f.content).decode())


def report_raw(client, r) -> str:
    return client.get(f"/downloads/{r.id}/report").text


def report(client, r) -> str:
    """The report without its ``#`` header lines: the column row, then one row per gene."""
    return "".join(ln for ln in report_raw(client, r).splitlines(keepends=True)
                   if not ln.startswith("#"))


def estimate(client, body):
    return client.post("/downloads?dry_run=true", json=body)


TP53 = {"query": {"names": ["tp53"], "alias": "off"}, "action": "cds"}


def test_query_sync_fasta_headers_manifest_and_cache(seq_client):
    client, _ = seq_client
    r = dl(client, TP53)
    assert r.status_code == 200 and r.headers["content-type"] == "application/gzip"
    manifest = report(client, r)
    assert r.headers["X-Sequence-Count"] == "5" and r.headers["X-Skipped-Count"] == "0", manifest
    hs = headers(r.text)
    assert len(hs) == 5 and all(h.startswith("tp53|Homo_sapiens|9606|GCF_000001405.40|ann") for h in hs)
    assert all(h.split("|")[5].split()[0] == "tx1a" for h in hs)          # longest CDS (41 > 32)
    assert "chr1:100-150(+)" in hs[0]
    lines = manifest.strip().splitlines()
    assert lines[0].split("\t")[:5] == ["locus_ref", "annotation_id", "symbol", "status", "transcript_id"]
    assert len(lines) == 6 and all(ln.split("\t")[3] == "ok" for ln in lines[1:])
    calls = fake_gffread.calls
    again = dl(client, TP53)                         # same request -> cached
    assert again.headers["X-Download-Id"] == r.headers["X-Download-Id"] and again.text == r.text
    assert fake_gffread.calls == calls


def test_transcript_rules(seq_client):
    client, _ = seq_client
    base = {"query": {"names": ["tp53"], "alias": "off"}, "action": "cds"}
    most = dl(client, {**base, "transcript": "most_exons"})
    assert {h.split("|")[5].split()[0] for h in headers(most.text)} == {"tx1b"}
    allt = dl(client, {**base, "transcript": "all"})
    assert len(headers(allt.text)) == 10 and allt.headers["X-Sequence-Count"] == "10"
    custom = dl(client, {**base, "transcript": {
        "rank_by": ["cds_len:asc"], "require": ["coding"], "keep": 1}})
    assert {h.split("|")[5].split()[0] for h in headers(custom.text)} == {"tx1b"}


def test_loci_mode_pinned_transcript_and_fail_by_default(seq_client):
    client, _ = seq_client
    aid = client.post("/transcripts", json=TP53).json()["genes"][0]["annotation_id"]
    ok = dl(client, {"action": "transcript",
                                         "loci": [{"locus_ref": f"{aid}:1", "transcript_id": "tx1b"}]})
    assert ok.status_code == 200 and headers(ok.text)[0].split("|")[5].split()[0] == "tx1b"
    bad = dl(client, {"action": "cds", "loci": [f"{aid}:1", "nope:1"]})
    assert bad.status_code == 404
    assert bad.json()["detail"]["code"] == "annotation_not_found"
    skip = dl(client, {"action": "cds", "on_error": "skip",
                                           "loci": [f"{aid}:1", "nope:1", f"{aid}:999"]})
    assert skip.status_code == 200 and skip.headers["X-Skipped-Count"] == "2"
    man = report(client, skip)
    reasons = [ln.split("\t")[7] for ln in man.strip().splitlines()[1:]]
    assert sorted(reasons) == ["", "annotation_not_found", "locus_not_found"]


def test_noncoding_gene_is_skipped_with_reason_and_fails_when_asked(seq_client):
    client, _ = seq_client
    q = {"query": {"names": ["uniq1"], "alias": "off"}, "action": "cds"}           # ann1 gene 2
    r = dl(client, q)
    assert r.status_code == 200 and r.headers["X-Sequence-Count"] == "0"
    man = report(client, r).splitlines()
    assert man[1].split("\t")[3:8:4] == ["skipped", "no_cds"]
    strict = dl(client, {**q, "on_error": "fail"})
    assert strict.status_code == 422 and strict.json()["detail"]["code"] == "no_cds"
    tx = dl(client, {**q, "action": "transcript"})
    assert tx.headers["X-Sequence-Count"] == "1"                                   # lncRNA is fine


def test_transcript_beyond_gene_bounds_is_fetched_whole(seq_client):
    client, _ = seq_client
    plan = client.post("/transcripts", json={
        "query": {"names": ["uniq0"], "alias": "off"}, "action": "cds"}).json()
    tx = plan["genes"][0]["transcripts"][0]
    assert tx["transcript_id"] == "tx2" and tx["spliced_len"] == 51 + 31 and tx["n_exons"] == 2
    assert tx["cds_len"] == 41 + 21 and plan["genes"][0]["end"] == 250


def test_plan_lists_candidates_and_a_postable_selection(seq_client):
    client, _ = seq_client
    plan = client.post("/transcripts", json={**TP53, "transcript": "most_exons"}).json()
    assert plan["n_genes"] == 5 and plan["n_skipped"] == 0 and len(plan["loci"]) == 5
    g = plan["genes"][0]
    assert [t["transcript_id"] for t in g["transcripts"]] == ["tx1a", "tx1b"]
    assert [t["selected"] for t in g["transcripts"]] == [False, True]
    assert g["transcripts"][1]["n_exons"] == 2 and g["rule"] == "most_exons"
    again = dl(client, {"action": "cds", "loci": plan["loci"]})
    assert again.status_code == 200 and again.headers["X-Sequence-Count"] == "5"
    assert {h.split("|")[5].split()[0] for h in headers(again.text)} == {"tx1b"}


def test_estimate_and_limits(seq_client):
    client, _ = seq_client
    est = estimate(client, TP53).json()
    assert est["n_genes"] == 5 and est["max_sequences"] == 200 and not est["cached"]
    assert est["est_bp_upper_bound"] == 5 * 51 and est["terms"][0]["found"] is True
    assert client.get("/downloads/quota").json()["used"] == 0          # a dry run uses no quota
    dl(client, TP53)
    assert estimate(client, TP53).json()["cached"] is True
    big = dl(client, {**TP53, "max_genes": 2})
    assert big.status_code == 413 and big.json()["detail"]["code"] == "too_many_genes"
    none = dl(client, {"query": {"names": ["zzzzz"]}, "action": "cds"})
    assert none.status_code == 404 and none.json()["detail"]["code"] == "no_genes_matched"


def test_estimate_counts_sequences_and_skipped_genes_like_the_download(seq_client):
    client, _ = seq_client
    est = estimate(client, TP53).json()
    assert est["n_sequences"] == 5 and est["n_skipped"] == 0 and est["skip_reasons"] == {}
    # More than one transcript per gene: the sequences are counted, not the genes.
    allx = estimate(client, {**TP53, "transcript": "all"}).json()
    done = dl(client, {**TP53, "transcript": "all"})
    assert allx["n_genes"] == 5 and allx["n_sequences"] == int(done.headers["X-Sequence-Count"]) > 5
    # A non-coding gene is skipped for CDS (and counted as such), and fine as a transcript.
    nc = {"query": {"names": ["uniq1"], "alias": "off"}, "action": "cds"}
    cds = estimate(client, nc).json()
    assert cds["n_genes"] == 1 and cds["n_sequences"] == 0
    assert cds["n_skipped"] == 1 and cds["skip_reasons"] == {"no_cds": 1}
    assert dl(client, nc).headers["X-Sequence-Count"] == "0"
    tx = estimate(client, {**nc, "action": "transcript"}).json()
    assert tx["n_sequences"] == 1 and tx["n_skipped"] == 0


def test_estimate_keeps_the_gene_count_when_the_sequences_cannot_be_counted(seq_client, monkeypatch):
    import threading
    from helpers import concurrency
    from settings import settings
    client, _ = seq_client
    taken = threading.Semaphore(1)
    taken.acquire()
    monkeypatch.setattr(concurrency, "_PLAN_SEMAPHORE", taken)             # readers busy
    busy = estimate(client, TP53)
    assert busy.status_code == 200
    assert busy.json()["n_genes"] == 5 and busy.json()["n_sequences"] is None
    taken.release()
    monkeypatch.setattr(settings, "SEQUENCES_PRECOUNT_MAX_GENES", 2)       # too many genes to read
    far = estimate(client, TP53).json()
    assert far["n_genes"] == 5 and far["n_sequences"] is None and far["n_skipped"] is None


def test_a_download_is_queued_polled_and_fetched(seq_client):
    client, _ = seq_client
    from services.seq_runner import stop_runner
    stop_runner()                                          # nothing runs until we say so
    r = client.post("/downloads", json=TP53)
    assert r.status_code == 202
    st = r.json()
    assert r.headers["Location"].endswith(f"/downloads/{st['id']}") and r.headers["Retry-After"] == "5"
    assert st["state"] == "queued" and st["queue_position"] == 1 and st["output"] == "fasta"
    assert st["progress"] == {"genes_done": 0, "genes_total": 5} and "fasta" not in st["links"]
    assert client.get(f"/downloads/{st['id']}/fasta").status_code == 409
    again = client.post("/downloads", json=TP53)                    # equal request: same download
    assert again.status_code == 202 and again.json()["id"] == st["id"]
    from services.seq_runner import run_pending_once
    assert run_pending_once() == 1
    done = client.get(f"/downloads/{st['id']}").json()
    assert done["state"] == "done" and done["n_sequences"] == 5 and done["queue_position"] is None
    assert set(done["links"]) == {"self", "fasta", "report"} and done["size_bytes"] > 0
    assert "Retry-After" not in client.get(f"/downloads/{st['id']}").headers
    f = client.get(done["links"]["fasta"].replace("http://testserver", ""))
    assert f.status_code == 200 and f.headers["x-sequence-count"] == "5"
    assert f.content[:2] == b"\x1f\x8b" and len(headers(gzip.decompress(f.content).decode())) == 5
    # The gzip header names no file and carries no time: `gunzip -N` must not produce "result.fa.gz.part".
    assert f.content[3] & 0x08 == 0 and f.content[4:8] == b"\x00\x00\x00\x00"
    assert client.get("/downloads/" + "0" * 20).status_code == 404
    assert client.get("/downloads/not-an-id").status_code == 404
    stored = client.post("/downloads", json=TP53)                   # finished: 200, no new work
    assert stored.status_code == 200 and stored.json()["state"] == "done"


def test_the_file_is_removed_after_the_first_complete_download(seq_client):
    import settings as settings_mod
    from services.seq_results import purge_expired
    client, _ = seq_client
    r = dl(client, TP53)
    purge_expired()
    assert client.get(f"/downloads/{r.id}").status_code == 200       # still inside the grace time
    assert client.get(f"/downloads/{r.id}").json()["expires_at"] > time.time()
    settings_mod.settings.DOWNLOAD_KEEP_AFTER_FETCH_S = 0
    try:
        time.sleep(0.01)
        purge_expired()
    finally:
        settings_mod.settings.DOWNLOAD_KEEP_AFTER_FETCH_S = 600
    assert client.get(f"/downloads/{r.id}").status_code == 404
    assert client.get(f"/downloads/{r.id}/fasta").status_code == 404


def test_a_new_download_request_clears_the_expired_ones_without_the_route_doing_it(seq_client):
    import settings as settings_mod
    client, _ = seq_client
    first = dl(client, TP53)
    assert client.get(f"/downloads/{first.id}").status_code == 200
    settings_mod.settings.DOWNLOAD_KEEP_AFTER_FETCH_S = 0
    try:
        time.sleep(0.01)
        assert estimate(client, TP53).status_code == 200                   # a dry run needs no purge
        assert dl(client, _variant(1)).status_code == 200                  # admit() purges the old one
    finally:
        settings_mod.settings.DOWNLOAD_KEEP_AFTER_FETCH_S = 600
    assert client.get(f"/downloads/{first.id}").status_code == 404


def test_an_unfetched_download_waits_longer_and_a_half_read_one_is_not_counted(seq_client):
    import settings as settings_mod
    from services.seq_results import purge_expired, read_status
    client, _ = seq_client
    r = client.post("/downloads", json=TP53).json()
    for _ in range(300):
        if client.get(f"/downloads/{r['id']}").json()["state"] == "done":
            break
        time.sleep(0.02)
    settings_mod.settings.DOWNLOAD_KEEP_AFTER_FETCH_S = 0
    try:
        purge_expired()                                  # never fetched: kept (2 h rule)
        assert client.get(f"/downloads/{r['id']}").status_code == 200
        client.get(f"/downloads/{r['id']}/fasta", headers={"Range": "bytes=0-5"})
        resp = client.get(f"/downloads/{r['id']}/fasta")
        assert resp.status_code == 200
    finally:
        settings_mod.settings.DOWNLOAD_KEEP_AFTER_FETCH_S = 600
    assert read_status(r["id"])["downloaded_at"]


def test_the_queue_runs_one_download_at_a_time_in_order(seq_client, limits):
    from services.seq_results import read_status
    from services.seq_runner import run_pending_once, stop_runner
    client, _ = seq_client
    stop_runner()
    limits.SEQUENCES_IP_MAX_ACTIVE = 0
    ids = [client.post("/downloads", json=_variant(i)).json()["id"] for i in range(3)]
    pos = [client.get(f"/downloads/{i}").json()["queue_position"] for i in ids]
    assert pos == [1, 2, 3]
    assert run_pending_once() == 3
    started = [read_status(i)["started"] for i in ids]
    assert started == sorted(started) and all(read_status(i)["state"] == "done" for i in ids)


def test_only_one_runner_works_at_a_time(seq_client):
    import fcntl
    import settings as settings_mod
    from services.seq_runner import run_pending_once, stop_runner
    client, _ = seq_client
    stop_runner()
    st = client.post("/downloads", json=TP53).json()
    with open(settings_mod.settings.DOWNLOADS_LOCK_FILE, "a+") as other:
        fcntl.flock(other, fcntl.LOCK_EX)                    # another worker is the runner
        assert run_pending_once() == 0
        assert client.get(f"/downloads/{st['id']}").json()["state"] == "queued"
    assert run_pending_once() == 1


def test_a_download_can_be_cancelled_only_by_its_client(seq_client):
    from services.seq_runner import stop_runner
    client, _ = seq_client
    stop_runner()
    st = client.post("/downloads", json=TP53).json()
    other = client.delete(f"/downloads/{st['id']}", headers={"X-Forwarded-For": "203.0.113.5"})
    assert other.status_code == 403 and other.json()["detail"]["code"] == "not_your_download"
    assert client.delete(f"/downloads/{st['id']}").status_code == 204
    assert client.get(f"/downloads/{st['id']}").status_code == 404


def test_more_sequences_than_the_limit_are_refused_before_any_fetch(seq_client, monkeypatch):
    import settings as settings_mod
    from services import seq_runner
    client, _ = seq_client
    settings_mod.settings.SEQUENCES_MAX_SEQUENCES = 3
    # 5 genes, one sequence each: the gene count already exceeds the limit
    r = dl(client, TP53)
    assert r.status_code == 413 and r.json()["detail"]["code"] == "too_many_genes"
    # several transcripts per gene: counted from the GFF slices, still before queueing
    settings_mod.settings.SEQUENCES_MAX_SEQUENCES = 200
    many = {**TP53, "transcript": "all"}
    n = dl(client, many)
    assert n.status_code == 200
    got = int(n.headers["X-Sequence-Count"])
    assert got == 10                                   # 5 genes, two transcripts each in the fixture
    settings_mod.settings.SEQUENCES_MAX_SEQUENCES = 9
    monkeypatch.setattr(seq_runner, "run_export",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("fetched")))
    r2 = client.post("/downloads", json={**many, "max_genes": 5})
    assert r2.status_code == 413 and r2.json()["detail"]["code"] == "too_many_sequences"
    assert r2.json()["detail"]["n_sequences_at_least"] == 10


@pytest.mark.parametrize("body,code", [
    ({"action": "cds"}, "exactly_one_source"),
    ({"action": "cds", "query": {"names": ["a"]}, "loci": ["x:1"]}, "exactly_one_source"),
    ({"query": {"names": ["a"]}}, "validation_error"),
    ({"action": "cds", "query": {"names": ["a"], "bogus": 1}}, "unknown_query_field"),
    ({"action": "cds", "query": {"names": []}}, "names_required"),
    ({"action": "cds", "query": {"names": ["a"]}, "buffer_bp": 5}, "buffer_not_supported"),
    ({"action": "cds", "query": {"names": ["a"]}, "transcript": "canonical"}, "unknown_transcript_preset"),
    ({"action": "cds", "query": {"names": ["a"]}, "transcript": {"rank_by": ["canonical"]}}, "unknown_rank_key"),
    ({"action": "cds", "loci": ["no-colon"]}, "invalid_locus_ref"),
    ({"action": "cds", "loci": ["a:1"], "on_error": "maybe"}, "validation_error"),
])
def test_invalid_requests_have_coded_errors(seq_client, body, code):
    client, _ = seq_client
    r = dl(client, body)
    assert r.status_code == 422, r.text
    assert r.json()["detail"]["code"] == code


def test_missing_ref_index_is_a_clear_503_for_loci_mode_only(seq_client):
    client, work = seq_client
    (work / "serve" / "current").resolve().joinpath("loci_ref.sqlite").unlink()
    r = dl(client, {"action": "cds", "loci": ["ann0:1"]})
    assert r.status_code == 503 and r.json()["detail"]["code"] == "locus_ref_index_unavailable"
    assert dl(client, TP53).status_code == 200


def test_links_use_the_public_base_url_behind_a_proxy(seq_client):
    import settings as settings_mod
    client, _ = seq_client
    settings_mod.settings.PUBLIC_BASE_URL = "https://example.org/annotrieve-genes/api/v1/"
    try:
        r = client.post("/downloads", json=TP53)
        base = "https://example.org/annotrieve-genes/api/v1/downloads/"
        assert r.headers["Location"] == base + r.json()["id"]
        assert r.json()["links"]["self"] == base + r.json()["id"]
    finally:
        settings_mod.settings.PUBLIC_BASE_URL = ""


def test_tabix_cache_keeps_at_most_two_files_open_and_releases_them(tmp_path):
    from helpers.annotation_files import AnnotationFiles
    from helpers.tabix_fetch import FetchError, TabixCache

    cache = TabixCache(max_handles=2)
    files = []
    for i in range(5):
        gff = tmp_path / f"a{i}" / "x.gff.gz"
        write_tabix(gff, GENE1)
        files.append(AnnotationFiles(gff, Path(str(gff) + ".tbi"), 9606, "GCF_1", gff.parent, ""))
    for f in files:
        assert any("gene-1" in ln for ln in cache.fetch(f, seqid="chr1", start=100, end=150))
        assert len(cache) <= 2
    with pytest.raises(FetchError) as exc:
        cache.fetch(files[0], seqid="no-such-contig", start=1, end=10)
    assert exc.value.code == "seqid_not_resolved"
    cache.close()
    assert len(cache) == 0


def test_oversized_gff_index_is_skipped_with_a_reason(seq_client):
    import settings as settings_mod
    client, _ = seq_client
    settings_mod.settings.SEQUENCES_MAX_INDEX_MB = 1e-9
    try:
        r = dl(client, TP53)
        assert r.status_code == 200 and r.headers["X-Sequence-Count"] == "0"
        assert r.headers["X-Skipped-Count"] == "5"
        man = report(client, r)
        assert {ln.split("\t")[7] for ln in man.strip().splitlines()[1:]} == {"index_too_large"}
    finally:
        settings_mod.settings.SEQUENCES_MAX_INDEX_MB = 0.0


def test_contig_unknown_to_ncbi_is_skipped_with_its_own_reason(seq_client):
    client, _ = seq_client

    def handler(request: httpx.Request) -> httpx.Response:
        return httpx.Response(200, text="Error: F a i l e d  t o  u n d e r s t a n d  i d : chr1")

    reset_ncbi_client(NcbiEutilsClient(rate_per_sec=1000, cache_mb=0,
                                       transport=httpx.MockTransport(handler)))
    r = dl(client, TP53)
    assert r.status_code == 200 and r.headers["X-Sequence-Count"] == "0"
    man = report(client, r)
    assert {ln.split("\t")[7] for ln in man.strip().splitlines()[1:]} == {"ncbi_sequence_not_found"}


def test_request_order_is_kept_when_genes_are_resolved_by_annotation(seq_client):
    client, _ = seq_client
    plan = client.post("/transcripts", json=TP53).json()
    refs = [g["locus_ref"] for g in plan["genes"]][::-1]           # reverse: annotation order differs
    r = dl(client, {"action": "cds", "loci": refs})
    got = [h.split("|")[4] for h in headers(r.text)]
    assert got == [ref.split(":")[0] for ref in refs]


FUZZ_BODIES = [
    {"action": "cds", "query": {"names": ["tp53"], "include_taxids": ["abc"]}},
    {"action": "cds", "query": {"names": ["tp53"], "include_taxids": 9606}},
    {"action": "cds", "query": {"names": ["tp53"], "exclude_taxids": [None]}},
    {"action": "cds", "query": {"names": ["tp53"], "annotation_ids": 5}},
    {"action": "cds", "query": {"names": [1, None, {}]}},
    {"action": "cds", "query": {"names": ["tp53"], "alias": "bogus"}},
    {"action": "cds", "query": {"names": ["tp53"], "alias": 7}},
    {"action": "cds", "query": {"names": ["tp53"], "case_sensitive": "false"}},
    {"action": "cds", "query": {"names": "tp53,"}},
    {"action": "cds", "query": {"names": []}},
    {"action": "cds", "query": "tp53"},
    {"action": "cds", "query": {"names": ["tp53"]}, "max_genes": 0},
    {"action": "cds", "query": {"names": ["tp53"]}, "max_genes": -3},
    {"action": "cds", "query": {"names": ["tp53"]}, "buffer_bp": -1},
    {"action": "transcript", "query": {"names": ["tp53"]}, "buffer_bp": 10**9},
    {"action": "cds", "query": {"names": ["tp53"]}, "transcript": 5},
    {"action": "cds", "query": {"names": ["tp53"]}, "transcript": {"keep": 0}},
    {"action": "cds", "query": {"names": ["tp53"]}, "transcript": {"keep": "x"}},
    {"action": "cds", "query": {"names": ["tp53"]}, "transcript": {"rank_by": "cds_len:desc"}},
    {"action": "cds", "query": {"names": ["tp53"]}, "transcript": {"rank_by": [3]}},
    {"action": "cds", "query": {"names": ["tp53"]}, "transcript": {"require": "coding"}},
    {"action": "cds", "query": {"names": ["tp53"]}, "transcript": {"nonsense": 1}},
    {"action": "cds", "loci": [5]},
    {"action": "cds", "loci": [[]]},
    {"action": "cds", "loci": [{"locus_ref": 7}]},
    {"action": "cds", "loci": [{"locus_ref": "a:1", "transcript_id": {"x": 1}}]},
    {"action": "cds", "loci": "ann0:1"},
    {"action": "cds", "items": [{"annotation_id": "a", "local_id": "x"}]},
    {"action": "cds", "items": [{"annotation_id": "a"}]},
    {"action": "cds", "loci": ["a:1"], "typo_field": True},
    {"action": ["cds"], "loci": ["a:1"]},
    {"action": "cds", "loci": ["a:99999999999999999999"]},
    {"action": "cds", "loci": ["ann1:99999999999999999999"]},
    {"action": "cds", "loci": ["ann1:\u00b2"]},
    {"action": "cds", "items": [{"annotation_id": "ann1", "local_id": 10**30}]},
    {"action": "cds", "query": {"names": ["tp53"], "include_taxids": ["99999999999999999999"]}},
    {"action": "cds", "query": {"names": ["tp53"], "include_taxids": ["\u00b2"]}},
    {"action": "cds", "query": {"names": ["tp53"]}, "transcript": {"rank_by": 5}},
    {"action": "cds", "query": {"names": ["tp53"]}, "transcript": {"require": 5}},
    [],
    "text",
]


@pytest.mark.parametrize("body", FUZZ_BODIES)
@pytest.mark.parametrize("path", ["/downloads", "/downloads?dry_run=true", "/transcripts"])
def test_malformed_bodies_never_cause_a_server_error(seq_client, path, body):
    client, _ = seq_client
    r = client.post(path, json=body)
    assert r.status_code < 500, (path, body, r.status_code, r.text[:300])
    if r.status_code >= 400:
        assert "code" in r.json()["detail"], r.text[:300]


def test_cors_exposes_the_headers_a_browser_client_needs(seq_client):
    client, _ = seq_client
    r = client.options("/downloads", headers={"Origin": "https://x.org",
                                              "Access-Control-Request-Method": "POST"})
    assert r.status_code == 200
    r = client.post("/downloads", json=TP53, headers={"Origin": "https://x.org"})
    exposed = {h.strip().lower() for h in r.headers["access-control-expose-headers"].split(",")}
    assert {"x-download-id", "x-skipped-count", "x-gene-count", "x-data-version",
            "x-sequence-count", "location", "retry-after", "content-disposition"} <= exposed
    d = client.options("/downloads/" + "0" * 20, headers={"Origin": "https://x.org",
                                                         "Access-Control-Request-Method": "DELETE"})
    assert d.status_code == 200


def test_a_crashing_export_ends_failed_and_can_be_asked_again(seq_client, monkeypatch):
    from services import seq_runner
    client, _ = seq_client

    def boom(*a, **k):
        raise RuntimeError("unexpected")

    monkeypatch.setattr(seq_runner, "run_export", boom)
    r = dl(client, TP53)
    assert r.status_code == 500 and r.json()["detail"]["code"] == "download_failed"
    monkeypatch.undo()
    again = dl(client, TP53)
    assert again.status_code == 200 and again.headers["X-Sequence-Count"] == "5"


def test_a_download_failed_on_our_side_gives_its_daily_place_back_but_a_bad_request_does_not(
        seq_client, limits, monkeypatch):
    from services import seq_runner
    from services.seq_resolve import SeqError
    client, _ = seq_client
    limits.DOWNLOADS_PER_DAY = 5

    def used():
        return client.get("/downloads/quota").json()["used"]

    def fails(exc):
        def boom(*a, **k):
            raise exc
        monkeypatch.setattr(seq_runner, "run_export", boom)

    fails(RuntimeError("unexpected"))                                   # our bug: refunded
    assert dl(client, _variant(0)).status_code == 500 and used() == 0
    fails(SeqError("ncbi_unavailable", "NCBI refused our key", status=503))
    assert dl(client, _variant(1)).status_code == 503 and used() == 0
    fails(SeqError("sequences_timeout", "too slow", status=504))        # the request's size: kept
    assert dl(client, _variant(2)).status_code == 504 and used() == 1
    fails(SeqError("id_not_found", "no such gene", status=404))         # the client's request: kept
    assert dl(client, _variant(3)).status_code == 404 and used() == 2
    monkeypatch.undo()
    assert dl(client, _variant(4)).status_code == 200 and used() == 3   # success: kept


def test_the_refund_takes_back_only_its_own_time_and_only_once(seq_client, limits):
    import json
    from helpers.client_ip import owner_key
    from services.seq_results import _quota_file, enqueue, read_status, refund_quota, result_dir
    client, _ = seq_client
    limits.DOWNLOADS_PER_DAY = 5
    owner = owner_key("testclient")
    now = time.time()
    _quota_file(owner).write_text(json.dumps([now - 100, now - 50, now - 10]))
    rid = "a" * 20
    enqueue(rid, {"action": "cds"}, owner=owner, total=1, data_version="v", quota_at=now - 50)
    refund_quota(rid)
    refund_quota(rid)                                                   # a second call does nothing
    assert json.loads(_quota_file(owner).read_text()) == [now - 100, now - 10]
    assert read_status(rid)["quota_at"] is None
    import shutil
    shutil.rmtree(result_dir(rid), ignore_errors=True)


def test_a_file_removed_while_listed_is_404_not_500(seq_client):
    import shutil
    client, _ = seq_client
    r = dl(client, TP53)
    from services.seq_results import result_dir
    (result_dir(r.id) / "result.fa.gz").unlink()
    assert client.get(f"/downloads/{r.id}/fasta").status_code == 404
    assert client.get(f"/downloads/{r.id}/report").status_code == 404
    shutil.rmtree(result_dir(r.id), ignore_errors=True)


# ---- quota, queue and storage limits -----------------------------------------------------------

@pytest.fixture()
def limits():
    import settings as settings_mod
    st = settings_mod.settings
    names = ("SEQUENCES_MAX_RESULTS", "SEQUENCES_IP_MAX_ACTIVE", "DOWNLOADS_PER_DAY",
             "DOWNLOADS_MAX_QUEUED", "DOWNLOADS_FREE_MAX_GENES")
    saved = {n: getattr(st, n) for n in names}
    st.DOWNLOADS_FREE_MAX_GENES = 0              # these tests count every download; see the free tests
    yield st
    for n, v in saved.items():
        setattr(st, n, v)


PRESETS = ["longest", "longest_cds", "most_exons", "shortest_cds", "fewest_exons"]


def _variant(i):
    return {**TP53, "transcript": PRESETS[i]}


def test_downloads_per_day_are_capped_per_ip_but_equal_requests_are_free(seq_client, limits):
    client, _ = seq_client
    limits.DOWNLOADS_PER_DAY = 2
    assert dl(client, _variant(0)).status_code == 200
    q = client.get("/downloads/quota").json()
    own = q.pop("own_key")
    assert (own["active"], own["max_active"], own["slots"], q.pop("slots")) == (0, 3, 3, 3)
    assert q.pop("requests_per_s") > 0
    assert q.pop("ncbi")["status"] == "unknown"          # checking is off in tests
    assert q | {"resets_at": None} == {
        "limit": 2, "used": 1, "remaining": 1, "window_hours": 24, "resets_at": None,
        "active": 0, "max_active": 2, "free_max_genes": 0}
    assert dl(client, _variant(1)).status_code == 200
    assert dl(client, _variant(0)).status_code == 200                        # equal: free
    r = client.post("/downloads", json=_variant(2))
    assert r.status_code == 429 and r.json()["detail"]["code"] == "daily_quota_exceeded"
    assert 0 < int(r.headers["Retry-After"]) <= 24 * 3600
    q = client.get("/downloads/quota").json()
    assert q["remaining"] == 0 and q["resets_at"] > time.time()
    other = dl(client, _variant(2), headers={"X-Forwarded-For": "203.0.113.9"})
    assert other.status_code == 200                                          # another client
    assert client.get("/downloads/quota", headers={"X-Forwarded-For": "203.0.113.9"}).json()["used"] == 1


def test_small_downloads_do_not_use_the_daily_quota(seq_client, limits):
    client, _ = seq_client
    limits.DOWNLOADS_PER_DAY = 1
    limits.DOWNLOADS_FREE_MAX_GENES = 50                   # TP53 gives 5 genes: free
    for i in range(3):
        assert dl(client, _variant(i)).status_code == 200
    q = client.get("/downloads/quota").json()
    assert q["used"] == 0 and q["remaining"] == 1 and q["free_max_genes"] == 50


def test_downloads_above_the_free_size_still_use_the_quota(seq_client, limits):
    client, _ = seq_client
    limits.DOWNLOADS_PER_DAY = 1
    limits.DOWNLOADS_FREE_MAX_GENES = 4                    # 5 genes: not free
    assert dl(client, _variant(0)).status_code == 200
    assert client.get("/downloads/quota").json()["used"] == 1
    r = client.post("/downloads", json=_variant(1))
    assert r.status_code == 429 and r.json()["detail"]["code"] == "daily_quota_exceeded"


def test_the_quota_window_is_rolling_24_hours(seq_client, limits):
    import json
    from helpers.client_ip import owner_key
    from services.seq_results import _quota_file
    client, _ = seq_client
    limits.DOWNLOADS_PER_DAY = 1
    f = _quota_file(owner_key("testclient"))
    f.write_text(json.dumps([time.time() - 24 * 3600 - 5]))        # used just over a day ago
    assert client.get("/downloads/quota").json()["used"] == 0
    assert dl(client, _variant(0)).status_code == 200
    assert client.post("/downloads", json=_variant(1)).status_code == 429


def test_old_quota_and_runner_time_files_are_deleted_but_live_ones_stay(seq_client, limits,
                                                                        monkeypatch):
    import json
    import os
    from services import seq_results
    from services.seq_results import purge_expired, results_root
    client, _ = seq_client
    now = time.time()
    old = now - 25 * 3600
    q, u = results_root() / ".quota", results_root() / ".usage"
    q.mkdir(exist_ok=True)
    u.mkdir(exist_ok=True)
    files = {
        q / "old.json": [old - 10], q / "recent.json": [now - 10],
        q / "odd.json": [now - 10],                     # old file date, but a time in the window
        u / "old.json": [[old - 10, 3.0]], u / "recent.json": [[now - 10, 3.0]],
    }
    for f, content in files.items():
        f.write_text(json.dumps(content))
    for f in (q / "old.json", q / "odd.json", u / "old.json"):
        os.utime(f, (old, old))
    monkeypatch.setattr(seq_results, "_ledgers_checked", time.time())     # swept a minute ago
    purge_expired()
    assert (q / "old.json").exists() and (u / "old.json").exists()
    monkeypatch.setattr(seq_results, "_ledgers_checked", 0.0)
    purge_expired()
    assert sorted(f.name for f in q.iterdir()) == ["odd.json", "recent.json"]
    assert sorted(f.name for f in u.iterdir()) == ["recent.json"]


def test_downloads_waiting_or_running_per_ip_are_capped(seq_client, limits):
    from services.seq_runner import stop_runner
    client, _ = seq_client
    stop_runner()
    limits.SEQUENCES_IP_MAX_ACTIVE = 1
    assert client.post("/downloads", json=_variant(0)).status_code == 202
    r = client.post("/downloads", json=_variant(1))
    assert r.status_code == 429 and r.json()["detail"]["code"] == "too_many_active_downloads"
    ok = client.post("/downloads", json=_variant(1), headers={"X-Forwarded-For": "198.51.100.7"})
    assert ok.status_code == 202


def test_the_client_is_the_first_x_forwarded_for_entry_not_the_proxy_behind_it(seq_client, limits):
    """As in Annotrieve: the visitor is the first entry; the proxies appended after it are not."""
    client, _ = seq_client
    limits.DOWNLOADS_PER_DAY = 1
    visitor_a = {"X-Forwarded-For": "1.1.1.1, 10.102.1.7"}    # front proxy appended last
    visitor_b = {"X-Forwarded-For": "2.2.2.2, 10.102.1.7"}    # another visitor, same front proxy
    assert dl(client, _variant(0), headers=visitor_a).status_code == 200
    assert client.post("/downloads", json=_variant(1), headers=visitor_a).status_code == 429   # a's quota
    assert dl(client, _variant(2), headers=visitor_b).status_code == 200                       # b has its own


def test_a_full_queue_refuses_new_downloads(seq_client, limits):
    from services.seq_runner import stop_runner
    client, _ = seq_client
    stop_runner()
    limits.SEQUENCES_IP_MAX_ACTIVE = 0
    limits.DOWNLOADS_MAX_QUEUED = 2
    for i in range(2):
        assert client.post("/downloads", json=_variant(i)).status_code == 202
    r = client.post("/downloads", json=_variant(2))
    assert r.status_code == 503 and r.json()["detail"]["code"] == "downloads_queue_full"
    assert "Retry-After" in r.headers


def test_a_full_store_refuses_and_never_removes_finished_downloads(seq_client, limits):
    from services.seq_results import results_root
    client, _ = seq_client
    limits.SEQUENCES_IP_MAX_ACTIVE = 0
    limits.SEQUENCES_MAX_RESULTS = 2
    first = [dl(client, _variant(i)) for i in range(2)]
    assert all(r.status_code == 200 for r in first)
    r = client.post("/downloads", json=_variant(2))
    assert r.status_code == 503 and r.json()["detail"]["code"] == "downloads_capacity"
    left = {d.name for d in results_root().iterdir() if d.is_dir() and not d.name.startswith(".")}
    assert left == {x.id for x in first}


def test_prefix_terms_in_sequences_query(seq_client):
    client, _ = seq_client
    body = {"query": {"terms": [{"q": "uniq*", "exclude": ["uniq4"]}], "alias": "off"},
            "action": "cds"}
    est = estimate(client, body).json()
    assert est["n_genes"] == 4
    t = est["terms"][0]
    assert t["kind"] == "prefix" and t["n_names"] == 4 and "uniq4" not in t["names"]
    # option order must not change the cached result
    same = {"query": {"alias": "off", "terms": [{"exclude": ["UNIQ4"], "q": "uniq*"}]},
            "action": "cds"}
    assert estimate(client, same).json()["id"] == est["id"]
    bad = dl(client, {"query": {"terms": [{"q": "tp53", "split": True}]}, "action": "cds"})
    assert bad.status_code == 422 and bad.json()["detail"]["code"] == "option_needs_prefix"
    short = dl(client, {"query": {"names": ["un*"]}, "action": "cds"})
    assert short.status_code == 422 and short.json()["detail"]["code"] == "prefix_too_short"


def test_transcripts_of_one_gene_by_locus_ref(seq_client):
    client, _ = seq_client
    aid = client.post("/transcripts", json=TP53).json()["genes"][0]["annotation_id"]
    g = client.get(f"/genes/{aid}:1/transcripts").json()
    assert [t["transcript_id"] for t in g["transcripts"]] == ["tx1a", "tx1b"]
    assert [t["selected"] for t in g["transcripts"]] == [True, False]          # longest CDS
    most = client.get(f"/genes/{aid}:1/transcripts", params={"transcript": "most_exons"}).json()
    assert [t["selected"] for t in most["transcripts"]] == [False, True]
    assert client.get(f"/genes/{aid}:999/transcripts").status_code == 404
    assert client.get("/genes/nope:1/transcripts").json()["detail"]["code"] == "annotation_not_found"
    bad = client.get(f"/genes/{aid}:1/transcripts", params={"action": "dna"})
    assert bad.status_code == 422
    assert client.get("/genes/no-colon/transcripts").json()["detail"]["code"] == "invalid_locus_ref"


def test_equal_requests_arriving_together_are_queued_and_charged_once(seq_client, limits):
    from concurrent.futures import ThreadPoolExecutor
    from services.seq_runner import stop_runner
    client, _ = seq_client
    stop_runner()
    limits.DOWNLOADS_PER_DAY = 5
    limits.SEQUENCES_IP_MAX_ACTIVE = 0
    with ThreadPoolExecutor(8) as pool:
        replies = list(pool.map(lambda _: client.post("/downloads", json=TP53), range(8)))
    assert {r.status_code for r in replies} == {202}
    assert len({r.json()["id"] for r in replies}) == 1
    assert client.get("/downloads/quota").json()["used"] == 1


def test_status_writers_do_not_share_a_temp_file(seq_client):
    """The runner's progress, a fetch's ``downloaded_at`` and a new request all write status.json."""
    import json
    from concurrent.futures import ThreadPoolExecutor
    from services.seq_results import read_status, result_dir, write_status
    rid = "0" * 20
    write_status(rid, create=True, state="done")
    try:
        def hammer(k):
            for i in range(60):
                write_status(rid, **{f"w{k}": i})
        with ThreadPoolExecutor(8) as pool:
            list(pool.map(hammer, range(8)))                 # any exception fails the test
        json.loads((result_dir(rid) / "status.json").read_text())
        assert read_status(rid)["state"] == "done"
        assert not list(result_dir(rid).glob("*.tmp"))
    finally:
        import shutil
        shutil.rmtree(result_dir(rid), ignore_errors=True)


def test_gff_reading_routes_refuse_at_once_when_all_slots_are_taken(seq_client, monkeypatch):
    import threading
    from helpers import concurrency
    client, _ = seq_client
    taken = threading.Semaphore(1)
    taken.acquire()
    monkeypatch.setattr(concurrency, "_PLAN_SEMAPHORE", taken)
    for r in (client.post("/transcripts", json=TP53),
              client.post("/downloads", json={**TP53, "transcript": "all"})):
        assert r.status_code == 503 and r.json()["detail"]["code"] == "plan_busy", r.text
        assert r.headers["retry-after"] == "2"
    taken.release()
    assert client.post("/transcripts", json=TP53).status_code == 200


# --- runner: shutdown, orphans, unrecordable failures --------------------------------------------

def _queued(client, body=None) -> str:
    from services.seq_runner import stop_runner
    stop_runner()
    return client.post("/downloads", json=body or TP53).json()["id"]


def test_a_stopping_worker_puts_its_download_back_in_the_queue(seq_client, monkeypatch):
    from collections import Counter
    from services import seq_runner
    from services.seq_results import read_status
    client, _ = seq_client
    rid = _queued(client)
    seq = read_status(rid)["seq"]

    def export_then_stop(req, items, *, out_dir, total, progress, **_):
        (out_dir / "result.fa.part").write_text(">partial\n")
        seq_runner._stop.set()                              # the worker is told to stop mid-run
        progress(1, total, Counter())
        raise AssertionError("progress should have interrupted the export")

    monkeypatch.setattr(seq_runner, "run_export", export_then_stop)
    seq_runner._stop.clear()                                # _queued stopped the runner thread
    seq_runner.run_pending_once(stoppable=True)
    st = read_status(rid)
    assert st["state"] == "queued" and st["seq"] == seq and st["attempts"] == 0
    assert st["done"] == 0 and st["error"] is None
    assert not (seq_runner.result_dir(rid) / "result.fa.part").exists()
    monkeypatch.undo()
    assert seq_runner.run_pending_once() == 1                # the next runner finishes it
    assert read_status(rid)["state"] == "done"


def test_a_download_left_running_by_a_dead_worker_is_queued_again_at_once(seq_client):
    from services.seq_results import read_status, write_status
    from services.seq_runner import run_pending_once
    client, _ = seq_client
    rid = _queued(client)
    write_status(rid, state="running", attempts=1, done=3)   # the worker died here, just now
    assert read_status(rid)["state"] == "running"            # looks alive for ~30 min otherwise
    assert run_pending_once() == 1
    st = read_status(rid)
    assert st["state"] == "done" and st["attempts"] == 2


def test_a_download_that_keeps_killing_its_worker_is_failed(seq_client):
    from services import seq_runner
    from services.seq_results import read_status, write_status
    client, _ = seq_client
    rid = _queued(client)
    write_status(rid, state="running", attempts=seq_runner.MAX_ATTEMPTS)
    assert seq_runner.run_pending_once() == 0
    st = read_status(rid)
    assert st["state"] == "failed" and st["error"]["code"] == "download_lost"


def test_an_orphan_that_was_cancelled_is_removed(seq_client):
    from services import seq_runner
    from services.seq_results import read_status, write_status
    client, _ = seq_client
    rid = _queued(client)
    write_status(rid, state="running", attempts=1)
    (seq_runner.result_dir(rid) / "cancel").touch()
    assert seq_runner.run_pending_once() == 0
    assert read_status(rid) is None


def test_a_download_whose_status_cannot_be_written_is_not_retried_forever(seq_client, monkeypatch):
    from services import seq_runner
    from services.seq_results import read_status
    client, _ = seq_client
    rid = _queued(client)
    other = _queued(client, {**TP53, "transcript": "all"})   # must still run: not blocked
    real = seq_runner.write_status
    calls = {"n": 0}

    def disk_full(r, **fields):
        if r == rid and fields.get("state") != "queued":
            calls["n"] += 1
            raise OSError(28, "No space left on device")
        return real(r, **fields)

    monkeypatch.setattr(seq_runner, "write_status", disk_full)
    seen = []
    for _ in range(seq_runner.MAX_STRIKES + 2):
        seq_runner.run_pending_once()
        seen.append(calls["n"])
        # the hold keeps it out of the next pass until its wait is over
        for k in list(seq_runner._held_until):
            seq_runner._held_until[k] = 0.0
    assert read_status(other)["state"] == "done"             # the queue goes on
    assert read_status(rid) is None                          # removed after MAX_STRIKES
    assert seq_runner._held_until == {} and seq_runner._strikes == {}
    assert seen[-1] == seen[seq_runner.MAX_STRIKES - 1]      # no more attempts after removal


def test_a_download_with_a_strike_waits_before_the_next_try(seq_client, monkeypatch):
    from services import seq_runner
    client, _ = seq_client
    rid = _queued(client)
    real = seq_runner.write_status
    calls = {"n": 0}

    def disk_full(r, **fields):
        calls["n"] += 1
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(seq_runner, "write_status", disk_full)
    seq_runner.run_pending_once()
    first = calls["n"]
    assert first >= 1 and rid in seq_runner._held_until
    seq_runner.run_pending_once()                            # still held: not tried again
    assert calls["n"] == first
    monkeypatch.setattr(seq_runner, "write_status", real)
    seq_runner._held_until.clear()
    seq_runner._strikes.clear()


def test_any_error_while_the_worker_stops_requeues_instead_of_failing(seq_client, monkeypatch):
    from services import seq_runner
    from services.seq_results import read_status
    client, _ = seq_client
    rid = _queued(client)

    def export_with_closed_client(*a, **k):
        seq_runner._stop.set()                          # shutdown began, the client was closed
        raise RuntimeError("Cannot send a request, as the client has been closed.")

    monkeypatch.setattr(seq_runner, "run_export", export_with_closed_client)
    seq_runner._stop.clear()                                # _queued stopped the runner thread
    seq_runner.run_pending_once(stoppable=True)
    st = read_status(rid)
    assert st["started"]                                    # it did run
    assert st["state"] == "queued" and st["attempts"] == 0 and st["error"] is None


@pytest.mark.parametrize("how", ["interrupted", "error"])
def test_a_download_deleted_while_its_worker_stops_is_not_queued_again(seq_client, monkeypatch,
                                                                       how):
    from collections import Counter
    from services import seq_runner
    from services.seq_results import read_status
    client, _ = seq_client
    rid = _queued(client)

    def export_deleted_then_stop(req, items, *, out_dir, total, progress, **_):
        assert client.delete(f"/downloads/{rid}").status_code == 204    # 204: gone or going
        seq_runner._stop.set()
        if how == "interrupted":
            progress(1, total, Counter())
        raise RuntimeError("Cannot send a request, as the client has been closed.")

    monkeypatch.setattr(seq_runner, "run_export", export_deleted_then_stop)
    seq_runner._stop.clear()                                # _queued stopped the runner thread
    seq_runner.run_pending_once(stoppable=True)
    seq_runner._stop.clear()
    assert read_status(rid) is None and not seq_runner.result_dir(rid).exists()
    monkeypatch.undo()
    assert seq_runner.run_pending_once() == 0                # nothing left to run


def test_a_download_stopped_by_a_shutdown_gets_its_attempt_back(seq_client):
    import time as _time
    from services import seq_runner
    from services.seq_results import read_status, write_status
    client, _ = seq_client
    rid = _queued(client)
    # Third run cut by a deploy (stop_runner marked it): not a download that kills its worker.
    write_status(rid, state="running", attempts=seq_runner.MAX_ATTEMPTS, shutdown_at=_time.time())
    assert seq_runner.run_pending_once() == 1
    st = read_status(rid)
    assert st["state"] == "done" and st["attempts"] == seq_runner.MAX_ATTEMPTS
    assert st["shutdown_at"] is None


def test_stop_runner_marks_what_still_runs_and_says_so(seq_client):
    from services import seq_runner
    from services.seq_results import read_status, write_status
    client, _ = seq_client
    rid = _queued(client)
    write_status(rid, state="running", attempts=1)
    seq_runner._active.add(rid)                         # a download thread that did not stop
    try:
        assert seq_runner.stop_runner() is False        # the NCBI client must stay open
    finally:
        seq_runner._active.discard(rid)
    assert read_status(rid)["shutdown_at"]
    assert seq_runner.stop_runner() is True


def test_a_stop_signal_starts_stopping_the_downloads_at_once(monkeypatch):
    import signal
    import main as main_mod
    from services import seq_runner
    seen = []
    old = signal.signal(signal.SIGTERM, lambda signum, frame: seen.append(signum))
    old_int = signal.getsignal(signal.SIGINT)
    seq_runner._stop.clear()
    try:
        main_mod._stop_downloads_on_signal()
        main_mod._stop_downloads_on_signal()            # installing twice does not chain twice
        signal.getsignal(signal.SIGTERM)(signal.SIGTERM, None)
        assert seq_runner._stop.is_set() and seen == [signal.SIGTERM]
    finally:
        signal.signal(signal.SIGTERM, old)
        signal.signal(signal.SIGINT, old_int)
        seq_runner._stop.clear()


# --- deletes racing the runner ----------------------------------------------------------------------

def test_a_deleted_download_is_never_brought_back_by_a_status_write(seq_client):
    from services.seq_results import Gone, mark_downloaded, remove, result_dir, write_status
    client, _ = seq_client
    rid = _queued(client)
    remove(rid)
    with pytest.raises(Gone):
        write_status(rid, state="running")
    mark_downloaded(rid)                                     # a late "file received" is a no-op
    assert not result_dir(rid).exists()


def test_a_download_deleted_while_it_runs_leaves_nothing(seq_client, monkeypatch):
    from services import seq_runner
    from services.seq_results import remove
    client, _ = seq_client
    rid = _queued(client)
    real = seq_runner.run_export

    def delete_midway(*a, progress, **k):
        def progress_after_delete(*pa, **pk):
            remove(rid)                                       # DELETE won the race
            return progress(*pa, **pk)
        return real(*a, progress=progress_after_delete, **k)

    monkeypatch.setattr(seq_runner, "run_export", delete_midway)
    assert seq_runner.run_pending_once() == 1
    assert not seq_runner.result_dir(rid).exists()


def test_a_cancel_that_arrives_as_the_run_ends_still_removes_it(seq_client, monkeypatch):
    from services import seq_runner
    from services.seq_results import read_status
    client, _ = seq_client
    rid = _queued(client)
    real = seq_runner.run_export

    def finish_then_cancel(*a, **k):
        result = real(*a, **k)
        (seq_runner.result_dir(rid) / "cancel").touch()       # DELETE saw it running: 204
        return result

    monkeypatch.setattr(seq_runner, "run_export", finish_then_cancel)
    seq_runner.run_pending_once()
    assert read_status(rid) is None and not seq_runner.result_dir(rid).exists()
    assert client.get(f"/downloads/{rid}/fasta").status_code == 404


def test_delete_and_claim_are_decided_one_at_a_time(seq_client, monkeypatch):
    import threading
    from services import seq_runner
    from services.seq_results import read_status
    client, _ = seq_client
    rid = _queued(client)
    in_claim, go = threading.Event(), threading.Event()
    real_read = seq_runner.read_status

    def slow_read(r, **k):                                   # claim reads "queued", then waits
        st = real_read(r, **k)
        if threading.current_thread().name == "claimer":
            in_claim.set()
            go.wait(5)
        return st

    monkeypatch.setattr(seq_runner, "read_status", slow_read)
    out = {}
    t = threading.Thread(target=lambda: out.setdefault("c", seq_runner.claim(rid)), name="claimer")
    t.start()
    assert in_claim.wait(5)
    deleted = {}
    d = threading.Thread(target=lambda: deleted.setdefault("r", client.delete(f"/downloads/{rid}")))
    d.start()
    d.join(0.5)
    assert d.is_alive()                                      # DELETE waits for the claim to end
    go.set()
    t.join(5)
    d.join(5)
    assert out["c"] is not None and deleted["r"].status_code == 204
    st = read_status(rid, _raw=True)
    assert st["state"] == "running" and (seq_runner.result_dir(rid) / "cancel").exists()


@pytest.mark.parametrize("path", ["/transcripts", "/downloads?dry_run=true"])
def test_plan_requests_read_through_the_shared_index_pool(seq_client, monkeypatch, path):
    """The GFF reads of a request handler borrow the open indexes of the running downloads: none
    of their own, and they wait while all of them are in use."""
    import threading
    from helpers.tabix_fetch import TabixCache
    from services.seq_slots import pool
    from settings import settings
    client, _ = seq_client
    monkeypatch.setattr(settings, "SEQUENCES_RESOLVE_WORKERS", 1)
    opened_by = []
    real_open = TabixCache._open

    def spy(self, *a, **kw):
        opened_by.append(self)
        return real_open(self, *a, **kw)

    monkeypatch.setattr(TabixCache, "_open", spy)
    out = {}
    with pool.running():
        with pool.index("download") as held:
            t = threading.Thread(target=lambda: out.setdefault("r", client.post(path, json=TP53)))
            t.start()
            t.join(0.5)
            assert t.is_alive()                         # waiting for the only index
        t.join(30)
        assert not t.is_alive()
        assert out["r"].status_code == 200, out["r"].text
        assert opened_by and all(c is held for c in opened_by)


@pytest.mark.parametrize("path", ["/transcripts", "/genes/{ref}/transcripts"])
def test_transcripts_give_up_with_503_when_the_shared_indexes_stay_busy(seq_client, monkeypatch,
                                                                        path):
    import time as _time
    from services.seq_slots import pool
    from settings import settings
    client, _ = seq_client
    ref = client.post("/transcripts", json=TP53).json()["genes"][0]["locus_ref"]
    monkeypatch.setattr(settings, "SEQUENCES_RESOLVE_WORKERS", 1)
    monkeypatch.setattr(settings, "SEQUENCES_PLAN_INDEX_WAIT_S", 0.3)
    with pool.running():
        with pool.index("download"):                    # a running download keeps the only one
            t0 = _time.monotonic()
            if "{ref}" in path:
                r = client.get(path.format(ref=ref))
            else:
                r = client.post(path, json=TP53)
            waited = _time.monotonic() - t0
    assert r.status_code == 503 and r.json()["detail"]["code"] == "plan_busy", r.text
    assert r.headers["Retry-After"] == "5" and waited < 5


def test_a_gene_over_the_span_limit_is_skipped_before_its_gff_is_read(seq_client, monkeypatch):
    from helpers.tabix_fetch import TabixCache
    from settings import settings
    client, _ = seq_client
    monkeypatch.setattr(settings, "SEQUENCES_MAX_GENE_SPAN_BP", 50)         # gene 1 spans 51 bp

    def no_fetch(self, *a, **kw):
        raise AssertionError("GFF read for a gene over the span limit")

    monkeypatch.setattr(TabixCache, "fetch", no_fetch)
    plan = client.post("/transcripts", json=TP53).json()
    assert plan["n_genes"] == 5 and plan["n_skipped"] == 5
    assert {g["reason"] for g in plan["genes"]} == {"window_too_large"}
    assert "spans 51 bp" in plan["genes"][0]["message"]


def test_a_sequence_count_out_of_time_queues_anyway_and_the_runner_enforces_the_cap(
        seq_client, monkeypatch):
    from services.seq_runner import run_pending_once, stop_runner
    from settings import settings
    client, _ = seq_client
    monkeypatch.setattr(settings, "SEQUENCES_PRECOUNT_BUDGET_S", 0.0)     # no time to count
    monkeypatch.setattr(settings, "SEQUENCES_MAX_SEQUENCES", 9)           # the request gives 10
    many = {**TP53, "transcript": "all"}
    est = estimate(client, many).json()
    assert est["n_genes"] == 5 and est["n_sequences"] is None and est["n_skipped"] is None
    assert est["over_limit"] is False and "stopped after 0 s" in est["note"]
    stop_runner()
    r = client.post("/downloads", json=many)
    assert r.status_code == 202, r.text                                    # queued uncounted
    assert run_pending_once() == 1
    st = client.get(f"/downloads/{r.json()['id']}").json()
    assert st["state"] == "failed" and st["error"]["code"] == "too_many_sequences"


def test_a_count_within_its_budget_still_refuses_before_queueing(seq_client, monkeypatch):
    from settings import settings
    client, _ = seq_client
    monkeypatch.setattr(settings, "SEQUENCES_MAX_SEQUENCES", 9)
    est = estimate(client, {**TP53, "transcript": "all"}).json()
    assert est["note"] is None and est["over_limit"] is True and est["n_sequences_at_least"] == 10
    r = client.post("/downloads", json={**TP53, "transcript": "all"})
    assert r.status_code == 413 and r.json()["detail"]["code"] == "too_many_sequences"


def test_the_count_budget_also_bounds_the_wait_for_an_open_index(seq_client, monkeypatch):
    from services.seq_slots import pool
    from settings import settings
    client, _ = seq_client
    monkeypatch.setattr(settings, "SEQUENCES_RESOLVE_WORKERS", 1)
    monkeypatch.setattr(settings, "SEQUENCES_PRECOUNT_BUDGET_S", 0.3)
    with pool.running(), pool.index("download"):           # the only index stays busy
        t0 = time.monotonic()
        est = estimate(client, {**TP53, "transcript": "all"}).json()
        took = time.monotonic() - t0
    assert est["n_sequences"] is None and "stopped after 0.3 s" in est["note"]
    assert 0.25 <= took < 5


def test_polling_reuses_one_queue_scan_per_second_and_a_runner_pass_scans_once(
        seq_client, monkeypatch):
    import threading as _t

    from services import seq_results, seq_runner
    from services.seq_runner import stop_runner
    from settings import settings
    client, _ = seq_client
    monkeypatch.setattr(settings, "SEQUENCES_IP_MAX_ACTIVE", 10)
    stop_runner()
    ids = [client.post("/downloads", json={**TP53, "max_genes": n}).json()["id"] for n in (5, 6, 7)]
    scans = []
    real = seq_results.entries

    def counted():
        scans.append(1)
        return real()

    monkeypatch.setattr(seq_results, "entries", counted)
    monkeypatch.setattr(seq_runner, "entries", counted)
    seq_results._snapshot = None
    positions = [client.get(f"/downloads/{i}").json()["queue_position"] for i in ids * 3]
    assert positions == [1, 2, 3] * 3 and len(scans) == 1          # nine polls, one scan
    seq_results._snapshot = None
    client.get(f"/downloads/{ids[0]}")
    time.sleep(seq_results.SNAPSHOT_MAX_AGE_S + 0.05)
    client.get(f"/downloads/{ids[0]}")
    assert len(scans) == 3                                           # stale after a second

    scans.clear()
    monkeypatch.setattr(seq_runner, "_slots", lambda lane: 2 if lane == seq_results.SERVER else 0)
    monkeypatch.setattr(seq_runner, "_run_one", lambda *a: None)    # start nothing for real
    running: dict = {}
    assert seq_runner._fill(running, False, _t.Event(), set()) == 2
    assert sorted(running) == sorted(ids[:2]) and len(scans) == 1  # two starts, one scan


# ---------------------------------------------------------------- ids: the client's own IDs

def _shard(work: Path, aid: str) -> sqlite3.Connection:
    return sqlite3.connect(work / "per_gff" / aid / "genes.sqlite")


@pytest.fixture()
def ids_client(seq_client, monkeypatch):
    """seq_client with the gene shards readable, and some identifiers added to 'nonames'
    (a shard the loci index has no name for): locus tag, transcript accession, and a second
    locus that repeats the GFF ID ``gene-1``."""
    from settings import settings
    client, work = seq_client
    monkeypatch.setattr(settings, "GENE_CORPUS_DIR", str(work))
    conn = _shard(work, "nonames")
    conn.executemany("INSERT INTO gene_xref VALUES (?,?,?,?,?,?)", [
        (1, "locus_tag", "LT_0001", None, "gff", 0),
        (1, "refseq_transcript", "tx1b", None, "gff", 1),
    ])
    conn.commit()
    conn.close()
    return client, work


def _tx(fasta: str) -> list[str]:
    return [h.split("|")[5].split()[0] for h in headers(fasta)]


def test_ids_find_genes_the_loci_index_has_no_name_for(ids_client):
    client, _ = ids_client
    by_name = dl(client, {"action": "cds", "query": {"names": ["gene-1"], "alias": "off"}})
    assert by_name.status_code == 404 and by_name.json()["detail"]["code"] == "no_genes_matched"
    r = dl(client, {"action": "cds", "ids": {"nonames": ["gene-1"]}})
    assert r.status_code == 200, r.text
    assert r.headers["X-Gene-Count"] == "1" and r.headers["X-Sequence-Count"] == "1"
    rows = [ln.split("\t") for ln in report(client, r).strip().splitlines()[1:]]
    assert [(c[0], c[3]) for c in rows] == [("nonames:1", "ok")]
    assert "chr1:100-150(+)" in headers(r.text)[0]


def test_ids_take_one_annotation_many_ids_and_several_annotations(ids_client):
    client, _ = ids_client
    r = dl(client, {"action": "cds", "ids": {"nonames": ["gene-1"], "ann0": ["gene-1", "gene-2"]}})
    assert r.status_code == 200 and r.headers["X-Gene-Count"] == "3"
    # Order: annotations sorted, ids as given; a repeated id counts once.
    again = dl(client, {"action": "cds",
                        "ids": {"ann0": ["gene-1", "gene-2", "gene-1"], "nonames": ["gene-1"]}})
    assert again.headers["X-Download-Id"] == r.headers["X-Download-Id"]


def test_ids_match_locus_tags_and_pick_a_transcript_from_a_transcript_accession(ids_client):
    client, _ = ids_client
    tag = dl(client, {"action": "cds", "ids": {"nonames": ["LT_0001"]}})
    assert _tx(tag.text) == ["tx1a"]                                     # the rule: longest CDS
    pinned = dl(client, {"action": "cds", "ids": {"nonames": ["tx1b"]}})
    assert _tx(pinned.text) == ["tx1b"]                                  # the accession picks it
    prefixed = dl(client, {"action": "cds", "ids": {"nonames": ["rna-tx1b"]}})
    assert _tx(prefixed.text) == ["tx1b"]                                # ...also with the GFF prefix


def test_ids_that_resolve_to_nothing_or_to_several_genes(ids_client):
    client, work = ids_client
    conn = _shard(work, "nonames")
    conn.execute("INSERT INTO gene (local_id, source_gene_id, feature_type, seqid, start, end, strand,"
                 " parse_flags) VALUES (9, 'gene-1', 'gene', 'chr2', 5, 9, 1, 0)")
    conn.commit()
    conn.close()
    missing = dl(client, {"action": "cds", "ids": {"nonames": ["nope"]}})
    assert missing.status_code == 404 and missing.json()["detail"]["code"] == "id_not_found"
    twice = dl(client, {"action": "cds", "ids": {"nonames": ["gene-1"]}})
    assert twice.status_code == 422 and twice.json()["detail"]["code"] == "id_ambiguous"
    skip = dl(client, {"action": "cds", "on_error": "skip",
                       "ids": {"nonames": ["gene-1", "nope"], "ann0": ["gene-2"], "ghost": ["gene-1"]}})
    assert skip.status_code == 200 and skip.headers["X-Skipped-Count"] == "3"
    rows = [ln.split("\t") for ln in report(client, skip).strip().splitlines()[1:]]
    assert sorted((c[0], c[7]) for c in rows) == [
        ("ann0:2", ""), ("ghost:gene-1", "annotation_not_found"),
        ("nonames:gene-1", "id_ambiguous"), ("nonames:nope", "id_not_found")]


def test_ids_say_so_when_an_annotation_has_no_gene_shard(ids_client):
    import shutil
    client, work = ids_client
    shutil.rmtree(work / "per_gff" / "ann3")
    r = dl(client, {"action": "cds", "ids": {"ann3": ["gene-1"]}})
    assert r.status_code == 503 and r.json()["detail"]["code"] == "gene_shard_unavailable"


def test_ids_body_is_validated(ids_client):
    client, _ = ids_client
    def code(body):
        r = dl(client, {"action": "cds", **body})
        return r.status_code, r.json()["detail"]["code"]
    assert code({"ids": {}}) == (422, "items_required")
    assert code({"ids": {"nonames": []}}) == (422, "items_required")
    assert code({"ids": ["gene-1"]})[0] == 422
    assert code({"ids": {"nonames": [1]}})[0] == 422
    assert code({"ids": {"nonames": ["gene-1"]}, "loci": ["nonames:1"]}) == (422, "exactly_one_source")
    assert code({"ids": {"nonames": [f"g{i}" for i in range(5001)]}}) == (422, "too_many_items")


def test_ids_dry_run_counts_without_a_download(ids_client):
    client, _ = ids_client
    est = estimate(client, {"action": "cds", "ids": {"ann0": ["gene-1", "gene-2"]}}).json()
    assert est["n_genes"] == 2 and est["n_sequences"] == 2 and est["n_skipped"] == 0
    assert client.get("/downloads/quota").json()["used"] == 0


def test_ids_are_counted_from_the_request_without_opening_a_gene_shard(ids_client, monkeypatch):
    from services import seq_genes
    client, _ = ids_client
    body = {"action": "cds", "ids": {"ann0": ["gene-1", "gene-2"], "ghost": ["x"]}}
    opened = []
    real = seq_genes.open_shard
    monkeypatch.setattr(seq_genes, "open_shard", lambda a: opened.append(a) or real(a))
    est = estimate(client, {**body, "max_genes": 3}).json()
    assert est["n_genes"] == 3 and est["complete"] is True and est["est_bp_upper_bound"] == 2 * 51
    opened.clear()
    over = estimate(client, {**body, "max_genes": 2}).json()
    assert over["n_genes"] is None and over["n_genes_at_least"] == 3 and over["over_limit"] is True
    assert over["est_bp_upper_bound"] is None
    r = client.post("/downloads", json={**body, "max_genes": 2})       # the cap is checked, no shard read
    assert r.status_code == 413 and r.json()["detail"]["code"] == "too_many_genes"
    assert opened == []


def test_the_ids_dry_run_takes_a_plan_slot_and_stops_reading_shards_after_the_budget(
        ids_client, monkeypatch):
    import threading
    from helpers import concurrency
    from settings import settings
    client, _ = ids_client
    body = {"action": "cds", "ids": {"ann0": ["gene-1", "gene-2"]}}
    monkeypatch.setattr(settings, "SEQUENCES_PRECOUNT_BUDGET_S", 0.0)       # no time to read shards
    est = estimate(client, body).json()
    assert est["n_genes"] == 2 and est["est_bp_upper_bound"] is None and est["over_limit"] is False
    taken = threading.Semaphore(1)
    taken.acquire()
    monkeypatch.setattr(concurrency, "_PLAN_SEMAPHORE", taken)
    r = estimate(client, body)
    assert r.status_code == 503 and r.json()["detail"]["code"] == "plan_busy"
    # The sequence count of a real POST is gated by the same slot.
    assert client.post("/downloads", json={**body, "transcript": "all"}).status_code == 503


@pytest.mark.parametrize("taxid,field", [(9606, "9606"), (0, "NA"), (None, "NA")])
def test_the_defline_carries_the_taxon_id_after_the_organism(taxid, field):
    from types import SimpleNamespace
    from services.seq_export import _defline
    gene = SimpleNamespace(symbol="TP53", gene_id="g1", organism="Homo sapiens", taxid=taxid,
                           accession="GCF_000001405.40", annotation_id="ann1", seqid="chr17")
    res = SimpleNamespace(gene=gene, models={"NM_1": SimpleNamespace(start=10, end=99, strand="-")})
    assert _defline(res, "NM_1", 0) == (
        f"TP53|Homo_sapiens|{field}|GCF_000001405.40|ann1|NM_1 chr17:10-99(-)")
    assert _defline(res, "NM_1", 50).endswith(" chr17:10-99(-) buffer=50")


def test_the_report_starts_with_what_was_asked_and_what_came_out(seq_client):
    client, _ = seq_client
    r = dl(client, {**TP53, "transcript": "longest", "buffer_bp": 0})
    raw = report_raw(client, r)
    head = [ln for ln in raw.splitlines() if ln.startswith("#")]
    assert raw.startswith("# annotrieve-genes download report\n")
    assert head and raw.splitlines()[len(head)].startswith("locus_ref\t")   # then the column row
    kv = dict(ln[2:].split(": ", 1) for ln in head[1:])
    assert kv["download_id"] == r.id and kv["data_version"] == r.headers["X-Data-Version"]
    assert kv["action"] == "cds" and kv["transcript_rule"] == "longest"
    assert kv["flank_bp"] == "0" and kv["on_error"] and kv["max_genes"]
    assert kv["genes_from"] == "query" and kv["query.names"] == "tp53"
    assert kv["query.alias"] == "off" and kv["query.include_taxids"] == "-"
    assert kv["genes"] == "5" and kv["sequences"] == "5" and kv["skipped_genes"] == "0"
    assert kv["fasta_record"].startswith(">symbol|organism|taxid|assembly|annotation_id|transcript_id")
    assert "'_'" in kv["fasta_spelling"] and kv["row_key"].startswith("locus_ref identifies a row")
    import json as _json
    assert _json.loads(kv["request_json"])["query"]["names"] == ["tp53"]
    assert all(ln.startswith("# ") for ln in head)
    assert "api_key" not in raw and "owner" not in raw.split("locus_ref")[0]   # no key, no client


def test_the_report_header_lists_loci_and_skipped_reasons(seq_client):
    client, _ = seq_client
    ref = client.post("/transcripts", json=TP53).json()["genes"][0]["locus_ref"]
    r = dl(client, {"loci": [ref, "nope:0"], "action": "cds", "on_error": "skip"})
    head = [ln for ln in report_raw(client, r).splitlines() if ln.startswith("#")]
    kv = dict(ln[2:].split(": ", 1) for ln in head[1:])
    assert kv["genes_from"] == "loci" and kv["loci"].startswith("2 entries; first: " + ref)
    assert kv["skipped_genes"].startswith("1 (") and "annotation_not_found" in kv["skipped_genes"]


def test_the_report_header_caps_long_lists_and_keeps_each_line_whole():
    from datetime import datetime, timezone
    from services.seq_export import report_header
    from services.seq_request import parse_request
    names = [f"gene{i}" for i in range(60)]
    req = parse_request({"query": {"names": names + ["bad\tname\nwith break"]}, "action": "cds"})
    text = report_header(req, download_id="abc", data_version="dv", catalogue_date=None, n_genes=1,
                         n_sequences=1, n_skipped=0, reasons={},
                         finished=datetime(2026, 12, 9, tzinfo=timezone.utc))
    lines = text.splitlines()
    assert all(ln.startswith("# ") and "\t" not in ln for ln in lines)
    names_line = next(ln for ln in lines if ln.startswith("# query.names:"))
    assert names_line.endswith("(+41 more)") and names_line.count(",") == 19
    assert "# catalogue_date: -" in lines and "# generated: 2026-12-09T00:00:00Z" in lines
    import json as _json
    blob = next(ln for ln in lines if ln.startswith("# request_json:"))[len("# request_json: "):]
    assert len(_json.loads(blob)["query"]["names"]) == 61          # the JSON is whole, the list capped
    big = parse_request({"query": {"names": [f"gene{i:04d}" for i in range(500)]}, "action": "cds"})
    text = report_header(big, download_id="abc", data_version="dv", catalogue_date="2026-12-07",
                         n_genes=1, n_sequences=1, n_skipped=0, reasons={})
    assert "# request_json: (not written: " in text and "# catalogue_date: 2026-12-07" in text


def test_the_example_body_of_the_docs_is_a_valid_request(seq_client):
    from routers.downloads import DownloadBody
    client, _ = seq_client
    [example] = DownloadBody.model_json_schema()["examples"]
    r = estimate(client, example)
    assert r.status_code == 200, r.text


def test_genomic_is_the_whole_gene_one_record_per_gene_whatever_transcript_is_sent(seq_client):
    client, _ = seq_client
    base = {"query": {"names": ["tp53"], "alias": "off"}, "action": "genomic"}
    ids, sizes = set(), set()
    for choice in (None, "longest", "all", "most_exons", {"rank_by": ["span"], "keep": 3}):
        body = base if choice is None else {**base, "transcript": choice}
        ids.add(client.post("/downloads", json=body).json()["id"])          # one download, however it is asked
    assert len(ids) == 1
    r = dl(client, {**base, "transcript": "all"})
    assert r.status_code == 200 and r.headers["X-Sequence-Count"] == "5", report(client, r)   # 5 genes, 5 records
    rows = [ln.split("\t") for ln in report(client, r).strip().splitlines()[1:]]
    assert {row[5] for row in rows} == {"gene"} and {row[6] for row in rows} == {"1"}   # rule, n_candidates
    assert len(headers(r.text)) == 5
    kv = dict(ln[2:].split(": ", 1) for ln in report_raw(client, r).splitlines() if ln.startswith("# ") and ": " in ln)
    assert kv["transcript_rule"] == "gene"


def test_genomic_gene_span_takes_the_flank_and_reads_no_gff(seq_client, monkeypatch):
    client, _ = seq_client
    from helpers import gff_slice
    monkeypatch.setattr(gff_slice, "load_features_from_lines",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("the GFF was read")))
    import services.seq_resolve as sr
    monkeypatch.setattr(sr, "load_features_from_lines", gff_slice.load_features_from_lines)
    plain = dl(client, {"query": {"names": ["tp53"], "alias": "off"}, "action": "genomic"})
    flank = dl(client, {"query": {"names": ["tp53"], "alias": "off"}, "action": "genomic", "buffer_bp": 10})
    assert plain.status_code == 200 and flank.status_code == 200
    assert all("buffer=10" in h for h in headers(flank.text)) and not any("buffer" in h for h in headers(plain.text))
    assert plain.headers["X-Sequence-Count"] == flank.headers["X-Sequence-Count"] == "5"


def test_a_dry_run_says_when_the_sequences_were_not_counted(seq_client, monkeypatch):
    client, _ = seq_client
    import settings as settings_mod
    monkeypatch.setattr(settings_mod.settings, "SEQUENCES_PRECOUNT_MAX_GENES", 2)       # 5 genes are over it
    several = estimate(client, {**TP53, "transcript": "all"}).json()
    assert several["n_sequences"] is None and "not counted" in several["note"]
    assert "2 genes" in several["note"] and str(settings_mod.settings.SEQUENCES_MAX_SEQUENCES) in several["note"]
    one = estimate(client, TP53).json()                  # one transcript per gene: the count is the gene count
    assert one["note"] is None
    monkeypatch.setattr(settings_mod.settings, "SEQUENCES_PRECOUNT_MAX_GENES", 1000)
    assert estimate(client, {**TP53, "transcript": "all"}).json()["note"] is None      # counted


def test_genomic_loci_ignore_the_transcript_they_name(seq_client):
    client, _ = seq_client
    locus = client.post("/transcripts", json=TP53).json()["genes"][0]["annotation_id"] + ":1"
    pinned = {"locus_ref": locus, "transcript_id": "tx1b"}
    assert dl(client, {"action": "genomic", "loci": [locus]}).id == \
        dl(client, {"action": "genomic", "loci": [pinned]}).id        # the same whole gene, the same download
    assert dl(client, {"action": "cds", "loci": [locus]}).id != \
        dl(client, {"action": "cds", "loci": [pinned]}).id            # cds keeps the pin


def test_genomic_plan_lists_no_transcripts_and_pins_none(seq_client):
    client, _ = seq_client
    plan = client.post("/transcripts", json=TP53 | {"action": "genomic"}).json()
    assert plan["n_genes"] == 5 and plan["n_skipped"] == 0
    assert all(g["transcripts"] == [] and g["rule"] == "gene" and g["status"] == "ok" for g in plan["genes"])
    assert all(entry["transcript_id"] is None for entry in plan["loci"])
    ref = plan["loci"][0]["locus_ref"]
    one = client.get(f"/genes/{ref}/transcripts", params={"action": "genomic"}).json()
    assert one["transcripts"] == [] and one["rule"] == "gene" and one["strand"] == "+"
    # the selection can be posted back as it is, for genomic and for cds (no pin is made up)
    assert dl(client, {"action": "genomic", "loci": plan["loci"][:1]}).status_code == 200
    assert dl(client, {"action": "cds", "loci": plan["loci"][:1]}).status_code == 200
    # the other actions still list the real transcripts
    cds = client.get(f"/genes/{ref}/transcripts", params={"action": "cds"}).json()
    assert [t["transcript_id"] for t in cds["transcripts"]] == ["tx1a", "tx1b"]


def test_genomic_plan_leaves_skipped_genes_out_of_the_selection(seq_client, monkeypatch):
    import settings as settings_mod
    client, _ = seq_client
    monkeypatch.setattr(settings_mod.settings, "SEQUENCES_MAX_GENE_SPAN_BP", 10)    # every gene is too long
    plan = client.post("/transcripts", json=TP53 | {"action": "genomic"}).json()
    assert plan["n_genes"] == plan["n_skipped"] == 5
    assert {g["reason"] for g in plan["genes"]} == {"window_too_large"}
    assert plan["loci"] == []
