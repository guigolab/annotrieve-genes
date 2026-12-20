"""genomic = the whole gene on the gene's strand: minus-strand genes are fetched from NCBI with strand=2."""
from __future__ import annotations

import dataclasses
from types import SimpleNamespace
from urllib.parse import parse_qsl

import httpx

from helpers.ncbi_eutils import NcbiEutilsClient, reset_ncbi_client
from helpers.windows import CoalescedWindow, GenomicWindow, coalesce_windows
from services.seq_export import _cut
from tests.test_sequences_api import seq_client  # noqa: F401

_COMP = str.maketrans("ACGT", "TGCA")


def base(p: int) -> str:
    return "ACGT"[(p * p + 3 * p) % 4] if p % 7 else "AACCGGT"[p % 5]


def plus(a: int, b: int) -> str:
    return "".join(base(p) for p in range(a, b + 1))


def minus(a: int, b: int) -> str:
    return plus(a, b).translate(_COMP)[::-1]


def positional_ncbi(seqlen: int = 10_000) -> NcbiEutilsClient:
    """NCBI as efetch answers: seq_start..seq_stop on strand 1, or its reverse complement on strand 2;
    a window past the end of the sequence is cut there."""
    calls: list[dict] = []

    def handler(request: httpx.Request) -> httpx.Response:
        p = dict(parse_qsl(request.content.decode()))
        a, b = int(p["seq_start"]), min(int(p["seq_stop"]), seqlen)
        calls.append(p)
        body = plus(a, b) if p["strand"] == "1" else minus(a, b)
        return httpx.Response(200, text=">chr1\n" + body + "\n")

    client = NcbiEutilsClient(rate_per_sec=1000, cache_mb=0, transport=httpx.MockTransport(handler))
    client.calls = calls
    return client


def test_a_minus_window_is_cut_from_the_top_of_what_ncbi_returned():
    w = GenomicWindow("chr1", 100, 150, 2)
    parent = CoalescedWindow("chr1", 90, 160, (w,), 2)
    res = SimpleNamespace(window=w, models={})
    fetched = {("chr1", 90, 160, 2): minus(90, 160)}
    window, seq = _cut(res, parent, fetched, 0)
    assert seq == minus(100, 150) and window == w


def test_a_minus_window_past_the_end_of_the_sequence_is_clipped_at_the_end():
    w = GenomicWindow("chr1", 100, 170, 2)                 # the flank runs past the end (155)
    parent = CoalescedWindow("chr1", 100, 170, (w,), 2)
    res = SimpleNamespace(window=w, models={"t": SimpleNamespace(start=110, end=150)})
    fetched = {("chr1", 100, 170, 2): minus(100, 155)}      # NCBI stopped at 155
    window, seq = _cut(res, parent, fetched, 20)
    assert seq == minus(100, 155) and window == GenomicWindow("chr1", 100, 155, 2)


def test_windows_of_the_two_strands_are_never_merged():
    out = coalesce_windows([GenomicWindow("a", 1, 10, 1), GenomicWindow("a", 5, 20, 2),
                            GenomicWindow("a", 8, 30, 1)])
    assert sorted((c.strand, c.start, c.stop) for c in out) == [(1, 1, 30), (2, 5, 20)]


def test_a_genomic_download_gives_minus_genes_the_reverse_complement_from_ncbi(seq_client, tmp_path):
    from services import seq_export as se
    from services.seq_request import parse_request
    from services.seq_source import Source

    client = positional_ncbi()
    reset_ncbi_client(client)
    req = parse_request({"action": "genomic", "buffer_bp": 5,
                         "query": {"names": ["tp53"], "alias": "off"}})
    src = Source(req)
    try:
        items = [(ref, dataclasses.replace(g, strand="-") if g and i % 2 else g, r)
                 for i, (ref, g, r) in enumerate(src.items())]      # every second gene on the minus strand
        result = se.run_export(req, iter(items), out_dir=tmp_path / "out", total=None, progress=None,
                               client=client, fetch_threads=2, check=lambda: None,
                               data_version=src.data_version, catalogue_date=src.catalogue_date)
    finally:
        src.close()
    assert result.n_sequences == 5 and result.n_skipped == 0
    records = [r for r in result.fasta_path.read_text().split(">")[1:]]
    kinds = set()
    for rec in records:
        head, *lines = rec.strip().splitlines()
        strand = head.split("(")[-1][0]
        want = (minus if strand == "-" else plus)(95, 155)        # gene 100-150 and the 5 bp flank
        assert "".join(lines) == want and all(len(x) <= 70 for x in lines)
        assert head.endswith(f"chr1:100-150({strand}) buffer=5")
        kinds.add(strand)
    assert kinds == {"+", "-"}
    assert {c["strand"] for c in client.calls} == {"1", "2"}      # the minus genes were asked for as strand 2
