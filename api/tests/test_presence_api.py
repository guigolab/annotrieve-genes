"""Presence-backed /names and /hits: alias as a suggestion."""
from __future__ import annotations

import sqlite3
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from gene_corpus.sql.postings import decode_postings, encode_postings
from gene_corpus.sql.serve_presence import _OUT_SCHEMA
from helpers.postings import iter_bits, to_bitset

MAX_ORD = 3
# name -> (sym ordinals, alias ordinals)
NAMES = {
    "brca1": ([1], []),
    "p53": ([], [1, 2]),
    "selenoh": ([], [3]),
    "seleno1": ([1], []),
    "selenow": ([2, 3], []),
    "tp53": ([1, 2], [3]),
}


def build_presence(path: Path) -> None:
    conn = sqlite3.connect(path)
    conn.executescript(_OUT_SCHEMA)
    conn.executemany(
        "INSERT INTO annotation (ord, annotation_id, taxid, organism_name, assembly_accession, "
        "assembly_name, source, release_date, gff_path, is_reference) VALUES (?,?,?,?,?,?,?,?,?,?)",
        [(1, "ann-human", 9606, "Homo sapiens", "GCF_1", "GRCh38", 3, "2024-01-02",
          "/data/annotrieve/files/9606/GCF_1/RefSeq_a.gff.gz", 1),
         (2, "ann-mouse", 10090, "Mus musculus", "GCF_2", "GRCm39", 3, "2024-02-02",
          "/data/annotrieve/files/10090/GCF_2/RefSeq_b.gff.gz", 0),
         (3, "ann-fish", 7955, "Danio rerio", "GCF_3", "GRCz11", 1, "2023-03-03",
          "/data/annotrieve/files/7955/GCF_3/Ensembl_c.gff.gz", 0)])
    conn.executemany("INSERT INTO named VALUES (?)", [(1,), (3,)])
    conn.executemany("INSERT INTO lineage VALUES (?,?)",
                     [(9606, 1), (40674, 1), (10090, 2), (40674, 2), (7955, 3)])
    for i, (name, (sym, alias)) in enumerate(sorted(NAMES.items()), 1):
        only = len(set(alias) - set(sym))
        conn.execute("INSERT INTO name_dict VALUES (?,?,?,?)", (name, i, len(sym), only))
        conn.execute("INSERT INTO posting VALUES (?,?,?)", (
            i, encode_postings(sym, MAX_ORD) if sym else None,
            encode_postings(alias, MAX_ORD) if alias else None))
    conn.executemany("INSERT INTO meta VALUES (?,?)",
                     [("data_version", "abc123"), ("schema_version", "1"),
                      ("n_annotations", "4"), ("n_annotations_with_names", "3"),
                      ("built_at", "2026-11-30T01:42:00"), ("catalogue_loaded_at", "2026-11-30T00:01:02Z")])
    conn.commit()
    conn.close()


@pytest.fixture()
def presence_client(tmp_path: Path):
    import settings as settings_mod
    from helpers import presence as presence_mod
    from main import create_app

    root = tmp_path / "serve"
    (root / "v1").mkdir(parents=True)
    build_presence(root / "v1" / "presence.sqlite")
    (root / "current").symlink_to("v1")
    old = settings_mod.settings.PRESENCE_DIR
    settings_mod.settings.PRESENCE_DIR = str(root)
    presence_mod.close_presence()
    with TestClient(create_app()) as client:
        yield client, root
    presence_mod.close_presence()
    settings_mod.settings.PRESENCE_DIR = old


def rows_by_id(body):
    return {r[0]: r for r in body["rows"]}


def test_suggest_is_the_default(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/hits", params={"names": "TP53,brca1"}).json()
    assert body["alias"] == "suggest" and body["data_version"] == "abc123"
    assert body["fields"][-4:] == ["alias_only", "organism_name", "assembly_accession",
                                   "is_reference_genome"]
    t0, t1 = body["terms"]
    assert (t0["n_hits"], t0["n_alias_extra"], t0["namespaces"]) == (2, 1, ["symbol", "alias"])
    assert (t1["n_hits"], t1["n_alias_extra"]) == (1, 0)
    assert [r[0] for r in body["rows"]] == ["ann-human", "ann-mouse", "ann-fish"]
    rows = rows_by_id(body)
    assert rows["ann-human"][3] == [0, 1] and rows["ann-human"][6] == []
    assert rows["ann-mouse"][3] == [0]
    assert rows["ann-fish"][3] == [] and rows["ann-fish"][6] == [0]     # alias only
    assert rows["ann-fish"][7] == "Danio rerio"
    assert [rows[a][9] for a in ("ann-human", "ann-mouse", "ann-fish")] == [True, False, False]


def test_alias_off_and_include(presence_client) -> None:
    client, _ = presence_client
    off = client.get("/hits", params={"names": "tp53", "alias": "off"}).json()
    assert {r[0] for r in off["rows"]} == {"ann-human", "ann-mouse"}
    assert off["terms"][0]["n_alias_extra"] == 0
    inc = client.get("/hits", params={"names": "tp53", "alias": "include"}).json()
    assert {r[0] for r in inc["rows"]} == {"ann-human", "ann-mouse", "ann-fish"}
    fish = rows_by_id(inc)["ann-fish"]
    assert fish[3] == [0] and fish[6] == []
    assert inc["terms"][0]["n_hits"] == 3


def test_alias_only_name_has_no_matches_but_a_suggestion(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/hits", params={"names": "p53"}).json()
    assert body["terms"][0]["n_hits"] == 0 and body["terms"][0]["n_alias_extra"] == 2
    assert all(r[3] == [] and r[6] == [0] for r in body["rows"])


def test_taxon_scope(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/hits", params={"names": "tp53", "include_taxids": "40674"}).json()
    assert {r[0] for r in body["rows"]} == {"ann-human", "ann-mouse"}
    assert body["terms"][0]["n_alias_extra"] == 0
    body = client.post("/hits", json={"names": ["tp53"], "exclude_taxids": [10090],
                                      "alias": "include"}).json()
    assert {r[0] for r in body["rows"]} == {"ann-human", "ann-fish"}


def test_invalid_alias_mode_is_422(presence_client) -> None:
    client, _ = presence_client
    assert client.get("/hits", params={"names": "tp53", "alias": "maybe"}).status_code == 422
    assert client.get("/names", params={"prefix": "seleno", "alias": "x"}).status_code == 422


def test_names_prefix_counts(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/names", params={"prefix": "seleno"}).json()
    got = {r["name"]: (r["n_annotations"], r["n_alias_extra"]) for r in body["results"]}
    assert got == {"selenow": (2, 0), "seleno1": (1, 0)}      # alias-only selenoh is hidden
    assert [r["name"] for r in body["results"]] == ["selenow", "seleno1"]
    off = client.get("/names", params={"prefix": "seleno", "alias": "off"}).json()
    assert {r["name"] for r in off["results"]} == {"selenow", "seleno1"}
    inc = client.get("/names", params={"prefix": "seleno", "alias": "include"}).json()
    assert {r["name"]: r["n_annotations"] for r in inc["results"]}["selenoh"] == 1
    tp = client.get("/names", params={"prefix": "tp5"}).json()
    assert [(r["name"], r["n_annotations"], r["n_alias_extra"]) for r in tp["results"]] == [("tp53", 2, 1)]


def test_names_scoped_counts(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/names", params={"prefix": "seleno", "exclude_taxids": "7955"}).json()
    got = {r["name"]: (r["n_annotations"], r["n_alias_extra"]) for r in body["results"]}
    assert got == {"selenow": (1, 0), "seleno1": (1, 0)}


def test_presence_missing_is_503(presence_client) -> None:
    client, root = presence_client
    (root / "current").unlink()
    assert client.get("/hits", params={"names": "tp53"}).status_code == 503


@pytest.mark.parametrize("ords,max_ord", [
    ([1, 2, 3], 3), ([5, 4000], 5000), (list(range(0, 4000, 2)), 4000), ([0], 0), ([7], 7),
])
def test_api_decoder_matches_the_builders_codec(ords, max_ord) -> None:
    blob = encode_postings(ords, max_ord)
    assert list(iter_bits(to_bitset(blob))) == decode_postings(blob) == ords


def test_sources_filter_and_facets(presence_client) -> None:
    client, _ = presence_client
    plain = client.get("/hits", params={"names": "tp53"}).json()
    assert plain["facets"] == {"source": {"Ensembl": 1, "GenBank": 0, "RefSeq": 2}}
    refseq = client.get("/hits", params={"names": "tp53", "sources": "refseq"}).json()
    assert {r[0] for r in refseq["rows"]} == {"ann-human", "ann-mouse"}
    assert refseq["source_filter"] == ["RefSeq"]
    assert refseq["facets"] == plain["facets"]              # counts are taken before the filter
    ensembl = client.get("/hits", params={"names": "tp53", "sources": "Ensembl,RefSeq"}).json()
    assert len(ensembl["rows"]) == 3
    bad = client.get("/hits", params={"names": "tp53", "sources": "ncbi"})
    assert bad.status_code == 422 and bad.json()["detail"]["code"] == "invalid_source"


def test_min_matched(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/hits", params={"names": "TP53,brca1", "min_matched": 2}).json()
    assert [r[0] for r in body["rows"]] == ["ann-human"] and body["min_matched"] == 2
    one = client.get("/hits", params={"names": "TP53,brca1", "min_matched": 1}).json()
    assert {r[0] for r in one["rows"]} == {"ann-human", "ann-mouse"}      # alias-only fish is dropped
    too_big = client.get("/hits", params={"names": "TP53,brca1", "min_matched": 3})
    assert too_big.status_code == 422 and too_big.json()["detail"]["code"] == "invalid_min_matched"
    assert client.get("/hits", params={"names": "tp53", "min_matched": 0}).status_code == 422
    post = client.post("/hits", json={"names": ["tp53", "brca1"], "min_matched": 2}).json()
    assert [r[0] for r in post["rows"]] == ["ann-human"]


def test_records_shape(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/hits", params={"names": "TP53,brca1", "shape": "records"}).json()
    assert "rows" not in body and body["total"] == 3
    human, mouse, fish = body["results"]
    assert human["annotation_id"] == "ann-human" and human["source"] == "RefSeq"
    assert (human["n_matched"], human["n_terms"], human["missing"]) == (2, 2, [])
    assert (mouse["n_matched"], mouse["matched"], mouse["missing"]) == (1, [0], [1])
    assert fish["n_matched"] == 0 and fish["alias_only"] == [0] and fish["missing"] == [0, 1]
    assert human["download_url"].endswith("/files/9606/GCF_1/RefSeq_a.gff.gz")
    assert client.get("/hits", params={"names": "tp53", "shape": "wide"}).status_code == 422


def test_tsv_format(presence_client) -> None:
    client, _ = presence_client
    r = client.get("/hits", params={"names": "TP53,brca1", "format": "tsv", "min_matched": 1})
    assert r.status_code == 200 and r.headers["content-type"].startswith("text/tab-separated-values")
    assert r.headers["x-data-version"] == "abc123"
    lines = r.text.splitlines()
    assert lines[0].startswith("#format=tsv data_version=abc123")
    assert "min_matched=1" in lines[1] and "names=TP53,brca1" in lines[1]
    header = lines[2].split("\t")
    assert header[:3] == ["annotation_id", "organism_name", "taxid"] and header[-2:] == ["download_url", "is_reference_genome"]
    human = dict(zip(header, lines[3].split("\t")))
    assert human["annotation_id"] == "ann-human" and human["matched_terms"] == "TP53,brca1"
    mouse = dict(zip(header, lines[4].split("\t")))
    assert mouse["missing_terms"] == "brca1" and mouse["n_matched"] == "1"
    assert (human["is_reference_genome"], mouse["is_reference_genome"]) == ("true", "false")
    assert lines[-1] == "#end rows=2 complete=true"
    assert client.get("/hits", params={"names": "tp53", "format": "xml"}).status_code == 422
    post = client.post("/hits", json={"names": ["tp53"], "format": "tsv"})
    assert post.status_code == 200 and post.text.splitlines()[-1].startswith("#end rows=3")


def test_unknown_parameters_are_rejected_not_ignored(presence_client) -> None:
    client, _ = presence_client
    r = client.get("/hits", params={"names": "tp53", "frmat": "tsv"})
    assert r.status_code == 422
    detail = r.json()["detail"]
    assert detail["code"] == "unknown_parameter" and detail["unknown"] == ["frmat"]
    assert "min_matched" in detail["allowed"]
    assert client.get("/names", params={"prefix": "seleno", "format": "tsv"}).status_code == 422
    assert client.get("/loci", params={"names": "tp53", "limti": 1}).status_code == 422
    assert client.post("/hits", json={"names": ["tp53"], "min_matchd": 2}).status_code == 422


def test_hits_prefix_term_is_expanded_and_echoed(presence_client) -> None:
    presence_client, _ = presence_client
    r = presence_client.get("/hits", params={"names": "seleno*"})
    assert r.status_code == 200, r.text
    t = r.json()["terms"][0]
    assert t["kind"] == "prefix" and t["names"] == ["seleno1", "selenow"]  # selenoh is alias-only
    assert t["n_names"] == 2 and t["found"]


def test_hits_prefix_options_and_split(presence_client) -> None:
    presence_client, _ = presence_client
    body = {"terms": [{"q": "seleno*", "exclude": ["selenow"]}]}
    t = presence_client.post("/hits", json=body).json()["terms"][0]
    assert t["names"] == ["seleno1"]
    t = presence_client.post("/hits", json={"terms": [{"q": "seleno*", "split": True}]}).json()["terms"]
    assert [x["name"] for x in t] == ["seleno1", "selenow"] and t[0]["from_prefix"] == "seleno*"
    r = presence_client.post("/hits", json={"terms": [{"q": "tp53", "split": True}]})
    assert r.status_code == 422 and r.json()["detail"]["code"] == "option_needs_prefix"


def test_hits_prefix_limits(presence_client) -> None:
    presence_client, _ = presence_client
    for q, code in (("se*", "prefix_too_short"), ("sel*no", "invalid_prefix")):
        r = presence_client.get("/hits", params={"names": q})
        assert r.status_code == 422 and r.json()["detail"]["code"] == code


def test_names_sources_filter(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/names", params={"prefix": "seleno", "sources": "Ensembl"}).json()
    assert body["source_filter"] == ["Ensembl"]
    assert [(r["name"], r["n_annotations"]) for r in body["results"]] == [("selenow", 1)]


def test_health_reports_version_and_lookup(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/health").json()
    assert body["status"] == "ok" and body["data_version"] == "abc123"
    assert body["lookup"] == "ok" and body["loci"] == "unpublished" and body["index"] == "disk"
    assert body["corpus"] == {"n_annotations": 4, "n_annotations_with_names": 3}
    assert body["built_at"] == "2026-11-30T01:42:00" and body["catalogue_date"] == "2026-11-30T00:01:02Z"
    assert "sync" not in body                                  # no sync has run


def test_health_reports_the_last_weekly_sync(presence_client) -> None:
    import json

    client, root = presence_client
    (root / "sync_status.json").write_text(json.dumps({
        "started_at": "2026-11-30T00:00:01Z", "finished_at": "2026-11-30T02:10:00Z",
        "outcome": "failed", "failed_step": "stage", "error": "x" * 50, "data_version": "abc"}))
    body = client.get("/health").json()
    assert body["status"] == "ok"                              # the published index still serves
    assert body["sync"] == {"started_at": "2026-11-30T00:00:01Z", "finished_at": "2026-11-30T02:10:00Z",
                            "outcome": "failed", "failed_step": "stage", "data_version": "abc"}
    (root / "sync_status.json").write_text("not json")
    assert "sync" not in client.get("/health").json()


def test_health_shows_a_large_drop_and_the_warning_count_not_their_text(presence_client) -> None:
    import json

    client, root = presence_client
    (root / "sync_status.json").write_text(json.dumps({
        "started_at": "2026-12-08T06:00:01Z", "outcome": "published",
        "warnings": ["the report lost 700 of the previous 1,000 annotations ...",
                     "shard removal: OSError: /data/gene_corpus/per_gff/x busy"],
        "large_drop": {"removed": 700, "previous": 1000}}))
    sync = client.get("/health").json()["sync"]
    assert sync["n_warnings"] == 2 and sync["large_drop"] == {"removed": 700, "previous": 1000}
    assert "warnings" not in sync and "/data" not in json.dumps(sync)


def test_health_fails_when_nothing_is_published(presence_client) -> None:
    client, root = presence_client
    (root / "current").unlink()
    r = client.get("/health")
    assert r.status_code == 503
    assert r.json() == {"status": "unavailable", "reason": "presence_unavailable"}


@pytest.mark.parametrize("value", ["99999999999999999999", "\u00b2", "-1", "1_0", "x"])
def test_taxid_values_that_are_not_plain_positive_integers_are_422(presence_client, value) -> None:
    client, _ = presence_client
    for route in ("/hits", "/names"):
        params = {"names" if route == "/hits" else "prefix": "tp53", "include_taxids": value}
        r = client.get(route, params=params)
        assert r.status_code == 422 and r.json()["detail"]["code"] == "invalid_taxid", (route, value)


def test_tsv_header_cannot_be_forged_through_a_name(presence_client) -> None:
    client, _ = presence_client
    r = client.post("/hits", json={"names": ["tp53", "x\n#end rows=0 complete=true\nforged\tline"],
                                   "format": "tsv"})
    assert r.status_code == 200
    lines = r.text.split("\n")
    assert sum(1 for line in lines if line.startswith("#query")) == 1
    assert not any(line.startswith(("forged", "#end rows=0")) for line in lines)
    assert lines[-2].startswith("#end rows=") and lines[-2].endswith("complete=true")


def test_coverage_counts_annotations_with_names_per_clade(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/coverage?taxids=40674,7955,9999").json()
    assert body["available"] is True
    by = {r["taxid"]: r for r in body["results"]}
    # Mammals: human (named) and mouse (not named); two organisms, one with names.
    assert by[40674] == {"taxid": 40674, "n_annotations": 2, "n_annotations_with_names": 1,
                         "n_organisms": 2, "n_organisms_with_names": 1}
    assert by[7955]["n_annotations_with_names"] == 1
    assert by[9999]["n_annotations"] == 0
    assert [r["taxid"] for r in body["results"]] == [40674, 7955, 9999]


def test_coverage_is_unavailable_on_older_builds(presence_client) -> None:
    client, root = presence_client
    import sqlite3 as _sqlite3
    from helpers import presence as presence_mod
    db = root / "v1" / "presence.sqlite"
    conn = _sqlite3.connect(db)
    conn.execute("DROP TABLE named")
    conn.commit()
    conn.close()
    presence_mod.close_presence()
    body = client.get("/coverage?taxids=40674").json()
    assert body == {"available": False, "data_version": "abc123", "results": []}


def test_coverage_rejects_bad_taxids(presence_client) -> None:
    client, _ = presence_client
    assert client.get("/coverage?taxids=x").status_code == 422
    assert client.get("/coverage").status_code == 422


def test_tsv_keeps_its_hits_slot_until_the_stream_ends(presence_client, monkeypatch) -> None:
    import threading
    from helpers import concurrency
    from routers import hits as hits_router
    monkeypatch.setattr(concurrency, "_HITS_SEMAPHORE", threading.Semaphore(1))
    args = dict(names="tp53", include_taxids=None, exclude_taxids=None, alias=None, sources=None,
                min_matched=None, shape=None, max_names=200)
    tsv = hits_router._gated(fmt="tsv", **args)
    assert tsv.status_code == 200
    busy = hits_router._gated(fmt="json", **args)            # the TSV result is still held
    assert busy.status_code == 503
    import anyio

    async def drain():
        return "".join([chunk async for chunk in tsv.body_iterator])

    body = anyio.run(drain)
    assert body.splitlines()[-1] == "#end rows=3 complete=true"
    assert hits_router._gated(fmt="json", **args).status_code == 200


def test_a_tsv_stream_dropped_before_reading_frees_its_slot(presence_client, monkeypatch) -> None:
    import threading
    from helpers import concurrency
    from routers import hits as hits_router
    monkeypatch.setattr(concurrency, "_HITS_SEMAPHORE", threading.Semaphore(1))
    args = dict(names="tp53", include_taxids=None, exclude_taxids=None, alias=None, sources=None,
                min_matched=None, shape=None, max_names=200)
    tsv = hits_router._gated(fmt="tsv", **args)
    del tsv                                                   # client gone before the first row
    import gc
    gc.collect()
    assert hits_router._gated(fmt="json", **args).status_code == 200


def _client_with_names(tmp_path, monkeypatch, many):
    """A client over a presence index whose names are ``many`` (name -> (symbol ords, alias ords))."""
    import sys
    import settings as settings_mod
    from helpers import presence as presence_mod
    from main import create_app
    monkeypatch.setattr(sys.modules[__name__], "NAMES", many)
    root = tmp_path / "serve"
    (root / "v1").mkdir(parents=True)
    build_presence(root / "v1" / "presence.sqlite")
    (root / "current").symlink_to("v1")
    monkeypatch.setattr(settings_mod.settings, "PRESENCE_DIR", str(root))
    presence_mod.close_presence()
    return TestClient(create_app()), presence_mod


def test_prefixes_expand_to_at_most_5000_names_in_total(tmp_path, monkeypatch) -> None:
    from services import terms
    assert terms.MAX_EXPANDED_NAMES == 5000 and terms.MAX_PREFIX_EXPAND == 5000
    monkeypatch.setattr(terms, "MAX_EXPANDED_NAMES", 500)
    many = {f"slc{i:03d}": ([1], []) for i in range(300)}
    many.update({f"znf{i:03d}": ([2], []) for i in range(300)})
    client, presence_mod = _client_with_names(tmp_path, monkeypatch, many)
    try:
        with client:
            one = client.post("/hits", json={"terms": [{"q": "slc*", "split": True}]})
            assert one.status_code == 200 and len(one.json()["terms"]) == 300
            both = client.post("/hits", json={"terms": [{"q": "slc*", "split": True},
                                                        {"q": "znf*", "split": True}]})
            assert both.status_code == 422
            assert both.json()["detail"]["code"] == "prefix_too_broad"
    finally:
        presence_mod.close_presence()


def test_a_prefix_over_the_old_500_limit_works_and_echoes_only_the_first_names(tmp_path, monkeypatch) -> None:
    many = {f"hox{i:04d}": ([1 + i % 2], []) for i in range(620)}
    client, presence_mod = _client_with_names(tmp_path, monkeypatch, many)
    try:
        with client:
            r = client.get("/hits", params={"names": "hox*"})
            assert r.status_code == 200
            term = r.json()["terms"][0]
            assert term["n_names"] == 620 and len(term["names"]) == 200 and term["truncated"] is True
            assert term["names"][0] == "hox0000"
            short = client.get("/hits", params={"names": "hox000*"}).json()["terms"][0]
            assert short["n_names"] == 10 and len(short["names"]) == 10 and short["truncated"] is False
    finally:
        presence_mod.close_presence()


def test_names_pages_in_the_same_order_as_the_full_list(tmp_path, monkeypatch) -> None:
    many = {f"hox{i:04d}": ([1] * 1 if i % 3 else [1, 2], []) for i in range(620)}
    client, presence_mod = _client_with_names(tmp_path, monkeypatch, many)
    try:
        with client:
            full = client.get("/names", params={"prefix": "hox", "limit": 1000}).json()
            assert full["total"] == 620 and len(full["results"]) == 620 and full["next_offset"] is None
            seen, offset = [], 0
            while offset is not None:
                page = client.get("/names", params={"prefix": "hox", "limit": 250, "offset": offset}).json()
                assert page["total"] == 620 and page["offset"] == offset and len(page["results"]) <= 250
                seen += page["results"]
                offset = page["next_offset"]
            assert seen == full["results"]
            assert client.get("/names", params={"prefix": "hox", "offset": 700}).json()["results"] == []
            assert len(client.get("/names", params={"prefix": "hox"}).json()["results"]) == 500   # default page
            for bad in ({"limit": 0}, {"limit": 1001}, {"offset": -1}):
                assert client.get("/names", params={"prefix": "hox", **bad}).status_code == 422
    finally:
        presence_mod.close_presence()


def test_bitsets_from_ordinals_and_varint_postings_match_the_plain_build():
    import random

    from gene_corpus.sql.postings import encode_postings
    from helpers.postings import ords_to_bitset, to_bitset

    def plain(ords):
        m = 0
        for o in ords:
            m |= 1 << o
        return m

    rnd = random.Random(11)
    for _ in range(300):
        top = rnd.randint(0, 20_000)
        ords = sorted(rnd.sample(range(top + 1), rnd.randint(1, min(top + 1, 400))))
        assert to_bitset(encode_postings(ords, top)) == plain(ords)
        assert ords_to_bitset(reversed(ords)) == plain(ords)      # any order
    assert ords_to_bitset([]) == 0 and ords_to_bitset([0]) == 1 and ords_to_bitset([7, 8]) == 384


def test_records_carry_is_reference_genome(presence_client) -> None:
    client, _ = presence_client
    body = client.get("/hits", params={"names": "tp53", "shape": "records"}).json()
    got = {r["annotation_id"]: r["is_reference_genome"] for r in body["results"]}
    assert got == {"ann-human": True, "ann-mouse": False, "ann-fish": False}


def test_an_index_built_before_the_field_answers_null(tmp_path) -> None:
    """The API may be deployed before the index is rebuilt: the column is then missing."""
    import json

    import settings as settings_mod
    from helpers import presence as presence_mod
    from services.presence_hits import list_name_hits_presence, render_hits_json

    root = tmp_path / "serve"
    (root / "v1").mkdir(parents=True)
    build_presence(root / "v1" / "presence.sqlite")
    conn = sqlite3.connect(root / "v1" / "presence.sqlite")
    conn.execute("ALTER TABLE annotation DROP COLUMN is_reference")
    conn.commit()
    conn.close()
    (root / "current").symlink_to("v1")
    old = settings_mod.settings.PRESENCE_DIR
    settings_mod.settings.PRESENCE_DIR = str(root)
    presence_mod.close_presence()
    try:
        reader = presence_mod.presence_reader()
        body = json.loads(render_hits_json(reader, "tp53"))
        assert body["fields"][-1] == "is_reference_genome"
        assert {r[9] for r in body["rows"]} == {None}
        records = list_name_hits_presence(reader, "tp53", shape="records")["results"]
        assert {r["is_reference_genome"] for r in records} == {None}
    finally:
        presence_mod.close_presence()
        settings_mod.settings.PRESENCE_DIR = old
