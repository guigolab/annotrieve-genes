"""Tests for the sidecar-based loci build."""
from __future__ import annotations

import sqlite3

import pytest

from gene_corpus.serve_build_cli import main as serve_build_main
from gene_corpus.sql import loci_from_sidecars as lfs
from gene_corpus.sql.sidecar import sidecar_path_for
from gene_corpus.tests.test_presence_from_sidecars import corpus


def published(tmp_path, n=5):
    work = corpus(tmp_path, n=n)
    assert serve_build_main(["build", "--work-dir", str(work)]) == 0
    return work


def loci_db(work):
    return sqlite3.connect(work / "serve" / "current" / "loci.sqlite")


def test_loci_rows_match_genes_and_presence(tmp_path):
    work = published(tmp_path)
    assert serve_build_main(["loci", "--work-dir", str(work)]) == 0
    pres = sqlite3.connect(work / "serve" / "current" / "presence.sqlite")
    names = dict(pres.execute("SELECT name, name_id FROM name_dict"))
    ords = dict(pres.execute("SELECT annotation_id, ord FROM annotation"))
    c = loci_db(work)

    meta = dict(c.execute("SELECT key, value FROM meta"))
    assert meta["data_version"] == dict(pres.execute("SELECT key, value FROM meta"))["data_version"]

    rows = c.execute("SELECT ord, local_id, start, end, strand, via, gene_id, primary_name "
                     "FROM locus WHERE name_id=? AND local_id=1 ORDER BY ord", (names["tp53"],)).fetchall()
    assert [r[0] for r in rows] == sorted(ords[f"ann{i}"] for i in range(5))   # tp53 symbol in all 5
    assert all(r[1] == 1 and (r[2], r[3]) == (100, 150) and r[5] == 0 for r in rows)
    assert rows[0][6] == "gene-1"
    # alias-only gene: ann odd -> gene 2 is alias of tp53 too, but gene 2 is not the symbol gene
    alias = c.execute("SELECT ord, local_id, via FROM locus WHERE name_id=? AND local_id=2",
                      (names["tp53"],)).fetchall()
    assert sorted(a[0] for a in alias) == sorted(ords[f"ann{i}"] for i in range(5) if i % 2)
    assert all(a[2] == 1 for a in alias)
    assert c.execute("SELECT n_loci FROM name_loci WHERE name_id=?", (names["tp53"],)).fetchone()[0] \
        == 5 + 2
    assert c.execute("SELECT n_sym_loci FROM name_loci WHERE name_id=?",
                     (names["tp53"],)).fetchone()[0] == 5
    for nid, n_all, n_sym in c.execute("SELECT name_id, n_loci, n_sym_loci FROM name_loci").fetchall():
        assert (n_all, n_sym) == tuple(c.execute(
            "SELECT COUNT(*), COALESCE(SUM(via=0), 0) FROM locus WHERE name_id=?", (nid,)).fetchone())
    n_rows = c.execute("SELECT COUNT(*) FROM locus").fetchone()[0]
    assert n_rows == int(meta["n_loci"]) == sum(r[0] for r in c.execute("SELECT n_loci FROM name_loci"))
    assert set(c.execute("SELECT name FROM dict_feature_type")) == {("gene",)}
    assert dict(c.execute("SELECT seqid_id, seqid FROM seqid WHERE ord=?", (ords["ann0"],))) == {1: "chr1"}


@pytest.mark.parametrize("budget,limit", [(1, 150_000), (300_000, 1)])
def test_batching_and_scratch_store_give_identical_rows(tmp_path, monkeypatch, budget, limit):
    work = published(tmp_path)
    serve_build_main(["loci", "--work-dir", str(work)])
    ref = sorted(loci_db(work).execute("SELECT * FROM locus"))
    monkeypatch.setattr(lfs, "DICT_GENES_LIMIT", limit)          # limit=1 forces the SQLite store
    assert serve_build_main(["loci", "--work-dir", str(work), "--gene-budget", str(budget)]) == 0
    assert sorted(loci_db(work).execute("SELECT * FROM locus")) == ref


def test_refuses_partial_presence_and_changed_manifest(tmp_path, capsys):
    work = corpus(tmp_path)
    serve_build_main(["build", "--work-dir", str(work), "--name-prefix", "uniq"])   # partial only
    assert serve_build_main(["loci", "--work-dir", str(work)]) == 2                 # nothing published
    serve_build_main(["build", "--work-dir", str(work)])
    m = sqlite3.connect(work / "serve" / "manifest.sqlite")
    m.execute("UPDATE annotation SET in_catalogue=0 WHERE annotation_id='ann0'")
    m.commit()
    capsys.readouterr()
    assert serve_build_main(["loci", "--work-dir", str(work)]) == 1
    assert "annotation set differs" in capsys.readouterr().err
    assert not (work / "serve" / "current" / "loci.sqlite").exists()


def test_corrupt_sidecar_fails_without_publishing(tmp_path):
    work = published(tmp_path)
    side = sidecar_path_for(work / "per_gff" / "ann2" / "genes.sqlite")
    side.write_bytes(side.read_bytes()[:-20])
    assert serve_build_main(["loci", "--work-dir", str(work)]) == 1
    assert not (work / "serve" / "current" / "loci.sqlite").exists()


def test_ref_index_resolves_every_gene_after_loci_build(tmp_path):
    work = published(tmp_path)
    assert serve_build_main(["loci", "--work-dir", str(work)]) == 0   # also builds loci_ref.sqlite
    cur = work / "serve" / "current"
    ref = sqlite3.connect(cur / "loci_ref.sqlite")
    loci = sqlite3.connect(cur / "loci.sqlite")
    genes = loci.execute("SELECT COUNT(*) FROM (SELECT DISTINCT ord, local_id FROM locus)").fetchone()[0]
    assert ref.execute("SELECT COUNT(*) FROM ref").fetchone()[0] == genes
    assert dict(ref.execute("SELECT key, value FROM meta"))["data_version"] == \
        dict(loci.execute("SELECT key, value FROM meta"))["data_version"]
    for ord_, local_id, name_id in ref.execute("SELECT ord, local_id, name_id FROM ref").fetchall():
        assert loci.execute("SELECT 1 FROM locus WHERE name_id=? AND ord=? AND local_id=?",
                            (name_id, ord_, local_id)).fetchone()


def test_loci_ref_command_alone_replaces_the_file(tmp_path):
    work = published(tmp_path)
    assert serve_build_main(["loci", "--work-dir", str(work)]) == 0
    ref_file = work / "serve" / "current" / "loci_ref.sqlite"
    ref_file.unlink()
    assert serve_build_main(["loci-ref", "--work-dir", str(work)]) == 0
    assert ref_file.exists()
    assert sqlite3.connect(ref_file).execute("SELECT COUNT(*) FROM ref").fetchone()[0] > 0


def many_loci_corpus(tmp_path, n=3):
    """``hox`` is the symbol of 40 genes and an alias of 10 more in each annotation; gene 5 also
    lists it as an alias (the symbol row must win, one locus per gene)."""
    from gene_corpus.tests.test_presence_from_sidecars import tsv
    from gene_corpus.tests.test_sidecar_manifest import make_shard
    from gene_corpus.tests.test_sync import genes
    work = tmp_path / "corpus"
    for i in range(n):
        xrefs = [(g, "symbol", "hox", None, "gff", 0) for g in range(1, 41)]
        xrefs += [(g, "alias", "hox", None, "gff", 0) for g in range(41, 51)]
        xrefs += [(5, "alias", "hox", None, "gff", 0), (51, "symbol", f"solo{i}", None, "gff", 0)]
        make_shard(work / "per_gff", f"ann{i}", genes=genes(*range(1, 52)), xrefs=xrefs)
    rep = tmp_path / "report.tsv"
    rep.write_text("\n".join(tsv(*[(f"ann{i}", "GCF_1", "G", "Homo sapiens", 9606, "RefSeq", "p",
                                    "2024-01-01", "1;9606") for i in range(n)])) + "\n")
    assert serve_build_main(["sidecars", "--work-dir", str(work), "--workers", "1"]) == 0
    assert serve_build_main(["catalogue", "--work-dir", str(work), "--tsv-file", str(rep)]) == 0
    assert serve_build_main(["build", "--work-dir", str(work)]) == 0
    return work


def build_direct(work, out, **kw):
    lfs.build_loci(work / "serve" / "current" / "presence.sqlite", work / "serve" / "manifest.sqlite",
                   work / "per_gff", out, tmp_dir=out.parent / f"{out.stem}.tmp", log=lambda m: None, **kw)
    c = sqlite3.connect(out)
    return list(c.execute("SELECT * FROM locus")), list(c.execute("SELECT * FROM name_loci"))


def test_many_loci_per_name_one_row_per_gene_symbol_wins(tmp_path):
    work = many_loci_corpus(tmp_path)
    locus, _ = build_direct(work, tmp_path / "a.sqlite")
    c = sqlite3.connect(tmp_path / "a.sqlite")
    pres = sqlite3.connect(work / "serve" / "current" / "presence.sqlite")
    hox = pres.execute("SELECT name_id FROM name_dict WHERE name='hox'").fetchone()[0]
    rows = c.execute("SELECT ord, local_id, via FROM locus WHERE name_id=?", (hox,)).fetchall()
    assert len(rows) == 3 * 50 and len(set((o, g) for o, g, _ in rows)) == 3 * 50   # one per gene
    assert {g for _, g, v in rows if v == 0} == set(range(1, 41))                  # gene 5: symbol
    assert {g for _, g, v in rows if v == 1} == set(range(41, 51))
    assert c.execute("SELECT n_loci, n_sym_loci FROM name_loci WHERE name_id=?", (hox,)).fetchone() \
        == (150, 120)


def test_small_annotation_batches_and_mid_name_flushes_give_identical_rows(tmp_path, monkeypatch):
    work = many_loci_corpus(tmp_path)
    ref = build_direct(work, tmp_path / "ref.sqlite")
    monkeypatch.setattr(lfs, "INSERT_BATCH", 7)          # flushes inside one name's run of loci
    assert build_direct(work, tmp_path / "small.sqlite", max_batch=1) == ref
