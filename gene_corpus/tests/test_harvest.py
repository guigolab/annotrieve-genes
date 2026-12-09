"""Harvest window + per-GFF shard + merge gene_hit tests."""
from __future__ import annotations

import sqlite3
import tempfile
from pathlib import Path

import pytest

from gene_corpus.catalog.models import AnnotationJob
from gene_corpus.gating import build_parse_gate
from gene_corpus.sql.per_gff import (
    connect_per_gff,
    init_schema as init_per_gff_schema,
    shard_dir,
    shard_sqlite_path,
    write_shard_meta,
)
from gene_corpus.stream.harvest import FLAG_ATTACH_MISS, harvest_annotation


def _job(
    gff: Path,
    *,
    profile_id: str = "genbank",
    database: str = "GenBank",
    annotation_id: str = "test1",
    **gate_kw,
) -> AnnotationJob:
    default_attrs = {
        "genbank": [
            "ID",
            "Parent",
            "Name",
            "Ontology_term",
            "Dbxref",
            "description",
            "Note",
            "protein_id",
        ],
        "refseq": [
            "ID",
            "Parent",
            "Name",
            "description",
            "Dbxref",
            "transcript_id",
            "protein_id",
        ],
        "ensembl": ["ID", "Parent", "Name", "gene_id", "description", "biotype", "transcript_id"],
    }
    gate = build_parse_gate(
        profile_id,
        attribute_keys=gate_kw.get(
            "attribute_keys",
            default_attrs.get(profile_id, ["ID", "Parent", "Name"]),
        ),
        feature_types=gate_kw.get("feature_types", ["gene", "CDS", "mRNA", "exon"]),
        root_type_counts=gate_kw.get("root_type_counts", {"gene": 2}),
        has_cds=True,
    )
    return AnnotationJob(
        annotation_id=annotation_id,
        database=database,
        profile_id=profile_id,
        taxid=1,
        assembly_accession="GCA_TEST",
        provider=None,
        attribute_keys=list(gate.effective_attr_keys),
        feature_types=list(gate.feature_types),
        root_type_counts={"gene": 2},
        has_cds=True,
        bgzip_path="x",
        source_url="",
        gff_mode="local",
        resolved_path=str(gff),
        gate=gate,
    )


def _tier_a_map(shard: Path) -> dict[tuple[str, str], int]:
    """Load tier_a_counts from a finished shard (tests only)."""
    conn = sqlite3.connect(str(shard))
    try:
        return {
            (str(ns), str(acc)): int(gc)
            for ns, acc, gc in conn.execute(
                "SELECT namespace, accession, gene_count FROM tier_a_counts"
            )
        }
    finally:
        conn.close()


def _run_harvest(root: Path, gff_text: str, **job_kw):
    gff_path = root / "t.gff"
    gff_path.write_text(gff_text)
    per_gff = root / "per_gff"
    job = _job(gff_path, **job_kw)
    harvest_annotation(job, per_gff_root=per_gff)
    shard = shard_sqlite_path(per_gff, job.annotation_id)
    return _tier_a_map(shard), shard


def test_gene_direct_cds_go() -> None:
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=foo
chr1\t.\tCDS\t1\t100\t.\t+\t0\tID=c1;Parent=g1;Ontology_term=GO:0008150
chr2\t.\tgene\t1\t50\t.\t+\t.\tID=g2;Name=bar
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert counts[("go", "GO:0008150")] == 1
        assert counts[("symbol", "foo")] == 1
        assert shard.exists()
        conn = sqlite3.connect(str(shard))
        xrefs = {
            (r[0], r[1])
            for r in conn.execute("SELECT namespace, accession FROM gene_xref")
        }
        assert ("go", "GO:0008150") in xrefs
        assert ("symbol", "foo") in xrefs
        tier_a = {
            (r[0], r[1])
            for r in conn.execute(
                "SELECT namespace, accession FROM tier_a_counts"
            )
        }
        assert ("go", "GO:0008150") in tier_a
        assert ("symbol", "foo") in tier_a
        from gene_corpus.sql.per_gff import meta_complete, read_shard_meta

        meta = read_shard_meta(conn)
        assert meta_complete(meta)
        assert meta["annotation_id"] == "test1"
        conn.close()


def test_tier_b_protein_in_xref_not_tier_a_counts() -> None:
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=foo
chr1\t.\tCDS\t1\t100\t.\t+\t0\tID=c1;Parent=g1;Ontology_term=GO:0008150;protein_id=ABC123.1
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert ("go", "GO:0008150") in counts
        assert ("ncbi_gp", "ABC123.1") not in counts
        conn = sqlite3.connect(str(shard))
        xrefs = {
            (r[0], r[1])
            for r in conn.execute("SELECT namespace, accession FROM gene_xref")
        }
        assert ("ncbi_gp", "ABC123.1") in xrefs
        assert ("go", "GO:0008150") in xrefs
        tier_a = {
            r[0]
            for r in conn.execute("SELECT namespace FROM tier_a_counts")
        }
        assert "go" in tier_a
        assert "ncbi_gp" not in tier_a
        conn.close()


def test_flush_on_seqid_when_over_cap() -> None:
    lines = ["##gff-version 3"]
    lines.append("chr1\t.\tgene\t1\t10\t.\t+\t.\tID=g1;Name=a")
    lines.append("chr2\t.\tgene\t1\t10\t.\t+\t.\tID=g2;Name=b")
    with tempfile.TemporaryDirectory() as d:
        root = Path(d)
        gff_path = root / "t.gff"
        gff_path.write_text("\n".join(lines) + "\n")
        per_gff = root / "per_gff"
        harvest_annotation(
            _job(gff_path),
            per_gff_root=per_gff,
            memory_flush_units=1,
        )
        shard = shard_sqlite_path(per_gff, "test1")
        counts = _tier_a_map(shard)
        assert counts[("symbol", "a")] == 1
        assert counts[("symbol", "b")] == 1


def test_exon_skipped_no_xref_no_span_change() -> None:
    """Exons are reader-skipped: no Dbxref, gene end stays gene-row only."""
    gff = """##gff-version 3
chr1\t.\tgene\t1\t10\t.\t+\t.\tID=g1;Name=foo
chr1\t.\tmRNA\t1\t200\t.\t+\t.\tID=t1;Parent=g1
chr1\t.\texon\t1\t200\t.\t+\t.\tParent=t1;Dbxref=GeneID:999;Name=should_not_emit
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(
            Path(d), gff, profile_id="refseq", database="RefSeq"
        )
        assert counts[("symbol", "foo")] == 1
        assert ("geneid", "999") not in counts
        assert ("symbol", "should_not_emit") not in counts
        conn = sqlite3.connect(str(shard))
        end = conn.execute(
            "SELECT end FROM gene WHERE source_gene_id='g1'"
        ).fetchone()[0]
        assert end == 10
        conn.close()


def test_child_does_not_extend_gene_end() -> None:
    """Contained children attach; gene coordinates stay gene-row only."""
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=foo
chr1\t.\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1
chr1\t.\tCDS\t10\t90\t.\t+\t0\tID=c1;Parent=t1;Ontology_term=GO:0008150
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert counts[("go", "GO:0008150")] == 1
        conn = sqlite3.connect(str(shard))
        start, end = conn.execute(
            "SELECT start, end FROM gene WHERE source_gene_id='g1'"
        ).fetchone()
        assert start == 1
        assert end == 100
        conn.close()


def test_source_gene_id_is_raw_gff_id() -> None:
    """source_gene_id keeps the GFF ID string; exact Parent still attaches."""
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=gene-LOC1;Name=foo
chr1\t.\tCDS\t1\t100\t.\t+\t0\tID=c1;Parent=gene-LOC1;Ontology_term=GO:0008150
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert counts[("go", "GO:0008150")] == 1
        conn = sqlite3.connect(str(shard))
        sid = conn.execute(
            "SELECT source_gene_id FROM gene WHERE primary_name='foo'"
        ).fetchone()[0]
        assert sid == "gene-LOC1"
        conn.close()


def test_parent_suffix_does_not_attach() -> None:
    """Bare Parent suffix after gene- prefix must not attach."""
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=gene-LOC1;Name=foo
chr1\t.\tCDS\t1\t100\t.\t+\t0\tID=c1;Parent=LOC1;Ontology_term=GO:0008150
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert counts[("symbol", "foo")] == 1
        assert ("go", "GO:0008150") not in counts
        conn = sqlite3.connect(str(shard))
        n = conn.execute("SELECT COUNT(*) FROM gene").fetchone()[0]
        assert n == 1
        sid = conn.execute("SELECT source_gene_id FROM gene").fetchone()[0]
        assert sid == "gene-LOC1"
        conn.close()


def test_gene_without_id_skipped() -> None:
    """Top-level gene with no ID is not stored; children cannot attach."""
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tName=orphan
chr1\t.\tCDS\t1\t100\t.\t+\t0\tID=c1;Parent=orphan;Ontology_term=GO:0008150
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert ("symbol", "orphan") not in counts
        assert ("go", "GO:0008150") not in counts
        conn = sqlite3.connect(str(shard))
        assert conn.execute("SELECT COUNT(*) FROM gene").fetchone()[0] == 0
        conn.close()


def test_unresolved_parent_skipped() -> None:
    """Child whose Parent is not an open ID contributes no xrefs."""
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=foo
chr1\t.\tCDS\t1\t100\t.\t+\t0\tID=c1;Parent=missing;Ontology_term=GO:0008150
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert counts[("symbol", "foo")] == 1
        assert ("go", "GO:0008150") not in counts
        conn = sqlite3.connect(str(shard))
        assert conn.execute("SELECT COUNT(*) FROM gene").fetchone()[0] == 1
        conn.close()


def test_duplicate_id_attach_tightest() -> None:
    gff = """##gff-version 3
chr1\t.\tgene\t1\t1000\t.\t+\t.\tID=dup;Name=wide
chr1\t.\tgene\t100\t200\t.\t+\t.\tID=dup;Name=tight
chr1\t.\tCDS\t110\t150\t.\t+\t0\tID=c1;Parent=dup;Ontology_term=GO:0008150
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert counts[("go", "GO:0008150")] == 1
        conn = sqlite3.connect(str(shard))
        rows = conn.execute(
            """
            SELECT g.primary_name, g.start, g.end
            FROM gene g
            JOIN gene_xref x ON x.local_id = g.local_id
            WHERE x.namespace='go' AND x.accession='GO:0008150'
            """
        ).fetchall()
        assert len(rows) == 1
        assert rows[0][0] == "tight"
        assert rows[0][1] == 100
        conn.close()


def test_duplicate_id_attach_miss_flags() -> None:
    gff = """##gff-version 3
chr1\t.\tgene\t1\t50\t.\t+\t.\tID=dup;Name=a
chr1\t.\tgene\t100\t150\t.\t+\t.\tID=dup;Name=b
chr1\t.\tCDS\t60\t90\t.\t+\t0\tID=c1;Parent=dup;Ontology_term=GO:0008150
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert ("go", "GO:0008150") not in counts
        conn = sqlite3.connect(str(shard))
        flags = [
            r[0]
            for r in conn.execute("SELECT parse_flags FROM gene ORDER BY start")
        ]
        assert flags == [FLAG_ATTACH_MISS, FLAG_ATTACH_MISS]
        conn.close()


def test_unique_parent_outside_span_no_attach() -> None:
    """Single Parent candidate still requires containment."""
    gff = """##gff-version 3
chr1\t.\tgene\t1\t50\t.\t+\t.\tID=g1;Name=foo
chr1\t.\tCDS\t100\t200\t.\t+\t0\tID=c1;Parent=g1;Ontology_term=GO:0008150
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        assert ("go", "GO:0008150") not in counts
        assert counts.get(("symbol", "foo")) == 1
        conn = sqlite3.connect(str(shard))
        flags = conn.execute(
            "SELECT parse_flags FROM gene WHERE source_gene_id='g1'"
        ).fetchone()[0]
        assert flags == FLAG_ATTACH_MISS
        conn.close()


def test_refseq_description_prose() -> None:
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=foo;description=selenoprotein S
chr1\t.\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1;product=ignored isoform X1
"""
    with tempfile.TemporaryDirectory() as d:
        _counts, shard = _run_harvest(
            Path(d),
            gff,
            profile_id="refseq",
            database="RefSeq",
            annotation_id="rs1",
        )
        conn = sqlite3.connect(str(shard))
        prose, kind = conn.execute(
            "SELECT prose, prose_kind FROM gene"
        ).fetchone()
        assert prose == "selenoprotein S"
        assert kind == "description"
        conn.close()


def test_refseq_bare_uncharacterized_prose_null() -> None:
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=foo;description=uncharacterized LOC143119705
"""
    with tempfile.TemporaryDirectory() as d:
        _counts, shard = _run_harvest(
            Path(d),
            gff,
            profile_id="refseq",
            database="RefSeq",
            annotation_id="rs2",
        )
        conn = sqlite3.connect(str(shard))
        prose, kind = conn.execute(
            "SELECT prose, prose_kind FROM gene"
        ).fetchone()
        assert prose is None
        assert kind is None
        conn.close()


def test_genbank_note_and_product_not_prose() -> None:
    """Product/Note are ignored for prose; Note still yields EggNOG xref."""
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=foo;Note=expressed protein
chr1\t.\tCDS\t1\t100\t.\t+\t0\tID=c1;Parent=g1;product=hypothetical protein;Note=EggNog:ENOG410X
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(Path(d), gff)
        conn = sqlite3.connect(str(shard))
        prose, kind = conn.execute(
            "SELECT prose, prose_kind FROM gene"
        ).fetchone()
        assert prose is None
        assert kind is None
        xrefs = {
            (r[0], r[1])
            for r in conn.execute("SELECT namespace, accession FROM gene_xref")
        }
        assert ("eggnog", "ENOG410X") in xrefs
        conn.close()
        assert ("eggnog", "ENOG410X") in counts


def test_genbank_description_prose_when_present() -> None:
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=foo;description=rare genbank desc
"""
    with tempfile.TemporaryDirectory() as d:
        _counts, shard = _run_harvest(Path(d), gff)
        conn = sqlite3.connect(str(shard))
        prose, kind = conn.execute(
            "SELECT prose, prose_kind FROM gene"
        ).fetchone()
        assert prose == "rare genbank desc"
        assert kind == "description"
        conn.close()


def test_ensembl_tier_b_description_in_xref_not_tier_a() -> None:
    # Real Ensembl encodes ';' inside description as %3B so col9 doesn't split.
    gff = """##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=gene:ENSG1;gene_id=ENSG1;Name=foo;description=selenoprotein S [Source:INSDC protein ID%3BAcc:CAA12345.1] [Source:RefSeq mRNA%3BAcc:NM_000001.1] [Source:HGNC Symbol%3BAcc:HGNC:11998]
"""
    with tempfile.TemporaryDirectory() as d:
        counts, shard = _run_harvest(
            Path(d),
            gff,
            profile_id="ensembl",
            database="Ensembl",
            annotation_id="ens1",
        )
        assert ("hgnc", "11998") in counts
        assert ("ensembl", "ENSG1") in counts
        assert ("insdc_protein", "CAA12345.1") not in counts
        assert ("refseq_mrna", "NM_000001.1") not in counts
        conn = sqlite3.connect(str(shard))
        xrefs = {
            (r[0], r[1])
            for r in conn.execute("SELECT namespace, accession FROM gene_xref")
        }
        assert ("insdc_protein", "CAA12345.1") in xrefs
        assert ("refseq_mrna", "NM_000001.1") in xrefs
        assert ("hgnc", "11998") in xrefs
        tier_a = {
            r[0]
            for r in conn.execute("SELECT DISTINCT namespace FROM tier_a_counts")
        }
        assert "hgnc" in tier_a
        assert "ensembl" in tier_a
        assert "insdc_protein" not in tier_a
        assert "refseq_mrna" not in tier_a
        conn.close()


def _nested_gff() -> str:
    """One seqid: plain genes, a long gene with genes nested inside it, and a child of the long
    gene that comes after the nested ones."""
    lines = ["##gff-version 3"]
    for i in range(30):
        s = 1 + i * 1000
        e = s + (25_000 if i == 5 else 500)
        lines.append(f"chr1\t.\tgene\t{s}\t{e}\t.\t+\t.\tID=g{i};Name=S{i};Dbxref=GeneID:{i}")
        lines.append(f"chr1\t.\tmRNA\t{s}\t{s + 400}\t.\t+\t.\tID=t{i};Parent=g{i}")
        lines.append(f"chr1\t.\tCDS\t{s + 10}\t{s + 300}\t.\t+\t0\tID=c{i};Parent=t{i};"
                     f"Ontology_term=GO:{i:07d}")
        if i == 20:   # inside g5's span, after 15 nested genes
            lines.append(f"chr1\t.\tCDS\t{s + 50}\t{s + 60}\t.\t+\t0\tID=late;Parent=t5;"
                         "Ontology_term=GO:7777777")
    lines.append("chr2\t.\tgene\t1\t100\t.\t+\t.\tID=g99;Name=S99")
    return "\n".join(lines) + "\n"


def _rows(shard: Path):
    c = sqlite3.connect(str(shard))
    try:
        return [list(c.execute(f"SELECT * FROM {t} ORDER BY 1, 2, 3"))
                for t in ("gene", "gene_xref", "tier_a_counts")]
    finally:
        c.close()


def test_flush_inside_a_seqid_gives_identical_shard(tmp_path, capsys) -> None:
    gff = tmp_path / "t.gff"
    gff.write_text(_nested_gff())
    ref_root, small_root = tmp_path / "ref", tmp_path / "small"
    harvest_annotation(_job(gff), per_gff_root=ref_root)
    harvest_annotation(_job(gff), per_gff_root=small_root, memory_flush_units=1)
    import re
    m = re.search(r"\((\d+) flush\(es\) inside a seqid\)", capsys.readouterr().err)
    assert m and int(m.group(1)) > 1
    ref = _rows(shard_sqlite_path(ref_root, "test1"))
    assert _rows(shard_sqlite_path(small_root, "test1")) == ref
    assert ("go", "GO:7777777") in {(r[1], r[2]) for r in ref[1]}   # g5 stayed open for it


def test_a_repeated_gene_line_is_skipped_and_counted(tmp_path, capsys) -> None:
    from gene_corpus.sql.per_gff import read_shard_meta
    lines = ["##gff-version 3",
             "chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=first",
             "chr1\t.\tCDS\t1\t90\t.\t+\t0\tID=c1;Parent=g1;Ontology_term=GO:0000001",
             "chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=second",          # repeated line
             "chr1\t.\tgene\t50\t300\t.\t+\t.\tID=g2;Name=other"]
    for units in (2_000_000, 1):                     # duplicate in the pending batch / written
        root = tmp_path / str(units)
        gff = root / "t.gff"
        gff.parent.mkdir()
        gff.write_text("\n".join(lines) + ("\nchr2\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=third\n"
                                           "chr2\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=fourth\n"
                                           # back on chr1: units=1 has written g1 by now
                                           "chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1;Name=fifth\n"))
        harvest_annotation(_job(gff), per_gff_root=root / "per_gff", memory_flush_units=units)
        conn = sqlite3.connect(str(shard_sqlite_path(root / "per_gff", "test1")))
        genes = conn.execute("SELECT local_id, source_gene_id, seqid, primary_name FROM gene "
                             "ORDER BY local_id").fetchall()
        assert genes == [(0, "g1", "chr1", "first"), (1, "g2", "chr1", "other"),
                         (2, "g1", "chr2", "third")]
        assert read_shard_meta(conn)["n_duplicate_genes"] == "3"
        assert {r[0] for r in conn.execute("SELECT local_id FROM gene_xref")} <= {0, 1, 2}
        assert "3 repeated gene line(s) skipped" in capsys.readouterr().err


_UNIQUE_GENES = ["##gff-version 3"] + [
    f"chr{1 + i % 3}\t.\tgene\t{10 * i + 1}\t{10 * i + 9}\t.\t+\t.\tID=g{i};Name=n{i}"
    for i in range(40)]


def _count_gene_lookups(monkeypatch) -> list[str]:
    """The shard queries issued while harvesting (SELECTs on ``gene``). On the network drive each
    one costs ~5 ms: a harvest must not ask the shard about every gene."""
    from gene_corpus.stream import harvest as harvest_mod
    seen: list[str] = []
    real = harvest_mod.connect_per_gff

    def traced(path):
        conn = real(path)
        conn.set_trace_callback(lambda sql: seen.append(sql) if "SELECT 1 FROM gene" in sql else None)
        return conn

    monkeypatch.setattr(harvest_mod, "connect_per_gff", traced)
    return seen


def test_distinct_genes_are_never_looked_up_in_the_shard(tmp_path, monkeypatch) -> None:
    gff = tmp_path / "t.gff"
    gff.write_text("\n".join(_UNIQUE_GENES) + "\n")
    lookups = _count_gene_lookups(monkeypatch)
    for units in (2_000_000, 1):                     # flushed at the end / one by one
        harvest_annotation(_job(gff), per_gff_root=tmp_path / f"per_gff{units}", memory_flush_units=units)
        conn = sqlite3.connect(str(shard_sqlite_path(tmp_path / f"per_gff{units}", "test1")))
        assert conn.execute("SELECT COUNT(*) FROM gene").fetchone()[0] == 40
    assert lookups == []


def test_a_repeated_line_is_still_caught_when_every_hash_collides(tmp_path, monkeypatch) -> None:
    """The in-memory hashes only say "never written"; a hash hit is checked exactly, so
    colliding hashes can neither drop a distinct gene nor let a repeated one through."""
    from gene_corpus.stream import harvest as harvest_mod
    monkeypatch.setattr(harvest_mod, "hash", lambda _key: 0, raising=False)
    lookups = _count_gene_lookups(monkeypatch)
    lines = _UNIQUE_GENES + ["chr1\t.\tgene\t1\t9\t.\t+\t.\tID=g0;Name=again"]   # repeats g0
    gff = tmp_path / "t.gff"
    gff.write_text("\n".join(lines) + "\n")
    harvest_annotation(_job(gff), per_gff_root=tmp_path / "per_gff", memory_flush_units=1)
    conn = sqlite3.connect(str(shard_sqlite_path(tmp_path / "per_gff", "test1")))
    ids = [r[0] for r in conn.execute("SELECT source_gene_id FROM gene ORDER BY local_id")]
    assert ids == [f"g{i}" for i in range(40)]
    assert lookups                                    # collisions went to the exact check


def test_a_gff_not_sorted_by_start_keeps_every_child_when_flushed(tmp_path, capsys) -> None:
    """All gene lines first, then all CDS: a flush inside the seqid writes genes whose CDS come
    later. The harvest notices and runs again without flushing inside a seqid."""
    lines = ["##gff-version 3"]
    for i in range(20):
        s = 1 + i * 1000
        lines.append(f"chr1\t.\tgene\t{s}\t{s + 500}\t.\t+\t.\tID=g{i};Name=S{i}")
    for i in range(20):
        s = 1 + i * 1000
        lines.append(f"chr1\t.\tCDS\t{s + 10}\t{s + 300}\t.\t+\t0\tID=c{i};Parent=g{i};"
                     f"Ontology_term=GO:{i:07d}")
    gff = tmp_path / "t.gff"
    gff.write_text("\n".join(lines) + "\n")
    ref_root, small_root = tmp_path / "ref", tmp_path / "small"
    harvest_annotation(_job(gff), per_gff_root=ref_root)
    capsys.readouterr()
    harvest_annotation(_job(gff), per_gff_root=small_root, memory_flush_units=25)
    assert "harvesting it again without flushing inside a sequence" in capsys.readouterr().err
    ref = _rows(shard_sqlite_path(ref_root, "test1"))
    assert len([r for r in ref[1] if r[1] == "go"]) == 20
    assert _rows(shard_sqlite_path(small_root, "test1")) == ref


def test_a_sorted_gff_is_flushed_without_a_second_pass(tmp_path, capsys) -> None:
    gff = tmp_path / "t.gff"
    gff.write_text(_nested_gff())
    harvest_annotation(_job(gff), per_gff_root=tmp_path / "small", memory_flush_units=1)
    assert "harvesting it again" not in capsys.readouterr().err


def test_two_workers_share_the_step_budget() -> None:
    from gene_corpus.harvest_cli import worker_cap_mb
    assert worker_cap_mb(1200, 1) == 1200
    assert worker_cap_mb(1200, 2) == 1000
    assert worker_cap_mb(800, 2) == 800
    assert worker_cap_mb(0, 2) == 0
