"""TOGA2 (CommunityRegistry) profile: comma IDs, symbols from transcript IDs, classes, merging."""
from __future__ import annotations

import sqlite3
from pathlib import Path

import pytest

from gene_corpus.catalog.report import parse_report_rows
from gene_corpus.profiles.toga2 import is_toga2, name_from_gene_id, symbol_from_transcript_id
from gene_corpus.resolve import profile_id_for_database, resolve_jobs
from gene_corpus.sql.catalogue import load_catalogue
from gene_corpus.sql.manifest import STATUS_SKIPPED_COMMUNITY, classify_source, open_manifest
from gene_corpus.sync import plan_shards
from gene_corpus.tests.test_catalogue_report_wins import HEADER
from gene_corpus.tests.test_harvest import _run_harvest

TOGA_URL = ("https://genome.senckenberg.de/download/TOGA2/TOGA2integration/v1/Aves/"
            "Columba_livia__rock_pigeon__HLcolLiv2__GCA_000337935.2/query_annotation.gff.gz")
OTHER_URL = "https://example.org/some_other_project/annotation.gff3.gz"


def line(seqid, ftype, start, end, strand, attrs):
    return "\t".join([seqid, "TOGA2", ftype, str(start), str(end), ".", strand, ".", attrs])


# Real TOGA2 patterns. Children come before their gene at the same start (TOGA2's own order).
GFF = "\n".join([
    "##gff-version 3",
    # GPA33 projected from two references to the same place -> merged into one gene
    line("c1", "CDS", 100, 300, "+", "Parent=hg38.ENST1#GPA33#5,6$1;exon_number=1;"),
    line("c1", "exon", 100, 300, "+", "Parent=hg38.ENST1#GPA33#5,6$1;exon_number=1;"),
    line("c1", "gene", 100, 900, "+", "ID=HLgalGal7.ENSGALG00010008216,HLtaeGut5.GPA33;"),
    line("c1", "gene", 100, 950, "+", "ID=hg38.ENSG00000999;"),
    line("c1", "mRNA", 100, 900, "+",
         "ID=HLtaeGut5.XM_1#GPA33#990;Parent=HLgalGal7.ENSGALG00010008216,HLtaeGut5.GPA33;"),
    line("c1", "mRNA", 100, 950, "+", "ID=hg38.ENST1#GPA33#5,6$1;Parent=hg38.ENSG00000999;"),
    # a lost projection: not indexed
    line("c1", "gene", 2000, 2500, "+", "ID=lost_HLgalGal7.TP53;"),
    line("c1", "mRNA", 2000, 2500, "+", "ID=HLgalGal7.XM_2#TP53#1;Parent=lost_HLgalGal7.TP53;"),
    # a paralog: indexed
    line("c1", "gene", 3000, 3500, "+", "ID=paralog_HLrisTri2.MLIP;"),
    line("c1", "mRNA", 3000, 3500, "+", "ID=HLrisTri2.XM_3#MLIP#2;Parent=paralog_HLrisTri2.MLIP;"),
    # a second GPA33 copy further along: not merged (no overlap)
    line("c1", "gene", 5000, 5600, "+", "ID=HLtaeGut5.GPA33+_2;"),
    line("c1", "mRNA", 5000, 5600, "+", "ID=HLtaeGut5.XM_4#GPA33#7;Parent=HLtaeGut5.GPA33+_2;"),
    # only an Ensembl gene id where the symbol would be: ensembl namespace, no name
    line("c1", "gene", 6000, 6500, "+", "ID=HLbosTau10.ENSBTAG00000015129;"),
    line("c1", "mRNA", 6000, 6500, "+",
         "ID=HLbosTau10.ENSBTAT1#ENSBTAG00000015129#3;Parent=HLbosTau10.ENSBTAG00000015129;"),
    # same symbol on the other strand over the first locus: not merged
    line("c1", "gene", 150, 800, "-", "ID=HLtaeGut5.GPA33+_3;"),
    line("c1", "mRNA", 150, 800, "-", "ID=HLtaeGut5.XM_5#GPA33#8;Parent=HLtaeGut5.GPA33+_3;"),
]) + "\n"


@pytest.mark.parametrize("raw,want", [
    ("HLtaeGut5.XM_030263541.3#GPA33#990", "GPA33"),
    ("hg38.ENST00000358789.8#KLK10#8935,4698$2", "KLK10"),
    ("gene-HLrisTri2.XM_054186989.1#CDC20B#4691,14084,5144$2", "CDC20B"),
    ("HLgalGal7.XM_046900490", None),
])
def test_symbol_from_transcript_id(raw, want):
    assert symbol_from_transcript_id(raw) == want


@pytest.mark.parametrize("raw,want", [
    ("HLtaeGut5.GPA33", "GPA33"),
    ("paralog_HLrisTri2.MLIP", "MLIP"),
    ("HLtaeGut5.MAJIN+_3", "MAJIN"),
    ("HLtaeGut5.ILDR2+", "ILDR2"),
    ("HLgalGal7.ENSGALG00010008216,HLtaeGut5.GPA33", None),     # first part is an accession
    ("gene-hg38.ENST00000358789.8#KLK10#8935,4698$2", "KLK10"),
    ("hg38.ENSG00000186212", None),
    ("HLdroNov3.LOC135330576", None),
])
def test_name_from_gene_id(raw, want):
    assert name_from_gene_id(raw) == want


def test_only_toga2_community_annotations_get_a_profile():
    assert is_toga2("CommunityRegistry", TOGA_URL)
    assert not is_toga2("CommunityRegistry", OTHER_URL)
    assert not is_toga2("RefSeq", TOGA_URL)
    assert profile_id_for_database("CommunityRegistry", TOGA_URL) == "toga2"
    assert profile_id_for_database("CommunityRegistry", OTHER_URL) is None
    assert profile_id_for_database("RefSeq") == "refseq"
    assert classify_source("CommunityRegistry", source_url=TOGA_URL) is None
    assert classify_source("CommunityRegistry", profile_id="toga2") is None
    assert classify_source("CommunityRegistry", source_url=OTHER_URL) == STATUS_SKIPPED_COMMUNITY
    assert classify_source("CommunityRegistry") == STATUS_SKIPPED_COMMUNITY


def test_harvest_report_reads_toga2_rows_and_skips_other_community(tmp_path):
    files = tmp_path / "files"
    for name in ("t.gff.gz", "o.gff.gz"):
        (files / "1").mkdir(parents=True, exist_ok=True)
        (files / "1" / name).write_bytes(b"")
    rep = tmp_path / "rep.tsv"
    cols = ["annotation_id", "database", "taxid", "assembly_accession", "organism_name", "provider",
            "bgzip_path", "source_url"]
    rep.write_text("\t".join(cols) + "\n"
                   + "\t".join(["t1", "CommunityRegistry", "1", "GCA_1", "o", "Hiller Lab", "/1/t.gff.gz",
                                TOGA_URL]) + "\n"
                   + "\t".join(["o1", "CommunityRegistry", "1", "GCA_1", "o", "Someone", "/1/o.gff.gz",
                                OTHER_URL]) + "\n")
    rows = parse_report_rows(rep)
    assert [r.annotation_id for r in rows] == ["t1", "o1"]
    jobs, stats = resolve_jobs(rows, gff_mode="local", files_root=files)
    assert [(j.annotation_id, j.profile_id) for j in jobs] == [("t1", "toga2")]
    assert stats.skipped_no_profile == 1


@pytest.fixture
def shard(tmp_path):
    _tier_a, path = _run_harvest(
        tmp_path, GFF, profile_id="toga2", database="CommunityRegistry",
        attribute_keys=["ID", "Parent", "exon_number"],
        feature_types=["gene", "mRNA", "CDS", "exon", "start_codon", "stop_codon"],
        root_type_counts={"gene": 8})
    return sqlite3.connect(path)


def genes(conn):
    return conn.execute(
        "SELECT g.seqid, g.start, g.end, g.strand, g.primary_name, g.biotype, "
        "group_concat(x.namespace || ':' || x.accession, ' ') FROM gene g "
        "LEFT JOIN gene_xref x ON x.local_id = g.local_id GROUP BY g.local_id ORDER BY g.start, g.strand"
    ).fetchall()


def test_harvest_comma_ids_classes_names_and_merging(shard):
    assert genes(shard) == [
        # two projections of GPA33 at the same place: one gene, outer span, the merged name
        ("c1", 100, 950, 1, "GPA33", "toga_intact", "symbol:gpa33"),
        ("c1", 150, 800, -1, "GPA33", "toga_intact", "symbol:gpa33"),     # other strand: apart
        ("c1", 3000, 3500, 1, "MLIP", "toga_paralog", "symbol:mlip"),      # paralog kept
        ("c1", 5000, 5600, 1, "GPA33", "toga_intact", "symbol:gpa33"),     # no overlap: apart
        ("c1", 6000, 6500, 1, None, "toga_intact", "ensembl:ENSBTAG00000015129"),
    ]
    # the lost TP53 projection is not a gene of this species
    assert not shard.execute("SELECT 1 FROM gene_xref WHERE accession = 'tp53'").fetchone()
    # no xref row points to a merged-away gene
    assert not shard.execute(
        "SELECT 1 FROM gene_xref x LEFT JOIN gene g USING (local_id) WHERE g.local_id IS NULL").fetchone()


def test_a_gene_named_only_by_its_transcript_takes_that_name(tmp_path):
    gff = "\n".join([
        line("c1", "gene", 100, 900, "+", "ID=hg38.ENSG00000186212;"),
        line("c1", "mRNA", 100, 900, "+", "ID=hg38.ENST00000334306.4#SOWAHB#7631;Parent=hg38.ENSG00000186212;"),
    ]) + "\n"
    _t, path = _run_harvest(tmp_path, gff, profile_id="toga2", database="CommunityRegistry",
                            attribute_keys=["ID", "Parent"], feature_types=["gene", "mRNA"],
                            root_type_counts={"gene": 1})
    c = sqlite3.connect(path)
    assert c.execute("SELECT source_gene_id, primary_name FROM gene").fetchall() == [
        ("hg38.ENSG00000186212", "SOWAHB")]


def test_sync_plans_toga2_and_skips_other_community(tmp_path):
    conn = open_manifest(tmp_path / "m.sqlite")

    def row(aid, db, url):
        return "\t".join([aid, "GCA_1", "a", "o", "1", db, "p", url, f"/1/{aid}.gff.gz",
                          f"/1/{aid}.gff.gz.csi", "2024-01-01", "1"])

    load_catalogue(conn, [HEADER, row("t1", "CommunityRegistry", TOGA_URL),
                          row("o1", "CommunityRegistry", OTHER_URL), row("r1", "RefSeq", "http://x")])
    to_harvest, to_sidecar = plan_shards(conn, tmp_path / "per_gff")
    assert to_harvest == ["r1", "t1"] and to_sidecar == []


def test_post_harvest_leaves_other_profiles_alone():
    from gene_corpus.profiles import MODULES
    assert [p for p, m in MODULES.items() if hasattr(m, "post_harvest")] == ["toga2"]
    assert Path(MODULES["toga2"].__file__).name == "toga2.py"
