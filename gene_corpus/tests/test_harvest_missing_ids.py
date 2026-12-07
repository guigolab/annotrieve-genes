"""An id the report does not list is skipped; the others are still harvested."""
from __future__ import annotations

import gzip
from pathlib import Path

from gene_corpus.harvest_cli import main as harvest_main
from gene_corpus.sql.per_gff import shard_sqlite_path

GFF = """##gff-version 3
chr1\ts\tgene\t100\t200\t.\t+\t.\tID=gene-1;Name=TP53;gene_biotype=protein_coding
"""
HEADER = ("annotation_id\tdatabase\tbgzip_path\ttaxid\tassembly_accession\torganism_name\t"
          "attribute_keys\tfeature_types\troot_type_counts\thas_cds")


def _report(tmp: Path) -> Path:
    gff = tmp / "files" / "9606" / "GCF_1" / "a.gff.gz"
    gff.parent.mkdir(parents=True)
    with gzip.open(gff, "wt") as fh:
        fh.write(GFF)
    rep = tmp / "report.tsv"
    rep.write_text(HEADER + "\n" + "id1\tRefSeq\t/9606/GCF_1/a.gff.gz\t9606\tGCF_1\tHomo sapiens"
                   "\tID;Name;gene_biotype\tgene\tgene:1\tfalse\n")
    return rep


def _run(tmp: Path, ids: str) -> int:
    ids_file = tmp / "ids.txt"
    ids_file.write_text(ids)
    return harvest_main(["--report", str(_report(tmp)), "--gff-mode", "local",
                         "--files-root", str(tmp / "files"), "--annotation-ids-file",
                         str(ids_file), "--work-dir", str(tmp / "work"), "--workers", "1"])


def test_an_id_missing_from_the_report_does_not_stop_the_others(tmp_path, capsys):
    code = _run(tmp_path, "id1\nid_gone\n")
    assert shard_sqlite_path(tmp_path / "work" / "per_gff", "id1").is_file()
    assert code == 0
    assert "1 annotation-id(s) not in the report, skipped: id_gone" in capsys.readouterr().err


def test_no_requested_id_in_the_report_is_an_error(tmp_path):
    assert _run(tmp_path, "id_gone\n") == 1
    assert not (tmp_path / "work" / "per_gff").exists()
