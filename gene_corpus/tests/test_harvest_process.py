"""harvest CLI: every GFF in its own capped child process; one that fails or dies fails alone."""
from __future__ import annotations

import gzip
import os
import signal
from pathlib import Path

import pytest

import gene_corpus.harvest_cli as hc
from gene_corpus.sql.per_gff import shard_sqlite_path

GFF = """##gff-version 3
chr1\ts\tgene\t100\t200\t.\t+\t.\tID=gene-1;Name=TP53;gene_biotype=protein_coding
"""
HEADER = ("annotation_id\tdatabase\tbgzip_path\ttaxid\tassembly_accession\torganism_name\t"
          "attribute_keys\tfeature_types\troot_type_counts\thas_cds")


def _run(tmp: Path, ids, *extra) -> int:
    rows = []
    for i in ids:
        gff = tmp / "files" / "9606" / i / "a.gff.gz"
        gff.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(gff, "wt") as fh:
            fh.write(GFF)
        rows.append(f"{i}\tRefSeq\t/9606/{i}/a.gff.gz\t9606\tGCF_1\tHomo sapiens"
                    "\tID;Name;gene_biotype\tgene\tgene:1\tfalse")
    rep = tmp / "report.tsv"
    rep.write_text(HEADER + "\n" + "\n".join(rows) + "\n")
    return hc.main(["--report", str(rep), "--gff-mode", "local", "--files-root", str(tmp / "files"),
                    "--work-dir", str(tmp / "work"), *extra])


def _shard(tmp: Path, aid: str) -> Path:
    return shard_sqlite_path(tmp / "work" / "per_gff", aid)


def _vm_mb() -> int:
    with open("/proc/self/status") as fh:
        for line in fh:
            if line.startswith("VmSize:"):
                return int(line.split()[1]) // 1024
    raise AssertionError("no VmSize")


@pytest.mark.parametrize("workers", ["1", "2"])
def test_every_gff_is_harvested_in_a_child(tmp_path, monkeypatch, workers):
    parent = os.getpid()
    seen = []
    real = hc.harvest_annotation

    def spy(job, **kw):
        assert os.getpid() != parent
        seen.append(job.annotation_id)       # in the child: invisible to the parent
        return real(job, **kw)

    monkeypatch.setattr(hc, "harvest_annotation", spy)
    assert _run(tmp_path, ["a1", "a2", "a3"], "--workers", workers) == 0
    assert all(_shard(tmp_path, a).is_file() for a in ("a1", "a2", "a3"))
    assert seen == []


def test_a_gff_over_the_memory_cap_fails_alone(tmp_path, monkeypatch, capsys):
    real = hc.harvest_annotation

    def hungry(job, **kw):
        if job.annotation_id == "big":
            blob = bytearray(400 * 1024 * 1024)      # over the cap set below
            blob[-1] = 1
        return real(job, **kw)

    monkeypatch.setattr(hc, "harvest_annotation", hungry)
    cap = _vm_mb() + 200
    assert _run(tmp_path, ["a1", "big", "a2"], "--max-memory-mb", str(cap)) == 1
    assert "harvest fail big: MemoryError" in capsys.readouterr().err
    assert _shard(tmp_path, "a1").is_file() and _shard(tmp_path, "a2").is_file()
    assert not _shard(tmp_path, "big").exists()
    assert not list((tmp_path / "work" / "per_gff" / "big").glob("*.tmp*"))


def test_a_killed_child_fails_alone(tmp_path, monkeypatch, capsys):
    real = hc.harvest_annotation

    def crash(job, **kw):
        if job.annotation_id == "dies":
            os.kill(os.getpid(), signal.SIGKILL)
        return real(job, **kw)

    monkeypatch.setattr(hc, "harvest_annotation", crash)
    assert _run(tmp_path, ["a1", "dies", "a2"], "--workers", "2") == 1
    assert "harvest fail dies: harvest process died (exit code -9)" in capsys.readouterr().err
    assert _shard(tmp_path, "a1").is_file() and _shard(tmp_path, "a2").is_file()


def test_a_duplicate_report_row_is_harvested_once(tmp_path, monkeypatch, capsys):
    calls = tmp_path / "calls"
    calls.mkdir()
    real = hc.harvest_annotation

    def count(job, **kw):
        (calls / f"{job.annotation_id}.{os.getpid()}").touch()
        return real(job, **kw)

    monkeypatch.setattr(hc, "harvest_annotation", count)
    assert _run(tmp_path, ["a1", "a1", "a2"], "--workers", "2") == 0
    assert "1 duplicate report row(s) ignored" in capsys.readouterr().err
    assert sorted(p.name.split(".")[0] for p in calls.iterdir()) == ["a1", "a2"]
