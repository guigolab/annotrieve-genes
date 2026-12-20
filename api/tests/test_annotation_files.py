"""Annotation GFF path + seqid→accession resolver tests."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from helpers.annotation_files import (
    AnnotationFilesError,
    clear_annotation_file_caches,
    resolve_annotation_files,
    resolve_seqid_accession,
)


@pytest.fixture(autouse=True)
def _clear_caches():
    clear_annotation_file_caches()
    yield
    clear_annotation_file_caches()


def _write_gff_pair(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"##gff-version 3\n")
    (Path(str(path) + ".csi")).write_bytes(b"csi")
    return path


def test_resolve_by_convention(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "annotations"
    gff = _write_gff_pair(
        root / "9606" / "GCF_000001405.40" / "RefSeq_abc.gff.gz"
    )
    monkeypatch.setenv("ANNOTATIONS_DIR", str(root))
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    settings_mod.settings.ANNOTATIONS_GFF_PATH_PREFIX = ""

    files = resolve_annotation_files(
        taxid=9606,
        assembly_accession="GCF_000001405.40",
        gff_path="/harvest/root/9606/GCF_000001405.40/RefSeq_abc.gff.gz",
        source_database="RefSeq",
    )
    assert files.gff_path == gff
    assert files.csi_path == Path(str(gff) + ".csi")


def test_resolve_when_folder_is_not_the_annotation_taxid(tmp_path: Path):
    """The assembly's taxid changed (2219007 -> 3440260) but its GFF was never moved."""
    root = tmp_path / "annotations"
    gff = _write_gff_pair(root / "2219007" / "GCA_949709995.1" / "Ensembl_abc.gff.gz")
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    settings_mod.settings.ANNOTATIONS_GFF_PATH_PREFIX = ""
    for stored in ("/data/annotrieve/files/2219007/GCA_949709995.1/Ensembl_abc.gff.gz",
                   "/2219007/GCA_949709995.1/Ensembl_abc.gff.gz"):
        clear_annotation_file_caches()
        files = resolve_annotation_files(taxid=3440260, assembly_accession="GCA_949709995.1",
                                         gff_path=stored)
        assert files.gff_path == gff


def test_tail_path_cannot_escape_the_root(tmp_path: Path):
    root = tmp_path / "annotations"
    root.mkdir()
    (tmp_path / "secret").mkdir()
    _write_gff_pair(tmp_path / "secret" / "x.gff.gz")
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    settings_mod.settings.ANNOTATIONS_GFF_PATH_PREFIX = ""
    with pytest.raises(AnnotationFilesError):
        resolve_annotation_files(taxid=1, assembly_accession="A", gff_path="/../secret/x.gff.gz")


def test_resolve_by_rebase_prefix(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "annotations"
    harvest = tmp_path / "harvest"
    gff = _write_gff_pair(
        root / "9606" / "GCA_1" / "Ensembl_x.gff.gz"
    )
    # Same relative layout under harvest (not used as the live file).
    _ = gff
    monkeypatch.setenv("ANNOTATIONS_DIR", str(root))
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    settings_mod.settings.ANNOTATIONS_GFF_PATH_PREFIX = str(harvest)

    files = resolve_annotation_files(
        taxid=9606,
        assembly_accession="GCA_1",
        gff_path=str(harvest / "9606" / "GCA_1" / "Ensembl_x.gff.gz"),
        source_database="Ensembl",
    )
    assert files.gff_path.name == "Ensembl_x.gff.gz"
    assert files.gff_path.is_file()


def test_missing_annotations_dir(monkeypatch: pytest.MonkeyPatch):
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = ""
    with pytest.raises(AnnotationFilesError) as exc:
        resolve_annotation_files(
            taxid=1,
            assembly_accession="GCA_1",
            gff_path="/x.gff.gz",
        )
    assert exc.value.code == "annotations_unavailable"


def test_missing_gff(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "annotations"
    root.mkdir()
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    settings_mod.settings.ANNOTATIONS_GFF_PATH_PREFIX = ""
    with pytest.raises(AnnotationFilesError) as exc:
        resolve_annotation_files(
            taxid=9606,
            assembly_accession="GCA_1",
            gff_path="/9606/GCA_1/missing.gff.gz",
        )
    assert exc.value.code == "annotation_file_not_found"


def test_seqid_passthrough_when_unmapped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """No chromosomes/aliases → raw seqid is the accession (no regex gate)."""
    root = tmp_path / "annotations"
    gff = _write_gff_pair(root / "9606" / "GCF_1" / "x.gff.gz")
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    files = resolve_annotation_files(
        taxid=9606,
        assembly_accession="GCF_1",
        gff_path=str(gff),
        source_database="RefSeq",
    )
    assert resolve_seqid_accession(files, "NC_000017.11") == "NC_000017.11"
    assert resolve_seqid_accession(files, "JAGHMJ010000030.1") == "JAGHMJ010000030.1"
    assert resolve_seqid_accession(files, "chrZ") == "chrZ"


def test_seqid_via_chromosomes_json(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "annotations"
    ass = root / "9606" / "GCA_041900085.1"
    gff = _write_gff_pair(ass / "Ensembl_x.gff.gz")
    (ass / "chromosomes.json").write_text(
        json.dumps(
            [
                {
                    "chr_name": "1",
                    "sequence_name": "scaffoldA",
                    "ucsc_style_name": "chr1",
                    "genbank_accession": "CM085869.1",
                    "refseq_accession": "",
                    "canonical_id": "CM085869.1",
                }
            ]
        ),
        encoding="utf-8",
    )
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    files = resolve_annotation_files(
        taxid=9606,
        assembly_accession="GCA_041900085.1",
        gff_path=str(gff),
        source_database="Ensembl",
    )
    assert resolve_seqid_accession(files, "1") == "CM085869.1"
    assert resolve_seqid_accession(files, "chr1") == "CM085869.1"


def test_seqid_prefer_refseq(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "annotations"
    ass = root / "9606" / "GCF_000001405.40"
    gff = _write_gff_pair(ass / "RefSeq_x.gff.gz")
    (ass / "chromosomes.json").write_text(
        json.dumps(
            [
                {
                    "chr_name": "17",
                    "genbank_accession": "CM000679.2",
                    "refseq_accession": "NC_000017.11",
                    "canonical_id": "NC_000017.11",
                }
            ]
        ),
        encoding="utf-8",
    )
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    files = resolve_annotation_files(
        taxid=9606,
        assembly_accession="GCF_000001405.40",
        gff_path=str(gff),
        source_database="RefSeq",
    )
    assert resolve_seqid_accession(files, "17") == "NC_000017.11"


def test_seqid_mapped_row_without_accession_raises(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    root = tmp_path / "annotations"
    ass = root / "9606" / "GCA_1"
    gff = _write_gff_pair(ass / "x.gff.gz")
    (ass / "chromosomes.json").write_text(
        json.dumps(
            [
                {
                    "chr_name": "1",
                    "genbank_accession": "",
                    "refseq_accession": "",
                    "canonical_id": "",
                }
            ]
        ),
        encoding="utf-8",
    )
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    files = resolve_annotation_files(
        taxid=9606,
        assembly_accession="GCA_1",
        gff_path=str(gff),
        source_database="Ensembl",
    )
    with pytest.raises(AnnotationFilesError) as exc:
        resolve_seqid_accession(files, "1")
    assert exc.value.code == "seqid_not_resolved"


def test_seqid_empty_raises(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    root = tmp_path / "annotations"
    gff = _write_gff_pair(root / "9606" / "GCA_1" / "x.gff.gz")
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    files = resolve_annotation_files(
        taxid=9606,
        assembly_accession="GCA_1",
        gff_path=str(gff),
        source_database="Ensembl",
    )
    with pytest.raises(AnnotationFilesError) as exc:
        resolve_seqid_accession(files, "  ")
    assert exc.value.code == "seqid_not_resolved"


def test_chromosomes_json_left_in_the_annotation_taxid_folder(tmp_path: Path):
    """GFF still under the retired taxid folder (2219007); chromosomes.json under the current taxid."""
    root = tmp_path / "annotations"
    gff = _write_gff_pair(root / "2219007" / "GCA_949709995.1" / "Ensembl_abc.gff.gz")
    old = root / "3440260" / "GCA_949709995.1"
    old.mkdir(parents=True)
    (old / "chromosomes.json").write_text(json.dumps([
        {"chr_name": "1", "sequence_name": "1", "ucsc_style_name": "chr1",
         "genbank_accession": "OX440001.1", "refseq_accession": "",
         "canonical_id": "OX440001.1"}]), encoding="utf-8")
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    settings_mod.settings.ANNOTATIONS_GFF_PATH_PREFIX = ""
    files = resolve_annotation_files(taxid=3440260, assembly_accession="GCA_949709995.1",
                                     gff_path=str(gff), source_database="Ensembl")
    assert files.extra_dirs == (old,)
    assert resolve_seqid_accession(files, "1") == "OX440001.1"


def test_unmapped_bare_number_seqid_is_not_passed_to_ncbi(tmp_path: Path):
    root = tmp_path / "annotations"
    gff = _write_gff_pair(root / "9606" / "GCA_3" / "x.gff.gz")
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    files = resolve_annotation_files(taxid=9606, assembly_accession="GCA_3", gff_path=str(gff),
                                     source_database="Ensembl")
    with pytest.raises(AnnotationFilesError) as exc:
        resolve_seqid_accession(files, "17")
    assert exc.value.code == "seqid_not_resolved"


def test_seqid_via_alias_refname_passthrough(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Alias maps to a refName that is not in chromosomes.json → use refName."""
    root = tmp_path / "annotations"
    ass = root / "9606" / "GCA_2"
    gff = _write_gff_pair(ass / "x.gff.gz")
    (ass / "chr_aliases.tsv").write_text(
        "CM085869.1\tchr1\t1\n",
        encoding="utf-8",
    )
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    files = resolve_annotation_files(
        taxid=9606,
        assembly_accession="GCA_2",
        gff_path=str(gff),
        source_database="Ensembl",
    )
    assert resolve_seqid_accession(files, "chr1") == "CM085869.1"


def _assembly(tmp_path: Path, name: str, rows: list[dict], aliases: str | None = None):
    import settings as settings_mod

    root = tmp_path / "annotations"
    ass = root / "9606" / name
    gff = _write_gff_pair(ass / "x.gff.gz")
    (ass / "chromosomes.json").write_text(json.dumps(rows), encoding="utf-8")
    if aliases is not None:
        (ass / "chr_aliases.tsv").write_text(aliases, encoding="utf-8")
    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    return resolve_annotation_files(taxid=9606, assembly_accession=name, gff_path=str(gff),
                                    source_database="Ensembl")


def test_the_first_row_with_a_name_wins_also_through_an_alias(tmp_path: Path):
    files = _assembly(tmp_path, "GCA_9", [
        {"chr_name": "A", "genbank_accession": "", "refseq_accession": ""},      # first: no accession
        {"chr_name": "A", "genbank_accession": "CM2.1"},
        {"chr_name": "B", "genbank_accession": "CM3.1"},
        {"chr_name": "C", "genbank_accession": "CM4.1"},
    ], aliases="B\tx\nC\ty\n")
    with pytest.raises(AnnotationFilesError):                  # the first "A" row decides
        resolve_seqid_accession(files, "A")
    assert resolve_seqid_accession(files, "x") == "CM3.1"      # alias -> refName "B"


def test_a_contig_lookup_does_not_scan_the_rows(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    from helpers import annotation_files as af

    n = 2000
    files = _assembly(tmp_path, "GCA_8", [
        {"chr_name": f"c{i}", "genbank_accession": f"CM{i}.1"} for i in range(n)])
    calls = []
    real = af._chromosome_identifiers
    monkeypatch.setattr(af, "_chromosome_identifiers", lambda row: calls.append(1) or real(row))
    for i in range(0, n, 7):                                   # many new contig names
        assert resolve_seqid_accession(files, f"c{i}") == f"CM{i}.1"
    assert len(calls) == n                                     # each row read once, when loaded


def test_only_a_few_chromosome_files_stay_cached(tmp_path: Path):
    from helpers import annotation_files as af

    paths = []
    for i in range(af._CACHED_FILES + 5):
        p = tmp_path / f"c{i}.json"
        p.write_text(json.dumps([{"chr_name": "1", "genbank_accession": f"CM{i}.1"}]))
        af._load_chromosomes(str(p))
        paths.append(p)
    assert af._load_chromosomes.cache_info().currsize == af._CACHED_FILES


_REPORT = (
    "# Assembly name:  TEST1\n"
    "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\t"
    "GenBank-Accn\tRelationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name\n"
    "1\tassembled-molecule\t1\tChromosome\tCM000001.1\t=\tNC_000001.1\tPrimary Assembly\t1000\tchr1\n"
    "scaffold_31\tunplaced-scaffold\tna\tna\tGL010058.1\t=\tNW_003573451.1\tPrimary Assembly\t900\tscaffold_31\n"
    "scaffold_310\tunplaced-scaffold\tna\tna\tGL010334.1\t=\tNW_003573730.1\tPrimary Assembly\t90\tna\n"
    "pathogen_EmW_scaffold_01\tunplaced-scaffold\tna\tna\tLN902841.1\t<>\tna\tPrimary Assembly\t80\tna\n"
    "scaffold_9\tunlocalized-scaffold\t1\tChromosome\tKI000009.1\t=\tNW_000009.1\tPrimary Assembly\t70\tna\n"
)


def _files_with_report(tmp_path: Path, source: str, acc: str = "GCA_5"):
    root = tmp_path / "annotations"
    gff = _write_gff_pair(root / "9606" / acc / "x.gff.gz")
    (root / "9606" / acc / "assembly_report.txt").write_text(_REPORT)
    import settings as settings_mod

    settings_mod.settings.ANNOTATIONS_DIR = str(root)
    return resolve_annotation_files(taxid=9606, assembly_accession=acc, gff_path=str(gff),
                                    source_database=source)


def test_a_scaffold_that_only_the_assembly_report_lists_is_resolved(tmp_path: Path):
    """No chromosomes.json, no aliases: the report has every sequence of the assembly."""
    files = _files_with_report(tmp_path, "Ensembl")
    assert resolve_seqid_accession(files, "scaffold_31") == "GL010058.1"             # GenBank for Ensembl
    assert resolve_seqid_accession(files, "pathogen_EmW_scaffold_01") == "LN902841.1"
    assert resolve_seqid_accession(files, "scaffold_310") == "GL010334.1"            # not scaffold_31
    assert resolve_seqid_accession(files, "1") == "CM000001.1"                       # a bare number fits the molecule
    clear_annotation_file_caches()
    refseq = _files_with_report(tmp_path / "r", "RefSeq")
    assert resolve_seqid_accession(refseq, "scaffold_31") == "NW_003573451.1"
    assert resolve_seqid_accession(refseq, "pathogen_EmW_scaffold_01") == "LN902841.1"   # no RefSeq: GenBank


def test_the_assembly_report_matches_names_loosely_but_never_guesses(tmp_path: Path):
    files = _files_with_report(tmp_path, "Ensembl")
    assert resolve_seqid_accession(files, "chr1") == "CM000001.1"                    # UCSC name
    assert resolve_seqid_accession(files, "CM000001") == "CM000001.1"                # version ignored
    assert resolve_seqid_accession(files, "SCAFFOLD_31") == "GL010058.1"             # case ignored
    assert resolve_seqid_accession(files, "scaffold_99") == "scaffold_99"            # unknown: passed through
    # "1" also names the parent chromosome of scaffold_9, but a scaffold never answers to it.
    assert resolve_seqid_accession(files, "1") == "CM000001.1"
