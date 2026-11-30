"""Staged build: data_version is known in advance, current switches once, after all three files."""
from __future__ import annotations

import sqlite3

from gene_corpus.serve_build_cli import main as serve_build_main
from gene_corpus.sql.presence_from_sidecars import predict_data_version
from gene_corpus.tests.test_presence_from_sidecars import build, corpus


def cli(*args):
    return serve_build_main(list(args))


def current(work):
    link = work / "serve" / "current"
    return link.resolve().name if link.exists() else None


def test_data_version_is_predicted_before_the_build(tmp_path):
    work = corpus(tmp_path)
    predicted = predict_data_version(work / "serve" / "manifest.sqlite")
    assert build(work, tmp_path)["data_version"] == predicted


def test_metadata_only_change_is_a_new_version(tmp_path):
    work = corpus(tmp_path)
    manifest = work / "serve" / "manifest.sqlite"
    before = predict_data_version(manifest)
    conn = sqlite3.connect(manifest)
    conn.execute("UPDATE annotation SET gff_path='/moved.gff.gz' WHERE annotation_id='ann0'")
    conn.commit()
    after = predict_data_version(manifest)
    assert after != before
    conn.execute("DELETE FROM lineage WHERE taxid=1 AND ord=(SELECT ord FROM annotation WHERE annotation_id='ann1')")
    conn.commit()
    assert predict_data_version(manifest) not in (before, after)


def test_staged_version_is_published_only_by_publish(tmp_path, capsys):
    work = corpus(tmp_path)
    w = str(work)
    dv = predict_data_version(work / "serve" / "manifest.sqlite")
    vdir = work / "serve" / f"v{dv}"

    assert cli("build", "--work-dir", w, "--no-publish") == 0
    assert current(work) is None and (vdir / "presence.sqlite").is_file()
    assert cli("publish", "--work-dir", w, "--version-dir", str(vdir)) == 1     # loci not built yet
    assert "loci.sqlite is missing" in capsys.readouterr().err
    assert current(work) is None

    assert cli("loci", "--work-dir", w, "--version-dir", str(vdir)) == 0       # loci + loci-ref
    assert (vdir / "loci.sqlite").is_file() and (vdir / "loci_ref.sqlite").is_file()
    assert current(work) is None
    assert cli("publish", "--work-dir", w, "--version-dir", str(vdir)) == 0
    assert current(work) == f"v{dv}"

    # same inputs again: staging into the live directory is refused, nothing is touched
    assert cli("build", "--work-dir", w, "--no-publish") == 1
    assert "already the published version" in capsys.readouterr().err
    assert (vdir / "loci.sqlite").is_file()


def test_publish_refuses_mismatched_loci(tmp_path, capsys):
    work = corpus(tmp_path)
    w = str(work)
    assert cli("build", "--work-dir", w, "--no-publish") == 0
    dv = predict_data_version(work / "serve" / "manifest.sqlite")
    vdir = work / "serve" / f"v{dv}"
    assert cli("loci", "--work-dir", w, "--version-dir", str(vdir)) == 0
    c = sqlite3.connect(vdir / "loci_ref.sqlite")
    c.execute("UPDATE meta SET value='other' WHERE key='data_version'")
    c.commit()
    c.close()
    assert cli("publish", "--work-dir", w, "--version-dir", str(vdir)) == 1
    assert "loci_ref.sqlite data_version" in capsys.readouterr().err
    assert current(work) is None


def test_presence_meta_records_the_catalogue_date(tmp_path):
    work = corpus(tmp_path)
    stats = build(work, tmp_path)
    meta = dict(sqlite3.connect(tmp_path / "presence.sqlite").execute("SELECT key, value FROM meta"))
    assert meta["catalogue_loaded_at"] == stats["catalogue_loaded_at"]
    assert meta["catalogue_loaded_at"].endswith("Z")
