"""Catalogue rules for the weekly sync: the report wins, the GFF path follows it, reports are compared."""
from __future__ import annotations

import sqlite3

from gene_corpus.sql.catalogue import META_FILES_ROOT, apply_catalogue, get_meta, load_catalogue
from gene_corpus.sql.manifest import open_manifest
from gene_corpus.tests.test_sidecar_manifest import index_shard, make_shard

HEADER = ("annotation_id\tassembly_accession\tassembly_name\torganism_name\ttaxid\tdatabase\t"
          "provider\tsource_url\tbgzip_path\tcsi_path\trelease_date\ttaxon_lineage")


def row(aid, *, acc="GCF_9", name="Asm", org="Mus musculus", taxid="10090", db="RefSeq",
        bgzip="/10090/GCF_9/x.gff.gz", rel="2024-01-01", lineage="1;10090"):
    return "\t".join([aid, acc, name, org, str(taxid), db, "NCBI", "http://x", bgzip, bgzip + ".csi",
                      rel, lineage])


def manifest_with(tmp_path, *ids):
    root = tmp_path / "per_gff"
    conn = open_manifest(tmp_path / "m.sqlite")
    for aid in ids:
        make_shard(root, aid)            # shard meta: taxid 9606, Homo sapiens, /gff/<id>.gff.gz
        index_shard(conn, root, aid)
    return conn


def fields(conn, aid):
    return conn.execute(
        "SELECT taxid, organism_name, assembly_accession, assembly_name, release_date, gff_path "
        "FROM annotation WHERE annotation_id=?", (aid,)).fetchone()


def test_report_overwrites_shard_metadata_and_gff_path(tmp_path):
    conn = manifest_with(tmp_path, "a1")
    load_catalogue(conn, [HEADER, row("a1")], files_root="/data/files/")
    assert fields(conn, "a1") == (10090, "Mus musculus", "GCF_9", "Asm", "2024-01-01",
                                  "/data/files/10090/GCF_9/x.gff.gz")
    assert get_meta(conn, META_FILES_ROOT) == "/data/files"
    lineage = {t for (t,) in conn.execute("SELECT taxid FROM lineage")}
    assert lineage == {1, 10090}         # the report's taxid, not the shard's 9606


def test_empty_report_fields_keep_the_shard_values(tmp_path):
    conn = manifest_with(tmp_path, "a1")
    load_catalogue(conn, [HEADER, row("a1", acc="", org="", taxid="", bgzip="")], files_root="/r")
    taxid, org, acc, _name, _rel, gff = fields(conn, "a1")
    assert (taxid, org, acc, gff) == (9606, "Homo sapiens", "GCF_000001405.40", "/gff/a1.gff.gz")


def test_without_files_root_the_gff_path_is_left_alone(tmp_path):
    conn = manifest_with(tmp_path, "a1")
    load_catalogue(conn, [HEADER, row("a1")])
    assert fields(conn, "a1")[5] == "/gff/a1.gff.gz"


def test_files_root_is_remembered_after_shards_are_registered_again(tmp_path):
    conn = manifest_with(tmp_path, "a1")
    load_catalogue(conn, [HEADER, row("a1")], files_root="/r")
    index_shard(conn, tmp_path / "per_gff", "a1")    # sidecars step writes the shard values back
    assert fields(conn, "a1")[0] == 9606
    apply_catalogue(conn)
    assert fields(conn, "a1")[0] == 10090 and fields(conn, "a1")[5] == "/r/10090/GCF_9/x.gff.gz"


def test_moved_file_updates_the_gff_path(tmp_path):
    conn = manifest_with(tmp_path, "a1")
    load_catalogue(conn, [HEADER, row("a1")], files_root="/r")
    st = load_catalogue(conn, [HEADER, row("a1", bgzip="/10090/GCF_9/moved.gff.gz")])
    assert fields(conn, "a1")[5] == "/r/10090/GCF_9/moved.gff.gz"
    assert (st.added, st.removed, st.changed) == (0, 0, 1)


def test_reports_are_compared(tmp_path):
    conn = manifest_with(tmp_path)
    first = load_catalogue(conn, [HEADER, row("a"), row("b"), row("c")])
    assert (first.added, first.removed, first.changed) == (3, 0, 0)
    second = load_catalogue(conn, [HEADER, row("a"), row("b", rel="2025-02-02"), row("d")])
    assert (second.added, second.removed, second.changed) == (1, 1, 1)
    assert second.added_ids == ["d"] and second.removed_ids == ["c"]
    assert conn.execute("SELECT COUNT(*) FROM catalogue_prev").fetchone()[0] == 0   # emptied after use
    assert not conn.execute("SELECT name FROM sqlite_temp_master").fetchone()          # no temp table


def test_new_queries_need_no_sort_and_no_temp_index(tmp_path):
    """Temp b-trees and automatic indexes spill to SQLite's temp dir: none in these queries."""
    conn = manifest_with(tmp_path)
    load_catalogue(conn, [HEADER, row("a")])
    plans = []
    for sql in ("SELECT taxid, ord FROM lineage ORDER BY taxid, ord",
                "SELECT COUNT(*) FROM catalogue c WHERE NOT EXISTS (SELECT 1 FROM catalogue_prev p "
                "WHERE p.annotation_id = c.annotation_id)",
                "SELECT COUNT(*) FROM catalogue_prev p WHERE NOT EXISTS (SELECT 1 FROM catalogue c "
                "WHERE c.annotation_id = p.annotation_id)",
                "SELECT COUNT(*) FROM catalogue c JOIN catalogue_prev p USING (annotation_id)"):
        plans += [r[3] for r in conn.execute("EXPLAIN QUERY PLAN " + sql)]
    assert not [p for p in plans if "TEMP B-TREE" in p or "AUTOMATIC" in p or p == "SCAN p"], plans


def test_old_manifest_gets_the_missing_sync_columns(tmp_path):
    path = tmp_path / "old.sqlite"
    old = sqlite3.connect(path)
    old.execute("CREATE TABLE annotation (ord INTEGER PRIMARY KEY, annotation_id TEXT NOT NULL UNIQUE, "
                "taxid INTEGER, organism_name TEXT, assembly_accession TEXT, assembly_name TEXT, "
                "source_database TEXT NOT NULL, source_provider TEXT, release_date TEXT, gff_path TEXT, "
                "shard_fingerprint TEXT, sidecar_fingerprint TEXT, n_genes INTEGER, n_genes_named INTEGER, "
                "n_name_rows INTEGER, in_catalogue INTEGER NOT NULL DEFAULT 0, status TEXT NOT NULL, error TEXT)")
    old.execute("INSERT INTO annotation (ord, annotation_id, source_database, status) VALUES (1,'a','RefSeq','indexed')")
    old.commit()
    old.close()
    conn = open_manifest(path)
    assert conn.execute("SELECT missing_syncs, missing_since FROM annotation").fetchone() == (0, None)
    open_manifest(path).close()           # idempotent


def test_a_carriage_return_inside_a_field_keeps_the_row_whole(tmp_path):
    from gene_corpus.catalog.report import parse_report_rows
    from gene_corpus.sync import load_report
    rep = tmp_path / "report.tsv"
    rep.write_bytes((HEADER + "\r\n" + row("a1", org="Homo\rsapiens") + "\r\n"
                     + row("a2") + "\n").encode())
    conn = manifest_with(tmp_path, "a1", "a2")
    st = load_report(conn, rep, "/r")
    assert st["rows"] == 2 and st["added"] == 2
    assert sorted(r[0] for r in conn.execute("SELECT annotation_id FROM catalogue")) == ["a1", "a2"]
    assert fields(conn, "a1")[1] == "Homo sapiens"
    got = {r.annotation_id: r for r in parse_report_rows(rep)}      # the harvest's reader
    assert set(got) == {"a1", "a2"} and got["a1"].organism_name == "Homo sapiens"
    assert got["a1"].database == "RefSeq"
