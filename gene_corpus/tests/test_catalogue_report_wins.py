"""Catalogue rules for the sync: the report wins, the GFF path follows it, reports are compared."""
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


# --- mirroring: every drop is loaded, only a broken report is refused ----------------------------

def test_a_report_that_lost_most_annotations_is_loaded(tmp_path):
    conn = manifest_with(tmp_path, "a1", "a2", "a3")
    load_catalogue(conn, [HEADER, row("a1"), row("a2"), row("a3")])
    st = load_catalogue(conn, [HEADER, row("a1")])
    assert (st.removed, st.previous_rows) == (2, 3)
    assert {a for (a,) in conn.execute("SELECT annotation_id FROM annotation WHERE in_catalogue=1")} == {"a1"}


def test_a_cut_short_report_is_refused_and_the_previous_catalogue_stays(tmp_path):
    import pytest
    from gene_corpus.sql.catalogue import CatalogueError
    conn = manifest_with(tmp_path, "a1", "a2")
    load_catalogue(conn, [HEADER, row("a1"), row("a2")])
    cut = row("a2")[:row("a2").index("\t", 20)]                  # broke off after a few fields
    with pytest.raises(CatalogueError, match="cut short"):
        load_catalogue(conn, [HEADER, row("a1"), cut])
    assert conn.execute("SELECT COUNT(*) FROM catalogue").fetchone()[0] == 2
    assert conn.execute("SELECT COUNT(*) FROM annotation WHERE in_catalogue=1").fetchone()[0] == 2


def test_a_report_without_the_optional_columns_loads(tmp_path):
    conn = manifest_with(tmp_path, "a1")
    head = HEADER.split("\t")
    keep = [i for i, c in enumerate(head) if c not in ("source_url", "bgzip_path", "csi_path")]
    pick = lambda line: "\t".join(line.split("\t")[i] for i in keep)   # noqa: E731
    st = load_catalogue(conn, [pick(HEADER), pick(row("a1"))], files_root="/r")
    assert st.rows == 1 and fields(conn, "a1")[5] == "/gff/a1.gff.gz"


def test_a_stream_that_breaks_off_is_a_fetch_error(tmp_path):
    """Annotrieve streams the report chunked: a connection lost mid-stream must fail the fetch,
    not hand the loader a shorter report."""
    import socket
    import threading
    import pytest
    from gene_corpus.sql.catalogue import CatalogueError, fetch_report_lines

    srv = socket.socket()
    srv.bind(("127.0.0.1", 0))
    srv.listen(1)

    def serve():
        c, _ = srv.accept()
        c.recv(65536)
        body = (HEADER + "\n" + row("a1") + "\n").encode()
        c.sendall(b"HTTP/1.1 200 OK\r\nContent-Type: text/tab-separated-values\r\n"
                  b"Transfer-Encoding: chunked\r\n\r\n"
                  + f"{len(body):x}\r\n".encode() + body + b"\r\n")   # no closing 0-chunk
        c.close()

    t = threading.Thread(target=serve, daemon=True)
    t.start()
    url = f"http://127.0.0.1:{srv.getsockname()[1]}/annotations/report"
    with pytest.raises(CatalogueError, match="cannot fetch"):
        list(fetch_report_lines(url, timeout=5))
    t.join(5)
    srv.close()


def test_fetch_yields_every_line_of_a_whole_stream(tmp_path):
    """Lines split across read blocks come out whole; a last line without "\\n" is kept."""
    import http.server
    import threading
    from gene_corpus.sql import catalogue as cat_mod

    body = (HEADER + "\n" + "\n".join(row(f"a{i}") for i in range(50))).encode()

    class H(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def do_GET(self):
            self.send_response(200)
            self.send_header("Transfer-Encoding", "chunked")
            self.end_headers()
            for i in range(0, len(body), 777):
                part = body[i:i + 777]
                self.wfile.write(f"{len(part):x}\r\n".encode() + part + b"\r\n")
            self.wfile.write(b"0\r\n\r\n")

        def log_message(self, *a):
            pass

    srv = http.server.HTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.handle_request, daemon=True).start()
    import pytest
    mp = pytest.MonkeyPatch()
    mp.setattr(cat_mod, "_READ_BLOCK", 100)                      # many lines span two blocks
    try:
        lines = list(cat_mod.fetch_report_lines(f"http://127.0.0.1:{srv.server_port}/", timeout=5))
    finally:
        mp.undo()
        srv.server_close()
    assert lines == body.decode().split("\n")


def _raw_server(response: bytes) -> str:
    import socket
    import threading

    srv = socket.socket()
    srv.bind(("127.0.0.1", 0))
    srv.listen(1)

    def serve():
        c, _ = srv.accept()
        c.recv(65536)
        c.sendall(response)
        c.close()
        srv.close()

    threading.Thread(target=serve, daemon=True).start()
    return f"http://127.0.0.1:{srv.getsockname()[1]}/annotations/report"


def _halves():
    body = (HEADER + "\n" + "".join(row(f"a{i}") + "\n" for i in range(50))).encode()
    half = body[: body.index(b"\n", len(body) // 2) + 1]          # broke off at a row boundary
    return body, half


def test_a_sized_response_that_ends_early_is_a_fetch_error():
    import pytest
    from gene_corpus.sql.catalogue import CatalogueError, fetch_report_lines
    body, half = _halves()
    url = _raw_server(b"HTTP/1.1 200 OK\r\nContent-Length: %d\r\n\r\n" % len(body) + half)
    with pytest.raises(CatalogueError, match="bytes short"):
        list(fetch_report_lines(url, timeout=5))


def test_a_whole_sized_response_is_read():
    from gene_corpus.sql.catalogue import fetch_report_lines
    body, _ = _halves()
    url = _raw_server(b"HTTP/1.1 200 OK\r\nContent-Length: %d\r\n\r\n" % len(body) + body)
    assert len(list(fetch_report_lines(url, timeout=5))) == 51


def test_a_response_whose_end_cannot_be_checked_is_refused():
    import pytest
    from gene_corpus.sql.catalogue import CatalogueError, fetch_report_lines
    _, half = _halves()
    url = _raw_server(b"HTTP/1.0 200 OK\r\n\r\n" + half)          # ends when the socket closes
    with pytest.raises(CatalogueError, match="neither chunked nor sized"):
        list(fetch_report_lines(url, timeout=5))


def _with_category(line: str, cat: str) -> str:
    return line + "\t" + cat


def test_the_reference_genome_category_follows_the_report(tmp_path):
    conn = manifest_with(tmp_path, "a1", "a2")
    head = HEADER + "\tassembly_refseq_category"
    load_catalogue(conn, [head, _with_category(row("a1"), "reference genome"),
                          _with_category(row("a2"), "")])
    cats = dict(conn.execute("SELECT annotation_id, refseq_category FROM annotation"))
    assert cats == {"a1": "reference genome", "a2": None}
    # the assembly stops being a reference: the report wins, the old value is not kept
    load_catalogue(conn, [head, _with_category(row("a1"), ""), _with_category(row("a2"), "")])
    assert {c for (c,) in conn.execute("SELECT refseq_category FROM annotation")} == {None}
    # a report without the column (an older Annotrieve) still loads and keeps what is stored
    load_catalogue(conn, [head, _with_category(row("a1"), "reference genome"), _with_category(row("a2"), "")])
    st = load_catalogue(conn, [HEADER, row("a1"), row("a2")])
    assert st.rows == 2
    assert dict(conn.execute("SELECT annotation_id, refseq_category FROM annotation")) == {
        "a1": "reference genome", "a2": None}


def test_a_category_only_change_is_not_a_changed_annotation(tmp_path):
    conn = manifest_with(tmp_path, "a1")
    head = HEADER + "\tassembly_refseq_category"
    load_catalogue(conn, [head, _with_category(row("a1"), "")])
    st = load_catalogue(conn, [head, _with_category(row("a1"), "reference genome")])
    assert st.changed == 0          # the first sync after the column exists must not report all rows
    assert conn.execute("SELECT refseq_category FROM annotation").fetchone()[0] == "reference genome"


def test_an_annotrieve_without_the_category_column_is_still_read(tmp_path):
    """Annotrieve rolled back to a version that refuses the column: the report is read without it."""
    import http.server
    import threading
    from gene_corpus.sql.catalogue import fetch_report_lines, report_url

    body = (HEADER + "\n" + row("a1") + "\n").encode()
    asked: list[str] = []

    class H(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def do_GET(self):
            asked.append(self.path)
            if "assembly_refseq_category" in self.path:
                self.send_response(400)
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            self.send_response(200)
            self.send_header("Transfer-Encoding", "chunked")
            self.end_headers()
            self.wfile.write(f"{len(body):x}\r\n".encode() + body + b"\r\n0\r\n\r\n")

        def log_message(self, *a):
            pass

    srv = http.server.HTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=lambda: [srv.handle_request() for _ in range(2)], daemon=True).start()
    try:
        lines = list(fetch_report_lines(report_url(f"http://127.0.0.1:{srv.server_port}"), timeout=5))
    finally:
        srv.server_close()
    assert lines == body.decode().split("\n")[:-1]
    assert "assembly_refseq_category" in asked[0] and "assembly_refseq_category" not in asked[1]


def test_an_old_manifest_gets_the_report_columns_too(tmp_path):
    """The live manifest has 11-column catalogue tables: the sync must not crash on the new column."""
    path = tmp_path / "old.sqlite"
    conn = open_manifest(path)
    for table in ("catalogue", "catalogue_prev"):
        conn.execute(f"ALTER TABLE {table} DROP COLUMN assembly_refseq_category")
    conn.execute("ALTER TABLE annotation DROP COLUMN refseq_category")
    conn.commit()
    conn.close()
    conn = open_manifest(path)
    for table in ("catalogue", "catalogue_prev"):
        assert "assembly_refseq_category" in {r[1] for r in conn.execute(f"PRAGMA table_info({table})")}
    load_catalogue(conn, [HEADER + "\tassembly_refseq_category",
                          _with_category(row("a1"), "reference genome")])
    load_catalogue(conn, [HEADER + "\tassembly_refseq_category",
                          _with_category(row("a1"), "reference genome")])    # second run copies catalogue_prev
    assert conn.execute("SELECT COUNT(*) FROM catalogue").fetchone()[0] == 1
