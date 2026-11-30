"""Weekly sync: harvest new ids, publish once, skip unchanged weeks, remove absent shards later."""
from __future__ import annotations

import fcntl
import json
import sqlite3
from pathlib import Path

import pytest

from gene_corpus import sync as sync_mod
from gene_corpus.serve_build_cli import main as serve_build_main
from gene_corpus.tests.test_catalogue_report_wins import HEADER, row
from gene_corpus.tests.test_sidecar_manifest import make_shard


def genes(*ids):
    return [(i, f"gene-{i}", "gene", "chr1", i * 100, i * 100 + 50, 1, None, None, None, None, 0)
            for i in ids]


def shard(root: Path, aid: str) -> None:
    make_shard(root, aid, genes=genes(1, 2),
               xrefs=[(1, "symbol", "tp53", None, "gff", 0), (2, "symbol", f"u_{aid}", None, "gff", 0)])


class Fake:
    """Stands in for the child processes: serve_build runs in-process, harvest writes shards."""

    def __init__(self, work: Path, fail: str | None = None):
        self.work = work
        self.fail = fail
        self.harvested: list[list[str]] = []
        self.calls: list[str] = []

    def __call__(self, module: str, args: list[str]) -> int:
        name = args[0] if module.endswith("serve_build") else "harvest"
        self.calls.append(name)
        if name == self.fail:
            return 1
        if module.endswith("harvest"):
            ids = Path(args[args.index("--annotation-ids-file") + 1]).read_text().split()
            self.harvested.append(ids)
            for aid in ids:
                if aid != "nofile":
                    shard(self.work / "per_gff", aid)
            return 1 if "nofile" in ids else 0
        return serve_build_main(args)


@pytest.fixture
def env(tmp_path):
    work = tmp_path / "corpus"
    for aid in ("a0", "a1"):
        shard(work / "per_gff", aid)
    return work, tmp_path


def run_sync(env, ids, fake=None, *extra):
    work, tmp = env
    rep = tmp / "report.tsv"
    rep.write_text("\n".join([HEADER, *(row(a, db="Community" if a.startswith("c") else "RefSeq",
                                            bgzip=f"/10090/GCF_9/{a}.gff.gz") for a in ids)]) + "\n")
    args = sync_mod.build_parser().parse_args([
        "--work-dir", str(work), "--files-root", "/files", "--report-file", str(rep),
        "--sidecar-workers", "1", "--lock-file", str(tmp / "lock"), *extra])
    fake = fake or Fake(work)
    return sync_mod.sync(args, run=fake), fake


def current(work):
    return (work / "serve" / "current").resolve().name


def manifest(work):
    return sqlite3.connect(work / "serve" / "manifest.sqlite")


def served_ids(work):
    c = sqlite3.connect(work / "serve" / "current" / "presence.sqlite")
    return {a for (a,) in c.execute("SELECT annotation_id FROM annotation")}


def versions(work):
    return sorted(d.name for d in (work / "serve").glob("v*"))


def test_first_sync_harvests_new_ids_and_publishes_all_three_files(env):
    work, _ = env
    rep, fake = run_sync(env, ["a0", "a1", "a2", "c1"])
    assert rep["outcome"] == "published", rep
    assert fake.harvested == [["a2"]]                      # community id c1 is never harvested
    assert rep["sidecars"]["requested"] == 3               # a0, a1 had no manifest row yet; a2 new
    assert current(work) == f"v{rep['data_version']}"
    assert served_ids(work) == {"a0", "a1", "a2"}
    for f in ("presence.sqlite", "loci.sqlite", "loci_ref.sqlite"):
        assert (work / "serve" / "current" / f).is_file()
    gff = manifest(work).execute("SELECT gff_path FROM annotation WHERE annotation_id='a2'").fetchone()[0]
    assert gff == "/files/10090/GCF_9/a2.gff.gz"            # the report's path, not the shard's
    status = json.loads((work / "serve" / "sync_status.json").read_text())
    assert status["outcome"] == "published" and status["catalogue"]["added"] == 4
    assert len(list((work / "serve" / "sync").glob("20*.json"))) == 1


def test_unchanged_week_builds_nothing(env):
    work, _ = env
    first, _ = run_sync(env, ["a0", "a1"])
    again, fake = run_sync(env, ["a0", "a1"])
    assert again["outcome"] == "unchanged"
    assert again["data_version"] == first["data_version"] == current(work)[1:]
    assert fake.calls == []                                 # no harvest, no sidecars, no build
    assert again["sidecars"] == {"requested": 0}


def test_metadata_change_alone_publishes_a_new_version(env):
    work, tmp = env
    first, _ = run_sync(env, ["a0", "a1"])
    rep = tmp / "report.tsv"
    rep.write_text(rep.read_text().replace("2024-01-01", "2025-05-05"))
    args = sync_mod.build_parser().parse_args([
        "--work-dir", str(work), "--files-root", "/files", "--report-file", str(rep),
        "--sidecar-workers", "1"])
    second = sync_mod.sync(args, run=Fake(work))
    assert second["outcome"] == "published" and second["catalogue"]["changed"] == 2
    assert second["data_version"] != first["data_version"]
    assert second["previous_version"] == first["data_version"]


def test_gone_annotation_leaves_the_index_at_once_and_its_shard_after_four_syncs(env):
    work, _ = env
    first, _ = run_sync(env, ["a0", "a1"])
    gone, _ = run_sync(env, ["a0"])
    assert gone["outcome"] == "published" and served_ids(work) == {"a0"}
    assert versions(work) == sorted([f"v{first['data_version']}", f"v{gone['data_version']}"])
    for week in (2, 3):
        assert run_sync(env, ["a0"])[0]["outcome"] == "unchanged"
        assert manifest(work).execute(
            "SELECT missing_syncs FROM annotation WHERE annotation_id='a1'").fetchone()[0] == week
    assert (work / "per_gff" / "a1" / "genes.sqlite").is_file()
    fourth, _ = run_sync(env, ["a0"])
    assert fourth["removed_shards"] == ["a1"] and fourth["outcome"] == "unchanged"
    assert not (work / "per_gff" / "a1").exists()
    m = manifest(work)
    ord_a1, status = m.execute("SELECT ord, status FROM annotation WHERE annotation_id='a1'").fetchone()
    assert status == "removed"

    back, fake = run_sync(env, ["a0", "a1"])               # it comes back: harvested again, same ord
    assert fake.harvested == [["a1"]] and back["outcome"] == "published"
    assert served_ids(work) == {"a0", "a1"}
    assert manifest(work).execute(
        "SELECT ord, status, missing_syncs FROM annotation WHERE annotation_id='a1'").fetchone() == \
        (ord_a1, "indexed", 0)


def test_older_versions_are_pruned_keeping_current_and_previous(env):
    work, tmp = env
    seen = []
    for ids in (["a0", "a1"], ["a0"], ["a0", "a1", "a2"]):
        seen.append(run_sync(env, ids)[0]["data_version"])
    assert versions(work) == sorted(f"v{d}" for d in seen[1:])
    assert run_sync(env, ["a0", "a1", "a2"])[0]["outcome"] == "unchanged"
    assert versions(work) == sorted(f"v{d}" for d in seen[1:])   # the rollback version stays
    (work / "serve" / "partial-x").mkdir()                  # trial builds are never touched
    run_sync(env, ["a0"])
    assert (work / "serve" / "partial-x").is_dir()


def test_failed_step_keeps_current_and_removes_the_staged_version(env):
    work, _ = env
    first, _ = run_sync(env, ["a0", "a1"])
    failed, _ = run_sync(env, ["a0"], Fake(work, fail="loci"))
    assert failed["outcome"] == "failed" and failed["failed_step"] == "stage"
    assert current(work) == f"v{first['data_version']}"
    assert not (work / "serve" / f"v{failed['data_version']}").exists()
    status = json.loads((work / "serve" / "sync_status.json").read_text())
    assert status["outcome"] == "failed" and "loci" in status["error"]


def test_harvest_failures_are_retried_next_week_and_do_not_block(env):
    work, _ = env
    rep, fake = run_sync(env, ["a0", "a1", "nofile"])
    assert rep["outcome"] == "published" and rep["harvest"]["shards_written"] == 0
    assert served_ids(work) == {"a0", "a1"}
    _, fake2 = run_sync(env, ["a0", "a1", "nofile"])
    assert fake2.harvested == [["nofile"]]


def test_a_second_run_waits_for_the_lock(env, tmp_path):
    work, _ = env
    lock = tmp_path / "held.lock"
    with open(lock, "w") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        code = sync_mod.main(["--work-dir", str(work), "--files-root", "/f", "--lock-file", str(lock)])
    assert code == 75


def test_relative_paths_reach_the_child_processes(env, monkeypatch):
    work, tmp = env
    monkeypatch.chdir(tmp)
    seen = []

    def run(module, args):
        seen.append(args)
        return Fake(work)(module, args)

    rep = tmp / "report.tsv"
    rep.write_text("\n".join([HEADER, row("a0"), row("a1")]) + "\n")
    args = sync_mod.build_parser().parse_args([
        "--work-dir", "corpus", "--files-root", "files", "--report-file", "report.tsv",
        "--sidecar-workers", "1"])
    assert sync_mod.sync(args, run=run)["outcome"] == "published"
    for a in seen:
        assert Path(a[a.index("--work-dir") + 1]).is_absolute()
    gff = manifest(work).execute("SELECT gff_path FROM annotation WHERE annotation_id='a0'").fetchone()[0]
    assert gff == str(tmp / "files") + "/10090/GCF_9/x.gff.gz"


def test_only_new_shards_get_sidecars(env):
    work, _ = env
    run_sync(env, ["a0", "a1"])
    seen = []

    def run(module, args):
        if args[0] == "sidecars":
            seen.append(Path(args[args.index("--ids") + 1]).read_text().split())
        return Fake(work)(module, args)

    rep = run_sync(env, ["a0", "a1", "a2"], run)[0]
    assert rep["outcome"] == "published" and seen == [["a2"]]


def test_a_lost_shard_or_sidecar_is_rebuilt(env):
    work, _ = env
    run_sync(env, ["a0", "a1"])
    import shutil
    shutil.rmtree(work / "per_gff" / "a1")                       # indexed, shard gone
    (work / "per_gff" / "a0" / "sidecar.tsv.gz").unlink()        # indexed, sidecar gone
    rep, fake = run_sync(env, ["a0", "a1"])
    assert fake.harvested == [["a1"]] and rep["sidecars"]["requested"] == 2
    assert rep["outcome"] in ("published", "unchanged") and served_ids(work) == {"a0", "a1"}


def test_any_exception_fails_cleanly(env):
    work, _ = env
    first, _ = run_sync(env, ["a0", "a1"])

    def run(module, args):
        if args[0] == "loci":
            (work / "serve" / ".loci.building.sqlite").write_text("half")
            raise RuntimeError("boom")
        return Fake(work)(module, args)

    failed, _ = run_sync(env, ["a0"], run)
    assert failed["outcome"] == "failed" and failed["error"] == "RuntimeError: boom"
    assert current(work) == f"v{first['data_version']}"
    assert not (work / "serve" / f"v{failed['data_version']}").exists()
    assert not (work / "serve" / ".loci.building.sqlite").exists()


def test_sigterm_is_a_failure(env):
    work, _ = env

    def run(module, args):
        sync_mod._on_signal(15, None)

    rep, _ = run_sync(env, ["a0", "a1"], run)
    assert rep["outcome"] == "failed" and "SIGTERM" in rep["error"]


def test_every_step_gets_the_nfs_scratch_dir(env):
    import os
    work, _ = env
    seen = []

    def run(module, args):
        seen.append((os.environ.get("TMPDIR"), os.environ.get("SQLITE_TMPDIR")))
        return Fake(work)(module, args)

    run_sync(env, ["a0", "a1", "a2"], run)
    scratch = str((work / "serve" / "tmp").resolve())
    assert seen and set(seen) == {(scratch, scratch)}
    conn = sqlite3.connect(":memory:")
    assert conn.execute("PRAGMA temp_store_directory").fetchone()[0] == scratch
