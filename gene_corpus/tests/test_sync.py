"""Sync: harvest new ids, publish once, skip unchanged runs, mirror drops, remove absent shards later."""
from __future__ import annotations

import fcntl
import os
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


@pytest.fixture(autouse=True)
def _each_sync_in_its_own_week(monkeypatch):
    """Absence counts once per ISO week; these tests run several "weekly" syncs in a row."""
    weeks = iter(range(1, 10_000))
    monkeypatch.setattr(sync_mod, "iso_week", lambda t=None: f"2026-W{next(weeks):04d}")
    days = iter(range(10_000))
    from datetime import date as _date, timedelta as _td
    monkeypatch.setattr(sync_mod, "local_today",
                        lambda: (_date(2026, 1, 5) + _td(days=7 * next(days))).isoformat())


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


def test_gone_annotation_leaves_the_index_at_once_and_its_shard_after_four_weeks(env):
    work, _ = env
    first, _ = run_sync(env, ["a0", "a1"])
    gone, _ = run_sync(env, ["a0"])
    assert gone["outcome"] == "published" and served_ids(work) == {"a0"}
    assert versions(work) == sorted([f"v{first['data_version']}", f"v{gone['data_version']}"])
    for week in (2, 3, 4):                                   # 7, 14 and 21 days after: kept
        assert run_sync(env, ["a0"])[0]["outcome"] == "unchanged"
        assert manifest(work).execute(
            "SELECT missing_syncs FROM annotation WHERE annotation_id='a1'").fetchone()[0] == week
    assert (work / "per_gff" / "a1" / "genes.sqlite").is_file()
    fourth, _ = run_sync(env, ["a0"])                        # 28 days after the first miss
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


def test_remove_absent_shards_keeps_27_days_removes_28_skips_symlinks_and_marks_after_delete(
        tmp_path, monkeypatch):
    from gene_corpus.sql.manifest import open_manifest
    per_gff = tmp_path / "per_gff"
    for aid in ("d27", "d28", "locked"):
        (per_gff / aid).mkdir(parents=True)
        (per_gff / aid / "genes.sqlite").write_bytes(b"x")
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "keep.txt").write_text("not ours")
    (per_gff / "link").symlink_to(outside, target_is_directory=True)
    conn = open_manifest(tmp_path / "manifest.sqlite")
    # today = 2026-02-01: d27 first missed 27 days before, the others 28 days before.
    for ord_, (aid, since) in enumerate([("d27", "2026-01-05"), ("d28", "2026-01-04"),
                                         ("link", "2026-01-04"), ("locked", "2026-01-04")], 1):
        conn.execute("INSERT INTO annotation (ord, annotation_id, source_database, in_catalogue, "
                     "status, missing_since, shard_fingerprint) VALUES (?, ?, 'RefSeq', 0, "
                     "'indexed', ?, 'fp')", (ord_, aid, since))
    conn.commit()
    real_rmtree = sync_mod.shutil.rmtree

    def rmtree(path, *a, **k):
        if Path(path).name == "locked":
            raise OSError("busy")
        return real_rmtree(path, *a, **k)

    monkeypatch.setattr(sync_mod.shutil, "rmtree", rmtree)
    errors: list[str] = []
    removed = sync_mod.remove_absent_shards(conn, per_gff, 4, errors, today="2026-02-01")
    assert removed == ["d28"]
    assert (per_gff / "d27").is_dir() and not (per_gff / "d28").exists()
    assert (per_gff / "link").is_symlink() and (outside / "keep.txt").read_text() == "not ours"
    assert (per_gff / "locked" / "genes.sqlite").is_file() and len(errors) == 1
    status = dict(conn.execute("SELECT annotation_id, status FROM annotation"))
    assert status == {"d27": "indexed", "d28": "removed", "link": "indexed", "locked": "indexed"}
    assert conn.execute("SELECT shard_fingerprint FROM annotation WHERE annotation_id='locked'"
                        ).fetchone()[0] == "fp"
    with pytest.raises(OSError):                       # without an errors list the failure is raised
        sync_mod.remove_absent_shards(conn, per_gff, 4, None, today="2026-02-01")


def test_retries_in_one_week_count_absence_once(env, monkeypatch):
    work, _ = env
    run_sync(env, ["a0", "a1"])
    monkeypatch.setattr(sync_mod, "iso_week", lambda t=None: "2026-W50")
    monkeypatch.setattr(sync_mod, "local_today", lambda: "2026-12-08")
    for _ in range(5):                                       # failed-sync retries, manual runs
        rep = run_sync(env, ["a0"])[0]
        assert rep["absent_annotations"] == 1 and rep.get("removed_shards", []) == []
    assert manifest(work).execute(
        "SELECT missing_syncs FROM annotation WHERE annotation_id='a1'").fetchone()[0] == 1
    assert (work / "per_gff" / "a1" / "genes.sqlite").is_file()


def test_a_large_drop_is_mirrored_at_once_with_a_warning(tmp_path):
    work = tmp_path / "corpus"
    ids = [f"a{i}" for i in range(20)]
    for aid in ids:
        shard(work / "per_gff", aid)
    env = (work, tmp_path)
    assert run_sync(env, ids)[0]["outcome"] == "published"
    small = run_sync(env, ids[:18])[0]                                  # 2 of 20: 10%, no warning
    assert small["outcome"] == "published" and "warnings" not in small
    big = run_sync(env, ids[:6])[0]                                     # 12 of 18 gone at once
    assert big["outcome"] == "published" and served_ids(work) == set(ids[:6])
    assert len(big["warnings"]) == 1 and "lost 12 of the previous 18" in big["warnings"][0]
    status = json.loads((work / "serve" / "sync_status.json").read_text())
    assert status["outcome"] == "published" and status["warnings"] == big["warnings"]
    # the shard files wait the grace period: back within it, served again with no harvest
    assert sync_mod.shard_sqlite_path(work / "per_gff", "a19").is_file()
    assert big["removed_shards"] == []
    fake = Fake(work)
    back = run_sync(env, ids, fake)[0]
    assert back["outcome"] == "published" and served_ids(work) == set(ids)
    assert back["harvest"]["requested"] == 0


def test_a_cut_short_report_is_refused_and_nothing_changes(env):
    work, tmp = env
    first = run_sync(env, ["a0", "a1"])[0]
    assert first["outcome"] == "published"
    rep = tmp / "report.tsv"
    full = "\n".join([HEADER, row("a0", db="RefSeq", bgzip="/10090/GCF_9/a0.gff.gz"),
                      row("a1", db="RefSeq", bgzip="/10090/GCF_9/a1.gff.gz")])
    rep.write_text(full[: full.rindex("\t")] + "\n")                  # stream broke off mid-row
    args = sync_mod.build_parser().parse_args([
        "--work-dir", str(work), "--files-root", "/files", "--report-file", str(rep),
        "--sidecar-workers", "1", "--lock-file", str(tmp / "lock")])
    bad = sync_mod.sync(args, run=Fake(work))
    assert bad["outcome"] == "failed" and bad["failed_step"] == "catalogue"
    assert "cut short" in bad["error"]
    assert current(work) == f"v{first['data_version']}" and served_ids(work) == {"a0", "a1"}
    assert manifest(work).execute("SELECT COUNT(*) FROM catalogue").fetchone()[0] == 2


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


def test_a_crashed_sidecars_step_fails_the_sync(env):
    work, _ = env
    first, _ = run_sync(env, ["a0", "a1"])

    def crash(module, args):
        return 1 if args[0] == "sidecars" else Fake(work)(module, args)   # traceback: exit 1

    rep, _ = run_sync(env, ["a0", "a1", "a2"], crash)
    assert rep["outcome"] == "failed" and rep["failed_step"] == "sidecars"
    assert current(work) == f"v{first['data_version']}"


def test_some_failed_shards_do_not_fail_the_sync(env):
    from gene_corpus.serve_backfill_cli import EXIT_SOME_FAILED
    work, _ = env

    def partly(module, args):
        code = Fake(work)(module, args)
        return EXIT_SOME_FAILED if args[0] == "sidecars" else code

    rep, _ = run_sync(env, ["a0", "a1"], partly)
    assert rep["outcome"] == "published" and rep["sidecars"]["exit_code"] == EXIT_SOME_FAILED


def test_a_worker_killed_mid_step_is_not_a_partial_success(tmp_path, monkeypatch):
    from concurrent.futures.process import BrokenProcessPool
    from gene_corpus import serve_backfill_cli as cli
    work = tmp_path / "corpus"
    shard(work / "per_gff", "a0")

    class Dead:
        def __init__(self, *a, **k):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def map(self, *a, **k):
            raise BrokenProcessPool("a process in the pool was terminated abruptly")

    monkeypatch.setattr(cli, "ProcessPoolExecutor", Dead)
    assert serve_build_main(["sidecars", "--work-dir", str(work), "--workers", "1"]) == \
        cli.EXIT_WORKER_DIED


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


def named_ids(work):
    c = sqlite3.connect(work / "serve" / "current" / "presence.sqlite")
    return {a for (a,) in c.execute(
        "SELECT a.annotation_id FROM annotation a JOIN named n ON n.ord = a.ord")}


def test_a_sidecar_whose_result_was_lost_still_serves_its_names(env):
    from gene_corpus.sql.per_gff import shard_sqlite_path
    from gene_corpus.sql.sidecar import write_sidecar
    work, _ = env
    run_sync(env, ["a0", "a1"])
    shard(work / "per_gff", "a2")
    write_sidecar(shard_sqlite_path(work / "per_gff", "a2"))   # written; manifest commit lost
    assert run_sync(env, ["a0", "a1", "a2"])[0]["outcome"] == "published"
    row = manifest(work).execute("SELECT status, shard_fingerprint IS NOT NULL, n_name_rows "
                                 "FROM annotation WHERE annotation_id='a2'").fetchone()
    assert row == ("indexed", 1, 2)
    assert "a2" in named_ids(work)


def test_an_indexed_row_without_counts_is_healed_by_the_next_sync(env):
    work, _ = env
    run_sync(env, ["a0", "a1"])
    m = manifest(work)                             # what an older run left behind
    m.execute("UPDATE annotation SET shard_fingerprint=NULL, sidecar_fingerprint=NULL, "
              "n_name_rows=NULL WHERE annotation_id='a1'")
    m.commit()
    rep = run_sync(env, ["a0", "a1"])[0]
    assert rep["sidecars"]["requested"] == 1 and rep["outcome"] in ("published", "unchanged")
    assert named_ids(work) == {"a0", "a1"}


def test_the_build_refuses_an_indexed_row_without_counts(env, tmp_path):
    from gene_corpus.sql.presence_from_sidecars import BuildError, build_from_sidecars
    work, _ = env
    run_sync(env, ["a0", "a1"])
    m = manifest(work)
    m.execute("UPDATE annotation SET n_name_rows=NULL WHERE annotation_id='a1'")
    m.commit()
    with pytest.raises(BuildError, match="a1"):
        build_from_sidecars(work / "serve" / "manifest.sqlite", work / "per_gff",
                            tmp_path / "p.sqlite", tmp_dir=tmp_path / "t")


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


# ---- --daily / --weekly scheduler ---------------------------------------------------
from datetime import datetime as _dt
from zoneinfo import ZoneInfo as _Zone

MADRID = _Zone("Europe/Madrid")


def test_slots_are_monday_01_madrid_across_dst():
    at = lambda *a: _dt(*a, tzinfo=MADRID)                       # noqa: E731
    assert sync_mod.latest_slot(at(2026, 11, 30, 0, 59), 0, 1, 0) == at(2026, 11, 23, 1, 0)
    assert sync_mod.latest_slot(at(2026, 11, 30, 1, 0), 0, 1, 0) == at(2026, 11, 30, 1, 0)
    assert sync_mod.next_slot(at(2026, 11, 30, 17, 0), 0, 1, 0) == at(2026, 12, 7, 1, 0)
    # the week of the spring change (Sun 29 Mar 2026, 02:00 -> 03:00): still 01:00 local
    nxt = sync_mod.next_slot(at(2026, 3, 24, 12, 0), 0, 1, 0)
    assert (nxt.hour, nxt.utcoffset().total_seconds()) == (1, 7200)


def test_daily_slots_are_07_madrid_across_dst():
    at = lambda *a: _dt(*a, tzinfo=MADRID)                       # noqa: E731
    assert sync_mod.latest_slot(at(2026, 12, 7, 6, 59), None, 7, 0) == at(2026, 12, 6, 7, 0)
    assert sync_mod.latest_slot(at(2026, 12, 7, 7, 0), None, 7, 0) == at(2026, 12, 7, 7, 0)
    assert sync_mod.next_slot(at(2026, 12, 7, 7, 0), None, 7, 0) == at(2026, 12, 8, 7, 0)
    assert sync_mod.next_slot(at(2026, 12, 31, 23, 0), None, 7, 0) == at(2027, 1, 1, 7, 0)
    # the night of the spring change (Sun 29 Mar 2026, 02:00 -> 03:00): still 07:00 local
    nxt = sync_mod.next_slot(at(2026, 3, 28, 12, 0), None, 7, 0)
    assert (nxt.day, nxt.hour, nxt.utcoffset().total_seconds()) == (29, 7, 7200)


def test_child_argv_drops_only_the_scheduler_options():
    argv = ["--weekly", "--work-dir", "/w", "--at", "02:30", "--timezone=UTC", "--weekday", "sun",
            "--files-root", "/f"]
    assert sync_mod.child_argv(argv) == ["--work-dir", "/w", "--files-root", "/f"]
    assert sync_mod.child_argv(["--daily", "--work-dir", "/w", "--at=07:00"]) == ["--work-dir", "/w"]


def test_daily_and_weekly_are_exclusive():
    with pytest.raises(SystemExit):
        sync_mod.build_parser().parse_args(["--daily", "--weekly", "--work-dir", "/w",
                                            "--files-root", "/f"])


class _Proc:
    def __init__(self, code=0):
        self.code = code

    def wait(self):
        return self.code

    def poll(self):
        return self.code


def _loop(tmp_path, now, status_started=None, max_runs=1, mode=("--weekly", "--at", "01:00")):
    serve = tmp_path / "serve"
    serve.mkdir(parents=True, exist_ok=True)
    if status_started:
        (serve / "sync_status.json").write_text(json.dumps({"started_at": status_started}))
    clock = {"t": now.timestamp()}
    launched = []
    argv = [*mode, "--work-dir", str(tmp_path), "--files-root", "/f"]
    args = sync_mod.build_parser().parse_args(argv)

    def launch(a):
        launched.append((a, _dt.fromtimestamp(clock["t"], MADRID)))
        return _Proc()

    def sleep(s):
        clock["t"] += s

    sync_mod.schedule_loop(args, argv, clock=lambda: clock["t"], sleep=sleep, launch=launch,
                           max_runs=max_runs)
    return launched


DAILY = ("--daily",)


def test_daily_waits_for_07_the_next_day(tmp_path):
    # today's 07:00 sync already ran (06:00:05 UTC); it is 17:00
    launched = _loop(tmp_path, _dt(2026, 12, 7, 17, 0, tzinfo=MADRID), "2026-12-07T06:00:05Z",
                     mode=DAILY)
    (argv, when), = launched
    assert argv == ["--work-dir", str(tmp_path), "--files-root", "/f"]
    assert when == _dt(2026, 12, 8, 7, 0, tzinfo=MADRID)


def test_daily_catches_up_a_missed_day_at_once(tmp_path):
    # last sync yesterday 07:00; the container was down at 07:00 today and is back at 09:00
    launched = _loop(tmp_path, _dt(2026, 12, 7, 9, 0, tzinfo=MADRID), "2026-12-06T06:00:05Z",
                     mode=DAILY)
    assert launched[0][1] == _dt(2026, 12, 7, 9, 0, tzinfo=MADRID)


def test_daily_retries_a_failed_sync_before_the_next_day(tmp_path):
    _history(tmp_path, ["2026-12-07T06:00:05Z"])                   # 07:00 Madrid, failed
    launched = _loop(tmp_path, _dt(2026, 12, 7, 8, 0, tzinfo=MADRID), mode=DAILY)
    assert launched[0][1] == _dt(2026, 12, 7, 13, 0, 59, tzinfo=MADRID)
    # after three retries (the last at 01:00), the next try is the 07:00 slot
    _history(tmp_path, ["2026-12-07T06:00:05Z", "2026-12-07T12:00:15Z", "2026-12-07T18:00:25Z",
                        "2026-12-08T00:00:35Z"])
    launched = _loop(tmp_path, _dt(2026, 12, 8, 2, 0, tzinfo=MADRID), mode=DAILY)
    assert launched[0][1] == _dt(2026, 12, 8, 7, 0, tzinfo=MADRID)


def test_weekly_waits_for_monday_01(tmp_path):
    launched = _loop(tmp_path, _dt(2026, 11, 30, 17, 0, tzinfo=MADRID), "2026-11-30T00:00:05Z")
    (argv, when), = launched
    assert argv == ["--work-dir", str(tmp_path), "--files-root", "/f"]
    assert when == _dt(2026, 12, 7, 1, 0, tzinfo=MADRID)


def test_weekly_catches_up_a_missed_slot_at_once(tmp_path):
    # last sync 16 Nov; it is now Wed 25 Nov: the 23 Nov slot was missed
    launched = _loop(tmp_path, _dt(2026, 11, 25, 9, 0, tzinfo=MADRID), "2026-11-16T00:00:03Z")
    assert launched[0][1] == _dt(2026, 11, 25, 9, 0, tzinfo=MADRID)


def test_weekly_first_start_without_history_waits(tmp_path):
    launched = _loop(tmp_path, _dt(2026, 11, 25, 9, 0, tzinfo=MADRID))
    assert launched[0][1] == _dt(2026, 11, 30, 1, 0, tzinfo=MADRID)


def _history(tmp_path, runs, outcome_last="failed"):
    """runs: UTC start times of this week's syncs (oldest first); the last one is the status."""
    serve = tmp_path / "serve"
    (serve / "sync").mkdir(parents=True, exist_ok=True)
    for i, started in enumerate(runs):
        outcome = outcome_last if i == len(runs) - 1 else "failed"
        finished = started[:17] + "59Z"               # ended within the same minute
        rep = {"started_at": started, "finished_at": finished, "outcome": outcome}
        (serve / "sync" / f"{started.replace(':', '').replace('-', '')}.json").write_text(json.dumps(rep))
    (serve / "sync_status.json").write_text(json.dumps(rep))


def test_weekly_retries_a_failed_sync_six_hours_later(tmp_path):
    # Mon 7 Dec 01:00 Madrid = 00:00 UTC; it failed at once; the container restarted at 02:30
    _history(tmp_path, ["2026-12-07T00:00:05Z"])
    launched = _loop(tmp_path, _dt(2026, 12, 7, 2, 30, tzinfo=MADRID))
    assert launched[0][1] == _dt(2026, 12, 7, 7, 0, 59, tzinfo=MADRID)


def test_weekly_gives_up_after_three_retries(tmp_path):
    _history(tmp_path, ["2026-12-07T00:00:05Z", "2026-12-07T06:00:15Z", "2026-12-07T12:00:25Z",
                        "2026-12-07T18:00:35Z"])
    launched = _loop(tmp_path, _dt(2026, 12, 8, 9, 0, tzinfo=MADRID))
    assert launched[0][1] == _dt(2026, 12, 14, 1, 0, tzinfo=MADRID)


def test_weekly_third_retry_is_still_made(tmp_path):
    _history(tmp_path, ["2026-12-07T00:00:05Z", "2026-12-07T06:00:15Z", "2026-12-07T12:00:25Z"])
    launched = _loop(tmp_path, _dt(2026, 12, 7, 13, 30, tzinfo=MADRID))
    assert launched[0][1] == _dt(2026, 12, 7, 19, 0, 59, tzinfo=MADRID)


def test_weekly_a_successful_sync_waits_for_the_next_slot(tmp_path):
    _history(tmp_path, ["2026-12-07T00:00:05Z"], outcome_last="published")
    launched = _loop(tmp_path, _dt(2026, 12, 7, 2, 30, tzinfo=MADRID))
    assert launched[0][1] == _dt(2026, 12, 14, 1, 0, tzinfo=MADRID)


def test_weekly_stops_on_sigterm_while_waiting(tmp_path):
    import signal as _signal
    serve = tmp_path / "serve"
    serve.mkdir(parents=True)
    argv = ["--daily", "--work-dir", str(tmp_path), "--files-root", "/f"]
    args = sync_mod.build_parser().parse_args(argv)
    clock = {"t": _dt(2026, 11, 30, 17, 0, tzinfo=MADRID).timestamp()}

    def sleep(s):
        _signal.getsignal(_signal.SIGTERM)(_signal.SIGTERM, None)

    assert sync_mod.schedule_loop(args, argv, clock=lambda: clock["t"], sleep=sleep,
                                launch=lambda a: pytest.fail("must not start")) == 0


# --- stopping a step ----------------------------------------------------------------------------

def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    try:                                           # a zombie child of ours is not alive
        with open(f"/proc/{pid}/stat") as fh:
            return fh.read().split(") ", 1)[1][0] != "Z"
    except OSError:
        return False


def test_a_stopped_sync_lets_its_step_clean_up_and_leaves_no_worker(tmp_path, monkeypatch):
    import signal
    import threading
    import time
    monkeypatch.setattr(sync_mod, "STEP_STOP_GRACE_S", 20.0)
    old = signal.signal(signal.SIGTERM, sync_mod._on_signal)

    def stop_when_ready():
        for _ in range(200):
            if (tmp_path / "ready").exists():
                break
            time.sleep(0.05)
        os.kill(os.getpid(), signal.SIGTERM)          # docker stop reaches the sync

    t = threading.Thread(target=stop_when_ready)
    t.start()
    try:
        with pytest.raises(sync_mod.Interrupted):
            sync_mod.run_module("gene_corpus.tests._slow_step", [str(tmp_path)])
    finally:
        t.join()
        signal.signal(signal.SIGTERM, old)
    assert (tmp_path / "cleaned").exists()             # the step's own clean-up ran
    worker = int((tmp_path / "worker.pid").read_text())
    for _ in range(50):
        if not _alive(worker):
            break
        time.sleep(0.1)
    assert not _alive(worker)


def test_a_sync_clears_scratch_left_by_a_killed_step(env):
    work, _ = env
    scratch = work / "serve" / "tmp"
    (scratch / "presence-runs-abc").mkdir(parents=True)
    (scratch / "presence-runs-abc" / "run0.tsv").write_text("x")
    (scratch / "x.names.sqlite").write_text("x")
    rep, _ = run_sync(env, ["a0", "a1"])
    assert rep["outcome"] == "published"
    assert not (scratch / "presence-runs-abc").exists() and not (scratch / "x.names.sqlite").exists()


def test_a_cleanup_error_after_publish_is_a_warning_and_is_retried(env, monkeypatch):
    work, _ = env
    seen = [run_sync(env, ids)[0]["data_version"] for ids in (["a0", "a1"], ["a0"])]
    real = sync_mod.shutil.rmtree

    def busy(path, *a, **kw):
        if Path(path).name.startswith("v"):
            raise OSError(16, "Device or resource busy", str(path))
        return real(path, *a, **kw)

    monkeypatch.setattr(sync_mod.shutil, "rmtree", busy)
    rep, _ = run_sync(env, ["a0", "a1", "a2"])
    assert rep["outcome"] == "published", rep
    assert rep["removed_versions"] == [] and "Device or resource busy" in rep["warnings"][0]
    assert f"v{seen[0]}" in versions(work)                          # left for the next publish
    status = json.loads((work / "serve" / "sync_status.json").read_text())
    assert status["outcome"] == "published" and status["warnings"]
    monkeypatch.setattr(sync_mod.shutil, "rmtree", real)
    later, _ = run_sync(env, ["a0"])
    assert later["outcome"] == "published" and f"v{seen[0]}" in later["removed_versions"]
    assert not any("busy" in w for w in later.get("warnings", []))   # only the drop warning


def test_back_to_an_earlier_catalogue_republishes_its_version_without_a_rebuild(env):
    work, _ = env
    a, _ = run_sync(env, ["a0", "a1"])
    run_sync(env, ["a0"])
    loci = work / "serve" / f"v{a['data_version']}" / "loci.sqlite"
    before = loci.stat().st_ino
    back, fake = run_sync(env, ["a0", "a1"])
    assert back["outcome"] == "published" and back["data_version"] == a["data_version"]
    assert back.get("reused_version") is True
    assert "build" not in fake.calls and "loci" not in fake.calls
    assert current(work) == f"v{a['data_version']}" and loci.stat().st_ino == before
    assert served_ids(work) == {"a0", "a1"}


def test_a_failing_build_cannot_remove_the_rollback_version(env):
    work, _ = env
    a, _ = run_sync(env, ["a0", "a1"])
    run_sync(env, ["a0"])
    rollback = work / "serve" / f"v{a['data_version']}"
    back, _ = run_sync(env, ["a0", "a1"], Fake(work, fail="build"))   # a build would fail
    assert back["outcome"] == "published" and rollback.is_dir()
    assert current(work) == rollback.name


# --- audit fixes: no relaunch loop, a stop in cleanup, the drop kept until published -------------

def _crashing_loop(tmp_path, monkeypatch, *, writable=True, runs=6):
    """Yesterday's sync is the last report; every sync started now dies without writing one."""
    serve = tmp_path / "serve"
    serve.mkdir(parents=True, exist_ok=True)
    (serve / "sync_status.json").write_text(json.dumps(
        {"started_at": "2026-12-06T06:00:05Z", "finished_at": "2026-12-06T06:30:00Z",
         "outcome": "published"}))
    if not writable:
        def no_write(*a, **k):
            raise OSError(5, "Input/output error")
        monkeypatch.setattr(sync_mod, "write_run_report", no_write)
    clock = {"t": _dt(2026, 12, 7, 9, 0, tzinfo=MADRID).timestamp()}
    launched = []

    class Dies:
        def wait(self):
            clock["t"] += 2
            return 1

        def poll(self):
            return 1

    def launch(a):
        launched.append(_dt.fromtimestamp(clock["t"], MADRID).strftime("%d %H:%M"))
        return Dies()

    argv = ["--daily", "--work-dir", str(tmp_path), "--files-root", "/f"]
    sync_mod.schedule_loop(sync_mod.build_parser().parse_args(argv), argv,
                           clock=lambda: clock["t"], sleep=lambda s: clock.__setitem__("t", clock["t"] + s),
                           launch=launch, max_runs=runs)
    return launched


@pytest.mark.parametrize("writable", [True, False])
def test_a_sync_that_dies_without_a_report_is_not_started_again_at_once(tmp_path, monkeypatch,
                                                                         writable):
    launched = _crashing_loop(tmp_path, monkeypatch, writable=writable)
    # the slot's run, three retries 6 h apart, then the next day's slot and its first retry
    assert launched == ["07 09:00", "07 15:00", "07 21:00", "08 03:00", "08 07:00", "08 13:00"]
    status = json.loads((tmp_path / "serve" / "sync_status.json").read_text())
    if writable:          # the scheduler wrote the report the sync could not: /health shows it
        assert status["outcome"] == "failed" and status["failed_step"] == "start"
        assert "without writing its report" in status["error"]
    else:
        assert status["outcome"] == "published"


def test_an_unusable_work_area_is_a_failed_run_not_a_crash(tmp_path):
    work = tmp_path / "corpus"
    work.write_text("not a directory")                            # every path under it fails
    args = sync_mod.build_parser().parse_args([
        "--work-dir", str(work), "--files-root", "/files", "--report-file", str(tmp_path / "r.tsv"),
        "--lock-file", str(tmp_path / "lock")])
    rep = sync_mod.sync(args, run=lambda m, a: pytest.fail("no step may run"))
    assert rep["outcome"] == "failed" and rep["failed_step"] == "start"
    assert "report_error" in rep                                  # and the scheduler is told


def test_a_stop_during_cleanup_keeps_the_published_outcome(env, monkeypatch):
    work, _ = env
    run_sync(env, ["a0", "a1"])

    def stopped(*a, **k):
        raise sync_mod.Interrupted("stopped by signal SIGTERM")

    monkeypatch.setattr(sync_mod, "prune_versions", stopped)
    rep, _ = run_sync(env, ["a0"])
    assert rep["outcome"] == "published" and served_ids(work) == {"a0"}
    assert any("cleanup stopped: Interrupted" in w for w in rep["warnings"])


def test_a_large_drop_stays_reported_until_a_run_publishes_it(tmp_path):
    work = tmp_path / "corpus"
    ids = [f"a{i}" for i in range(10)]
    for aid in ids:
        shard(work / "per_gff", aid)
    env = (work, tmp_path)
    run_sync(env, ids)
    failed, _ = run_sync(env, ids[:3], Fake(work, fail="build"))
    assert failed["outcome"] == "failed" and failed["large_drop"] == {"removed": 7, "previous": 10}
    retry, _ = run_sync(env, ids[:3])                              # compares with the loaded report
    assert retry["catalogue"]["removed"] == 0
    assert retry["outcome"] == "published" and retry["large_drop"] == {"removed": 7, "previous": 10}
    assert any("lost 7 of the previous 10" in w for w in retry["warnings"])
    status = json.loads((work / "serve" / "sync_status.json").read_text())
    assert status["large_drop"] == {"removed": 7, "previous": 10}
    later, _ = run_sync(env, ids[:3])
    assert "large_drop" not in later


def test_daily_syncs_keep_a_missing_shard_for_28_days(env, monkeypatch):
    """Daily syncs from a Sunday: the week boundary must not shorten the grace (was 15 days)."""
    from datetime import date as _date, timedelta as _td
    work, _ = env
    day = {"d": _date(2026, 12, 12)}                         # a Saturday, with both annotations
    monkeypatch.setattr(sync_mod, "local_today", lambda: day["d"].isoformat())
    monkeypatch.setattr(sync_mod, "iso_week",
                        lambda t=None: "%d-W%02d" % day["d"].isocalendar()[:2])
    run_sync(env, ["a0", "a1"])
    for n in range(1, 30):                                   # first sync without a1: Sun 13 Dec
        day["d"] = _date(2026, 12, 12) + _td(days=n)
        rep = run_sync(env, ["a0"])[0]
        assert rep["removed_shards"] == ([] if n < 29 else ["a1"]), (day["d"], rep["removed_shards"])
    assert day["d"] == _date(2027, 1, 10)                    # 28 days after 13 Dec
