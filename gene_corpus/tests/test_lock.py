"""One writer at a time: manual build commands refuse (exit 75) or wait while a sync runs."""
from __future__ import annotations

import fcntl
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from gene_corpus import lock as lock_mod
from gene_corpus.harvest_cli import main as harvest_main
from gene_corpus.serve_build_cli import main as serve_build_main
from gene_corpus.tests.test_presence_from_sidecars import corpus

REPO = Path(__file__).resolve().parents[2]


class Held:
    """The lock as another process holds it (a plain flock: no HELD_ENV in this process)."""

    def __init__(self, path: Path):
        self.fh = open(path, "a")
        fcntl.flock(self.fh, fcntl.LOCK_EX)

    def release(self):
        self.fh.close()


@pytest.fixture
def held(tmp_path):
    h = Held(tmp_path / "sync.lock")
    yield tmp_path / "sync.lock"
    h.release()


def test_write_commands_refuse_with_75_while_a_sync_runs(tmp_path, held, capsys):
    work = corpus(tmp_path)
    before = sorted(p.name for p in (work / "serve").iterdir())
    for cmd in (["build"], ["catalogue"], ["sidecars"], ["loci"], ["loci-ref"],
                ["publish", "--version-dir", str(work / "serve" / "vX")]):
        assert serve_build_main([*cmd, "--work-dir", str(work), "--lock-file", str(held)]) == 75, cmd
    assert "a sync is running (lock" in capsys.readouterr().err
    assert sorted(p.name for p in (work / "serve").iterdir()) == before
    assert harvest_main(["--report", str(tmp_path / "none.tsv"), "--gff-mode", "local",
                         "--files-root", str(tmp_path), "--work-dir", str(tmp_path / "h"),
                         "--lock-file", str(held)]) == 75
    assert not (tmp_path / "h").exists()


def test_read_only_commands_run_while_a_sync_runs(tmp_path, held):
    work = corpus(tmp_path)
    assert serve_build_main(["status", "--work-dir", str(work), "--lock-file", str(held)]) == 0


def test_wait_runs_the_command_once_the_sync_is_done(tmp_path):
    work = corpus(tmp_path)
    h = Held(tmp_path / "sync.lock")
    threading.Timer(0.5, h.release).start()
    t0 = time.monotonic()
    assert serve_build_main(["build", "--work-dir", str(work), "--wait",
                             "--lock-file", str(tmp_path / "sync.lock")]) == 0
    assert time.monotonic() - t0 >= 0.4
    assert (work / "serve" / "current" / "presence.sqlite").is_file()


def test_the_steps_of_a_lock_holder_do_not_lock_again(tmp_path):
    work = corpus(tmp_path)
    with lock_mod.work_lock(tmp_path / "sync.lock"):           # as the sync holds it for its steps
        assert os.environ[lock_mod.HELD_ENV]
        assert serve_build_main(["build", "--work-dir", str(work),
                                 "--lock-file", str(tmp_path / "sync.lock")]) == 0
    assert lock_mod.HELD_ENV not in os.environ
    assert not lock_mod.is_held(tmp_path / "sync.lock")


def test_check_command_reports_the_lock(tmp_path):
    path = tmp_path / "sync.lock"
    env = {k: v for k, v in os.environ.items() if k != lock_mod.HELD_ENV}
    env["PYTHONPATH"] = os.pathsep.join(p for p in (str(REPO), env.get("PYTHONPATH")) if p)

    def check():
        return subprocess.run([sys.executable, "-m", "gene_corpus.lock", "--check", "--lock-file",
                               str(path)], env=env, cwd=REPO).returncode

    assert check() == 0
    h = Held(path)
    try:
        assert check() == 75
    finally:
        h.release()
    assert check() == 0


def test_the_scheduled_service_waits_for_the_lock_instead_of_spinning(tmp_path, monkeypatch):
    from gene_corpus import sync as sync_mod
    launched = []

    class P:
        def __init__(self, cmd, **kw):
            launched.append(cmd)

        def wait(self):
            return 0

        def poll(self):
            return 0

    monkeypatch.setattr(sync_mod.subprocess, "Popen", P)
    serve = tmp_path / "serve"
    serve.mkdir()
    (serve / "sync_status.json").write_text('{"started_at": "2000-01-03T00:00:00Z"}')   # due now
    args = sync_mod.build_parser().parse_args(["--work-dir", str(tmp_path), "--files-root", "/f",
                                               "--daily"])
    sync_mod.schedule_loop(args, ["--daily", "--work-dir", str(tmp_path), "--files-root", "/f"],
                         clock=lambda: 4_000_000_000.0, sleep=lambda s: None, max_runs=1)
    assert launched and "--wait" in launched[0]


def test_hold_command_keeps_the_lock_until_stdin_closes(tmp_path):
    path = tmp_path / "sync.lock"
    env = {k: v for k, v in os.environ.items() if k != lock_mod.HELD_ENV}
    env["PYTHONPATH"] = os.pathsep.join(p for p in (str(REPO), env.get("PYTHONPATH")) if p)
    hold = [sys.executable, "-m", "gene_corpus.lock", "--hold", "--lock-file", str(path)]
    p = subprocess.Popen(hold, env=env, cwd=REPO, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                         text=True)
    try:
        assert p.stdout.readline().strip() == "held"
        assert lock_mod.is_held(path)
        second = subprocess.run(hold, env=env, cwd=REPO, stdin=subprocess.DEVNULL,
                                capture_output=True, text=True)
        assert second.returncode == 75 and "held" not in second.stdout
    finally:
        p.stdin.close()
        assert p.wait(timeout=30) == 0
    assert not lock_mod.is_held(path)
