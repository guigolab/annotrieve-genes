"""Run gffread to extract CDS / transcript / protein FASTA."""
from __future__ import annotations

import os
import resource
import shutil
import subprocess
from enum import Enum
from pathlib import Path

from settings import settings


class SequenceAction(str, Enum):
    cds = "cds"
    transcript = "transcript"
    protein = "protein"
    genomic = "genomic"          # the whole transcript span, introns included (gffread -u)


class GffreadError(Exception):
    def __init__(self, code: str, message: str, **extra) -> None:
        super().__init__(message)
        self.code = code
        self.extra = extra


_ACTION_FLAG = {
    SequenceAction.cds: "-x",
    SequenceAction.transcript: "-w",
    SequenceAction.protein: "-y",
    SequenceAction.genomic: "-u",
}

# --w-add widens the -w and -u sequences.
FLANK_ACTIONS = (SequenceAction.transcript, SequenceAction.genomic)


def limit_child() -> None:
    """Run in the child before exec: cap its data memory and make it the OOM killer's first pick."""
    limit = int(settings.GFFREAD_MAX_DATA_MB) * 1024 * 1024
    if limit > 0:
        resource.setrlimit(resource.RLIMIT_DATA, (limit, limit))
    try:
        with open("/proc/self/oom_score_adj", "w") as f:
            f.write("1000")
    except OSError:
        pass


_OOM_WRAPPER = 'echo 1000 > /proc/self/oom_score_adj 2>/dev/null; exec "$@"'


def _limited(cmd: list[str]) -> tuple[list[str], bool]:
    """
    ``cmd`` wrapped so the child gets the data limit and the OOM score without ``preexec_fn``.

    ``preexec_fn`` forces a fork() of the whole Python process for every gffread and is unsafe in a
    multithreaded program; ``prlimit`` + ``sh`` let subprocess use posix_spawn/vfork instead. When
    ``prlimit`` is missing the old ``preexec_fn`` path is kept: ``(cmd, True)``.
    """
    limit = int(settings.GFFREAD_MAX_DATA_MB) * 1024 * 1024
    prlimit = shutil.which("prlimit")
    if prlimit is None:
        return cmd, True
    head = [prlimit, f"--data={limit}"] if limit > 0 else []
    return [*head, "sh", "-c", _OOM_WRAPPER, "sh", *cmd], False


def gffread_bin() -> str:
    configured = (settings.GFFREAD_BIN or "gffread").strip() or "gffread"
    if "/" in configured or configured.startswith("."):
        if Path(configured).is_file() and os.access(configured, os.X_OK):
            return configured
        raise GffreadError(
            "gffread_unavailable",
            f"gffread binary not found: {configured}",
        )
    found = shutil.which(configured)
    if not found:
        raise GffreadError(
            "gffread_unavailable",
            f"gffread binary not found: {configured}",
        )
    return found


def run_gffread(
    *,
    gff_path: Path,
    fasta_path: Path,
    out_path: Path,
    action: SequenceAction,
    buffer_bp: int = 0,
    include_exon_coords: bool = False,
    timeout_s: float | None = None,
) -> None:
    """
    Invoke gffread with an argument list (no shell).

    ``buffer_bp`` maps to ``--w-add`` and is only valid for ``transcript`` and ``genomic``.
    """
    binary = gffread_bin()
    flag = _ACTION_FLAG[action]
    cmd = [
        binary,
        str(gff_path),
        "-g",
        str(fasta_path),
        flag,
        str(out_path),
    ]
    if include_exon_coords and action is not SequenceAction.genomic:      # -W is for -w, -x and -y
        cmd.append("-W")
    if buffer_bp:
        if action not in FLANK_ACTIONS:
            raise GffreadError(
                "buffer_not_supported",
                "buffer_bp is only supported with action=transcript or genomic",
                buffer_bp=buffer_bp,
                action=action.value,
            )
        cmd.extend(["--w-add", str(int(buffer_bp))])

    timeout = (
        settings.GFFREAD_TIMEOUT_S if timeout_s is None else float(timeout_s)
    )
    cmd, use_preexec = _limited(cmd)
    try:
        proc = subprocess.run(
            cmd,
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
            preexec_fn=limit_child if use_preexec else None,
        )
    except subprocess.TimeoutExpired as exc:
        raise GffreadError(
            "gffread_failed",
            f"gffread timed out after {timeout}s",
            action=action.value,
        ) from exc
    except FileNotFoundError as exc:
        raise GffreadError(
            "gffread_unavailable",
            f"gffread binary not found: {binary}",
        ) from exc

    if proc.returncode != 0:
        stderr = (proc.stderr or proc.stdout or "").strip()
        raise GffreadError(
            "gffread_failed",
            f"gffread exited with {proc.returncode}",
            action=action.value,
            stderr=stderr[-2000:],
        )

    if not out_path.is_file() or out_path.stat().st_size == 0:
        stderr = (proc.stderr or "").strip()
        raise GffreadError(
            "gffread_failed",
            "gffread produced empty output",
            action=action.value,
            stderr=stderr[-2000:] if stderr else None,
        )


def count_fasta_records(path: Path) -> int:
    count = 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                count += 1
    return count


def split_fasta_to_record_files(
    in_path: Path,
    out_dir: Path,
    *,
    header_for_id: dict[str, str],
) -> dict[str, Path]:
    """
    Stream ``in_path``, rewrite headers, and write one file per record.

    Returns ``{transcript_id: path}``. Peak memory is one record's sequence
    buffer only (deflines are rewritten immediately).
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    result: dict[str, Path] = {}
    current_id: str | None = None
    current_fh = None
    try:
        with open(in_path, encoding="utf-8", errors="replace") as src:
            for line in src:
                if line.startswith(">"):
                    if current_fh is not None:
                        current_fh.close()
                        current_fh = None
                    token = (
                        line[1:].strip().split()[0] if line[1:].strip() else ""
                    )
                    tid = token.split("|")[0]
                    header = header_for_id.get(tid)
                    if header is None and token != tid:
                        header = header_for_id.get(token)
                        if header is not None:
                            tid = token
                    if header is None:
                        raise GffreadError(
                            "gffread_failed",
                            f"unexpected gffread record id {token!r}",
                            transcript_id=token,
                        )
                    if tid in result:
                        raise GffreadError(
                            "gffread_failed",
                            f"duplicate gffread record id {tid!r}",
                            transcript_id=tid,
                        )
                    path = out_dir / f"{len(result):04d}.fa"
                    current_fh = open(path, "w", encoding="utf-8")
                    current_fh.write(f">{header}\n")
                    result[tid] = path
                    current_id = tid
                else:
                    if current_fh is None or current_id is None:
                        continue
                    current_fh.write(line)
    finally:
        if current_fh is not None:
            current_fh.close()
    return result


def parse_fasta_records(
    in_path: Path,
    *,
    header_for_id: dict[str, str],
) -> dict[str, tuple[bytes, int]]:
    """
    Read a gffread output file and rewrite the headers, in memory.

    Returns ``{transcript_id: (record bytes, sequence length)}``. The file holds the transcripts
    of a few genes (windows are capped at 1 Mbp), so one call keeps a few MiB at most. It replaces
    :func:`split_fasta_to_record_files` on the export path: no per-record files on the NFS scratch.
    """
    result: dict[str, tuple[bytes, int]] = {}
    parts: list[bytes] = []
    length = 0
    current: str | None = None

    def close() -> None:
        if current is not None:
            result[current] = (b"".join(parts), length)

    with open(in_path, "rb") as src:
        for line in src:
            if line.startswith(b">"):
                close()
                text = line[1:].decode("utf-8", "replace").strip()
                token = text.split()[0] if text else ""
                tid = token.split("|")[0]
                header = header_for_id.get(tid)
                if header is None and "%2C" in tid:
                    # IDs with commas were escaped for gffread (gff_slice._escape_id).
                    original = tid.replace("%2C", ",")
                    header = header_for_id.get(original)
                    if header is not None:
                        tid = original
                if header is None and token != tid:
                    header = header_for_id.get(token)
                    if header is not None:
                        tid = token
                if header is None:
                    raise GffreadError("gffread_failed",
                                       f"unexpected gffread record id {token!r}",
                                       transcript_id=token)
                if tid in result:
                    raise GffreadError("gffread_failed",
                                       f"duplicate gffread record id {tid!r}", transcript_id=tid)
                current, parts, length = tid, [f">{header}\n".encode()], 0
            elif current is not None:
                parts.append(line)
                length += len(line.strip())
    close()
    return result
