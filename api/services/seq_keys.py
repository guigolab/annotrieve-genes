"""Users' NCBI API keys while their downloads wait or run.

A key is never part of a request, a status, a report or a log. It is kept in one file per download
in a RAM filesystem (``DOWNLOADS_KEY_DIR``, default ``/dev/shm/annotrieve-keys``): every API worker
sees it, it survives a worker restart, and it is gone when the download ends or the container
restarts.
"""
from __future__ import annotations

import os
import re
import tempfile
from pathlib import Path

from settings import settings

HEADER = "X-NCBI-API-Key"
_FORMAT = re.compile(r"^[A-Za-z0-9]{20,64}$")


def well_formed(key: str) -> bool:
    return bool(_FORMAT.match(key or ""))


def key_dir() -> Path:
    raw = (settings.DOWNLOADS_KEY_DIR or "").strip()
    if raw:
        d = Path(raw)
    else:
        shm = Path("/dev/shm")
        d = (shm if shm.is_dir() else Path(tempfile.gettempdir())) / "annotrieve-keys"
    d.mkdir(mode=0o700, parents=True, exist_ok=True)
    return d


def _path(download_id: str) -> Path:
    if not re.fullmatch(r"[0-9a-f]{20}", download_id or ""):
        raise ValueError("invalid download id")
    return key_dir() / download_id


def store(download_id: str, key: str) -> None:
    path = _path(download_id)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    try:
        os.write(fd, key.encode())
    finally:
        os.close(fd)
    os.replace(tmp, path)


def load(download_id: str) -> str | None:
    try:
        return _path(download_id).read_text() or None
    except OSError:
        return None


def drop(download_id: str) -> None:
    try:
        _path(download_id).unlink(missing_ok=True)
    except (OSError, ValueError):
        pass


def stored_ids() -> list[str]:
    return [p.name for p in key_dir().iterdir() if re.fullmatch(r"[0-9a-f]{20}", p.name)]
