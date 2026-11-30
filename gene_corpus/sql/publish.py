"""
Checks a staged ``v<data_version>/`` directory before it is published as ``current``.

A version is publishable when its three files are there, are full builds and agree:
``presence.sqlite`` (not partial, its ``data_version`` is the directory name, at least one
annotation and one name), ``loci.sqlite`` and ``loci_ref.sqlite`` with the same
``data_version``. Reads only the small ``meta`` tables and one row of each file.
"""
from __future__ import annotations

import sqlite3
from pathlib import Path
from urllib.parse import quote

from gene_corpus.sql.loci_from_sidecars import LOCI_FILE, REF_FILE
from gene_corpus.sql.serve_presence import BuildError

PRESENCE_FILE = "presence.sqlite"


def _meta(path: Path) -> dict[str, str]:
    if not path.is_file():
        raise BuildError(f"{path.name} is missing in {path.parent}")
    conn = sqlite3.connect(f"file:{quote(str(path))}?mode=ro", uri=True)
    try:
        meta = dict(conn.execute("SELECT key, value FROM meta"))
        conn.execute("SELECT 1 FROM sqlite_master LIMIT 1").fetchone()
        return meta
    except sqlite3.DatabaseError as exc:
        raise BuildError(f"{path.name}: cannot read: {exc}") from exc
    finally:
        conn.close()


def check_version_dir(version_dir: Path) -> dict:
    """Raise ``BuildError`` unless ``version_dir`` can be published; return its presence meta."""
    pres = _meta(version_dir / PRESENCE_FILE)
    dv = pres.get("data_version", "")
    if version_dir.name != f"v{dv}":
        raise BuildError(f"{version_dir.name}: presence data_version is {dv!r}")
    if pres.get("partial") != "0":
        raise BuildError(f"{version_dir.name}: presence.sqlite is a partial build")
    for key in ("n_annotations", "n_names"):
        if int(pres.get(key) or 0) <= 0:
            raise BuildError(f"{version_dir.name}: presence {key} is {pres.get(key)!r}")
    for name in (LOCI_FILE, REF_FILE):
        other = _meta(version_dir / name).get("data_version")
        if other != dv:
            raise BuildError(f"{version_dir.name}: {name} data_version {other!r} != {dv!r}")
    return pres
