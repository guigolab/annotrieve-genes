"""CURIE parsing for the annotrieve-genes API (sidecar §4)."""
from __future__ import annotations

import re
import sys
from pathlib import Path

# Allow importing gene_corpus from the sibling package when installed beside api/.
_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from gene_corpus.namespaces.tiers import SEARCHABLE_NAMESPACES, TIER_A, TIER_B  # noqa: E402

# Public prefix → SQL namespace (slash forms are not legal CURIE prefixes).
PREFIX_TO_NAMESPACE: dict[str, str] = {
    "swiss-prot": "uniprot/swiss-prot",
}

# Slash-free form of the namespaces that contain a slash (``imgt/gene-db`` -> ``imgt-gene-db``).
SLUG_TO_NAMESPACE: dict[str, str] = {
    ns.replace("/", "-"): ns
    for ns in sorted(set(TIER_A) | set(TIER_B) | set(PREFIX_TO_NAMESPACE.values()))
    if "/" in ns
}


def namespace_slug(namespace: str) -> str:
    """The namespace as one path segment: no slash."""
    return namespace.replace("/", "-")


# Namespaces whose accession is casefolded at harvest (symbol / alias).
CASEFOLD_NAMESPACES = frozenset({"symbol", "alias"})

_GO_DIGITS_RE = re.compile(r"(?i)^(?:go[:_]?)?(\d{1,7})$")


class CurieError(ValueError):
    """Raised when a CURIE cannot be parsed or the prefix is unknown."""

    def __init__(self, message: str, *, code: str) -> None:
        super().__init__(message)
        self.code = code


def normalize_go_accession(raw: str) -> str | None:
    """Return ``GO:`` + 7 digits, or None if *raw* is not a GO id."""
    text = (raw or "").strip()
    if not text:
        return None
    m = _GO_DIGITS_RE.fullmatch(text)
    if m is None:
        return None
    return f"GO:{m.group(1).zfill(7)}"


def resolve_namespace(prefix: str) -> str | None:
    """
    Map a CURIE prefix to a stored namespace.

    Returns None for an unknown prefix (global searchable allowlist).
    """
    key = prefix.strip().lower()
    if not key:
        return None
    if key in PREFIX_TO_NAMESPACE:
        ns = PREFIX_TO_NAMESPACE[key]
        return ns if ns in SEARCHABLE_NAMESPACES else None
    if key in SEARCHABLE_NAMESPACES:
        return key
    return None


def resolve_namespace_local(prefix: str) -> str | None:
    """
    Map a CURIE / path prefix to a stored namespace for shard-local routes.

    Accepts any non-empty mapped or lowercased prefix (Tier A ∪ Tier B chips),
    not only ``SEARCHABLE_NAMESPACES``. Returns None when empty.
    """
    key = prefix.strip().lower()
    if not key:
        return None
    if key in PREFIX_TO_NAMESPACE:
        return PREFIX_TO_NAMESPACE[key]
    if key in SLUG_TO_NAMESPACE:
        return SLUG_TO_NAMESPACE[key]
    return key


def namespace_kind(namespace: str) -> str:
    """``name`` for the two gene-name types ``/hits`` searches, ``database`` for every other namespace."""
    return "name" if namespace in CASEFOLD_NAMESPACES else "database"


def normalize_accession(namespace: str, accession: str) -> str:
    """Normalize accession the way harvest stored it (sidecar §4)."""
    text = (accession or "").strip()
    if namespace == "go":
        go = normalize_go_accession(text)
        if go is None:
            return text
        return go
    if namespace in CASEFOLD_NAMESPACES:
        return text.casefold()
    # Pfam: harvest/meta keep optional .version; labels are unversioned.
    # Do not strip the version here — stored accessions may be versioned.
    return text


def _parse_curie_parts(raw: str) -> tuple[str, str]:
    """Split ``prefix:accession``; raise CurieError on malformed input."""
    text = (raw or "").strip()
    if ":" not in text:
        raise CurieError("CURIE must contain a colon", code="missing_colon")
    prefix, accession = text.split(":", 1)
    if not prefix.strip():
        raise CurieError("empty CURIE prefix", code="empty_prefix")
    if not accession.strip():
        raise CurieError("empty CURIE accession", code="empty_accession")
    return prefix, accession


def parse_curie_local(raw: str) -> tuple[str, str]:
    """
    Any non-empty prefix maps to a stored namespace.

    Used by annotation-scoped ``curies`` / accessions routes (chip namespaces).
    """
    prefix, accession = _parse_curie_parts(raw)
    namespace = resolve_namespace_local(prefix)
    if namespace is None:
        raise CurieError(
            f"unknown CURIE prefix: {prefix}",
            code="unknown_prefix",
        )
    return namespace, normalize_accession(namespace, accession)