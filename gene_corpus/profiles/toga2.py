"""
TOGA2 corpus profile: the Hiller Lab's ortholog projections in Annotrieve's CommunityRegistry.

A TOGA2 GFF (source column ``TOGA2``) projects genes from one or more reference species
(``hg38``, ``HLgalGal7``, ...) onto the target genome. Three things differ from the
Ensembl / GenBank / RefSeq files:

* **Commas inside IDs.** IDs such as ``hg38.ENST00000358789.8#KLK10#8935,4698$2`` carry raw
  commas (GFF3 wants ``%2C``). A ``Parent`` with a comma is always one whole ID, never a
  list (checked on 12 files, 400k+ values: no exception), so ``ID`` and ``Parent`` are
  single-valued here.
* **No Name attribute.** The symbol is the second ``#`` field of each transcript ID
  (``<ref>.<ref transcript>#<SYMBOL>#<n>``); Ensembl gene ids found there go to the
  ``ensembl`` namespace instead. A gene's display name comes from its own ID
  (``HLtaeGut5.GPA33`` -> ``GPA33``) or, when that is only an accession, from its first
  transcript (``name_from_child``).
* **Gene classes and duplicates.** Gene IDs carry TOGA's class as a prefix: none (intact),
  ``paralog_``, ``retro_``, ``lost_``, ``missing_``. Only intact and paralog genes are
  indexed (``include_gene``): a lost or missing gene is not a gene the species has. One
  real gene is often projected from several references to the same place; ``post_harvest``
  merges genes that share a symbol on the same contig and strand and overlap.

Only CommunityRegistry annotations whose source URL is a TOGA2 release use this profile
(``is_toga2``); any other community project stays skipped until it has its own rules.
"""
from __future__ import annotations

import re
import sqlite3

from gene_corpus.stream.attrs import first_attr
from gene_corpus.stream.symbol_gate import normalize_symbol, symbol_ok

PROFILE_ID = "toga2"
DATABASE = "communityregistry"

SINGLE_VALUED_KEYS: frozenset[str] = frozenset({"ID", "Parent"})
# Exons, CDS and codons carry nothing but Parent / exon_number.
SKIP_TYPES: frozenset[str] = frozenset({"exon", "CDS", "cds", "start_codon", "stop_codon"})
ID_PREFIX_STRIPS: tuple[str, ...] = ()
OMIT_ATTR_KEYS: frozenset[str] = frozenset({"exon_number"})

_STRUCTURAL: frozenset[str] = frozenset({"ID", "Parent"})
KEEP_GENE: frozenset[str] = _STRUCTURAL
KEEP_TRANSCRIPT: frozenset[str] = _STRUCTURAL
KEEP_CDS: frozenset[str] = _STRUCTURAL
GO_ATTR_KEYS: frozenset[str] = frozenset()

CLASS_PREFIX = re.compile(r"^(lost|paralog|retro|missing)_")
INDEXED_CLASSES: frozenset[str] = frozenset({"intact", "paralog"})
_ENSEMBL_GENE = re.compile(r"^ENS[A-Z]*G\d+(\.\d+)?$")
# A gene-ID tail that is an accession, not a symbol (the name then comes from a transcript).
_ACCESSION = re.compile(r"^(ENS[A-Z]*[GT]\d+|[NX][MRP]_\d+|LOC\d+)")


def is_toga2(database: str | None, source_url: str | None) -> bool:
    """A CommunityRegistry annotation from a TOGA2 release (its source URL names TOGA2)."""
    return ((database or "").strip().casefold() == DATABASE
            and "toga2" in (source_url or "").casefold())


def gene_class(gene_id: str) -> str:
    m = CLASS_PREFIX.match(gene_id or "")
    return m.group(1) if m else "intact"


def symbol_from_transcript_id(transcript_id: str) -> str | None:
    """``hg38.ENST00000358789.8#KLK10#8935,4698$2`` -> ``KLK10`` (None without two '#')."""
    parts = (transcript_id or "").split("#")
    if len(parts) < 3:
        return None
    return parts[1].strip() or None


def name_from_gene_id(gene_id: str) -> str | None:
    """
    ``HLtaeGut5.GPA33`` -> ``GPA33``; ``paralog_HLrisTri2.MLIP`` -> ``MLIP``;
    ``HLtaeGut5.MAJIN+_3`` -> ``MAJIN``; ``gene-hg38.ENST..#KLK10#..`` -> ``KLK10``;
    an accession tail (``hg38.ENSG00000186212``, ``HLgalGal7.XM_046900490``) -> None.
    """
    raw = CLASS_PREFIX.sub("", (gene_id or "").strip())
    if raw.startswith("gene-"):
        raw = raw[5:]
    from_tx = symbol_from_transcript_id(raw)
    if from_tx:
        name = from_tx
    else:
        raw = raw.split(",", 1)[0]
        name = raw.split(".", 1)[1] if "." in raw else raw
        name = re.sub(r"\+(_\d+)?$", "", name)
    if not name or _ACCESSION.match(name):
        return None
    return name


class Toga2Profile:
    """TOGA2 GFF attribute -> (namespace, accession, origin) emitter."""

    profile_id: str = PROFILE_ID

    def include_gene(self, attrs: dict[str, list[str]]) -> bool:
        return gene_class(first_attr(attrs, "ID") or "") in INDEXED_CLASSES

    def primary_name(self, attrs: dict[str, list[str]]) -> str | None:
        return name_from_gene_id(first_attr(attrs, "ID") or "")

    def name_from_child(self, feature_type: str, attrs: dict[str, list[str]]) -> str | None:
        if feature_type.casefold() != "mrna":
            return None
        sym = symbol_from_transcript_id(first_attr(attrs, "ID") or "")
        return sym if sym and not _ACCESSION.match(sym) else None

    def biotype(self, attrs: dict[str, list[str]]) -> str | None:
        return "toga_" + gene_class(first_attr(attrs, "ID") or "")

    def parse_feature(
        self, feature_type: str, attrs: dict[str, list[str]]
    ) -> list[tuple[str, str, str]]:
        if feature_type.casefold() != "mrna":
            return []
        fid = first_attr(attrs, "ID") or ""
        sym = symbol_from_transcript_id(fid)
        if not sym:
            return []
        if _ENSEMBL_GENE.match(sym):
            return [("ensembl", sym.split(".", 1)[0], "attr")]
        if symbol_ok(sym, feature_id=fid):
            return [("symbol", normalize_symbol(sym), "attr")]
        return []


def post_harvest(conn: sqlite3.Connection) -> int:
    """
    Merge genes projected to the same place from several references: genes that share a
    symbol on the same contig and strand and whose spans overlap (transitively) become the
    gene with the smallest ``local_id``, spanning all of them and holding all their xrefs.
    Returns how many gene rows were merged away.

    Streams the (seqid, strand, symbol, start)-ordered rows; memory is one union-find over
    the shard's gene ids (tens of thousands of integers). Runs before indexes are built, on
    the unfinished shard.
    """
    parent: dict[int, int] = {}

    def find(x: int) -> int:
        root = x
        while parent.get(root, root) != root:
            root = parent[root]
        while parent.get(x, x) != root:
            parent[x], x = root, parent[x]
        return root

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            lo, hi = (ra, rb) if ra < rb else (rb, ra)
            parent[hi] = lo

    group = None
    group_end = -1
    group_last = -1
    for seqid, strand, sym, start, end, local_id in conn.execute(
        "SELECT g.seqid, g.strand, x.accession, g.start, g.end, g.local_id FROM gene_xref x "
        "JOIN gene g ON g.local_id = x.local_id WHERE x.namespace = 'symbol' "
        "ORDER BY g.seqid, g.strand, x.accession, g.start, g.local_id"
    ):
        key = (seqid, strand, sym)
        if key != group or start > group_end:
            group, group_end, group_last = key, end, local_id
            continue
        union(group_last, local_id)
        group_end = max(group_end, end)
        group_last = local_id

    members: dict[int, list[int]] = {}
    for x in list(parent):
        members.setdefault(find(x), []).append(x)
    merged = 0
    for root, others in members.items():
        others = [o for o in others if o != root]
        if not others:
            continue
        ids = [root, *others]
        marks = ",".join("?" * len(ids))
        lo, hi = conn.execute(f"SELECT MIN(start), MAX(end) FROM gene WHERE local_id IN ({marks})",
                              ids).fetchone()
        conn.execute("UPDATE OR IGNORE gene SET start = ?, end = ? WHERE local_id = ?", (lo, hi, root))
        # Keep the best class: an intact projection wins over a paralog one.
        if conn.execute(f"SELECT 1 FROM gene WHERE local_id IN ({marks}) AND biotype = 'toga_intact'",
                        ids).fetchone():
            conn.execute("UPDATE gene SET biotype = 'toga_intact' WHERE local_id = ?", (root,))
        if conn.execute("SELECT primary_name FROM gene WHERE local_id = ?", (root,)).fetchone()[0] is None:
            conn.execute(
                f"UPDATE gene SET primary_name = (SELECT primary_name FROM gene WHERE local_id IN ({marks}) "
                f"AND primary_name IS NOT NULL ORDER BY local_id LIMIT 1) WHERE local_id = ?", (*ids, root))
        om = ",".join("?" * len(others))
        conn.execute(
            f"INSERT OR IGNORE INTO gene_xref (local_id, namespace, accession, display, origin, via_level) "
            f"SELECT ?, namespace, accession, display, origin, MIN(via_level) FROM gene_xref "
            f"WHERE local_id IN ({om}) GROUP BY namespace, accession", (root, *others))
        conn.execute(f"DELETE FROM gene_xref WHERE local_id IN ({om})", others)
        conn.execute(f"DELETE FROM gene WHERE local_id IN ({om})", others)
        merged += len(others)
    conn.commit()
    return merged
