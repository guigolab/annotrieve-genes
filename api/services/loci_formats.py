"""Streaming writers for /loci: tsv, ndjson (each ends with a completeness trailer)."""
from __future__ import annotations

import json
import time
from collections.abc import Iterable, Iterator

from services.presence_hits import SOURCE_LABELS
from services.presence_loci import LociQuery

TSV_COLUMNS = [
    "annotation_id", "organism_name", "assembly_accession", "source", "symbol", "terms",
    "matched_names", "matched_via", "seqid", "start", "end", "strand", "feature_type",
    "biotype", "locus_ref", "gene_id", "gff_url",
]
_BATCH = 500


def _cell(v) -> str:
    if v is None:
        return ""
    return str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")


CAVEAT = ("Name match, not orthology: gene symbols and aliases written in GFF files. "
          "Not found never means absent.")


def _provenance(q: LociQuery, fmt: str) -> list[str]:
    return [
        f"#format={fmt} data_version={q.data_version} generated={time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}",
        f"#query names={_cell(','.join(t['input'] for t in q.terms))} alias={q.mode} "
        f"include_taxids={','.join(map(str, q.include))} exclude_taxids={','.join(map(str, q.exclude))} "
        f"case_sensitive={str(q.case_sensitive).lower()} flank_bp={q.flank_bp} "
        f"sources={','.join(SOURCE_LABELS[c] for c in q.sources) or 'all'} annotation_ids="
        f"{len(q.annotation_ids) if q.annotation_ids else 'all'}",
        f"#note {CAVEAT}",
    ]


def _header_json(q: LociQuery) -> str:
    """First line of the ndjson export: what the tsv header says, as one object."""
    return json.dumps({"header": {
        "format": "ndjson", "data_version": q.data_version,
        "generated": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "query": {"names": [t["input"] for t in q.terms], "alias": q.mode,
                  "include_taxids": q.include, "exclude_taxids": q.exclude,
                  "case_sensitive": q.case_sensitive, "flank_bp": q.flank_bp,
                  "sources": [SOURCE_LABELS[c] for c in q.sources] or "all",
                  "annotation_ids": len(q.annotation_ids) if q.annotation_ids else "all"},
        "note": CAVEAT}}, ensure_ascii=False) + "\n"


def _limited(rows: Iterable[dict], limit: int, state: dict) -> Iterator[dict]:
    for row in rows:
        if state["rows"] >= limit:
            state["truncated"] = True
            return
        state["rows"] += 1
        yield row


def _trailer(state: dict) -> str:
    return f"#end rows={state['rows']} complete={str(not state['truncated']).lower()}\n"


def _tsv_row(r: dict) -> str:
    vals = dict(r)
    vals["terms"] = ",".join(map(str, r["terms"]))
    vals["matched_names"] = ",".join(r["matched_names"])
    return "\t".join(_cell(vals.get(c)) for c in TSV_COLUMNS) + "\n"


def _guard(inner: Iterator[str]) -> Iterator[str]:
    """Report a mid-stream failure in-band (the HTTP status is already sent)."""
    try:
        yield from inner
    except Exception as exc:  # noqa: BLE001
        yield f"#error {type(exc).__name__}: {_cell(exc)}\n"


def stream_tsv(q: LociQuery, rows: Iterable[dict], limit: int) -> Iterator[str]:
    return _guard(_stream_tsv(q, rows, limit))


def _stream_tsv(q: LociQuery, rows: Iterable[dict], limit: int) -> Iterator[str]:
    state = {"rows": 0, "truncated": False}
    yield "".join(line + "\n" for line in _provenance(q, "tsv"))
    yield "\t".join(TSV_COLUMNS) + "\n"
    buf: list[str] = []
    for r in _limited(rows, limit, state):
        buf.append(_tsv_row(r))
        if len(buf) >= _BATCH:
            yield "".join(buf)
            buf.clear()
    if buf:
        yield "".join(buf)
    yield _trailer(state)


def stream_ndjson(q: LociQuery, rows: Iterable[dict], limit: int) -> Iterator[str]:
    state = {"rows": 0, "truncated": False}
    buf: list[str] = [_header_json(q)]
    try:
        for r in _limited(rows, limit, state):
            buf.append(json.dumps(r, ensure_ascii=False) + "\n")
            if len(buf) >= _BATCH:
                yield "".join(buf)
                buf.clear()
        if buf:
            yield "".join(buf)
        yield json.dumps({"end": {"rows": state["rows"], "complete": not state["truncated"]}}) + "\n"
    except Exception as exc:  # report the failure in-band; the HTTP status is already sent
        yield "".join(buf)
        yield json.dumps({"error": {"type": type(exc).__name__, "message": str(exc)}}) + "\n"
