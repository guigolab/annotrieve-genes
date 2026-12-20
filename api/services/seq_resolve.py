"""Resolve one gene for /sequences: GFF slice -> transcript candidates -> chosen transcripts.

Local only (no network). The same result feeds ``/transcripts`` and the export. A per-gene
problem never raises: it is recorded as ``reason`` so the caller can skip the gene (manifest) or
fail the request, as ``on_error`` says. Only conditions that affect every gene (for example the
annotation directory not being configured) raise :class:`SeqError`.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from helpers.annotation_files import (
    AnnotationFiles,
    AnnotationFilesError,
    resolve_annotation_files,
    resolve_seqid_accession,
)
from helpers.gff_slice import TranscriptModel, load_features_from_lines, resolve_transcripts
from helpers.tabix_fetch import FetchError, TabixCache
from helpers.transcript_select import Candidate, Rule, gene_extent, list_candidates, select_transcripts
from helpers.windows import GenomicWindow
from services.seq_genes import Gene, strip_id_prefix
from settings import settings


class SeqError(Exception):
    """A condition that makes the whole request fail (HTTP status + API error code)."""

    def __init__(self, code: str, message: str, *, status: int = 500, retry_after=None,
                 **extra) -> None:
        super().__init__(message)
        self.code = code
        self.status = status
        self.retry_after = retry_after
        self.extra = extra


@dataclass
class Resolved:
    gene: Gene
    reason: str = ""                       # "" = ok, else a skip reason code
    message: str = ""
    rule: str = ""
    n_candidates: int = 0
    candidates: list[Candidate] = field(default_factory=list)
    chosen: list[Candidate] = field(default_factory=list)
    models: dict[str, TranscriptModel] = field(default_factory=dict)
    window: GenomicWindow | None = None

    @property
    def ok(self) -> bool:
        return not self.reason

    def fail(self, reason: str, message: str) -> "Resolved":
        self.reason, self.message = reason, message
        return self


_SKIP_MESSAGES = {
    "no_transcript": "the gene has no transcript with exon/CDS structure",
    "no_cds": "no transcript of the gene has a CDS",
    "filtered_out": "no transcript passed the 'require' filters",
}


class GeneResolver:
    """Caches annotation files and accession lookups across the genes of one request."""

    def __init__(self, action: str, rule: Rule, buffer_bp: int, *,
                 trim_on_evict: bool = True) -> None:
        self.action = action
        self.rule = rule
        self.buffer_bp = buffer_bp
        self.tabix = TabixCache(max_handles=1, trim_on_evict=trim_on_evict)
        self._files: dict[int, AnnotationFiles | AnnotationFilesError] = {}
        self._accessions: dict[tuple[int, str], str | AnnotationFilesError] = {}

    def close(self) -> None:
        """Release the open GFF files. Call when the request is done."""
        self.tabix.close()

    def _annotation_files(self, gene: Gene) -> AnnotationFiles:
        cached = self._files.get(gene.ord)
        if cached is None:
            try:
                cached = resolve_annotation_files(
                    taxid=gene.taxid, assembly_accession=gene.accession, gff_path=gene.gff_path)
            except AnnotationFilesError as exc:
                cached = exc
            self._files[gene.ord] = cached
        if isinstance(cached, AnnotationFilesError):
            raise cached
        return cached

    def _accession(self, files: AnnotationFiles, gene: Gene) -> str:
        key = (gene.ord, gene.seqid)
        cached = self._accessions.get(key)
        if cached is None:
            try:
                cached = resolve_seqid_accession(files, gene.seqid)
            except AnnotationFilesError as exc:
                cached = exc
            self._accessions[key] = cached
        if isinstance(cached, AnnotationFilesError):
            raise cached
        return cached

    def resolve(self, gene: Gene) -> Resolved:
        res = Resolved(gene, rule="pinned" if gene.pinned else self.rule.name)
        genomic = self.action == "genomic"
        if not gene.gene_id and not genomic:
            return res.fail("gene_id_missing", "the locus has no source gene id to look up in the GFF")
        try:
            files = self._annotation_files(gene)
        except AnnotationFilesError as exc:
            if exc.code == "annotations_unavailable":
                raise SeqError("annotations_unavailable", str(exc), status=503) from exc
            return res.fail("gff_unavailable", str(exc))

        limit_mb = float(settings.SEQUENCES_MAX_INDEX_MB)
        if limit_mb > 0 and not genomic:
            try:
                size_mb = files.csi_path.stat().st_size / 1048576
            except OSError:
                size_mb = 0.0
            if size_mb > limit_mb:
                return res.fail("index_too_large", f"the GFF index of this annotation is "
                                f"{size_mb:.0f} MiB (limit {limit_mb:.0f} MiB)")

        span = gene.end - gene.start + 1
        if span > int(settings.SEQUENCES_MAX_GENE_SPAN_BP):
            return res.fail("window_too_large", f"the gene spans {span} bp; genes over "
                            f"{settings.SEQUENCES_MAX_GENE_SPAN_BP} bp are not read")

        if genomic:
            self._whole_gene(res, gene)
            return self._window(res, gene, files)

        try:
            region = (gene.start, gene.end)
            feats = load_features_from_lines(
                self.tabix.fetch(files, seqid=gene.seqid, start=region[0], end=region[1]))
            ext = gene_extent(feats, gene.gene_id)
            if ext and (ext[0] < region[0] or ext[1] > region[1]):
                # A transcript reaches beyond the gene: fetch again so its exons are complete.
                region = (min(region[0], ext[0]), max(region[1], ext[1]))
                feats = load_features_from_lines(
                    self.tabix.fetch(files, seqid=gene.seqid, start=region[0], end=region[1]))
        except FetchError as exc:
            reason = "seqid_not_resolved" if exc.code == "seqid_not_resolved" else "gff_unavailable"
            return res.fail(reason, str(exc))

        cands = list_candidates(feats, gene.gene_id)
        res.candidates, res.n_candidates = cands, len(cands)
        if gene.pinned:
            # A pin may come as the xref accession (``NM_1``) while the GFF feature ID carries
            # the source's prefix (``rna-NM_1``): compare both without it.
            want = strip_id_prefix(gene.pinned)
            match = [c for c in cands
                     if c.transcript_id == gene.pinned or strip_id_prefix(c.transcript_id) == want]
            if not match:
                return res.fail("transcript_not_found",
                                f"transcript {gene.pinned!r} not found in the gene's GFF slice")
            if self.action in ("cds", "protein") and not match[0].coding:
                return res.fail("no_cds", f"transcript {gene.pinned!r} has no CDS")
            res.chosen = match
        else:
            sel = select_transcripts(cands, self.rule, self.action)
            if sel.skipped_reason:
                return res.fail(sel.skipped_reason, _SKIP_MESSAGES.get(sel.skipped_reason, ""))
            res.chosen = sel.chosen

        try:
            res.models = resolve_transcripts(
                feats, source_gene_id=gene.gene_id, transcript_ids=[c.transcript_id for c in res.chosen])
        except KeyError as exc:
            return res.fail("transcript_not_found", f"transcript {exc.args[0]!r} not found")
        return self._window(res, gene, files)

    def _whole_gene(self, res: Resolved, gene: Gene) -> None:
        """``genomic`` is the whole gene, start to end as in /loci, one record per gene: no GFF is read
        and no transcript is chosen. The gene becomes one synthetic transcript with a single exon, so
        the strand, the flank and the cut are done as for any other record."""
        tid = gene.gene_id or gene.locus_ref
        res.rule = "gene"
        res.n_candidates = 1
        cand = Candidate(transcript_id=tid, synthetic=True, spliced_len=gene.end - gene.start + 1,
                         cds_len=0, n_exons=1, span=gene.end - gene.start + 1, biotype="", tags=())
        res.candidates, res.chosen = [cand], [cand]
        safe = tid.replace(";", "_")
        span = (str(gene.start), str(gene.end), ".", gene.strand, ".")

        def line(kind: str, attrs: str) -> str:
            return "\t".join((gene.seqid, "annotrieve", kind, *span, attrs))

        res.models[tid] = TranscriptModel(
            transcript_id=tid, seqid=gene.seqid, start=gene.start, end=gene.end, strand=gene.strand,
            synthetic=True, has_cds=False, has_structure=True,
            lines=[line("mRNA", f"ID={safe}"), line("exon", f"Parent={safe}")])

    def _window(self, res: Resolved, gene: Gene, files: AnnotationFiles) -> Resolved:
        """Check the chosen transcripts and set the NCBI window that covers them (and the flank)."""
        for tid, model in res.models.items():
            if (model.strand or "").strip() not in ("+", "-"):
                return res.fail("transcript_strand_unknown", f"transcript {tid!r} has no usable strand")
            if not model.has_structure:
                return res.fail("no_transcript", f"transcript {tid!r} has no exon/CDS lines")

        try:
            accession = self._accession(files, gene)
        except AnnotationFilesError as exc:
            return res.fail("seqid_not_resolved", str(exc))
        start = max(1, min(m.start for m in res.models.values()) - self.buffer_bp)
        stop = max(m.end for m in res.models.values()) + self.buffer_bp
        if stop - start + 1 > int(settings.SEQUENCES_MAX_WINDOW_BP):
            return res.fail("window_too_large",
                            f"fetch window {stop - start + 1} bp exceeds {settings.SEQUENCES_MAX_WINDOW_BP}")
        # genomic is not run through gffread (which writes the plus strand for -u): a gene on the minus
        # strand is fetched as its reverse complement, which NCBI gives with strand=2.
        minus = self.action == "genomic" and gene.strand == "-"
        res.window = GenomicWindow(accession=accession, start=start, stop=stop, strand=2 if minus else 1)
        return res
