"""TOGA2 GFFs put raw commas inside IDs: transcripts must still find their parts, gffread must
see one ID, and its output must map back to the original transcript id."""
from __future__ import annotations

from helpers.gff_slice import (
    dedupe_gff_lines,
    load_features_from_lines,
    parse_gff_line,
    resolve_transcripts,
    shift_gff_lines,
)
from helpers.gffread_runner import parse_fasta_records
from helpers.source_codes import SOURCES_LEGEND, source_code
from services.presence_hits import parse_sources

TX = "hg38.ENST00000358789.8#KLK10#8935,4698$2"
GENE = "HLgalGal7.ENSGALG00010008216,HLtaeGut5.KLK10"

TOGA_GFF = f"""\
c1\tTOGA2\tCDS\t100\t200\t.\t+\t0\tParent={TX};exon_number=1;
c1\tTOGA2\texon\t100\t200\t.\t+\t.\tParent={TX};exon_number=1;
c1\tTOGA2\tgene\t100\t500\t.\t+\t.\tID={GENE};
c1\tTOGA2\tmRNA\t100\t500\t.\t+\t.\tID={TX};Parent={GENE};
c1\tTOGA2\tCDS\t400\t500\t.\t+\t1\tParent={TX};exon_number=2;
c1\tTOGA2\texon\t400\t500\t.\t+\t.\tParent={TX};exon_number=2;
"""


def test_a_parent_with_commas_that_is_one_id_stays_one_parent():
    feats = load_features_from_lines(TOGA_GFF.splitlines())
    assert {tuple(f.parents) for f in feats if f.type in ("CDS", "exon")} == {(TX,)}
    assert [f.parents for f in feats if f.type == "mRNA"] == [[GENE]]


def test_a_real_parent_list_is_still_split():
    feats = load_features_from_lines([
        "c1\ts\tmRNA\t1\t9\t.\t+\t.\tID=t1",
        "c1\ts\tmRNA\t1\t9\t.\t+\t.\tID=t2",
        "c1\ts\texon\t1\t9\t.\t+\t.\tParent=t1,t2",
    ])
    assert feats[2].parents == ["t1", "t2"]


def test_transcript_structure_and_gffread_lines_escape_the_commas():
    model = resolve_transcripts(load_features_from_lines(TOGA_GFF.splitlines()),
                                source_gene_id=GENE, transcript_ids=[TX])[TX]
    assert model.has_cds and model.has_structure and (model.start, model.end) == (100, 500)
    assert sum("\tCDS\t" in ln for ln in model.lines) == 2
    escaped = TX.replace(",", "%2C")
    for ln in model.lines:
        attrs = ln.split("\t")[8]
        assert "," not in attrs.replace("%2C", ""), ln      # gffread splits on commas
    assert model.lines[0].split("\t")[8].startswith(f"ID={escaped};Parent={GENE.replace(',', '%2C')}")
    # the window steps keep the escaped attributes
    shifted = shift_gff_lines(dedupe_gff_lines(model.lines), new_seqid="w", origin=100)
    assert all("%2C" in ln for ln in shifted)
    assert parse_gff_line(shifted[0]).feature_id == TX     # read back as the original id


def test_gffread_output_with_escaped_ids_maps_back(tmp_path):
    out = tmp_path / "o.fa"
    out.write_text(f">{TX.replace(',', '%2C')} gene=x\nACGT\nAC\n>plain\nGG\n")
    got = parse_fasta_records(out, header_for_id={TX: "KLK10|sp|asm|ann|tx", "plain": "P"})
    assert set(got) == {TX, "plain"}
    assert got[TX][0].startswith(b">KLK10|sp|asm|ann|tx\n") and got[TX][1] == 6


def test_community_registry_is_source_4():
    assert source_code("CommunityRegistry") == 4 and source_code("communityregistry") == 4
    assert SOURCES_LEGEND["4"] == "CommunityRegistry"
    assert parse_sources("CommunityRegistry,RefSeq") == [4, 3]
