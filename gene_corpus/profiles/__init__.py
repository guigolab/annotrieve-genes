"""Corpus profiles: Ensembl, GenBank, RefSeq, and TOGA2 (CommunityRegistry).

``PROFILES`` holds the emitters and ``MODULES`` the module of each profile (keep-maps, skip
types, optional hooks); gating and harvest read both from here.
"""

from gene_corpus.profiles import ensembl, genbank, refseq, toga2
from gene_corpus.profiles.ensembl import EnsemblProfile
from gene_corpus.profiles.genbank import GenBankProfile
from gene_corpus.profiles.refseq import RefSeqProfile
from gene_corpus.profiles.toga2 import Toga2Profile

PROFILES: dict[str, EnsemblProfile | GenBankProfile | RefSeqProfile | Toga2Profile] = {
    "ensembl": EnsemblProfile(),
    "genbank": GenBankProfile(),
    "refseq": RefSeqProfile(),
    "toga2": Toga2Profile(),
}

MODULES = {
    "ensembl": ensembl,
    "genbank": genbank,
    "refseq": refseq,
    "toga2": toga2,
}

__all__ = [
    "EnsemblProfile",
    "GenBankProfile",
    "MODULES",
    "PROFILES",
    "RefSeqProfile",
    "Toga2Profile",
]
