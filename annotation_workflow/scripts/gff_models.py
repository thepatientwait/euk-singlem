#!/usr/bin/env python3
"""Gene models (exon structure of the coding sequence) from the GFF3 of different annotators.

    models = read_models(path)          # {model id: Model}
    best = longest_per_gene(models)     # one model per gene: the one with the longest CDS

A ``Model`` is one transcript: contig, strand, the CDS exons ``[(start, end), ...]`` (1-based, inclusive, sorted by position),
the id of its gene and, when the file gives them, the ids of its protein (``protein_id``).

The annotators write the same thing in different shapes, all handled here:

* NCBI / RefSeq / GenBank: ``gene > mRNA > exon`` and ``CDS`` whose ``Parent`` is the mRNA, the protein in ``protein_id=`` or in
  the CDS id (``ID=cds-<protein accession>``);
* miniprot: ``mRNA`` + ``CDS`` (``Parent`` = the mRNA), the query protein in ``Target=`` (kept as ``Model.label``);
* MetaEuk: ``gene > mRNA > exon > CDS`` (the CDS's ``Parent`` is the *exon*; features are named by ``TCS_ID``, not ``ID``; the query
  protein is ``Target_ID``, kept as ``Model.label``);
* Augustus (``--gff3=on``): ``gene > transcript > CDS`` (+ intron/start/stop lines that are ignored).

A CDS is attached to the nearest ancestor that is a transcript (``mRNA``, ``transcript``, ...). Features without a usable ancestor
form a model of their own, keyed by their Parent.
"""
import gzip
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Tuple

TRANSCRIPT_TYPES = {"mRNA", "transcript", "mrna", "protein_coding_transcript"}
IGNORED_TYPES = {"gene", "exon", "intron", "start_codon", "stop_codon", "five_prime_UTR", "three_prime_UTR", "UTR", "region", "tRNA", "rRNA",
                 "ncRNA", "lnc_RNA", "snoRNA", "snRNA", "pseudogene", "repeat_region", "misc_RNA", "tmRNA", "SRP_RNA", "RNase_P_RNA", "Y_RNA"}


@dataclass
class Model:
    id: str
    contig: str
    strand: str
    gene: str = ""
    exons: List[Tuple[int, int]] = field(default_factory=list)
    proteins: List[str] = field(default_factory=list)
    label: str = ""          # the reference protein a homology-based tool placed (miniprot ``Target``, MetaEuk ``Target_ID``); "" for ab initio

    @property
    def og(self) -> str:
        """Marker OG of the label: ``<gene>|<og>`` (reference protein) or ``<og>_<suffix>`` (as written by orthodb_place); "" without label."""
        if "|" in self.label:
            return self.label.rpartition("|")[2]
        return self.label.rsplit("_", 1)[0] if self.label else ""

    @property
    def cds_length(self) -> int:
        return sum(e - s + 1 for s, e in self.exons)

    @property
    def start(self) -> int:
        return min(s for s, _ in self.exons)

    @property
    def end(self) -> int:
        return max(e for _, e in self.exons)

    def introns(self) -> List[Tuple[int, int]]:
        """Introns between consecutive CDS exons (1-based inclusive), sorted by position."""
        ex = sorted(self.exons)
        return [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1) if ex[i + 1][0] - ex[i][1] > 1]


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")


def _attrs(text):
    out = {}
    for kv in text.strip().rstrip(";").split(";"):
        if "=" in kv:
            key, value = kv.split("=", 1)
            out[key.strip()] = value.strip()
    return out


def read_models(path) -> Dict[str, Model]:
    """All transcripts that have CDS exons in a GFF3 file (plain or .gz)."""
    parent_of, ftype, transcripts, cds = {}, {}, {}, []
    with _open(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            feature = f[2]
            a = _attrs(f[8])
            fid, parent = a.get("ID") or a.get("TCS_ID"), a.get("Parent")        # MetaEuk names features by TCS_ID
            if fid:
                ftype[fid] = feature
                if parent:
                    parent_of[fid] = parent.split(",")[0]
            if feature in TRANSCRIPT_TYPES and fid:
                target = a.get("Target", "").split()
                transcripts[fid] = Model(fid, f[0], f[6], gene=(parent or "").split(",")[0] or fid,
                                         label=target[0] if target else a.get("Target_ID", ""))
            elif feature == "CDS" and parent:
                protein = a.get("protein_id", "")
                if not protein and fid and fid.startswith("cds-"):      # GenBank/RefSeq style: ID=cds-<protein accession>
                    protein = fid[4:]
                cds.append((parent.split(",")[0], f[0], f[6], int(f[3]), int(f[4]), protein))
    for parent, contig, strand, start, end, protein in cds:
        owner, hops = parent, 0
        while owner in ftype and ftype[owner] not in TRANSCRIPT_TYPES and owner in parent_of and hops < 6:
            owner, hops = parent_of[owner], hops + 1
        model = transcripts.get(owner)
        if model is None:
            model = transcripts[owner] = Model(owner, contig, strand, gene=owner)
        model.exons.append((start, end))
        if protein and protein not in model.proteins:
            model.proteins.append(protein)
    result = {}
    for key, model in transcripts.items():
        if model.exons:
            model.exons = sorted(set(model.exons))
            result[key] = model
    return result


def longest_per_gene(models: Dict[str, Model]) -> Dict[str, Model]:
    """One model per gene (``Model.gene``): the longest CDS; ties go to the smaller id. Returns ``{gene: model}``."""
    best: Dict[str, Model] = {}
    for key in sorted(models):
        m = models[key]
        if m.gene not in best or m.cds_length > best[m.gene].cds_length:
            best[m.gene] = m
    return best


def index_by_contig(models) -> Dict[str, List[Model]]:
    """``{contig: [models sorted by start]}`` for overlap searches."""
    out = defaultdict(list)
    for m in models:
        out[m.contig].append(m)
    for ms in out.values():
        ms.sort(key=lambda m: (m.start, m.end))
    return dict(out)
