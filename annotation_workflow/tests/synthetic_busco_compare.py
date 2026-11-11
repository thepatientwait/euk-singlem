"""Synthetic BUSCO results for the predictor head-to-head tests (no BUSCO needed).

``build(root)`` writes a panel and, for every genome and predictor, the files a condensed BUSCO run has (``full_table.tsv``, ``proteins.faa.gz``, ``cost.json``), plus
published-proteome results (``ceiling/``) for some genomes and a ``phase2_genomes.tsv``. Predictor quality is fixed per predictor, so the tests know what to expect:
``augustus`` finds the most markers, ``metaeuk`` the fewest, and ``metaeuk`` has no Duplicated calls.
"""
import csv
import gzip
import json
import random
from pathlib import Path

PREDICTORS = ["miniprot", "metaeuk", "augustus"]
GROUPS = [("Metazoa", "Chordata"), ("Fungi", "Ascomycota"), ("Viridiplantae", "Streptophyta"), ("Other eukaryotes", "Ciliophora")]
SKILL = {"miniprot": 0.70, "metaeuk": 0.55, "augustus": 0.85}
N_MARKERS = 40
AMINO = "ACDEFGHIKLMNPQRSTVWY"
LINEAGE = "eukaryota_odb12"
PANEL_COLUMNS = ["stratum", "genome_acc", "group", "genome_path", "phylum", "class", "order", "family", "genus", "species", "tax_status", "major_group", "clade", "genome_mb", "contig_n50", "source"]


def protein(rng, n=120):
    return "".join(rng.choice(AMINO) for _ in range(n))


def mutate(rng, seq, rate):
    return "".join(rng.choice(AMINO) if rng.random() < rate else c for c in seq)


def write_run(run_dir, rows, proteins):
    run_dir.mkdir(parents=True, exist_ok=True)
    with open(run_dir / "full_table.tsv", "w") as handle:
        handle.write("# BUSCO version is: 6.1.0 \n# The lineage dataset is: eukaryota_odb12 (Creation date: 2025-07-01, number of genomes: 456, number of BUSCOs: 40)\n")
        handle.write("# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tOrthoDB url\tDescription\n")
        for r in rows:
            handle.write("\t".join(map(str, r)) + "\n")
    with gzip.open(run_dir / "proteins.faa.gz", "wt") as handle:
        for header, seq in proteins:
            handle.write(f">{header}\n{seq}\n")


def build(root, per_group=8, n_bin_chicken=4, seed=1, ceiling_every=2):
    """Write everything under ``root``; returns ``{"panel": path, "runs": path, "ceiling": path, "phase2": path, "acc": [...]}``."""
    rng = random.Random(seed)
    root = Path(root)
    panel, accs = [], []
    for gi, (major, phylum) in enumerate(GROUPS):
        for i in range(per_group):
            acc = f"G{gi}{i:02d}"
            mb = round(20 + 400 * rng.random() * (gi + 1) / 2, 2)
            panel.append({"stratum": "reference", "genome_acc": acc, "group": "ncbi", "genome_path": f"/nonexistent/{acc}.fasta.gz", "phylum": phylum, "class": "", "order": "",
                          "family": f"F{gi}{i:02d}", "genus": "", "species": "", "tax_status": "complete", "major_group": major, "clade": phylum if per_group >= 3 else "other", "genome_mb": mb,
                          "contig_n50": 100000, "source": "ncbi"})
    for i in range(n_bin_chicken):
        acc = f"bc_{i}"
        panel.append({"stratum": "bin_chicken", "genome_acc": acc, "group": "external", "genome_path": f"/nonexistent/{acc}.fasta", "phylum": "", "class": "", "order": "", "family": "",
                      "genus": "", "species": "", "tax_status": "", "major_group": "Other eukaryotes", "clade": "other eukaryotes", "genome_mb": round(3 + 8 * i, 2), "contig_n50": 0, "source": "external"})
    (root / "panel").mkdir(parents=True, exist_ok=True)
    with open(root / "panel" / "panel.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PANEL_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(panel)
    runs, ceiling = root / "runs", root / "ceiling" / "runs"
    for gi, g in enumerate(panel):
        acc = g["genome_acc"]
        accs.append(acc)
        quality = 0.35 + 0.65 * rng.random()
        truth = {m: protein(rng) for m in range(N_MARKERS)}
        ceil_status = {}
        for p in PREDICTORS:
            rows, prots = [], []
            for m in range(N_MARKERS):
                gene = f"{m + 1}at2759"
                if rng.random() < quality * SKILL[p]:
                    dup = p != "metaeuk" and rng.random() < 0.06
                    shift = 0 if rng.random() < 0.9 else 500000
                    start = m * 10000 + rng.randint(0, 50) + shift
                    seq = mutate(rng, truth[m], 0.05 if rng.random() < 0.9 else 0.9)
                    status = "Duplicated" if dup else "Complete"
                    for copy in range(2 if dup else 1):
                        rows.append([gene, status, "c1", start + copy * 100000, start + 360 + copy * 100000, "+", round(100 + rng.random() * 100, 1), 120, "url", "desc"])
                        prots.append((f"{gene}_{copy}:abc|c1:{start + copy * 100000}-{start + 360 + copy * 100000}|+", seq))
                elif rng.random() < 0.3:
                    rows.append([gene, "Fragmented", "c1", m * 10000, m * 10000 + 100, "+", 50.0, 40, "url", "desc"])
                else:
                    rows.append([gene, "Missing"])
            base = runs / p / acc
            write_run(base / f"run_{LINEAGE}", rows, prots)
            mb = g["genome_mb"]
            cpu = {"miniprot": 400 + 3 * mb, "metaeuk": 200 + 6 * mb, "augustus": 300 + 40 * mb}[p] * (0.9 + 0.2 * rng.random())
            (base / "cost.json").write_text(json.dumps({"acc": acc, "predictor": p, "mode": "genome", "lineage": LINEAGE, "busco_version": "6.1.0", "threads": 4, "augustus_species": "", "augustus_long": False,
                                                        "input_mb": mb, "wall_s": round(cpu / 3, 1), "cpu_s": round(cpu, 1), "max_process_rss_mb": 800.0, "peak_tree_rss_mb": 1000.0 + 5 * mb,
                                                        "exit_status": 0, "ok": True, "finished": "2026-11-10T00:00:00", "files_kept": 9}))
            ceil_status[p] = None
        if g["stratum"] == "reference" and gi % ceiling_every == 0:
            rows, prots = [], []
            for m in range(N_MARKERS):
                gene = f"{m + 1}at2759"
                if rng.random() < 0.9:
                    rows.append([gene, "Complete", "", "", "", "", 200.0, 120, "url", "desc"])
                    prots.append((f"{gene}_0:proteome|NP_{m}.1", truth[m]))
                else:
                    rows.append([gene, "Missing"])
            write_run(ceiling / acc / f"run_{LINEAGE}", rows, prots)
    phase2 = root / "phase2_genomes.tsv"
    with open(phase2, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["genome_acc", "group", "phylum", "genome_mb", "done"])
        for i in range(60):
            writer.writerow([f"P{i}", "ncbi", "Chordata" if i % 3 == 0 else "Ascomycota", round(30 + 20 * i, 1), 0])
        writer.writerow(["DONE1", "ncbi", "Ascomycota", 100.0, 1])
    return {"panel": root / "panel" / "panel.tsv", "runs": runs, "ceiling": ceiling, "phase2": phase2, "acc": accs}
