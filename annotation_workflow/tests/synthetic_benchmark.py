"""A small, realistic benchmark result set (for tests of the collector and the notebook)."""
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import collect_benchmark as cb  # noqa: E402
import compare_models as cm  # noqa: E402

TOOLS = {"miniprot": 0.55, "miniprot_sensitive": 0.7, "metaeuk": 0.5, "augustus": 0.3}      # chance to find a reference marker
REFSETS = ["ascomycota", "alveolata", "chlorophyta"]


def write_busco(folder, tool, complete, total, stats):
    """A BUSCO protein-mode result (``<tool>.busco/run_*/full_table.tsv`` + cost.json) and the proteome statistics of a tool."""
    run = folder / f"{tool}.busco" / "run_eukaryota_odb12"
    run.mkdir(parents=True)
    rows = [f"# Busco id\tStatus\n"] + [f"{k}at2759\t{'Complete' if k < complete - 4 else 'Duplicated' if k < complete else 'Fragmented' if k < complete + 5 else 'Missing'}\n" for k in range(total)]
    (run / "full_table.tsv").write_text("# BUSCO version is: 6.1.0\n" + "".join(rows))
    (folder / f"{tool}.busco" / "cost.json").write_text('{"cpu_s": 60.0, "ok": true}')
    (folder / f"{tool}.proteome.json").write_text(__import__("json").dumps(stats))


def build(root: Path, n_genomes=6, n_markers=40, seed=0):
    rng = np.random.default_rng(seed)
    results = Path(root) / "results"
    genomes = []
    for i in range(n_genomes):
        acc, refset = f"G{i}", REFSETS[i % len(REFSETS)]
        genomes.append({"genome_acc": acc, "group": "p10k", "refset": refset, "genome_path": f"/x/{acc}.fa", "name": f"Species {i}", "taxid": str(i),
                        "genus": "Species", "genome_mb": 10 + 5 * i, "gff_url": "u", "protein_url": "u"})
        folder = results / acc
        folder.mkdir(parents=True)
        (Path(root) / "refs").mkdir(exist_ok=True)
        (Path(root) / "refs" / f"{acc}.faa").write_text("".join(f">r{k}|{k}at2759\nMKV\n" for k in range(200 if refset == "ascomycota" else 100)))
        n = n_markers if i != n_genomes - 1 else 5            # the last genome is too small to judge
        with open(folder / "truth.tsv", "w") as h:
            h.write("og\tprotein\tgene\tstatus\tscore\n" + "".join(f"OG{j}\tP{j}\tg{j}\tsingle\t100\n" for j in range(n)))
        shared = rng.random(n)
        for tool, p in TOOLS.items():
            rows = []
            for j in range(n):
                found = shared[j] < p
                row = {"tool": tool, "og": f"OG{j}", "protein": f"P{j}", "reference_model": f"r{j}", "contig": "c1", "strand": "+", "ref_exons": 5, "ref_cds": 1500,
                       "found": int(found), "pred_model": f"p{j}" if found else "", "shared_fraction": round(float(rng.uniform(0.6, 1)), 3) if found else 0.0}
                if found:
                    ref_i = 4
                    rec = int(rng.binomial(ref_i, 0.8 if tool.startswith("miniprot") else 0.4 if tool == "metaeuk" else 0.3))
                    row.update({"pred_exons": 5, "exons_exact": 3, "exon_sensitivity": 0.6, "exon_precision": 0.6, "ref_internal_exons": 3, "pred_internal_exons": 3,
                                "internal_exons_exact": 2, "ref_introns": ref_i, "ref_introns_recovered": rec, "pred_introns": 4, "pred_introns_correct": rec,
                                "same_intron_count": 1, "identical": int(rec == ref_i), "cds_ratio": 1.0})
                rows.append(row)
            cm.write_tsv(rows, folder / f"{tool}.per_og.tsv", cm.PER_OG_COLUMNS)
            labelled = tool != "augustus"
            judged = int(rng.integers(30, 40)) if labelled else 0
            correct = int(judged * {"miniprot": 0.92, "miniprot_sensitive": 0.85, "metaeuk": 0.75}.get(tool, 0))
            precision = {"labelled_models": judged + 3 if labelled else 0, "gene_judged": judged, "gene_correct": correct,
                         "gene_precision": round(correct / judged, 4) if judged else None, "pred_wrong_gene": judged - correct, "pred_no_reference_gene": 3,
                         "pred_unjudged": 0, "locus_precision": 0.9 if labelled else 0.8}
            summary = cm.summarise(rows, tool, {}, precision, {"truth_tier": "strong", "truth_ogs_single": n + 5, "truth_ogs_used": n})
            q = {"miniprot": 0.8, "miniprot_sensitive": 0.75, "metaeuk": 0.7, "augustus": 0.6}[tool]
            summary.update({"gw_pred_introns": 4000, "gw_intron_precision": q, "gw_junction_recall_in_loci": q - 0.1, "gw_junction_recall_in_loci_3_9": q - 0.3,
                            "gw_junction_recall_in_loci_10_99": q - 0.1, "gw_junction_recall_in_loci_100plus": q, "rna_intron_precision": q, "rna_junction_sensitivity": q - 0.1,
                            "reference_contig_share": 1.0, "ref_gw_intron_precision": 0.9, "ref_gw_junction_recall_in_loci": 0.85, "ref_gw_junction_recall_in_loci_3_9": 0.6,
                            "ref_gw_junction_recall_in_loci_10_99": 0.85, "ref_gw_junction_recall_in_loci_100plus": 0.97})
            cm.write_tsv([summary], folder / f"{tool}.summary.tsv", list(summary))
            seconds = (10 + 5 * i) * (1 if tool == "metaeuk" else 3 if tool == "augustus" else 0.5)
            (folder / f"{tool}.time.tsv").write_text("s\th:m:s\tmax_rss\tmax_vms\tmax_uss\tmax_pss\tio_in\tio_out\tmean_load\tcpu_time\n"
                                                      f"{seconds:.1f}\t0:00:10\t{2000 + 300 * i}\t0\t0\t0\t0\t0\t0\t{seconds * (1 if tool == 'augustus' else 4):.1f}\n")
            complete = {"miniprot": 100, "miniprot_sensitive": 105, "metaeuk": 90, "augustus": 80}[tool] - (i % 3) * 5
            write_busco(folder, tool, complete, 129, {"written": 400 if tool != "augustus" else 12000, "internal_stop": 3})
        write_busco(folder, "published", 120 - (i % 3) * 3, 129, {"written": 9000})
    genomes_path = Path(root) / "genomes.tsv"
    with open(genomes_path, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(genomes[0]), delimiter="\t")
        w.writeheader(); w.writerows(genomes)
    summary, per_og, runtime = cb.collect(cb.read_rows(genomes_path), results)
    cb.write(summary, Path(root) / "summary.tsv", []); cb.write(per_og, Path(root) / "per_og.tsv", []); cb.write(runtime, Path(root) / "runtime.tsv", [])
    cb.write(cb.collect_busco(cb.read_rows(genomes_path), results, sorted(TOOLS)), Path(root) / "busco_proteins.tsv", [])
    return Path(root)
