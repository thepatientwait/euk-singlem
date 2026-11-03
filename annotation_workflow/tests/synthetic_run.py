"""Build a small, realistic-looking finished annotation run (for tests of the report, the notebook and the benchmark)."""
import csv
import gzip
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import select_markers as sm  # noqa: E402

GROUPS = {"fungi": ("ascomycota", 40), "algae": ("chlorophyta", 15), "p10k": ("alveolata", 20), "tsa": ("other", 10)}


def build(root: Path, seed=0, n_markers=120, n_busco=30, target=20):
    """Returns the annotation folder. Genomes of a refset carry most of that refset's markers; a few are poor."""
    rng = np.random.default_rng(seed)
    ann = Path(root) / "outputs" / "annotation"
    for sub in ("qc", "selection", "export", "markers"):
        (ann / sub).mkdir(parents=True, exist_ok=True)
    genomes, stats = [], []
    odb_markers = {r: [f"{i}at{r[:3]}" for i in range(n_markers)] for r in {v[0] for v in GROUPS.values()}}
    busco_markers = [f"{i}at2759" for i in range(n_busco)]
    pres_o, pres_b = [], []
    for group, (refset, n) in GROUPS.items():
        for i in range(n):
            acc = f"{group}{i}"
            quality = 0.2 if i % 9 == 0 else 0.9          # a few poorly assembled genomes
            row = {"group": group, "genome_acc": acc, "genome_path": f"/x/{acc}.fa", "phylum": refset.title(), "tax_status": "complete", "refset": refset}
            genomes.append(row)
            o_found = [m for m in odb_markers[refset] if rng.random() < quality]
            b_found = [m for m in busco_markers if rng.random() < quality * 0.95]
            has_busco = rng.random() > 0.05
            pres_o += [(acc, m) for m in o_found]
            pres_b += [(acc, m) for m in b_found] if has_busco else []
            frag_o = int(0.05 * n_markers)
            stats.append([group, acc, row["phylum"], refset, "complete",
                          n_busco if has_busco else "", len(b_found) if has_busco else "", 1 if has_busco else "", 2 if has_busco else "", n_busco - len(b_found) - 3 if has_busco else "",
                          n_markers, len(o_found), 2, frag_o, n_markers - len(o_found) - 2 - frag_o])
    with open(ann / "genomes.tsv", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(genomes[0]), delimiter="\t")
        w.writeheader(); w.writerows(genomes)
    with open(ann / "qc" / "genome_stats.tsv", "w", newline="") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["group", "genome_acc", "phylum", "refset", "tax_status", "busco_n", "busco_complete", "busco_duplicated", "busco_fragmented",
                    "busco_missing", "orthodb_n", "orthodb_complete", "orthodb_duplicated", "orthodb_fragmented", "orthodb_missing"])
        w.writerows(stats)
    for kind, pairs in (("orthodb", pres_o), ("busco", pres_b)):
        with gzip.open(ann / "qc" / f"presence_{kind}.tsv.gz", "wt") as h:
            h.write("genome_acc\tmarker\n")
            h.writelines(f"{a}\t{m}\n" for a, m in pairs)
    for kind, pairs, universe in (("orthodb", pres_o, odb_markers), ("busco", pres_b, None)):
        found = {}
        for a, m in pairs:
            found[m] = found.get(m, 0) + 1
        refset_n = {}
        for g in genomes:
            refset_n[g["refset"]] = refset_n.get(g["refset"], 0) + 1
        with open(ann / "qc" / f"marker_stats_{kind}.tsv", "w") as h:
            h.write("marker\tsearched\tcomplete\tduplicated\tfragmented\tmissing\n")
            names = [(m, refset_n[r]) for r, ms in universe.items() for m in ms] if universe else [(m, len(genomes)) for m in busco_markers]
            for m, n in names:
                h.write(f"{m}\t{n}\t{found.get(m, 0)}\t0\t0\t{max(n - found.get(m, 0), 0)}\n")
    with open(ann / "qc" / "clades.tsv", "w") as h:
        h.write("genome_acc\tclade\n")
        h.writelines(f"{g['genome_acc']}\t{g['refset']}\n" for g in genomes)
    ids = [g["genome_acc"] for g in genomes]
    for kind, tgt in (("orthodb", target), ("busco", min(target, 10))):
        presence = sm.Presence.read(ann / "qc" / f"presence_{kind}.tsv.gz", ids)
        cl, names = sm.read_clades(ann / "qc" / "clades.tsv", presence.genomes)
        sm.write_rows(sm.greedy_select(presence, tgt, 200, cl, names, 0.5), ann / "selection" / f"{kind}_order.tsv")
    (ann / "export" / "orthodb_markers.txt").write_text("\n".join(m for m in list(odb_markers.values())[0][:50]) + "\n")
    (ann / "export" / "busco_markers.txt").write_text("\n".join(busco_markers) + "\n")
    return ann
