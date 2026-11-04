"""Build notebooks/genome_database.ipynb (the template is generated; edit this file, then run it with the
`notebook` pixi env: .pixi/envs/notebook/bin/python notebooks/build_genome_database.py)."""
from pathlib import Path
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell

cells = []
def md(t): cells.append(new_markdown_cell(t.strip("\n")))
def code(t): cells.append(new_code_cell(t.strip("\n")))

md("""
# The genome database: what is in it?

The metapackage is built from the eukaryotic genomes the workflow downloads (NCBI, the P10K protist collection and the JGI
MycoCosm / PhycoCosm portals). This notebook describes that collection *before* any quality filtering:

1. **Composition** - how many genomes, from which source, with which taxonomy status?
2. **Clades** - how many genomes does each major group, phylum, class, order, family and genus contribute?
3. **Assembly size** - how large are the genomes, per clade?
4. **Redundancy** - how deeply is each genus and species sampled?
5. **Taxonomy completeness** - how many genomes have a name at each rank?
6. **Contiguity** - how fragmented are the assemblies?

**What counts as a genome.** Every row of the unified download manifest except the NCBI TSA *transcriptomes* (they are
transcripts, have no genome size and are not downloaded yet). Clades come from `taxonomy_mapping.tsv` (NCBI lineages, see
`fetch_ncbi_taxonomy`). A genome with no phylum in NCBI (many protists) is listed under `(no phylum) <class>` or, without a class
either, `(no phylum, no class)`.

**Major groups.** The taxonomy table has no kingdom column, so every phylum is assigned by hand to *Metazoa*, *Fungi*,
*Viridiplantae* or *Other eukaryotes* (protists, algae outside the green lineage, and genomes without a phylum). Phyla that are not
in the table are listed below so none is silently misplaced.

**Assembly size** comes from metadata, not from reading the FASTA files: NCBI Datasets (`total_sequence_length`) for NCBI and P10K
genomes, the JGI portal tables for fungi and algae (`genome_assembly_stats` rule). It is the total length of all sequences in the
assembly, gaps included. It is **not** the genome size of the organism: partial, haploid-collapsed or contaminated assemblies differ.
""")

code(r"""
%matplotlib inline
import json, os
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import polars as pl

DEFAULTS = {
    "taxonomy": "outputs/metadata/taxonomy/taxonomy_mapping.tsv",
    "manifest": "outputs/metadata/manifests/unified_download_manifest.tsv",
    "genome_manifest": "outputs/metadata/manifests/genomes_to_process.paths",
    "stats": "outputs/metadata/reports/genome_assembly_stats.tsv",
    "out_dir": "notebooks/rendered/genome_database_tables",
}
PARAMS = {**DEFAULTS, **(json.load(open(os.environ["NB_PARAMS"])) if "NB_PARAMS" in os.environ else {})}
OUT_DIR = Path(PARAMS["out_dir"])
OUT_DIR.mkdir(parents=True, exist_ok=True)
RANKS = ["phylum", "class", "order", "family", "genus", "species"]
PLURAL = {"phylum": "phyla", "class": "classes", "order": "orders", "family": "families", "genus": "genera", "species": "species"}
MIN_GENOMES_PER_CLADE = 20     # clades with fewer genomes are not drawn in the size figures (the tables list them all)
TOP_CLADES = 30                # clades shown in the genome-count figures
plt.rcParams.update({"figure.dpi": 100, "axes.spines.top": False, "axes.spines.right": False})

# a major group has the same colour in every figure; sources are greys so they are never mistaken for a major group
MAJOR_GROUP_COLORS = {"Metazoa": "tab:blue", "Fungi": "tab:orange", "Viridiplantae": "tab:green", "Other eukaryotes": "tab:purple"}
SOURCE_COLORS = {"ncbi": "#222222", "p10k": "#666666", "fungi": "#999999", "algae": "#c4c4c4"}
SOURCE_LABELS = {"ncbi": "NCBI", "p10k": "P10K protists", "fungi": "JGI fungi", "algae": "JGI algae"}
STATUS_COLORS = {"complete": "#1a9850", "partial": "#fdae61", "unresolved": "#d73027"}

METAZOA = {"Arthropoda", "Chordata", "Mollusca", "Cnidaria", "Nematoda", "Annelida", "Echinodermata", "Platyhelminthes", "Porifera",
           "Rotifera", "Nemertea", "Bryozoa", "Ctenophora", "Tardigrada", "Xenacoelomorpha", "Nematomorpha", "Hemichordata",
           "Acanthocephala", "Phoronida", "Brachiopoda", "Chaetognatha", "Priapulida", "Onychophora", "Dicyemida", "Gastrotricha",
           "Orthonectida", "Placozoa"}
FUNGI = {"Ascomycota", "Basidiomycota", "Mucoromycota", "Kickxellomycota", "Microsporidia", "Glomeromycota", "Mortierellomycota",
         "Chytridiomycota", "Basidiobolomycota", "Neocallimastigomycota", "Entomophthoromycota", "Blastocladiomycota", "Zoopagomycota",
         "Rozellomycota", "Monoblepharomycota", "Aphelidiomycota", "Sanchytriomycota", "Olpidiomycota", "Calcarisporiellomycota"}
VIRIDIPLANTAE = {"Streptophyta", "Chlorophyta", "Prasinodermophyta"}


def major_group(phylum):
    '''Metazoa / Fungi / Viridiplantae / Other eukaryotes for a phylum name (None = no phylum).'''
    if phylum in METAZOA:
        return "Metazoa"
    if phylum in FUNGI:
        return "Fungi"
    if phylum in VIRIDIPLANTAE:
        return "Viridiplantae"
    return "Other eukaryotes"


def show_all(df, rows=60):
    '''Print a polars DataFrame without truncating it.

    Parameters
    ----------
    df : pl.DataFrame
        The table to print.
    rows : int, optional
        Maximum number of rows to print.
    '''
    with pl.Config(tbl_rows=rows, tbl_cols=30, fmt_str_lengths=60, tbl_width_chars=220):
        print(df)


def save_fig(name):
    '''Save the current figure as a PNG next to the tables, then show it.'''
    if plt.gcf().get_layout_engine() is None:
        plt.tight_layout()
    plt.savefig(OUT_DIR / f"{name}.png", dpi=150)
    plt.show()


def save_table(df, name):
    '''Write a table as TSV next to the figures.'''
    df.write_csv(OUT_DIR / f"{name}.tsv", separator="\t")


def thousands(ax, axis="x"):
    '''Show plain numbers with thousands separators on an axis.'''
    formatter = matplotlib.ticker.FuncFormatter(lambda value, _: f"{value:,.0f}")
    (ax.xaxis if axis == "x" else ax.yaxis).set_major_formatter(formatter)
""")

md("""
## Load the genome table

One row per genome: its taxonomy, download source and assembly statistics. `in_manifest` marks genomes whose FASTA is in
`genomes_to_process.paths`, i.e. genomes that were downloaded and are available to the BUSCO step.
""")

code(r"""
RANK_COLUMNS = RANKS
taxonomy = (pl.read_csv(PARAMS["taxonomy"], separator="\t", infer_schema_length=0)
            .with_columns([pl.when(pl.col(c).str.strip_chars() == "").then(None).otherwise(pl.col(c)).alias(c) for c in RANK_COLUMNS]))
manifest = pl.read_csv(PARAMS["manifest"], separator="\t", infer_schema_length=0).select("genome_acc", "group", "download_source")
stats = pl.read_csv(PARAMS["stats"], separator="\t", infer_schema_length=10000,
                    schema_overrides={"genome_acc": pl.Utf8, "group": pl.Utf8})
present = {Path(line.strip()).name.removesuffix(".gz").removesuffix(".fasta") for line in open(PARAMS["genome_manifest"]) if line.strip()}

all_rows = manifest.join(taxonomy, left_on="genome_acc", right_on="acc", how="left")
n_tsa = all_rows.filter(pl.col("group") == "tsa").height
genomes = (all_rows.filter(pl.col("group") != "tsa")
           .join(stats.drop("group"), on="genome_acc", how="left")
           .with_columns(
               pl.col("tax_status").fill_null("unresolved"),
               pl.col("genome_acc").is_in(list(present)).alias("in_manifest"),
               pl.col("phylum").map_elements(major_group, return_dtype=pl.Utf8, skip_nulls=False).alias("major_group"),
               pl.when(pl.col("phylum").is_not_null()).then(pl.col("phylum"))
                 .when(pl.col("class").is_not_null()).then(pl.lit("(no phylum) ") + pl.col("class"))
                 .otherwise(pl.lit("(no phylum, no class)")).alias("clade"),
               (pl.col("size_bp") / 1e6).alias("size_mb"))
           .with_columns(pl.col("tax_status").cast(pl.Utf8)))
assert genomes["genome_acc"].n_unique() == genomes.height, "duplicate genome accessions"
print(f"{genomes.height:,} genomes in the database ({n_tsa} TSA transcriptomes in the manifest are left out)")
print(f"{genomes.filter(pl.col('in_manifest')).height:,} are in the downloaded-genome manifest")
print(f"{genomes.filter(pl.col('size_bp').is_not_null()).height:,} have an assembly size")
unmapped = (genomes.filter(pl.col("phylum").is_not_null())
            .filter(pl.col("major_group") == "Other eukaryotes").group_by("phylum").len().sort("len", descending=True))
print(f"{unmapped.height} named phyla fall into 'Other eukaryotes' (check that none of them is a metazoan, fungus or green plant):")
print(", ".join(f"{p} ({n})" for p, n in unmapped.iter_rows()))
""")

md("""
## 1. Composition: sources and taxonomy status

**Question.** How many genomes does each source contribute, and how many of them could be named?

`tax_status` is the outcome of the taxonomy resolution: **complete** = a full lineage down to genus or species,
**partial** = some ranks missing, **unresolved** = no usable lineage (P10K genomes whose taxon could not be resolved; they are
excluded from the metapackage and only go to the tree). Sizes are on a log scale in later figures; counts here are plain.
""")

code(r"""
by_source = (genomes.group_by("group")
             .agg(pl.len().alias("genomes"),
                  (pl.col("tax_status") == "complete").sum().alias("complete"),
                  (pl.col("tax_status") == "partial").sum().alias("partial"),
                  (pl.col("tax_status") == "unresolved").sum().alias("unresolved"),
                  pl.col("in_manifest").sum().alias("downloaded"),
                  (pl.col("size_mb").sum() / 1000).round(1).alias("total_gb"))
             .sort("genomes", descending=True))
total = by_source.select(pl.lit("all").alias("group"), pl.all().exclude("group").sum())
by_source = pl.concat([by_source, total])
save_table(by_source, "genomes_by_source")
show_all(by_source)

by_major = (genomes.group_by("major_group")
            .agg(pl.len().alias("genomes"), pl.col("phylum").n_unique().alias("phyla"), pl.col("class").n_unique().alias("classes"),
                 pl.col("order").n_unique().alias("orders"), pl.col("family").n_unique().alias("families"),
                 pl.col("genus").n_unique().alias("genera"), pl.col("species").n_unique().alias("species"))
            .with_columns((pl.col("genomes") / genomes.height).round(4).alias("fraction"))
            .sort("genomes", descending=True))
save_table(by_major, "genomes_by_major_group")
show_all(by_major)

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
order = by_source.filter(pl.col("group") != "all")["group"].to_list()[::-1]
left = np.zeros(len(order))
for status in ["complete", "partial", "unresolved"]:
    values = np.array([genomes.filter((pl.col("group") == g) & (pl.col("tax_status") == status)).height for g in order])
    axes[0].barh([SOURCE_LABELS.get(g, g) for g in order], values, left=left, color=STATUS_COLORS[status], label=status)
    left += values
axes[0].set_xlabel("genomes"); axes[0].set_ylabel("download source"); thousands(axes[0])
axes[0].set_title("Genomes per source, by taxonomy status"); axes[0].legend(title="tax_status", frameon=False)
majors = by_major["major_group"].to_list()[::-1]
left = np.zeros(len(majors))
for group in ["ncbi", "p10k", "fungi", "algae"]:
    values = np.array([genomes.filter((pl.col("major_group") == m) & (pl.col("group") == group)).height for m in majors])
    axes[1].barh(majors, values, left=left, color=SOURCE_COLORS[group], label=SOURCE_LABELS[group], edgecolor="white", lw=.5)
    left += values
axes[1].set_xlabel("genomes"); axes[1].set_ylabel("major group"); thousands(axes[1])
axes[1].set_title("Genomes per major group, by source"); axes[1].legend(title="download source", frameon=False)
save_fig("composition")
""")

md("""
## 2. Genomes per clade

**Question.** How many genomes does each clade contribute, and how much diversity (lower ranks) sits inside it?

**How to read it.** Each bar is a clade and the length is its number of genomes (log scale, so a clade with 100 genomes is visible next to
one with 10,000). The colour is the major group. The table next to it counts the distinct classes, orders, families, genera and species
inside each phylum. A database dominated by a few arthropod, chordate and ascomycete clades will be good at those and thin elsewhere.
""")

code(r"""
def clade_table(rank):
    '''Genomes, lower-rank diversity and assembly size for every clade at ``rank`` (genomes without that rank are dropped).'''
    key = "clade" if rank == "phylum" else rank
    lower = RANKS[RANKS.index(rank) + 1:] if rank != "species" else []
    aggregations = [pl.len().alias("genomes"), pl.col("major_group").first().alias("major_group")]
    if rank != "phylum":
        aggregations.append(pl.col("clade").mode().first().alias("phylum"))
    aggregations += [pl.col(r).drop_nulls().n_unique().alias(PLURAL[r]) for r in lower]
    aggregations += [pl.col("size_mb").count().alias("genomes_with_size"), pl.col("size_mb").mean().round(2).alias("mean_size_mb"),
                     pl.col("size_mb").median().round(2).alias("median_size_mb"), pl.col("size_mb").std().round(2).alias("sd_size_mb"),
                     pl.col("size_mb").min().round(4).alias("min_size_mb"), pl.col("size_mb").max().round(2).alias("max_size_mb"),
                     (pl.col("size_mb").sum() / 1000).round(2).alias("total_gb")]
    table = (genomes.filter(pl.col(key).is_not_null()).group_by(key).agg(aggregations).sort(["genomes", key], descending=[True, False]))
    return table.rename({key: rank})


clade_tables = {rank: clade_table(rank) for rank in RANKS}
for rank, table in clade_tables.items():
    save_table(table, f"clades_{rank}")
    print(f"{rank:8s} {table.height:6,d} clades; largest: " + ", ".join(f"{r[rank]} ({r['genomes']:,})" for r in table.head(3).iter_rows(named=True)))
print()
show_all(clade_tables["phylum"].select("phylum", "major_group", "genomes", "classes", "orders", "families", "genera", "species").head(40), rows=40)
""")

code(r"""
def bar_top_clades(ax, rank, n=TOP_CLADES, log=True):
    '''Horizontal bars (log scale unless ``log`` is False) of the ``n`` largest clades at ``rank``, coloured by major group.'''
    top = clade_tables[rank].head(n)
    ax.barh(top[rank].to_list()[::-1], top["genomes"].to_list()[::-1], color=[MAJOR_GROUP_COLORS[m] for m in top["major_group"].to_list()[::-1]])
    for y, value in enumerate(top["genomes"].to_list()[::-1]):
        ax.text(value * 1.08 if log else value + top["genomes"].max() * .01, y, f"{value:,}", va="center", fontsize=7)
    if log:
        ax.set_xscale("log"); ax.set_xlabel("genomes (log scale)")
        ax.set_xlim(right=top["genomes"].max() * 2.2)
    else:
        ax.set_xlabel("genomes"); thousands(ax)
        ax.set_xlim(right=top["genomes"].max() * 1.15)
    ax.set_ylabel(rank)
    ax.tick_params(axis="y", labelsize=8)


fig, axes = plt.subplots(1, 2, figsize=(13, 8))
bar_top_clades(axes[0], "phylum"); axes[0].set_title(f"{TOP_CLADES} largest phyla")
bar_top_clades(axes[1], "class"); axes[1].set_title(f"{TOP_CLADES} largest classes")
axes[1].legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=c, label=m) for m, c in MAJOR_GROUP_COLORS.items()], title="major group", frameon=False, loc="lower right")
save_fig("genomes_per_clade")
""")

md("""
### Orders, families and genera

The same view one rank down. The full tables for every rank (with sizes) are saved as `clades_<rank>.tsv`.
""")

code(r"""
fig, axes = plt.subplots(1, 3, figsize=(17, 8))
for ax, rank in zip(axes, ["order", "family", "genus"]):
    bar_top_clades(ax, rank, n=25, log=False); ax.set_title(f"25 largest {rank}")
axes[2].legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=c, label=m) for m, c in MAJOR_GROUP_COLORS.items()], title="major group", frameon=False, loc="lower right")
save_fig("genomes_per_order_family_genus")
for rank in ["class", "order"]:
    print(f"\nlargest {rank} clades:")
    show_all(clade_tables[rank].select(rank, "phylum", "genomes", *[c for c in clade_tables[rank].columns if c in ("orders", "families", "genera", "species")]).head(25), rows=25)
""")

md("""
## 3. Assembly size per clade

**Question.** How large are the genomes, and does size differ between clades?

**How to read it.** In the box plot each box is a clade (n = genomes with a size): the box holds the middle half of the genomes, the
black line is the median and the whiskers span the 2nd to the 98th percentile (the extremes are listed below). Sizes span three orders of magnitude, hence the log
axis. A wide box means the clade is internally variable (polyploidy, repeat content, or assembly differences). Clades are ordered by
median size and drawn only with at least `MIN_GENOMES_PER_CLADE` sized genomes; the table lists all of them.
""")

code(r"""
sized = genomes.filter(pl.col("size_mb").is_not_null())
print(f"{sized.height:,} of {genomes.height:,} genomes have a size ({genomes.height - sized.height:,} missing)")
show_all(genomes.group_by("size_source").len().sort("len", descending=True))

size_by_major = (sized.group_by("major_group")
                 .agg(pl.len().alias("genomes"), pl.col("size_mb").mean().round(1).alias("mean_mb"), pl.col("size_mb").median().round(1).alias("median_mb"),
                      pl.col("size_mb").std().round(1).alias("sd_mb"), pl.col("size_mb").min().round(4).alias("min_mb"),
                      pl.col("size_mb").max().round(1).alias("max_mb"), (pl.col("size_mb").sum() / 1000).round(1).alias("total_gb"))
                 .sort("genomes", descending=True))
save_table(size_by_major, "assembly_size_by_major_group")
show_all(size_by_major)

size_by_source = (sized.group_by("group")
                  .agg(pl.len().alias("genomes"), pl.col("size_mb").mean().round(1).alias("mean_mb"), pl.col("size_mb").median().round(1).alias("median_mb"),
                       pl.col("size_mb").min().round(4).alias("min_mb"), pl.col("size_mb").max().round(1).alias("max_mb"))
                  .sort("genomes", descending=True))
save_table(size_by_source, "assembly_size_by_source")
show_all(size_by_source)
""")

code(r"""
fig, axes = plt.subplots(1, 2, figsize=(13, 4.2))
bins = np.logspace(np.log10(sized["size_mb"].min()), np.log10(sized["size_mb"].max()), 70)
for major, color in MAJOR_GROUP_COLORS.items():
    values = sized.filter(pl.col("major_group") == major)["size_mb"].to_numpy()
    if len(values):
        axes[0].hist(values, bins=bins, histtype="stepfilled", alpha=.45, color=color, label=f"{major} (n={len(values):,}, median {np.median(values):,.0f} Mb)")
axes[0].set_xscale("log"); axes[0].set_xlabel("assembly size (Mb, log scale)"); axes[0].set_ylabel("genomes")
axes[0].set_title("Assembly size by major group"); axes[0].legend(frameon=False, fontsize=8)
for group, color in SOURCE_COLORS.items():
    values = sized.filter(pl.col("group") == group)["size_mb"].to_numpy()
    if len(values):
        axes[1].hist(values, bins=bins, histtype="step", lw=1.8, color=color, label=f"{SOURCE_LABELS[group]} (n={len(values):,})", weights=np.full(len(values), 1 / len(values)))
axes[1].set_xscale("log"); axes[1].set_xlabel("assembly size (Mb, log scale)"); axes[1].set_ylabel("share of the source's genomes per bin")
axes[1].set_title("Assembly size by download source"); axes[1].legend(frameon=False, fontsize=8)
save_fig("assembly_size_distribution")
""")

code(r"""
eligible = (clade_tables["phylum"].filter(pl.col("genomes_with_size") >= MIN_GENOMES_PER_CLADE).sort(["median_size_mb", "phylum"]))
fig, ax = plt.subplots(figsize=(10, 0.3 * eligible.height + 1.8))
data = [sized.filter(pl.col("clade") == p)["size_mb"].to_numpy() for p in eligible["phylum"]]
box = ax.boxplot(data, tick_labels=[f"{p} (n={n:,})" for p, n in zip(eligible["phylum"], eligible["genomes_with_size"])],
                 orientation="horizontal", showfliers=False, whis=(2, 98), patch_artist=True, medianprops=dict(color="black", lw=2))
for patch, major in zip(box["boxes"], eligible["major_group"]):
    patch.set_facecolor(MAJOR_GROUP_COLORS[major]); patch.set_alpha(.7)
ax.set_xscale("log"); ax.set_xlabel("assembly size (Mb, log scale)"); ax.set_ylabel("phylum (n = genomes with a size)")
ax.set_title(f"Assembly size by phylum (phyla with at least {MIN_GENOMES_PER_CLADE} sized genomes)")
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=c, alpha=.7, label=m) for m, c in MAJOR_GROUP_COLORS.items()], title="major group", frameon=False, loc="lower right")
save_fig("assembly_size_by_phylum")
show_all(clade_tables["phylum"].select("phylum", "major_group", "genomes", "genomes_with_size", "mean_size_mb", "median_size_mb",
                                       "sd_size_mb", "min_size_mb", "max_size_mb", "total_gb").head(40), rows=40)
""")

md("""
### Smallest and largest assemblies

Extreme values are the quickest check for metadata mistakes. An assembly of a few hundred bp to a few kb is not a eukaryotic
genome (some records are single sequences filed as "Complete Genome"; organelle-only or amplicon entries look the same), so the
count below 10 kb, 100 kb and 1 Mb is given first. A very large assembly may be a real giant genome, a polyploid or contaminated.
They are listed here, not removed: BUSCO will show later which of them are unusable.
""")

code(r"""
small = pl.DataFrame([{"smaller_than": label, **{m: sized.filter((pl.col("major_group") == m) & (pl.col("size_mb") < mb)).height for m in MAJOR_GROUP_COLORS},
                       "all": sized.filter(pl.col("size_mb") < mb).height} for label, mb in [("10 kb", .01), ("100 kb", .1), ("1 Mb", 1)]])
save_table(small, "implausibly_small_assemblies")
print("genomes with an assembly smaller than:")
show_all(small)
columns = ["genome_acc", "group", "species", "phylum", "size_mb", "n_contigs", "contig_n50", "assembly_level"]
print("smallest assemblies")
show_all(sized.sort("size_mb").select(columns).head(12), rows=12)
print("largest assemblies")
show_all(sized.sort("size_mb", descending=True).select(columns).head(12), rows=12)
save_table(sized.sort("size_mb").select(columns).head(50), "smallest_assemblies")
save_table(sized.sort("size_mb", descending=True).select(columns).head(50), "largest_assemblies")
""")

md("""
## 4. How deeply is each genus and species sampled?

**Question.** Is the database many species of few genera, or a few genomes of many genera?

Left, the number of genomes per genus and per species as a distribution (log-log): a long tail means a few clades are sampled
extremely deeply (model organisms, outbreak isolates, pangenome projects). Right, the cumulative share of genomes taken by the
largest species: the steeper the curve, the more of the database is redundant. Redundancy is what dereplication (`galah`) removes later;
this is the picture before it.
""")

code(r"""
def depth(rank):
    '''Genomes per taxon at ``rank`` (named taxa only).'''
    return genomes.filter(pl.col(rank).is_not_null()).group_by(rank).len().rename({"len": "genomes"}).sort("genomes", descending=True)


depth_tables = {rank: depth(rank) for rank in ["genus", "species"]}
rows = []
for rank, table in depth_tables.items():
    counts = table["genomes"].to_numpy()
    rows.append({"rank": rank, "taxa": len(counts), "genomes_with_name": int(counts.sum()), "singleton_taxa": int((counts == 1).sum()),
                 "singleton_share": round(float((counts == 1).mean()), 3), "median_genomes_per_taxon": float(np.median(counts)),
                 "mean_genomes_per_taxon": round(float(counts.mean()), 2), "max_genomes_per_taxon": int(counts.max()),
                 "genomes_in_largest_1pct_of_taxa": round(float(counts[:max(1, len(counts) // 100)].sum() / counts.sum()), 3)})
depth_summary = pl.DataFrame(rows)
save_table(depth_summary, "sampling_depth")
show_all(depth_summary)
print("species with the most genomes:")
show_all(depth_tables["species"].head(15), rows=15)

fig, axes = plt.subplots(1, 2, figsize=(12, 4))
for rank, color in [("genus", "tab:blue"), ("species", "tab:red")]:
    counts = depth_tables[rank]["genomes"].to_numpy()
    axes[0].hist(counts, bins=np.logspace(0, np.log10(counts.max()) + .05, 40), histtype="step", lw=1.8, color=color, label=f"{rank} ({len(counts):,} taxa)")
axes[0].set_xscale("log"); axes[0].set_yscale("log"); axes[0].set_xlabel("genomes per taxon (log scale)"); axes[0].set_ylabel("taxa (log scale)")
axes[0].set_title("Sampling depth per genus and species"); axes[0].legend(frameon=False)
for rank, color in [("genus", "tab:blue"), ("species", "tab:red")]:
    counts = depth_tables[rank]["genomes"].to_numpy()
    axes[1].plot(np.arange(1, len(counts) + 1) / len(counts), np.cumsum(counts) / counts.sum(), color=color, lw=2, label=rank)
axes[1].plot([0, 1], [0, 1], color="grey", ls=":", lw=1, label="all taxa equally sampled")
axes[1].set_xlabel("fraction of taxa (largest first)"); axes[1].set_ylabel("cumulative share of genomes")
axes[1].set_title("How concentrated is the sampling?"); axes[1].legend(frameon=False)
save_fig("sampling_depth")
""")

md("""
## 5. Taxonomy completeness

**Question.** At which ranks does a genome have a name?

**How to read it.** Each cell is the share of the genomes of a source that carry a name at that rank. Metazoan and fungal genomes
are named nearly everywhere; protists and algae often miss phylum or class because NCBI places them in unranked clades. This matters
because the tree workflow names clades by RED and relies on the reference names where they exist.
""")

code(r"""
named = (genomes.group_by("group").agg(pl.len().alias("genomes"), *[pl.col(r).is_not_null().mean().alias(r) for r in RANKS]).sort("genomes", descending=True))
named_major = (genomes.group_by("major_group").agg(pl.len().alias("genomes"), *[pl.col(r).is_not_null().mean().alias(r) for r in RANKS]).sort("genomes", descending=True))
named_table = pl.concat([named.rename({"group": "set"}), named_major.rename({"major_group": "set"})])
save_table(named_table.with_columns(pl.col(RANKS).round(4)), "named_at_rank")
show_all(named_table.with_columns(pl.col(RANKS).round(3)))

fig, axes = plt.subplots(1, 2, figsize=(12, 3.6), layout="constrained")
for ax, frame, key, title in [(axes[0], named, "group", "by download source"), (axes[1], named_major, "major_group", "by major group")]:
    matrix = frame.select(RANKS).to_numpy()
    image = ax.imshow(matrix, vmin=0, vmax=1, cmap="viridis", aspect="auto")
    ax.set_xticks(range(len(RANKS)), RANKS); ax.set_yticks(range(frame.height), [f"{SOURCE_LABELS.get(k, k)} (n={n:,})" for k, n in zip(frame[key], frame["genomes"])])
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            ax.text(j, i, f"{matrix[i, j]:.0%}", ha="center", va="center", color="white" if matrix[i, j] < .6 else "black", fontsize=8)
    ax.set_title(f"Genomes with a name at each rank, {title}", fontsize=10); ax.spines[:].set_visible(False)
fig.colorbar(image, ax=axes, label="share of genomes", shrink=.9)
save_fig("taxonomy_completeness")
""")

md("""
## 6. Assembly contiguity

**Question.** How fragmented are the assemblies?

Contig N50 is the contig length such that half of the assembly lies in contigs at least that long (larger = better). It is a
property of the assembly, not of the organism; chromosome-scale assemblies from recent sequencing projects reach tens of Mb, older
draft assemblies a few kb. Poor contiguity makes gene models fragmentary and so hurts BUSCO completeness later.
JGI genomes have no N50 in the portal table and are left out (they appear once BUSCO has run).
""")

code(r"""
contig = genomes.filter(pl.col("contig_n50").is_not_null())
print(f"{contig.height:,} genomes have a contig N50 ({genomes.height - contig.height:,} do not: JGI portal tables carry the length only)")
contig_by_major = (contig.group_by("major_group")
                   .agg(pl.len().alias("genomes"), pl.col("contig_n50").median().alias("median_contig_n50"), pl.col("n_contigs").median().alias("median_contigs"),
                        (pl.col("assembly_level") == "Chromosome").mean().round(3).alias("share_chromosome"),
                        (pl.col("assembly_level") == "Complete Genome").mean().round(3).alias("share_complete_genome"))
                   .sort("genomes", descending=True))
save_table(contig_by_major, "contiguity_by_major_group")
show_all(contig_by_major)

levels = ["Complete Genome", "Chromosome", "Scaffold", "Contig"]
level_colors = {"Complete Genome": "#08519c", "Chromosome": "#6baed6", "Scaffold": "#fdae6b", "Contig": "#d94801"}
fig, axes = plt.subplots(1, 2, figsize=(13, 4))
majors = [m for m in MAJOR_GROUP_COLORS if contig.filter(pl.col("major_group") == m).height]
data = [contig.filter(pl.col("major_group") == m)["contig_n50"].to_numpy() / 1e3 for m in majors]
box = axes[0].boxplot(data, tick_labels=[f"{m} (n={len(d):,})" for m, d in zip(majors, data)], orientation="horizontal", showfliers=False,
                      whis=(2, 98), patch_artist=True, medianprops=dict(color="black", lw=2))
for patch, major in zip(box["boxes"], majors):
    patch.set_facecolor(MAJOR_GROUP_COLORS[major]); patch.set_alpha(.7)
axes[0].set_xscale("log"); axes[0].set_xlabel("contig N50 (kb, log scale)"); axes[0].set_title("Contiguity by major group")
left = np.zeros(len(majors))
for level in levels:
    values = np.array([contig.filter((pl.col("major_group") == m) & (pl.col("assembly_level") == level)).height / max(1, contig.filter(pl.col("major_group") == m).height) for m in majors])
    axes[1].barh(majors, values, left=left, color=level_colors[level], label=level); left += values
axes[1].set_xlabel("share of genomes"); axes[1].set_title("Assembly level (genomes with NCBI statistics)"); axes[1].legend(title="assembly level", frameon=False, bbox_to_anchor=(1.01, .5), loc="center left")
save_fig("contiguity")
""")

md("""
## Summary
""")

code(r"""
summary = {
    "genomes": genomes.height,
    "TSA transcriptomes left out": n_tsa,
    "downloaded (in manifest)": genomes.filter(pl.col("in_manifest")).height,
    "tax_status complete / partial / unresolved": " / ".join(str(genomes.filter(pl.col("tax_status") == s).height) for s in STATUS_COLORS),
    "phyla": genomes["phylum"].drop_nulls().n_unique(),
    "classes": genomes["class"].drop_nulls().n_unique(),
    "orders": genomes["order"].drop_nulls().n_unique(),
    "families": genomes["family"].drop_nulls().n_unique(),
    "genera": genomes["genus"].drop_nulls().n_unique(),
    "species": genomes["species"].drop_nulls().n_unique(),
    "genomes with an assembly size": sized.height,
    "mean assembly size (Mb)": round(float(sized["size_mb"].mean()), 1),
    "median assembly size (Mb)": round(float(sized["size_mb"].median()), 1),
    "total assembly size (Gb)": round(float(sized["size_mb"].sum()) / 1000, 1),
    "largest major group": f"{by_major['major_group'][0]} ({by_major['genomes'][0]:,})",
    "species with a single genome": f"{depth_summary.filter(pl.col('rank') == 'species')['singleton_share'][0]:.1%}",
}
for key, value in summary.items():
    print(f"{key:44s} {value}")
save_table(pl.DataFrame({"metric": list(summary), "value": [str(v) for v in summary.values()]}), "summary")
""")

md("""
## Not yet covered

BUSCO completeness and duplication per genome and clade, the genomes passing quality control, dereplication clusters (galah) and the
number of genomes that reach each marker gene depend on phase 2 (BUSCO has run for only part of the genomes). They will be added
here once those results are complete.
""")

nb = new_notebook(cells=cells, metadata={"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"}})
for i, c in enumerate(nb.cells):
    c["id"] = f"genomedb-{i:02d}"
nbf.write(nb, str(Path(__file__).resolve().parent / "genome_database.ipynb"))
print(len(cells), "cells")
