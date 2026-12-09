"""
OrthoFinder groups of the trial genes as a clustering (family, gene), so homology_evaluate scores them like the
Plover-style ones. Genes OrthoFinder left unassigned are their own family.
"""
# imports
# -------
from homology_lib import orthofinder_groups

# snakefile parameters
# --------------------
TABLE           = snakemake.input['table']
PROTEOME        = snakemake.input['proteome']
OUT             = snakemake.output['families']


def main():
    with open(TABLE) as handle:
        groups = orthofinder_groups(handle)
    with open(PROTEOME) as handle, open(OUT, 'w') as out:
        for line in handle:
            if line.startswith('>'):
                gene = line[1:].split()[0]
                # OrthoFinder writes the ':' of OrthoDB ids as '_'
                out.write(f"{groups.get(gene.replace(':', '_'), gene)}\t{gene}\n")


if __name__ == '__main__':
    main()
