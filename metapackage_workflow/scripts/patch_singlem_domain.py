"""
Make the installed SingleM use 'Eukarya', our domain name, wherever it hard-codes 'Eukaryota'.

SingleM (0.20.2) only accepts 'Eukaryota' as a target domain, while our taxonomy strings are 'd__Eukarya'. The mismatch is silent until
`singlem metapackage` finds no sequence in the target domain and its empty prefilter FASTA crashes diamond. Run once after every
(re)install of the singlem environment (it also puts the per-genome marker counts of the fork into `singlem metapackage`); running it again does nothing:
    .pixi/envs/singlem/bin/python scripts/patch_singlem_domain.py
"""
# imports
# -------
import shutil
from pathlib import Path

import singlem


# constants
# ---------
# the files that spell the domain: package validation, the condense step of `singlem pipe`, and the command help
FILES = ['singlem_package.py', 'condense.py', 'main.py']
# our off-target decoys are labelled only 'd__Bacteria', and condense assumes every best hit reaches genus level (IndexError). It
# already skips such a hit for eukaryotes; the decoys are skipped the same way
CONDENSE_FIXES = {
    "if not taxon_name[-2].startswith('g__'):":     "if len(taxon_name) < 2 or not taxon_name[-2].startswith('g__'):",
    "if not taxon_name[0] == 'd__Eukarya':":        "if taxon_name[0] not in ('d__Eukarya', 'd__Bacteria'):",
    }
# the fork checkout (euk-singlem/singlem) counts markers per genome instead of per sequence, at every rank, see Metapackage.markers_per_rank. The
# installed metapackage.py is identical to the checkout before that fix (checked 2026-12-02), so the checkout's file replaces it
FORK_METAPACKAGE = Path(__file__).resolve().parents[2] / 'singlem' / 'singlem' / 'metapackage.py'


def patch_marker_counts():
    path    = Path(singlem.__file__).parent / 'metapackage.py'
    source  = path.read_text()
    if 'def markers_per_rank' in source:
        print(f'{path}: marker counts already per genome and rank')
        return
    # the unpatched file counts sequences; an earlier patch counted genomes at species level only
    if 'total_count / len(taxonomy_marker_counts)' not in source and 'def markers_per_genome' not in source:
        raise ValueError(f'{path}: marker counting not found, check the SingleM version')
    if not path.with_name('metapackage.py.orig').exists():
        shutil.copy(path, path.with_name('metapackage.py.orig'))
    shutil.copy(FORK_METAPACKAGE, path)
    print(f'{path}: marker counts per genome (the unpatched file is kept as metapackage.py.orig)')


def main():
    for name in FILES:
        path    = Path(singlem.__file__).parent / name
        source  = path.read_text()
        count   = source.count('Eukaryota')
        path.write_text(source.replace('Eukaryota', 'Eukarya'))
        print(f'{path}: {count} replaced')

    path    = Path(singlem.__file__).parent / 'condense.py'
    source  = path.read_text()
    for old, new in CONDENSE_FIXES.items():
        # fail loudly if a new SingleM version no longer has the line
        if old not in source and new not in source:
            raise ValueError(f'{path}: line to patch not found: {old}')
        source = source.replace(old, new)
    path.write_text(source)
    print(f'{path}: decoy hits handled')

    patch_marker_counts()


if __name__ == '__main__':
    main()
