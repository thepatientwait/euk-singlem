#!/usr/bin/env python3
"""Print the `singlem pipe --translation-table` of one genome: translation_table.py GENOME_ACC CONFIG_YAML"""
import sys

import yaml

from run_busco import genetic_code

# orfm has no tables 26-31 and DIAMOND none of 27-31, so these genomes take the nearest table both accept
# (31 also reads TGA as Trp, which no table does together with TAA/TAG)
NEAREST = {26: 1, 27: 6, 28: 6, 29: 6, 31: 6}


def translation_table(genome_acc: str, code_config: dict) -> int:
    code = genetic_code(genome_acc, code_config)
    return NEAREST.get(code, code)


if __name__ == "__main__":
    with open(sys.argv[2]) as handle:
        print(translation_table(sys.argv[1], yaml.safe_load(handle)["busco"]["genetic_code"]))
