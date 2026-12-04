#!/usr/bin/env python3
"""Store the translation table `singlem pipe` uses by default in a metapackage: set_metapackage_translation_table.py METAPACKAGE TABLE

The fork's `singlem metapackage --translation-table` does the same; the installed SingleM (0.20.2) has no such option.
"""
import json
import sys
from pathlib import Path

path = Path(sys.argv[1]) / "CONTENTS.json"
contents = json.loads(path.read_text())
contents["translation_table"] = int(sys.argv[2])
path.write_text(json.dumps(contents))
print(f"{path}: translation_table = {contents['translation_table']}")
