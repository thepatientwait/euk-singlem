import re
import sys
from pathlib import Path

# shared by annotation-main (../snakefile) and the benchmarks (../benchmarks/*.smk): the workflow folder is the parent of rules/
ROOT = Path(workflow.current_basedir).resolve().parent
sys.path.insert(0, str(ROOT))

configfile: str(ROOT / "config" / "config.yaml")

ORTHODB     = config["orthodb"]
PATHS       = config["paths"]
SCRIPTS_DIR = ROOT / "scripts"
FILES       = ORTHODB["files"]
LEVEL       = int(ORTHODB["level_taxid"])
PYTHON      = sys.executable   # the driver env runs the plain-python rules
LOCAL_DIR   = str(ORTHODB.get("local_dir") or "")
RAW         = PATHS["orthodb_raw"]
EUK         = PATHS["orthodb_eukaryota"]
INDEX       = PATHS["orthodb_index"]
BASE_MEM_MB = int(config["resources"]["base_mem_mb"])
ATTEMPTS    = int(config["resources"]["total_attempts"])

# the sequence file (kind "fasta") is joined with the OG -> gene table (key "og_genes") into `>gene|og` records
SEQ_KEY = next((k for k, v in FILES.items() if v.get("kind") == "fasta"), None)
GENES_KEY = "og_genes"

def _flag(name, default=False):
    """Boolean config value; `--config name=false` arrives as the string "false"."""
    return str(config.get(name, default)).strip().lower() not in ("false", "0", "no", "n", "")

# Test subset: the real pipeline on the head of the sequence file only (see config.yaml). Own folders for what differs.
TEST = _flag("test_subset", False)
HEAD_BYTES = int(float(config.get("test_subset_fasta_head_mb", 300)) * 1024 * 1024)
SEQ_NAME = FILES[SEQ_KEY]["name"] if SEQ_KEY else None
SEQ_RAW = f"{RAW}/test_subset/{SEQ_NAME}" if TEST else (f"{RAW}/{SEQ_NAME}" if SEQ_KEY else None)
INDEX_DIR = f"{INDEX}/test_subset" if TEST else INDEX
FILE_NAME = {key: entry["name"] for key, entry in FILES.items()}
NAME_TO_KEY = {name: key for key, name in FILE_NAME.items()}


def log_path(rule_name, *wildcards):
    return f"logs/{rule_name}" + "".join("/{" + w + "}" for w in wildcards) + ".log"


ENVS_USED = ["diamond", "annotate", "notebook"]      # the benchmark entry points add "busco"


def env(name):
    """Path of pixi environment `name` (created with `pixi install --all`); existence is checked at start."""
    return str(ROOT / ".pixi" / "envs" / name)


onstart:
    # a missing env directory would otherwise be mistaken for an env *name* by snakemake
    if not workflow.dryrun and not config.get("skip_env_check"):
        for _name in ENVS_USED:
            if not Path(env(_name)).is_dir():
                raise WorkflowError(f"pixi environment {_name!r} not found at {env(_name)}; run `pixi install --all` in {ROOT}")


def _print_summary():
    if workflow.dryrun:
        return
    try:
        from scripts.download_summary import summarise
        summarise(config)
    except Exception as err:  # noqa: BLE001 - must not hide the real exit status
        print(f"[download_summary] could not summarise: {err}", file=sys.stderr)


onsuccess:
    _print_summary()


onerror:
    _print_summary()
