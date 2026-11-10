#!/usr/bin/env python3
"""Run BUSCO with ONE gene predictor on ONE genome (or proteome) and record what it cost (rules/busco_compare.smk, rules ``bc_run`` / ``bc_proteome``).

    busco_compare_run.py --input GENOME --acc ACC --predictor miniprot|metaeuk|augustus --out-dir DIR
        [--lineage eukaryota_odb12] [--download-path busco_downloads] [--threads 4] [--mode genome|proteins]
        [--augustus-species NAME] [--long] [--expect-version 6.1.0] [--record-failure]

BUSCO runs in a scratch folder (``TMPDIR``), offline, with the predictor switch of the arm (``--miniprot`` / ``--metaeuk`` / ``--augustus``; the
proteins mode of the ceiling takes none). The result is condensed with ``metapackage_workflow/scripts/busco_run.condense_run`` (``full_table.tsv`` and
the short summaries stay; per-hit proteins / models are concatenated into ``proteins.faa.gz`` / ``models.gff.gz``; the big intermediates go) and moved to
``DIR`` as a whole. ``DIR/cost.json`` has the cost and the settings: wall seconds, CPU seconds (user + system, all descendants), the largest single
process (``ru_maxrss``) and the **peak of the summed resident set of the process tree** sampled every few seconds (an upper bound: shared pages are
counted once per process), BUSCO version, genome size and the exit status.

A failed BUSCO run raises (Snakemake retries with more memory and time). With ``--record-failure`` (the rule passes it on the last attempt only) it
instead leaves ``DIR`` with ``cost.json`` (``ok: false``, the tail of BUSCO's output in ``error``) and a header-only ``full_table.tsv``, so the
collection step can count the failure instead of stopping.

Augustus: BUSCO starts from a species model (the lineage's ``fly`` for eukaryota_odb12 unless ``--augustus-species`` names another one), retrains on its
own first-pass hits and predicts again. It needs a WRITABLE ``AUGUSTUS_CONFIG_PATH`` whose ``species/`` folder it adds a ``BUSCO_<name>`` model to, so every
job gets a private config folder (symbolic links to the environment's models) in its scratch; concurrent jobs never share or modify the environment.
Augustus' per-hit protein headers carry no BUSCO id (``>contig:start-end|strand``), and neither do those of the proteins mode (the input record); they are
rewritten to ``>{busco id}_{n}:augustus|contig:start-end|strand`` (``:proteome|<record>``) before condensing, so the condensed file reads like MetaEuk's and
miniprot's (``busco_run.BuscoRun`` finds a gene by the text before the first ``_``).
"""
import argparse
import gzip
import json
import os
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "metapackage_workflow" / "scripts"))
from busco_run import condense_run  # noqa: E402

FLAGS = {"miniprot": "--miniprot", "metaeuk": "--metaeuk", "augustus": "--augustus"}
EXTRA_DIRS = ("blast_db",)              # written next to run_*/ by the Augustus mode (a BLAST database of the genome)
SAMPLE_SECONDS = 5.0
FULL_TABLE_HEADER = ("# BUSCO version is: {version}\n# The lineage dataset is: {lineage}\n"
                     "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tOrthoDB url\tDescription\n")


def descendants_rss_mb(root_pid, proc="/proc"):
    """Summed resident set (MB) of ``root_pid`` and all its descendants, read from ``/proc`` (processes that cannot be read count 0)."""
    children, rss = {}, {}
    page = os.sysconf("SC_PAGE_SIZE")
    for entry in os.listdir(proc):
        if not entry.isdigit():
            continue
        try:
            with open(f"{proc}/{entry}/stat") as handle:
                stat = handle.read()
            fields = stat[stat.rindex(")") + 2:].split()       # the fields after "(comm)": state, ppid, ...
            children.setdefault(int(fields[1]), []).append(int(entry))
            rss[int(entry)] = int(fields[21]) * page            # /proc/pid/stat field 24: resident set in pages
        except (OSError, ValueError, IndexError):
            continue
    total, stack, seen = 0, [int(root_pid)], set()
    while stack:
        pid = stack.pop()
        if pid in seen:
            continue
        seen.add(pid)
        total += rss.get(pid, 0)
        stack.extend(children.get(pid, []))
    return total / 1e6


class PeakSampler(threading.Thread):
    def __init__(self, pid, interval=SAMPLE_SECONDS):
        super().__init__(daemon=True)
        self.pid, self.interval, self.peak, self.halt = pid, interval, 0.0, threading.Event()

    def run(self):
        while not self.halt.is_set():
            self.peak = max(self.peak, descendants_rss_mb(self.pid))
            self.halt.wait(self.interval)


def input_mb(path):
    """Size of the input in MB: the file size, times 3.2 for a gzip file (about the compression of a genome; only used to relate cost to size)."""
    size = os.path.getsize(path) / 1e6
    return size * (3.2 if str(path).endswith(".gz") else 1.0)


def private_augustus_config(scratch, source=None):
    """A writable copy of the Augustus config folder made of symbolic links; returns its path (for ``AUGUSTUS_CONFIG_PATH``)."""
    source = Path(source or os.environ.get("AUGUSTUS_CONFIG_PATH") or Path(shutil.which("busco")).resolve().parents[1] / "config")
    if not (source / "species").is_dir():
        raise FileNotFoundError(f"no Augustus config with a species folder at {source}")
    target = Path(scratch) / "augustus_config"
    (target / "species").mkdir(parents=True)
    for entry in source.iterdir():
        if entry.name != "species":
            (target / entry.name).symlink_to(entry.resolve())
    for entry in (source / "species").iterdir():
        (target / "species" / entry.name).symlink_to(entry.resolve())
    return target


def tag_headers(run_dir, tag):
    """Prefix the headers of the per-hit ``.faa`` files that lack their BUSCO id (Augustus, proteins mode; see the module doc) with ``>{busco id}_{n}:{tag}|``; returns the number of files."""
    changed = 0
    for sub in ("single_copy_busco_sequences", "multi_copy_busco_sequences", "fragmented_busco_sequences"):
        folder = Path(run_dir) / "busco_sequences" / sub
        if not folder.is_dir():
            continue
        for path in sorted(folder.glob("*.faa")):
            busco_id = path.name[: -len(".faa")]
            out, n = [], 0
            for line in path.read_text().splitlines():
                if line.startswith(">") and not line[1:].startswith(busco_id + "_"):
                    line = f">{busco_id}_{n}:{tag}|{line[1:]}"
                    n += 1
                out.append(line)
            path.write_text("\n".join(out) + "\n")
            changed += 1
    return changed


def busco_version(busco="busco"):
    try:
        out = subprocess.run([busco, "--version"], capture_output=True, text=True, timeout=120).stdout
        match = re.search(r"(\d+\.\d+\.\d+)", out)
        return match.group(1) if match else out.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def build_command(args, scratch, source):
    cmd = [args.busco, "-i", str(source), "-l", args.lineage, "-m", args.mode, "-o", args.acc, "--cpu", str(args.threads),
           "--out_path", str(scratch), "-f", "-q", "--offline", "--opt-out-run-stats"]
    if args.download_path:
        cmd += ["--download_path", str(args.download_path)]
    if args.mode == "genome":
        cmd.append(FLAGS[args.predictor])
        if args.predictor == "augustus":
            if args.augustus_species:
                cmd += ["--augustus_species", args.augustus_species]
            if args.long:
                cmd.append("--long")
    return cmd


def run_busco(args, scratch):
    """Run BUSCO in ``scratch``; returns ``(cost dict, output text)``. Raises only for problems before BUSCO starts."""
    source = Path(args.input)
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(f"input missing or empty: {source}")
    env = dict(os.environ)
    if args.mode == "proteins" and str(source).endswith(".gz"):          # BUSCO's protein mode reads plain FASTA
        plain = Path(scratch) / (args.acc + ".faa")
        with gzip.open(source, "rb") as src, open(plain, "wb") as dst:
            shutil.copyfileobj(src, dst)
        source = plain
    if args.mode == "genome" and args.predictor == "augustus":
        env["AUGUSTUS_CONFIG_PATH"] = str(private_augustus_config(scratch)) + "/"
    cmd = build_command(args, scratch, source)
    print("running:", " ".join(cmd), flush=True)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.time()
    proc = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    sampler = PeakSampler(proc.pid, args.sample_seconds)
    sampler.start()
    output = proc.communicate()[0]
    wall = time.time() - start
    sampler.halt.set()
    sampler.join(timeout=10)
    used = resource.getrusage(resource.RUSAGE_CHILDREN)
    cost = {"acc": args.acc, "predictor": args.predictor if args.mode == "genome" else "proteins", "mode": args.mode, "lineage": args.lineage,
            "busco_version": busco_version(args.busco), "threads": args.threads,
            "augustus_species": (args.augustus_species or "lineage default") if args.mode == "genome" and args.predictor == "augustus" else "",
            "augustus_long": bool(args.long and args.mode == "genome" and args.predictor == "augustus"), "input_mb": round(input_mb(args.input), 2),
            "wall_s": round(wall, 1), "cpu_s": round((used.ru_utime - before.ru_utime) + (used.ru_stime - before.ru_stime), 1),
            "max_process_rss_mb": round(used.ru_maxrss / 1024, 1), "peak_tree_rss_mb": round(sampler.peak, 1), "exit_status": proc.returncode,
            "ok": proc.returncode == 0, "finished": time.strftime("%Y-%m-%dT%H:%M:%S")}
    return cost, output


def finish(produced, out_dir, cost):
    (produced / "cost.json").write_text(json.dumps(cost, indent=1) + "\n")
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(produced), str(out_dir))


def run(args):
    out_dir = Path(args.out_dir)
    scratch = Path(tempfile.mkdtemp(prefix=f"bc_{args.acc}_"))
    try:
        cost, output = run_busco(args, scratch)
        if args.expect_version and cost["busco_version"] and args.expect_version != cost["busco_version"]:
            raise RuntimeError(f"BUSCO {cost['busco_version']} found, {args.expect_version} expected (one version for the whole head-to-head)")
        produced = scratch / args.acc
        if cost["ok"] and not produced.is_dir():
            cost.update(ok=False, error=f"BUSCO reported success but wrote no {produced}")
            output = cost["error"]
        if not cost["ok"]:
            tail = output[-3000:]
            print(tail, file=sys.stderr)
            if not args.record_failure:
                raise RuntimeError(f"BUSCO failed (exit {cost['exit_status']}) for {args.acc} with {cost['predictor']}")
            cost["error"] = tail
            failed = scratch / "failed"
            run_dir = failed / f"run_{args.lineage}"
            run_dir.mkdir(parents=True)
            (run_dir / "full_table.tsv").write_text(FULL_TABLE_HEADER.format(version=cost["busco_version"], lineage=args.lineage))
            finish(failed, out_dir, cost)
            return cost
        for run_dir in sorted(produced.glob("run_*")):
            if args.mode == "proteins":
                tag_headers(run_dir, "proteome")
            elif args.predictor == "augustus":
                tag_headers(run_dir, "augustus")
            condense_run(run_dir)
        for name in EXTRA_DIRS:
            shutil.rmtree(produced / name, ignore_errors=True)
        cost["files_kept"] = sum(1 for p in produced.rglob("*") if p.is_file())
        finish(produced, out_dir, cost)
        print(json.dumps(cost), flush=True)
        return cost
    finally:
        shutil.rmtree(scratch, ignore_errors=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", required=True, help="genome FASTA (.gz allowed) or, with --mode proteins, a protein FASTA")
    parser.add_argument("--acc", required=True)
    parser.add_argument("--predictor", choices=sorted(FLAGS), default="miniprot", help="ignored in proteins mode")
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--lineage", default="eukaryota_odb12")
    parser.add_argument("--download-path", default="")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--mode", choices=("genome", "proteins"), default="genome")
    parser.add_argument("--augustus-species", default="")
    parser.add_argument("--long", action="store_true")
    parser.add_argument("--expect-version", default="")
    parser.add_argument("--busco", default="busco")
    parser.add_argument("--record-failure", action="store_true")
    parser.add_argument("--sample-seconds", type=float, default=SAMPLE_SECONDS)
    run(parser.parse_args(argv))


if __name__ == "__main__":
    main()
