import gzip
import importlib.util
import json
import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
import busco_compare_run as bcr  # noqa: E402

FAKE = """#!{python}
import json, os, pathlib, sys
args = sys.argv[1:]
if "--version" in args:
    print("BUSCO " + os.environ.get("FAKE_VERSION", "6.1.0"))
    sys.exit(0)
def value(flag):
    return args[args.index(flag) + 1] if flag in args else None
with open(os.environ["FAKE_LOG"], "a") as log:
    log.write(json.dumps({{"args": args, "augustus_config": os.environ.get("AUGUSTUS_CONFIG_PATH")}}) + "\\n")
if os.environ.get("FAKE_FAIL"):
    print("boom: something broke")
    sys.exit(3)
out, name, mode, lineage = value("--out_path"), value("-o"), value("-m"), value("-l")
root = pathlib.Path(out) / name
run = root / ("run_" + lineage)
(run / "busco_sequences" / "single_copy_busco_sequences").mkdir(parents=True)
(run / "miniprot_output").mkdir()
(run / "miniprot_output" / "ref.mpi").write_text("x" * 5000)
(root / "logs").mkdir()
(root / "logs" / "busco.log").write_text("log")
(root / "logs" / "miniprot.log").write_text("big log")
if "--augustus" in args:
    (root / "blast_db").mkdir()
    (root / "blast_db" / "genome.nhr").write_text("db")
    cfg = pathlib.Path(os.environ["AUGUSTUS_CONFIG_PATH"])
    assert os.access(cfg / "species", os.W_OK)
    (cfg / "species" / ("BUSCO_" + name)).mkdir()
header = "# Busco id\\tStatus\\tSequence\\tGene Start\\tGene End\\tStrand\\tScore\\tLength\\tOrthoDB url\\tDescription\\n"
rows = "1at2759\\tComplete\\tc1\\t100\\t400\\t+\\t90.0\\t100\\turl\\td\\n2at2759\\tMissing\\n"
if mode == "proteins":
    header = "# Busco id\\tStatus\\tSequence\\tScore\\tLength\\tOrthoDB url\\tDescription\\n"
    rows = "1at2759\\tComplete\\tp1\\t90.0\\t100\\turl\\td\\n2at2759\\tMissing\\n"
(run / "full_table.tsv").write_text("# BUSCO version is: 6.1.0 \\n# The lineage dataset is: x\\n" + header + rows)
fasta = ">c1:100-400|+\\nMKV\\n" if ("--augustus" in args or mode == "proteins") else ">1at2759_5_0:abc|c1:100-400|+\\nMKV\\n"
(run / "busco_sequences" / "single_copy_busco_sequences" / "1at2759.faa").write_text(fasta)
(root / ("short_summary.specific." + lineage + "." + name + ".txt")).write_text("summary")
"""


def make_fake(directory, python=sys.executable):
    path = Path(directory) / "busco"
    path.write_text(FAKE.format(python=python))
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


class RunnerCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.busco = make_fake(self.dir)
        self.genome = self.dir / "g.fasta"
        self.genome.write_text(">c1\n" + "ACGT" * 50000 + "\n")
        self.log = self.dir / "calls.jsonl"
        self.augustus = self.dir / "augcfg"
        (self.augustus / "species" / "fly").mkdir(parents=True)
        (self.augustus / "species" / "human").mkdir()
        (self.augustus / "extrinsic").mkdir()
        self.env = {"FAKE_LOG": str(self.log), "AUGUSTUS_CONFIG_PATH": str(self.augustus), "TMPDIR": str(self.dir)}
        self.saved = {k: os.environ.get(k) for k in list(self.env) + ["FAKE_FAIL", "FAKE_VERSION"]}
        os.environ.update(self.env)
        os.environ.pop("FAKE_FAIL", None)
        os.environ.pop("FAKE_VERSION", None)

    def tearDown(self):
        for k, v in self.saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        self.tmp.cleanup()

    def run_runner(self, predictor, *extra, out=None, acc="G1", genome=None):
        out = out or self.dir / "out" / predictor / acc
        bcr.main(["--input", str(genome or self.genome), "--acc", acc, "--predictor", predictor, "--out-dir", str(out), "--busco", str(self.busco),
                  "--lineage", "eukaryota_odb12", "--download-path", "/dl", "--threads", "3", "--sample-seconds", "0.05", *extra])
        return out

    def calls(self):
        return [json.loads(line) for line in self.log.read_text().splitlines()]


class TestFlags(RunnerCase):
    def test_predictor_switch_and_options(self):
        for predictor, flag in (("miniprot", "--miniprot"), ("metaeuk", "--metaeuk"), ("augustus", "--augustus")):
            self.run_runner(predictor, acc=f"G_{predictor}")
        args = {c["args"][c["args"].index("-o") + 1]: c["args"] for c in self.calls()}
        for predictor, flag in (("miniprot", "--miniprot"), ("metaeuk", "--metaeuk"), ("augustus", "--augustus")):
            a = args[f"G_{predictor}"]
            self.assertIn(flag, a)
            self.assertEqual(sum(f in a for f in ("--miniprot", "--metaeuk", "--augustus")), 1)       # exactly one predictor switch
            self.assertEqual(a[a.index("-m") + 1], "genome")
            self.assertEqual(a[a.index("-l") + 1], "eukaryota_odb12")
            self.assertIn("--offline", a)
            self.assertEqual(a[a.index("--cpu") + 1], "3")
            self.assertEqual(a[a.index("--download_path") + 1], "/dl")
            self.assertNotIn("--long", a)

    def test_augustus_species_and_long(self):
        self.run_runner("augustus", "--augustus-species", "human", "--long")
        a = self.calls()[-1]["args"]
        self.assertEqual(a[a.index("--augustus_species") + 1], "human")
        self.assertIn("--long", a)
        self.run_runner("miniprot", "--augustus-species", "human", "--long", acc="G2")
        a = self.calls()[-1]["args"]
        self.assertNotIn("--augustus_species", a)                                  # only for the Augustus arm
        self.assertNotIn("--long", a)


class TestResult(RunnerCase):
    def test_condensed_result_and_cost(self):
        out = self.run_runner("miniprot", "--expect-version", "6.1.0")
        run = out / "run_eukaryota_odb12"
        self.assertTrue((run / "full_table.tsv").is_file())
        self.assertTrue((run / "proteins.faa.gz").is_file())
        self.assertFalse((run / "miniprot_output").exists())                       # the big index is gone
        self.assertFalse((run / "busco_sequences").exists())
        self.assertFalse((out / "logs" / "miniprot.log").exists())
        with gzip.open(run / "proteins.faa.gz", "rt") as handle:
            self.assertTrue(handle.read().startswith(">1at2759_5_0:abc"))
        cost = json.loads((out / "cost.json").read_text())
        self.assertTrue(cost["ok"])
        self.assertEqual((cost["predictor"], cost["busco_version"], cost["threads"]), ("miniprot", "6.1.0", 3))
        for key in ("wall_s", "cpu_s", "peak_tree_rss_mb", "max_process_rss_mb", "input_mb"):
            self.assertIn(key, cost)
        self.assertGreater(cost["input_mb"], 0.19)
        self.assertEqual(list(out.parent.iterdir()), [out])                        # nothing else left next to it

    def test_existing_result_is_replaced(self):
        out = self.dir / "out" / "miniprot" / "G1"
        (out / "stale").mkdir(parents=True)
        self.run_runner("miniprot", out=out)
        self.assertFalse((out / "stale").exists())

    def test_augustus_private_config_and_headers(self):
        out = self.run_runner("augustus", "--augustus-species", "human")
        used = Path(self.calls()[-1]["augustus_config"])
        self.assertNotEqual(used.resolve(), self.augustus.resolve())               # not the environment's own folder
        self.assertFalse(used.exists())                                            # and gone with the scratch
        self.assertEqual(sorted(p.name for p in (self.augustus / "species").iterdir()), ["fly", "human"])      # the environment was not touched
        with gzip.open(out / "run_eukaryota_odb12" / "proteins.faa.gz", "rt") as handle:
            self.assertEqual(handle.readline().strip(), ">1at2759_0:augustus|c1:100-400|+")
        self.assertFalse((out / "blast_db").exists())

    def test_private_config_links(self):
        target = bcr.private_augustus_config(self.dir, self.augustus)
        self.assertTrue((target / "species" / "fly").is_symlink())
        self.assertTrue((target / "extrinsic").is_symlink())
        self.assertTrue(os.access(target / "species", os.W_OK))
        (target / "species" / "BUSCO_new").mkdir()
        self.assertFalse((self.augustus / "species" / "BUSCO_new").exists())

    def test_proteins_mode(self):
        faa = self.dir / "p.faa.gz"
        with gzip.open(faa, "wt") as handle:
            handle.write(">p1\nMKV\n")
        out = self.dir / "out" / "ceiling" / "P1"
        bcr.main(["--input", str(faa), "--acc", "P1", "--mode", "proteins", "--out-dir", str(out), "--busco", str(self.busco), "--sample-seconds", "0.05"])
        a = self.calls()[-1]["args"]
        self.assertEqual(a[a.index("-m") + 1], "proteins")
        self.assertFalse(any(f in a for f in ("--miniprot", "--metaeuk", "--augustus")))
        self.assertTrue(Path(a[a.index("-i") + 1]).name.endswith(".faa"))          # unzipped for BUSCO
        self.assertEqual(json.loads((out / "cost.json").read_text())["predictor"], "proteins")
        with gzip.open(out / "run_eukaryota_odb12" / "proteins.faa.gz", "rt") as handle:
            self.assertEqual(handle.readline().strip(), ">1at2759_0:proteome|c1:100-400|+")           # the BUSCO id is put back in front of the input record's name


class TestFailures(RunnerCase):
    def test_failure_raises(self):
        os.environ["FAKE_FAIL"] = "1"
        with self.assertRaises(RuntimeError):
            self.run_runner("metaeuk")
        self.assertFalse((self.dir / "out").exists())

    def test_failure_recorded_on_last_attempt(self):
        os.environ["FAKE_FAIL"] = "1"
        out = self.run_runner("metaeuk", "--record-failure")
        cost = json.loads((out / "cost.json").read_text())
        self.assertFalse(cost["ok"])
        self.assertEqual(cost["exit_status"], 3)
        self.assertIn("boom", cost["error"])
        table = out / "run_eukaryota_odb12" / "full_table.tsv"
        self.assertTrue(table.is_file())
        self.assertFalse([l for l in table.read_text().splitlines() if not l.startswith("#")])      # header only

    def test_version_mismatch_raises(self):
        os.environ["FAKE_VERSION"] = "6.0.0"
        with self.assertRaises(RuntimeError):
            self.run_runner("miniprot", "--expect-version", "6.1.0")

    def test_missing_input(self):
        with self.assertRaises(FileNotFoundError):
            self.run_runner("miniprot", genome=self.dir / "nope.fasta")


@unittest.skipUnless(importlib.util.find_spec("yaml") and (HERE.parents[1] / "metapackage_workflow" / ".pixi" / "envs" / "busco" / "config" / "species").is_dir(),
                     "needs pyyaml and the busco env")
class TestAugustusSpecies(unittest.TestCase):
    def test_every_configured_model_exists_in_the_busco_env(self):
        import yaml
        cfg = yaml.safe_load((HERE.parent / "config" / "config.yaml").read_text())["busco_compare"]
        have = {p.name for p in (HERE.parents[1] / "metapackage_workflow" / ".pixi" / "envs" / "busco" / "config" / "species").iterdir()}
        missing = {k: v for k, v in cfg["augustus_species"].items() if v not in have}
        for arm in cfg["arms"].values():
            if arm.get("species") not in (None, "", "by_clade") and arm["species"] not in have:
                missing[arm["species"]] = arm["species"]
        self.assertEqual(missing, {}, "names are case-sensitive")


class TestMemorySampler(unittest.TestCase):
    def test_own_process_tree(self):
        self.assertGreater(bcr.descendants_rss_mb(os.getpid()), 1.0)
        self.assertEqual(bcr.descendants_rss_mb(2 ** 22 + 12345), 0.0)

    def test_tag_headers_only_when_needed(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "busco_sequences" / "multi_copy_busco_sequences"
            folder.mkdir(parents=True)
            (folder / "7at2759.faa").write_text(">c1:1-9|+\nAAA\n>c2:5-20|-\nCCC\n")
            (folder / "8at2759.faa").write_text(">8at2759_9_0:ab|c1:1-9|+\nAAA\n")
            self.assertEqual(bcr.tag_headers(tmp, "augustus"), 2)
            self.assertEqual((folder / "7at2759.faa").read_text().splitlines()[::2], [">7at2759_0:augustus|c1:1-9|+", ">7at2759_1:augustus|c2:5-20|-"])
            self.assertTrue((folder / "8at2759.faa").read_text().startswith(">8at2759_9_0:ab"))


if __name__ == "__main__":
    unittest.main()
