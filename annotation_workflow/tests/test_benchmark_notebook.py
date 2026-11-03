import ast
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "notebooks"))
sys.path.insert(0, str(HERE.parent / "scripts"))
import build_annotator_benchmark as bb  # noqa: E402
import collect_benchmark as cb  # noqa: E402
import synthetic_benchmark  # noqa: E402

NARRATIVE = HERE.parents[1] / "tree_workflow" / "scripts"


class TestCollect(unittest.TestCase):
    def test_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = synthetic_benchmark.build(Path(tmp), n_genomes=3)
            rows = cb.read_rows(root / "summary.tsv")
            self.assertEqual(len(rows), 3 * 4)
            self.assertEqual({r["tool"] for r in rows}, set(synthetic_benchmark.TOOLS))
            self.assertEqual(rows[0]["truth_single"], "40")
            runtime = cb.read_rows(root / "runtime.tsv")
            self.assertEqual(len(runtime), 12)
            self.assertIn("seconds", runtime[0])
            self.assertEqual(len(cb.read_rows(root / "per_og.tsv")), (40 + 40 + 5) * 4)       # the last genome has 5 markers


class TestBuilder(unittest.TestCase):
    def test_valid_notebook_and_template_in_sync(self):
        nb = bb.notebook()
        for cell in nb["cells"]:
            if cell["cell_type"] == "code":
                ast.parse("".join(cell["source"]).replace("%matplotlib inline", ""))
        committed = json.loads((HERE.parent / "notebooks" / "annotator_benchmark.ipynb").read_text())
        strip = lambda n: [(c["cell_type"], "".join(c["source"])) for c in n["cells"]]
        self.assertEqual(strip(committed), strip(nb), "run: python notebooks/build_annotator_benchmark.py")


@unittest.skipUnless(importlib.util.find_spec("nbconvert") and importlib.util.find_spec("matplotlib") and importlib.util.find_spec("ipykernel"),
                     "needs nbconvert, matplotlib and ipykernel")
class TestExecution(unittest.TestCase):
    def test_runs_on_synthetic_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            root = synthetic_benchmark.build(tmp / "bm")
            params = {"label": "synthetic", "benchmark_dir": str(root), "out_dir": str(tmp / "tables"), "narrative_dir": str(NARRATIVE),
                      "pipeline_tool": "miniprot", "total_genome_mb": 100000}
            (tmp / "p.json").write_text(json.dumps(params))
            env = dict(os.environ, NB_PARAMS=str(tmp / "p.json"), MPLBACKEND="Agg", JUPYTER_RUNTIME_DIR=str(tmp / "rt"), IPYTHONDIR=str(tmp / "ip"))
            result = subprocess.run([sys.executable, "-m", "nbconvert", "--to", "notebook", "--execute",
                                     str(HERE.parent / "notebooks" / "annotator_benchmark.ipynb"), "--output", "out.ipynb", "--output-dir", str(tmp)],
                                    env=env, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr[-3000:])
            nb = json.loads((tmp / "out.ipynb").read_text())
            errors = [o for c in nb["cells"] if c["cell_type"] == "code" for o in c.get("outputs", []) if o["output_type"] == "error"]
            self.assertEqual(errors, [])
            self.assertGreaterEqual(len((tmp / "tables" / "findings.tsv").read_text().splitlines()), 3)
            for name in ("recall_heatmap.png", "structure.png", "by_refset.png", "complementarity.png", "cost.png"):
                self.assertTrue((tmp / "tables" / name).exists(), name)


if __name__ == "__main__":
    unittest.main()
