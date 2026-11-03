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
import build_annotation_qc as bq  # noqa: E402
import synthetic_run  # noqa: E402

NARRATIVE = HERE.parents[1] / "tree_workflow" / "scripts"


class TestBuilder(unittest.TestCase):
    def test_notebook_is_valid_and_code_parses(self):
        nb = bq.notebook()
        self.assertEqual(nb["nbformat"], 4)
        for cell in nb["cells"]:
            if cell["cell_type"] == "code":
                src = "".join(cell["source"]).replace("%matplotlib inline", "")
                ast.parse(src)
        tagged = [c for c in nb["cells"] if "findings-top" in c["metadata"].get("tags", [])]
        self.assertEqual(len(tagged), 2)

    def test_committed_template_matches_the_builder(self):
        committed = json.loads((HERE.parent / "notebooks" / "annotation_qc.ipynb").read_text())
        built = bq.notebook()
        strip = lambda nb: [(c["cell_type"], "".join(c["source"])) for c in nb["cells"]]
        self.assertEqual(strip(committed), strip(built), "run: python notebooks/build_annotation_qc.py")


@unittest.skipUnless(importlib.util.find_spec("nbconvert") and importlib.util.find_spec("matplotlib") and importlib.util.find_spec("ipykernel"),
                     "needs nbconvert, matplotlib and ipykernel")
class TestExecution(unittest.TestCase):
    def test_runs_on_a_synthetic_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            ann = synthetic_run.build(tmp)
            params = {"label": "synthetic", "annotation_dir": str(ann), "out_dir": str(tmp / "tables"), "narrative_dir": str(NARRATIVE),
                      "target_per_genome": 20, "export_markers": 50}
            (tmp / "p.json").write_text(json.dumps(params))
            template = HERE.parent / "notebooks" / "annotation_qc.ipynb"
            env = dict(os.environ, NB_PARAMS=str(tmp / "p.json"), MPLBACKEND="Agg", JUPYTER_RUNTIME_DIR=str(tmp / "rt"), IPYTHONDIR=str(tmp / "ip"))
            result = subprocess.run([sys.executable, "-m", "nbconvert", "--to", "notebook", "--execute", str(template), "--output", "out.ipynb",
                                     "--output-dir", str(tmp)], env=env, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr[-3000:])
            nb = json.loads((tmp / "out.ipynb").read_text())
            errors = [o for c in nb["cells"] if c["cell_type"] == "code" for o in c.get("outputs", []) if o["output_type"] == "error"]
            self.assertEqual(errors, [])
            findings = (tmp / "tables" / "findings.tsv").read_text().splitlines()
            self.assertGreaterEqual(len(findings), 5)
            for name in ("completeness_scatter.png", "greedy_curves.png", "prevalence.png"):
                self.assertTrue((tmp / "tables" / name).exists(), name)


if __name__ == "__main__":
    unittest.main()
