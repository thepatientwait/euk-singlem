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
import build_busco_predictor as bb  # noqa: E402
import busco_compare as bcmp  # noqa: E402
import synthetic_busco_compare as syn  # noqa: E402

NARRATIVE = HERE.parents[1] / "tree_workflow" / "scripts"
HAVE_TOOLS = bool(importlib.util.find_spec("nbconvert") and importlib.util.find_spec("matplotlib") and importlib.util.find_spec("ipykernel") and importlib.util.find_spec("yaml"))


class TestBuilder(unittest.TestCase):
    def test_valid_notebook_and_template_in_sync(self):
        nb = bb.notebook()
        for cell in nb["cells"]:
            if cell["cell_type"] == "code":
                ast.parse("".join(cell["source"]).replace("%matplotlib inline", ""))
        committed = json.loads((HERE.parent / "notebooks" / "busco_predictor.ipynb").read_text())
        strip = lambda n: [(c["cell_type"], "".join(c["source"])) for c in n["cells"]]       # noqa: E731
        self.assertEqual(strip(committed), strip(nb), "run: python notebooks/build_busco_predictor.py")

    def test_required_sections(self):
        text = "\n".join("".join(c["source"]) for c in bb.notebook()["cells"] if c["cell_type"] == "markdown")
        for heading in ("The panel", "Gain over miniprot", "Which markers", "Do the predictors agree", "Ceiling", "Cost", "Bin Chicken", "decision rule", "Limitations", "Key findings"):
            self.assertIn(heading, text)


@unittest.skipUnless(HAVE_TOOLS, "needs nbconvert, matplotlib, ipykernel and pyyaml")
class TestExecution(unittest.TestCase):
    def execute(self, tmp, paths, predictors, ceiling):
        import yaml
        cfg = yaml.safe_load((HERE.parent / "config" / "config.yaml").read_text())["busco_compare"]
        bc_dir = tmp / "bc"
        bcmp.main(["collect", "--panel", str(paths["panel"]), "--runs", str(paths["runs"]), "--out-dir", str(bc_dir), "--predictors", *predictors])
        bcmp.main(["compare", "--panel", str(paths["panel"]), "--runs", str(paths["runs"]), "--out-dir", str(bc_dir), "--markers", str(bc_dir / "markers_long.tsv"),
                   "--predictors", *predictors] + (["--ceiling-dir", str(paths["ceiling"])] if ceiling else []))
        (bc_dir / "panel.tsv").write_text(Path(paths["panel"]).read_text())
        params = {"label": "synthetic", "bc_dir": str(bc_dir), "phase2": str(paths["phase2"]), "out_dir": str(tmp / "tables"), "narrative_dir": str(NARRATIVE),
                  "scripts_dir": str(HERE.parent / "scripts"), "has_ceiling": ceiling, "baseline": "miniprot", "skip_phyla": ["Chordata"],
                  "config": {k: cfg[k] for k in ("pass_thresholds", "decision", "bootstrap", "max_hours", "seed", "busco_version", "lineage")} | {"arms": {p: {} for p in predictors}}}
        params["config"]["bootstrap"] = 100
        (tmp / "p.json").write_text(json.dumps(params))
        env = dict(os.environ, NB_PARAMS=str(tmp / "p.json"), MPLBACKEND="Agg", JUPYTER_RUNTIME_DIR=str(tmp / "rt"), IPYTHONDIR=str(tmp / "ip"),
                   MPLCONFIGDIR=str(tmp / "mpl"))
        result = subprocess.run([sys.executable, "-m", "nbconvert", "--to", "notebook", "--execute", str(HERE.parent / "notebooks" / "busco_predictor.ipynb"),
                                 "--output", "out.ipynb", "--output-dir", str(tmp)], env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr[-4000:])
        nb = json.loads((tmp / "out.ipynb").read_text())
        errors = [o for c in nb["cells"] if c["cell_type"] == "code" for o in c.get("outputs", []) if o["output_type"] == "error"]
        self.assertEqual(errors, [])
        return nb

    def test_runs_on_synthetic_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            paths = syn.build(tmp / "data", per_group=25)
            self.execute(tmp, paths, syn.PREDICTORS, ceiling=True)
            tables = tmp / "tables"
            findings = (tables / "findings.csv").read_text().splitlines()
            self.assertGreaterEqual(len(findings), 8)
            self.assertIn("Decision rule", "\n".join(findings))
            for name in ("panel", "single_by_group", "gain_over_baseline", "pass_rates", "occupancy_heatmap", "agreement", "ceiling", "cost_vs_size", "bin_chicken_markers"):
                self.assertTrue((tables / f"{name}.png").exists(), name)
                self.assertTrue((tables / f"{name}.svg").exists(), name)
            for name in ("headline_by_major_group", "gain_over_baseline_by_major_group", "pass_rate_by_major_group", "agreement_pairs", "ceiling_by_predictor", "phase2_projection",
                         "phase2_projection_all_genomes", "bin_chicken_headline", "decision_ranking"):
                self.assertTrue((tables / f"{name}.csv").exists(), name)
            ranking = (tables / "decision_ranking.csv").read_text()
            self.assertIn("augustus", ranking)

    def test_runs_with_two_predictors_and_no_ceiling(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            paths = syn.build(tmp / "data", per_group=6)
            self.execute(tmp, paths, ["miniprot", "metaeuk"], ceiling=False)
            self.assertTrue((tmp / "tables" / "findings.csv").exists())
            self.assertFalse((tmp / "tables" / "ceiling.png").exists())


if __name__ == "__main__":
    unittest.main()
