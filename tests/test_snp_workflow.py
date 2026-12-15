"""Small synthetic checks only; do not require or export participant data."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from statsmodels.discrete.discrete_model import Logit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "04_snp_association"))
for n in (5, 7):
    sys.path.insert(0, str(ROOT / "03_extended_data" / f"0{n}_Extended_Data_Fig_{n}"))

from family_models import conditional_design, fit_conditional, fit_site, species_mapping
import run_remaining_logistic as discovery
import validation477_logistic as validation
from snp_clumping import select_leads
import plot_Extended_Data_Fig_5 as plots
from plot_Extended_Data_Fig_7 import count_events


class TestModels(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(21)
        n = 200
        self.data = pd.DataFrame({
            "spid": [f"demo{i}" for i in range(n)], "family_sf_id": np.arange(n) // 2,
            "asd": np.arange(n) % 2, "MAF": rng.random(n),
            "sex": rng.choice(["Male", "Female"], n),
            "WGS_batch": rng.choice(["plate1", "plate2", "plate3"], n),
            "WGS_depth": rng.normal(30, 2, n),
            "age_at_registration_years": rng.uniform(4, 16, n),
            "lgRA": rng.uniform(-3, 0, n),
        })

    def test_conditional_equals_pair_differences(self):
        design = conditional_design(self.data)
        self.assertNotIn("Intercept", design)
        self.assertIn("lgRA", design)
        self.assertEqual(sum("WGS_batch" in col for col in design), 2)
        diff = design.to_numpy()[1::2] - design.to_numpy()[::2]
        expected = Logit(np.ones(len(diff)), diff).fit(disp=False)
        fitted = fit_conditional(self.data)
        np.testing.assert_allclose(fitted.params, expected.params, atol=0.002)
        np.testing.assert_allclose(fitted.pvalues, expected.pvalues, atol=0.002)

    def test_discovery_and_validation(self):
        with TemporaryDirectory() as folder:
            site = Path(folder) / "example-1.txt"
            mapping = Path(folder) / "map.tsv"
            mapping.write_text("scaffold\tSpecies\nexample\tdemo_species\n", encoding="ascii")
            frame = self.data.copy()
            frame["A"] = (frame["MAF"] * 90).round() + 10
            frame["C"] = 100 - frame.A
            frame["T"] = frame["G"] = 0
            frame["MAF"] = frame.A / 100
            frame.to_csv(site, sep="\t", index=False)
            discovery.init_worker("example", species_mapping(mapping).to_dict(), None, None)
            result = discovery.process_snp(site)
            other = validation.process_snp(site, {"example-1": "A"})
            self.assertEqual(result["model_type"], "CLR")
            self.assertEqual(result["global_major"], "A")
            self.assertEqual(result["n_model"], len(frame))
            self.assertTrue(other["lgRA_adjusted"])
            self.assertEqual(other["model_type"], "CLR")
            self.assertAlmostEqual(result["coef"], other["coef"], places=5)
            other_base = validation.process_snp(site, {"example-1": "C"})
            self.assertAlmostEqual(other_base["coef"], -result["coef"], places=4)
            with self.assertRaisesRegex(ValueError, "lgRA"):
                fit_site(frame.drop(columns="lgRA"))
            frame.loc[0, "lgRA"] = np.nan
            self.assertEqual(fit_site(frame)["n_model"], len(frame) - 2)
            frame.loc[2, ["A", "C", "T", "G"]] = 0
            self.assertEqual(fit_site(frame)["n_model"], len(frame) - 4)

    def test_same_fallback(self):
        with patch("family_models.fit_conditional", side_effect=ValueError("mock failure")):
            frame = self.data.assign(A=60 + np.arange(200) % 35, C=40 - np.arange(200) % 35, T=0, G=0)
            a, b = discovery.fit_counts(frame), validation.fit_counts(frame, "A")
        self.assertEqual(a["model_type"], "Penalized")
        self.assertIn("mock failure", a["conditional_error"])
        # A coefficient shrunk to zero can have an undefined P value in both fits.
        pd.testing.assert_series_equal(pd.Series(a), pd.Series(b))
        self.assertEqual(a["n_model"], len(self.data))

    def test_clump_inverse_and_keep_unrelated(self):
        a = self.data.MAF
        leads = select_leads({"a": a, "negative": (1 - a).iloc[::-1],
                              "positive": a * .8, "other": self.data.lgRA})
        self.assertEqual(leads, ["a", "other"])


class TestPlots(unittest.TestCase):
    def test_all_points_and_input_guards(self):
        p = [0, 1e-320, 1e-300, .42, .42, .42, .42, 1]
        table = pd.DataFrame({"scaffold": "s", "position": np.arange(1, 9), "pvalue": p,
                              **{k: "mock" for k in plots.TAXONOMY}})
        with TemporaryDirectory() as folder:
            site = Path(folder) / "sites.tsv"
            genes = Path(folder) / "genes.tsv"
            genes.write_text("SNP\tgene\ns-1\tgene\n", encoding="ascii")
            table.to_csv(site, sep="\t", index=False)
            qq, frame, threshold, _ = plots.read_inputs(site, genes, len(p))
            np.testing.assert_array_equal(qq, p)
            self.assertEqual(threshold, .05 / len(p))
            self.assertEqual(len(frame), len(p))
            x, y, *_ = plots.prepare_qq(qq)
            self.assertTrue(y[0] > y[1] > y[2])
            self.assertEqual(len(x), len(p))
            self.assertTrue(np.isfinite(y).all())
            fig, ax = plots.plt.subplots()
            try:
                with patch.object(plots, "CHUNK_SIZE", 3):
                    self.assertEqual(plots.draw_points(ax, x, y), len(p))
                self.assertEqual(len(ax.lines), 3)
            finally:
                plots.plt.close(fig)
            with self.assertRaises(ValueError):
                plots.read_inputs(site, genes, len(p) + 1)
            for key, value in [("position", 1), ("pvalue", np.nan), ("pvalue", 1.1)]:
                bad = table.copy()
                bad.loc[1, key] = value
                bad.to_csv(site, sep="\t", index=False)
                with self.assertRaises(ValueError):
                    plots.read_inputs(site, genes)

    def test_random_sets_include_upper_tail(self):
        x, counts = count_events([0, 0, 59, 60, 61, 66, 75])
        self.assertEqual(len(x), 6)
        self.assertEqual(counts.sum(), 7)
        self.assertEqual(counts[x >= 66].sum(), 2)
        with self.assertRaises(ValueError):
            count_events([0, np.nan])


if __name__ == "__main__":
    unittest.main()
