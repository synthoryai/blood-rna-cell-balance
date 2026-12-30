import json
from pathlib import Path
import unittest

import numpy as np

import study


class BloodTests(unittest.TestCase):
    def test_against_direct_residuals(self):
        a = np.random.default_rng(37).normal(size=(150, 13))
        a[:, 1] = a[:, 1] > 0
        a[:, 12] += .7 * a[:, 5] + a[:, 0]
        a[:, 8] += 3 * a[:, 0]
        centered = a - a.mean(axis=0)
        actual = study.adjusted_correlations(centered.T @ centered)
        x = np.column_stack([np.ones(len(a)), a[:, :2], a[:, 2:5].mean(axis=1)])
        y = np.column_stack([a[:, 5:11].mean(axis=1), a[:, 11:], a[:, 11] - a[:, 12]])
        residual = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
        np.testing.assert_allclose(actual, np.corrcoef(residual.T)[0, 1:], atol=1e-12, rtol=0)

    def test_reject_singular_or_nonfinite(self):
        for mat in (np.ones((13, 13)), np.full((13, 13), np.nan), np.eye(12)):
            with self.assertRaises(ValueError):
                study.adjusted_correlations(mat)

    def test_mapping_requires_unique_exact_match(self):
        lines = ["ID\tGene title\tGene symbol\tGene ID\n"]
        lines += [f"{cluster}\tname\t{symbol}\t{gid}\n" for symbol, gid, cluster in study.MARKERS]
        self.assertEqual(study.verify_mapping(lines), 9)
        for invalid in (lines[:-1], lines + lines[-1:], lines[:-1] + ["x\tname\tSH2D1B\t117157\n"]):
            with self.assertRaises(ValueError):
                study.verify_mapping(invalid)

    def test_frozen_sign_and_eligibility(self):
        folder = Path(__file__).parent
        for site, enrolled in [("austin", 138), ("vancouver", 197)]:
            data = json.loads((folder / "inputs" / f"{site}.json").read_bytes())
            result = study.estimate(data, enrolled)
            self.assertEqual(result["n"], 132 if site == "austin" else 197)
            self.assertLess(result["r_high"], -.10)
            self.assertEqual(result["theta_low"], -result["r_high"])
            data["variables"].reverse()
            with self.assertRaises(ValueError):
                study.estimate(data, enrolled)

    def test_sample_floor_and_strict_inequalities(self):
        high = dict(n=127, theta_low=.11, theta_high=.4)
        self.assertEqual(study.decision(high, high), "Supported")
        self.assertEqual(study.decision(high, high | dict(n=126)), "Inconclusive")
        self.assertEqual(study.decision(high, high | dict(theta_low=.10)), "Inconclusive")
        self.assertEqual(study.decision(high, high | dict(theta_low=-.2, theta_high=.09)), "Weakened")
