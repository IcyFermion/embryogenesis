import unittest

import numpy as np
import pandas as pd

from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_panels as sp


class HelperTests(unittest.TestCase):
    def test_matched_cohort_slots(self):
        parents = np.repeat(np.arange(300), 2)[:550]
        parents = np.r_[parents, np.arange(300, 330)]
        a, b = sp.matched_cohort(parents, 3), sp.matched_cohort(parents, 3)
        np.testing.assert_array_equal(a, b)
        mothers, counts = np.unique(parents[a], return_counts=True)
        self.assertEqual(len(a), 275)
        self.assertEqual(len(mothers), 172)
        self.assertEqual(int((counts == 2).sum()), 103)
        self.assertIsNone(sp.matched_cohort(np.arange(100), 0))

    def test_identical_states_are_fully_recognised(self):
        rng = np.random.default_rng(0)
        mothers = rng.normal(size=(6, 5))
        inverse = np.array([0, 0, 1, 2, 2, 3, 4, 5])
        out = sp.recognition_readouts(mothers, mothers[inverse], inverse, sp.sister_pairs(inverse))
        self.assertEqual(out["own_closest"], 1.0)
        self.assertEqual(out["retention_state"], 1.0)
        self.assertEqual(out["median_rank"], 1.0)
        self.assertAlmostEqual(out["edge_cost"], 0.0, places=12)
        self.assertAlmostEqual(out["sister_cost"], 0.0, places=12)

    def test_rank_map_keeps_order_and_takes_real_values(self):
        rng = np.random.default_rng(1)
        values, real = rng.normal(size=(40, 3)), rng.exponential(size=(40, 3))
        mapped = sp.rank_map(values, np.sort(real, axis=0))
        np.testing.assert_array_equal(np.sort(mapped, axis=0), np.sort(real, axis=0))
        np.testing.assert_array_equal(mapped.argsort(axis=0), values.argsort(axis=0))

    def test_correlation_factor(self):
        rng = np.random.default_rng(2)
        x = rng.normal(size=(200, 4))
        x[:, 1] += x[:, 0]
        x[:, 3] = 1.5  # constant column stays independent
        factor, shrinkage = sp.correlation_factor(x)
        corr = factor @ factor.T
        np.testing.assert_allclose(np.diag(corr), 1.0, atol=1e-12)
        self.assertGreater(corr[0, 1], 0.5)
        np.testing.assert_allclose(corr[3], [0, 0, 0, 1], atol=1e-12)
        self.assertTrue(0 <= shrinkage <= 1)


class GateTests(unittest.TestCase):
    def test_real_gate(self):
        real = sp.RealCohort()
        panels = {name: real.panel(name) for name in sp.PANELS}
        rows = {name: real.readouts(panels[name]) for name in sp.PANELS}
        gate = sp.real_gate(real, panels, rows)
        self.assertLess(gate["pipeline_cost_deviation"], 1e-12)
        self.assertEqual(len(real.random_keys()), sp.N_RANDOM_PANELS)

    def test_original_states_reproduce_cohort_run(self):
        D, original = sp.original_params()
        embryo = se.grow(D, 0)
        generator = sp.Generator(embryo, 20)
        saved = pd.read_csv(sp.COHORT_RUN / "simulated_cohort.csv").set_index(["source", "seed"])["own_closest"]
        for model, source in (("neutral", "neutral/none"), ("lineage-time", "lineage-time")):
            self.assertAlmostEqual(sp.full_recognition(generator, model, original[model]), saved.loc[(source, 0)],
                                   places=12)


if __name__ == "__main__":
    unittest.main()
