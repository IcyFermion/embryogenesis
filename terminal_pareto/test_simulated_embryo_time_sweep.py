"""Tests for the lineage-time strength sweep (``simulated_embryo_time_sweep``).

Run from the repository root: ``python -m unittest terminal_pareto.test_simulated_embryo_time_sweep``.
"""

import unittest

import numpy as np
import pandas as pd

from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_time_sweep as ts

SMALL = se.Settings(n_cells=120)


class TimeSweepTest(unittest.TestCase):
    def test_light_readouts_match_full_readouts(self):
        embryo = se.grow(0.1, 3, SMALL)
        index = lm.build_lineage_tree_index(se.lineage_json(embryo))
        children = [embryo.names[k] for k in embryo.terminal]
        parents = [embryo.names[k] for k in embryo.parent[embryo.terminal]]
        travel, state = se.cost_matrices(embryo, sc.LineageTime(embryo, SMALL).states(0.9, 1.3))
        full = se.readouts(travel, state, children, parents, index, identity="test:full")
        light = ts.light_readouts(travel, state, children, parents, index, identity="test:light")
        for name in ("d_LP", "d_CP", "d_full_random", "u_L", "similarity_travel", "similarity_state",
                     "max_similarity", "natural_travel_z", "natural_state_z"):
            self.assertEqual(light[name], full[name], name)
        self.assertAlmostEqual(light["front_fraction"], full["d_LP"] / full["d_full_random"], places=15)

    def test_no_decay_level_ignores_time(self):
        embryo = se.grow(0.1, 3, SMALL)
        model = sc.LineageTime(embryo, SMALL)
        np.testing.assert_allclose(model.covariance(0.9, ts.ELL_NO_DECAY), 0.9 ** model.path, rtol=1e-9)

    def test_levels_order_from_strong_to_weak_inheritance(self):
        D, ell = ts.levels(0.1, dict(state_q1=2.1, state_median=1.32, state_q3=0.88))
        self.assertEqual(sorted(D), list(ts.D_MULTIPLES))
        self.assertAlmostEqual(D[4.0], 0.4)
        self.assertEqual(list(ell)[0], "inf")
        self.assertEqual(ell["state_median"], 1.32)
        self.assertEqual(list(ell.values()), sorted(ell.values(), reverse=True))

    def test_gate_uses_the_matched_setting(self):
        sims = pd.DataFrame(dict(seed=[0, 0], D_multiple=[1.0, 2.0], ell_label=["state_median", "state_median"],
                                 d_LP=[0.2, 0.9], d_CP=[1.0, 1.0], d_full_random=[4.0, 5.0], u_L=[0.4, 0.5]))
        cohort = pd.DataFrame(dict(source=["lineage-time", "neutral/none"], seed=[0, 0], d_LP=[0.2, 7.0],
                                   d_CP=[1.0, 7.0], d_full_random=[4.0 * (1 + 1e-6), 7.0], u_L=[0.4, 7.0]))
        check = ts.gate(sims, cohort)
        self.assertEqual(check["embryos"], 1)
        self.assertEqual(check["max_relative_difference"]["d_LP"], 0.0)
        self.assertAlmostEqual(check["max_relative_difference"]["d_full_random"], 1e-6 / (1 + 1e-6), places=12)

    def test_crossing_interpolates_in_log(self):
        self.assertAlmostEqual(ts.crossing([0.2, 0.4, 0.6], [1e-4, 1e-3, 1e-2], 1e-3), 0.4)
        self.assertAlmostEqual(ts.crossing([0.0, 1.0], [1e-4, 1e-2], 1e-3), 0.5)
        self.assertIsNone(ts.crossing([0.0, 1.0], [1e-4, 1e-3], 1e-1))


if __name__ == "__main__":
    unittest.main()
