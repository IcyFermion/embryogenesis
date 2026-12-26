"""Tests for the inheritance-strength sweep (``simulated_embryo_strength``).

Run from the repository root: ``python -m unittest terminal_pareto.test_simulated_embryo_strength``.
"""

import unittest

import numpy as np
import pandas as pd

from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_strength as ss

SMALL = se.Settings(n_cells=120)


class StrengthTest(unittest.TestCase):
    def test_front_fraction_matches_readouts(self):
        embryo = se.grow(0.1, 3, SMALL)
        index = lm.build_lineage_tree_index(se.lineage_json(embryo))
        children = [embryo.names[k] for k in embryo.terminal]
        parents = [embryo.names[k] for k in embryo.parent[embryo.terminal]]
        travel, state = se.cost_matrices(embryo, se.ar1_states(embryo.parent, se.state_noise(embryo, SMALL), 0.6))
        full = se.readouts(travel, state, children, parents, index, identity="test:full")
        light = ss.front_fraction(travel, state, children, parents, index, identity="test:light")
        self.assertEqual(light["d_LP"], full["d_LP"])
        self.assertEqual(light["d_full_random"], full["d_full_random"])
        self.assertAlmostEqual(light["front_fraction"], full["d_LP"] / full["d_full_random"], places=15)

    def test_levels_include_the_calibrated_values(self):
        D, rho = ss.levels(dict(D_star=0.1, rho=dict(state_q1=0.79, state_median=0.6, state_q3=0.32)))
        self.assertEqual(sorted(D), list(ss.D_MULTIPLES))
        self.assertAlmostEqual(D[2.0], 0.2)
        self.assertEqual(rho["state_median"], 0.6)
        self.assertEqual(list(rho.values()), sorted(rho.values()))

    def test_gate_compares_shared_settings(self):
        sims = pd.DataFrame(dict(seed=[0, 0], D_multiple=[1.0, 4.0], rho_label=["state_median", "state_median"],
                                 d_LP=[0.2, 0.9], d_full_random=[4.0, 5.0]))
        neutral = pd.DataFrame(dict(seed=[0], D_level=["matched"], rho_level=["matched"], d_LP=[0.2],
                                    d_full_random=[4.0 * (1 + 1e-6)]))
        check = ss.gate(sims, neutral)
        self.assertEqual(check["settings"], 1)
        self.assertEqual(check["max_relative_difference"]["d_LP"], 0.0)
        self.assertAlmostEqual(check["max_relative_difference"]["d_full_random"], 1e-6 / (1 + 1e-6), places=12)


if __name__ == "__main__":
    unittest.main()
