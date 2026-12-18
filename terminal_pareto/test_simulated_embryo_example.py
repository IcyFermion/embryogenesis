"""Tests for the representative simulated embryo (``simulated_embryo_example``).

Run from the repository root: ``python -m unittest terminal_pareto.test_simulated_embryo_example``.
"""

import unittest

import numpy as np
import pandas as pd

from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_example as ex
from terminal_pareto import simulated_embryo_time_sweep as ts

SMALL = se.Settings(n_cells=120)


class ExampleTest(unittest.TestCase):
    def test_select_takes_the_ranked_embryo_at_the_matched_setting(self):
        sims = pd.DataFrame(dict(seed=[0, 1, 2, 3, 4], D_multiple=[1.0, 1.0, 1.0, 2.0, 1.0],
                                 ell_label=["state_median"] * 3 + ["state_median", "inf"],
                                 front_fraction=[0.3, 0.1, 0.1, 0.0, 0.0]))
        self.assertEqual(int(ex.select(sims, rank=0).seed), 1)  # tie at 0.1 broken by seed
        self.assertEqual(int(ex.select(sims, rank=2).seed), 0)

    def test_example_matches_the_sweep_readouts(self):
        front, clouds, metrics = ex.example(3, 0.1, 0.9, 1.3, SMALL, identity="test:example")
        embryo = se.grow(0.1, 3, SMALL)
        travel, state = se.cost_matrices(embryo, sc.LineageTime(embryo, SMALL).states(0.9, 1.3))
        index = lm.build_lineage_tree_index(se.lineage_json(embryo))
        light = ts.light_readouts(travel, state, [embryo.names[k] for k in embryo.terminal],
                                  [embryo.names[k] for k in embryo.parent[embryo.terminal]], index, identity="test:light")
        for name in ex.GATED + ("front_fraction", "similarity_state", "max_similarity"):
            self.assertEqual(metrics[name], light[name], name)
        self.assertEqual(len(front), se.INTERVALS + 1)
        self.assertEqual(sorted(clouds.family.unique()), sorted(se.FAMILIES))
        self.assertEqual((clouds.family == "full_random").sum(), se.FAMILIES["full_random"][2])
        nearest = front.iloc[metrics["nearest_index"]]
        self.assertAlmostEqual(np.hypot(nearest.D1 - metrics["natural_D1"], nearest.D2 - metrics["natural_D2"]),
                               metrics["d_LP"], places=12)


if __name__ == "__main__":
    unittest.main()
