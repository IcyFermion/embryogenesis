import json
import unittest

import numpy as np
import pandas as pd

from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_chimera as ch
from terminal_pareto import simulated_embryo_cohort as sc


class SyntheticTreeTest(unittest.TestCase):
    def test_path_matrix_counts_divisions(self):
        # root 0 -> 1, 2; 1 -> 3, 4; 2 -> 5
        parent = np.array([-1, 0, 0, 1, 1, 2])
        path = ch.path_matrix(parent)
        self.assertEqual(path[3, 4], 2)
        self.assertEqual(path[3, 5], 4)
        self.assertEqual(path[0, 5], 2)
        self.assertTrue((np.diag(path) == 0).all())
        np.testing.assert_array_equal(path, path.T)

    def test_untracked_cells_are_placed_from_their_daughters(self):
        cells = ["P", "A", "B"]
        parent = np.array([-1, 0, 0])
        frames = [(20, {"A": 10, "B": 12}, {"A": 20, "B": 20}), (20, {"P": 2, "A": 10, "B": 12}, {"P": 9, "A": 20, "B": 20})]
        ends = np.array([False, True, True])
        times = ch.middle_times(cells, parent, ends, frames)
        # P untracked in the first embryo: divides at 9, lives 8 time points as in the second (2-9)
        np.testing.assert_allclose(times[0], ((2 + 9) / 2 - 20 + (2 + 9) / 2 - 20) / 2)
        np.testing.assert_allclose(times[1], (10 + 20) / 2 - 20)

    def test_lineage_time_states_are_zscored_and_tighten_with_strength(self):
        parent = np.array([-1, 0, 0, 1, 1, 2, 2])
        path = ch.path_matrix(parent)
        time = np.array([0.0, 1, 1, 2, 2, 2, 2])
        gap2 = (time[:, None] - time[None, :]) ** 2
        noise = np.random.default_rng(0).standard_normal((7, 400))
        weak = ch.lineage_time_states(path, gap2, noise, 0.3, 0.3)
        strong = ch.lineage_time_states(path, gap2, noise, 0.99, 5.0)
        np.testing.assert_allclose(strong.mean(axis=0), 0, atol=1e-12)
        np.testing.assert_allclose(strong.std(axis=0), 1)
        mothers, terminal, sisters = np.array([1, 1, 2, 2]), np.array([3, 4, 5, 6]), np.array([[0, 1], [2, 3]])
        self.assertLess(ch.edge_and_sister_medians(strong, mothers, terminal, sisters, 400)[0],
                        ch.edge_and_sister_medians(weak, mothers, terminal, sisters, 400)[0])


class RealTreeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tree = ch.RealTree()

    def test_tree_matches_the_cohort(self):
        tree = self.tree
        self.assertEqual(len(tree.terminal), 275)
        self.assertEqual(tree.cells[0], "P0")
        self.assertTrue(np.all(tree.parent[1:] < np.arange(1, len(tree.cells))))
        paths = sc.path_lengths([tree.chain(c) for c in tree.children[:40]])
        np.testing.assert_array_equal(paths, tree.terminal_paths[:40, :40])
        self.assertEqual(len(tree.sisters), 103)

    def test_real_states_reproduce_every_real_reference(self):
        row, worst = ch.gate_real(self.tree)
        self.assertLess(max(worst.values()), ch.GATE_TOL)
        self.assertAlmostEqual(row["own_closest"], 0.16, places=12)

    def test_simulated_rows_regenerate_the_runs(self):
        record = json.loads((ch.FIELD_RUN / "provenance.json").read_text())
        time_model = json.loads((ch.COHORT_RUN / "provenance.json").read_text())["lineage_time"]
        neutral = pd.read_csv(ch.NEUTRAL_RUN / "simulated_readouts.csv")
        matched = neutral[(neutral.D_level == "matched") & (neutral.rho_level == "matched") & (neutral.seed == 0)]
        rows = ch._simulated_task((0, record, time_model, float(matched.rho.iloc[0]), se.Settings()))
        cohort = pd.read_csv(ch.COHORT_RUN / "simulated_cohort.csv")
        lt = cohort[(cohort.source == "lineage-time") & (cohort.seed == 0)].iloc[0]
        nt = cohort[(cohort.source == "neutral/none") & (cohort.seed == 0)].iloc[0]
        for column in ("own_closest", "front_fraction", "sister_cost", "neighbour_state_ratio"):
            self.assertAlmostEqual(rows[0][column], lt[column], places=12)
        for column in ("own_closest", "sister_cost", "neighbour_state_ratio"):
            self.assertAlmostEqual(rows[1][column], nt[column], places=12)
        self.assertAlmostEqual(rows[1]["d_LP"], matched.d_LP.iloc[0], places=12)

    def test_forest_round_analysis_reproduces_the_cached_references(self):
        _, worst = ch.gate_forest(ch.RealForest(self.tree.unit))
        self.assertLess(worst, ch.GATE_TOL)


if __name__ == "__main__":
    unittest.main()
