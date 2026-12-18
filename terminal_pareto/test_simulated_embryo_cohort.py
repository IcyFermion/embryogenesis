"""Fast checks of the whole-cohort statistics and the lineage-time state model (small embryos only)."""

import unittest

import numpy as np

from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc

SMALL = se.Settings(n_cells=96)


class CohortTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.embryo = se.grow(0.1, 3, SMALL)
        cls.model = sc.LineageTime(cls.embryo, SMALL)

    def test_path_lengths(self):
        names = ["S00", "S01", "S10", "S0", "S111"]
        paths = sc.path_lengths([sc.name_chain(n) for n in names])
        self.assertEqual(paths[0, 1], 2)  # sisters
        self.assertEqual(paths[0, 2], 4)  # first cousins
        self.assertEqual(paths[0, 3], 1)  # mother
        self.assertEqual(paths[2, 4], 3)  # S10 and S111: aunt-niece path
        np.testing.assert_array_equal(paths, paths.T)

    def test_lineage_time_paths_match_names(self):
        k = len(self.embryo.names)
        rng = np.random.default_rng(0)
        for i, j in rng.integers(0, k, (40, 2)):
            expected = sc.path_lengths([sc.name_chain(self.embryo.names[i]), sc.name_chain(self.embryo.names[j])])[0, 1]
            self.assertEqual(self.model.path[i, j], expected)

    def test_lineage_time_covariance(self):
        K = self.model.covariance(0.9, 1.3)
        np.testing.assert_allclose(np.diag(K), 1.0)
        self.assertGreater(np.linalg.eigvalsh(K).min(), -1e-9)  # Schur product of two kernels
        s = self.embryo.terminal[0]
        m = self.embryo.parent[s]
        gap = self.model.time[s] - self.model.time[m]
        self.assertAlmostEqual(K[s, m], 0.9 * np.exp(-(gap / 1.3) ** 2))
        sisters = self.model.sisters[0]
        self.assertAlmostEqual(K[sisters[0], sisters[1]], 0.81)  # measured at the same time

    def test_time_scale_controls_edge_cost(self):
        slow, fast = self.model.stats(0.9, 5.0), self.model.stats(0.9, 0.5)
        self.assertLess(slow[0], fast[0])  # a short time scale separates mothers from daughters
        self.assertAlmostEqual(slow[1], fast[1], delta=0.15)  # sisters share their time

    def test_cohort_stats_extremes(self):
        rng = np.random.default_rng(1)
        xyz = rng.uniform(0, 30, (200, 3))
        labels = rng.integers(0, 4, 200)
        paths = np.full((200, 200), 10)
        smooth = np.column_stack([np.sin(xyz[:, 0] / 6 + k) for k in range(20)]) + 0.05 * rng.standard_normal((200, 20))
        stats = sc.cohort_stats(smooth, xyz, labels, paths)
        self.assertLess(stats["state_rank_1_5"], 0.3)
        noise = sc.cohort_stats(rng.standard_normal((200, 20)), xyz, labels, paths)
        self.assertAlmostEqual(noise["state_rank_1_5"], 1.0, delta=0.1)
        self.assertGreater(noise["participation"], stats["participation"])

    def test_mother_recognition(self):
        parents = np.asarray(["S00", "S00", "S01", "S01", "S10"])
        own = np.full((5, 5), 0.9)
        own[[0, 1, 2, 3, 4], [0, 1, 2, 3, 4]] = 0.1
        result = sc.mother_recognition(own, parents, sc.name_chain)
        self.assertEqual(result["own_closest"], 1.0)
        aunt = own.copy()
        aunt[2, 0] = 0.05  # the aunt slot (S01) is closer than the own mother for the first cell
        result = sc.mother_recognition(aunt, parents, sc.name_chain)
        self.assertAlmostEqual(result["closer_aunt"], 1 / 5)
        self.assertAlmostEqual(result["own_closest"], 4 / 5)


if __name__ == "__main__":
    unittest.main()
