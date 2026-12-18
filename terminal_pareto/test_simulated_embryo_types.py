"""Fast checks of the simulated-embryo variant with terminal cell types (small embryos only)."""

import unittest

import numpy as np

from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_types as st

SMALL = se.Settings(n_cells=128)
PROPORTIONS = [0.37, 0.22, 0.21, 0.20]


class TypesTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.embryos = [se.grow(0.1, seed, SMALL) for seed in range(12)]

    def test_founders_are_alive_at_the_founder_count(self):
        for n_founders in (4, 7, 16):
            cells = st.founders(self.embryos[0], n_founders)
            self.assertEqual(len(cells), n_founders)
            ancestors = set()
            for k in cells:  # no founder descends from another
                p = self.embryos[0].parent[k]
                while p >= 0:
                    ancestors.add(int(p))
                    p = self.embryos[0].parent[p]
            self.assertFalse(ancestors & set(cells))

    def test_clones_inherit_and_all_types_present(self):
        e = self.embryos[1]
        types = st.assign_types(e, 6, 0.0, PROPORTIONS)
        self.assertEqual(set(types[st.founders(e, 6)]), {0, 1, 2, 3})
        typed = np.flatnonzero(types >= 0)
        for k in typed:
            if types[e.parent[k]] >= 0:
                self.assertEqual(types[k], types[e.parent[k]])

    def test_split_rate_sets_sister_concordance(self):
        values = []
        for e in self.embryos:
            types = st.assign_types(e, 6, 0.3, PROPORTIONS)[e.terminal]
            mothers = e.parent[e.terminal]
            values.append(st.concordance(types, mothers, e.parent[mothers])[0])
        self.assertAlmostEqual(np.mean(values), 0.7, delta=0.06)

    def test_no_type_tied_states_equal_first_model(self):
        e = self.embryos[2]
        prepared = st.Prepared(e, st.assign_types(e, 6, 0.3, PROPORTIONS), SMALL)
        np.testing.assert_array_equal(prepared.states(0.6, 0.6, 0.0),
                                      se.ar1_states(e.parent, se.state_noise(e, SMALL), 0.6))

    def test_type_weight_raises_type_r2(self):
        e = self.embryos[3]
        prepared = st.Prepared(e, st.assign_types(e, 6, 0.3, PROPORTIONS), SMALL)
        r2 = [prepared.stats(0.6, 0.6, w)[1] for w in (0.0, 0.3, 0.6)]
        self.assertTrue(r2[0] < r2[1] < r2[2])

    def test_relative_costs_toy(self):
        parents = np.asarray(["m1", "m1", "m2", "m3"])
        grandparents = np.asarray(["g1", "g1", "g1", "g2"])
        state = np.asarray([[0.1, 0.2, 0.5, 0.9],
                            [0.1, 0.2, 0.5, 0.9],
                            [0.4, 0.6, 0.3, 0.8],
                            [1.0, 1.1, 1.2, 0.2]])
        costs = st.relative_costs(state, parents, grandparents)
        self.assertAlmostEqual(costs["cost_own"], 0.2)      # 0.1, 0.2, 0.3, 0.2
        self.assertAlmostEqual(costs["cost_aunt"], 0.5)     # 0.5 (m1 -> c2), 0.4, 0.6 (m2 -> c0, c1)
        self.assertAlmostEqual(costs["cost_unrelated"], 1.0)

    def test_type_r2_bounds(self):
        rng = np.random.default_rng(0)
        labels = np.repeat([0, 1], 50)
        separated = np.where(labels[:, None] == 0, 1.0, -1.0) * np.ones((100, 3)) + 1e-3 * rng.random((100, 3))
        self.assertGreater(st.type_r2(separated, labels), 0.99)
        self.assertLess(st.type_r2(rng.standard_normal((100, 20)), labels), 0.05)


if __name__ == "__main__":
    unittest.main()
