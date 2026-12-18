"""Fast checks of the simulated-embryo negative control (small embryos only)."""

import unittest

import numpy as np
from scipy.stats import spearmanr

from terminal_pareto import lineage_metrics as lm
from terminal_pareto import pareto_engine as pe
from terminal_pareto import simulated_embryo as se

SMALL = se.Settings(n_cells=64)


def edges(embryo):
    return ([embryo.names[k] for k in embryo.terminal],
            [embryo.names[k] for k in embryo.parent[embryo.terminal]])


class SimulatedEmbryoTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.embryo = se.grow(0.1, 3, SMALL)
        cls.still = se.grow(0.0, 3, SMALL)

    def test_growth_stops_at_target(self):
        e = self.embryo
        self.assertEqual(len(e.terminal), SMALL.n_cells)
        self.assertEqual(len(e.names), 2 * SMALL.n_cells - 1)
        mothers = set(e.parent[e.terminal].tolist())
        self.assertFalse(mothers & set(e.terminal.tolist()))
        self.assertTrue(np.isfinite(e.position).all())
        self.assertGreater(e.t_end, e.birth.max())

    def test_tree_does_not_depend_on_diffusivity(self):
        self.assertEqual(self.embryo.names, self.still.names)
        np.testing.assert_array_equal(self.embryo.parent, self.still.parent)
        np.testing.assert_array_equal(self.embryo.birth, self.still.birth)
        self.assertFalse(np.allclose(self.embryo.position, self.still.position))

    def test_lineage_json_matches_parents(self):
        e = self.embryo
        index = lm.build_lineage_tree_index(se.lineage_json(e))
        self.assertEqual(len(index), len(e.names))
        for k, p in enumerate(e.parent):
            self.assertEqual(index[e.names[k]]["parent"], None if p < 0 else e.names[p])

    def test_ar1_states(self):
        e = self.embryo
        noise = se.state_noise(e, SMALL)
        states = se.ar1_states(e.parent, noise, 0.6)
        np.testing.assert_allclose(states.mean(axis=0), 0, atol=1e-12)
        np.testing.assert_allclose(states.std(axis=0), 1, atol=1e-12)
        costs = [np.median(np.diag(se.cost_matrices(e, se.ar1_states(e.parent, noise, rho))[1]))
                 for rho in (0.3, 0.6, 0.9)]
        self.assertTrue(costs[0] > costs[1] > costs[2])

    def test_shuffle_permutations_mirror_engine(self):
        e = self.embryo
        children, _ = edges(e)
        index = lm.build_lineage_tree_index(se.lineage_json(e))
        travel, state = se.cost_matrices(e, se.ar1_states(e.parent, se.state_noise(e, SMALL), 0.6))
        groups = pe.build_ancestor_groups(children, index, 3)
        rt, rs = pe.compute_group_shuffle_costs(travel, state, groups, n_random=50, seed=7)
        perms = se.shuffle_permutations(groups, len(children), 50, 7)
        rows = np.arange(len(children))
        np.testing.assert_allclose(travel[rows, perms].sum(axis=1), rt)
        np.testing.assert_allclose(state[rows, perms].sum(axis=1), rs)

    def test_spearman_rows(self):
        rng = np.random.default_rng(0)
        a, b = rng.random((3, 40)), rng.random((3, 40))
        expected = [spearmanr(x, y)[0] for x, y in zip(a, b)]
        np.testing.assert_allclose(se.spearman_rows(a, b), expected)

    def test_readouts_run(self):
        e = self.embryo
        children, parents = edges(e)
        index = lm.build_lineage_tree_index(se.lineage_json(e))
        travel, state = se.cost_matrices(e, se.ar1_states(e.parent, se.state_noise(e, SMALL), 0.6))
        out = se.readouts(travel, state, children, parents, index, identity="test")
        self.assertEqual(out["n"], SMALL.n_cells)
        self.assertTrue(all(np.isfinite(v) for v in out.values()))
        self.assertLess(abs(out["d_first_cousin"] - out["d_CP"]), 0.1 * out["d_CP"] + 1e-3)


if __name__ == "__main__":
    unittest.main()
