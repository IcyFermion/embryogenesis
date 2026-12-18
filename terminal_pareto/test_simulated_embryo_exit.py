"""Tests for the early-exit and fate-switch control (``simulated_embryo_exit``).

Run from the repository root: ``python -m unittest terminal_pareto.test_simulated_embryo_exit``.
"""

import unittest

import numpy as np

from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_exit as sx
from terminal_pareto import simulated_embryo_types as st

SMALL = se.Settings(n_cells=120)
PROPORTIONS = [0.42, 0.25, 0.23, 0.10]


class GrowthTest(unittest.TestCase):
    def test_no_exits_equals_standard_growth(self):
        standard = se.grow(0.1, 7, SMALL)
        for kwargs in (dict(), dict(n_founders=5, proportions=PROPORTIONS, epithelial_exit=False)):
            grown, exits = sx.grow_exit(0.1, 7, settings=SMALL, **kwargs)
            self.assertEqual(grown.names, standard.names)
            np.testing.assert_array_equal(grown.position, standard.position)
            np.testing.assert_array_equal(grown.terminal, standard.terminal)
            self.assertEqual(grown.t_end, standard.t_end)
            self.assertFalse(exits.exited.any())

    def test_founder_types_match_assign_types(self):
        for seed in range(5):
            grown, exits = sx.grow_exit(0.0, seed, n_founders=5, proportions=PROPORTIONS, settings=SMALL)
            labels = st.assign_types(grown, 5, 0.3, PROPORTIONS)
            cells = st.founders(grown, 5)
            np.testing.assert_array_equal(labels[cells], exits.clone[cells])

    def test_exits_stop_dividing(self):
        grown, exits = sx.grow_exit(0.0, 2, n_founders=5, proportions=PROPORTIONS, p_death=0.7, death_depth=6,
                                    settings=se.Settings(n_cells=200))
        depth = np.asarray([len(name) - 1 for name in grown.names])
        divided = np.zeros(len(grown.names), bool)
        divided[grown.parent[grown.parent >= 0]] = True
        self.assertTrue(exits.death.any())
        self.assertFalse(divided[exits.exited].any())
        self.assertTrue(np.all(depth[exits.death] == 6))
        self.assertTrue(np.all(exits.clone[exits.death] != sx.EPITHELIAL))
        pairs = grown.parent[exits.death]  # one death per division at most
        self.assertEqual(len(pairs), len(np.unique(pairs)))
        self.assertTrue(np.all(exits.exited[np.flatnonzero(exits.death)]))
        self.assertTrue(set(np.flatnonzero(exits.exited)) <= set(grown.terminal.tolist()))

    def test_fixed_end_time(self):
        grown, _ = sx.grow_exit(0.0, 1, n_founders=5, proportions=PROPORTIONS, t_stop=150.0, settings=SMALL)
        self.assertAlmostEqual(grown.t_end, 150.0, delta=SMALL.dt)
        self.assertTrue(np.all(grown.birth[grown.terminal] <= grown.t_end))

    def test_death_labels(self):
        grown, exits = sx.grow_exit(0.0, 3, n_founders=5, proportions=PROPORTIONS, p_death=0.8, death_depth=6,
                                    settings=se.Settings(n_cells=200))
        labels = sx.exit_types(grown, exits, 5, 0.3, PROPORTIONS)
        self.assertTrue(np.all(labels[exits.death] == sx.OTHER))


class StateTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.grown, cls.exits = sx.grow_exit(0.1, 4, n_founders=5, proportions=PROPORTIONS, p_death=0.6,
                                            death_depth=6, settings=se.Settings(n_cells=200))
        cls.labels = sx.exit_types(cls.grown, cls.exits, 5, 0.3, PROPORTIONS)
        cls.prepared = sx.ExitPrepared(cls.grown, cls.exits, cls.labels, se.Settings(n_cells=200))

    def test_defaults_equal_type_states(self):
        p = self.prepared
        ours = p.states(0.95, 0.7, 0.15)
        theirs = st.type_states(self.grown, p.noise, p.signatures, self.labels, p.levels, 0.95, 0.7, 0.15)
        np.testing.assert_allclose(ours, theirs)

    def test_switch_and_drift_raise_their_groups_costs(self):
        p = self.prepared
        plain = p.stats(rho_p=0.95, rho_t=0.7, w=0.15)
        switched = p.stats(rho_p=0.95, rho_t=0.7, w=0.15, rho_d=0.1, tau=0.3)
        self.assertGreater(switched[3], plain[3] + 0.1)  # deaths
        self.assertGreater(switched[2], plain[2] + 0.1)  # epithelial

    def test_only_drifting_cells_drift(self):
        p = self.prepared
        a = p.states(rho_p=0.95, rho_t=0.7, w=0.0)
        b = p.states(rho_p=0.95, rho_t=0.7, w=0.0, tau=0.5)
        unchanged = np.setdiff1d(np.arange(len(a)), p.drifting)
        # z-scoring over all cells rescales everything; the undrifted cells keep their directions
        unit = lambda v: v / np.linalg.norm(v, axis=1, keepdims=True)  # noqa: E731
        cos = (unit(a[unchanged]) * unit(b[unchanged])).sum(1)
        self.assertGreater(np.median(cos), 0.9)


class ReadoutTest(unittest.TestCase):
    def test_partial_spearman_removes_a_shared_driver(self):
        rng = np.random.default_rng(0)
        age = rng.random(400)
        x, y = age + 0.1 * rng.standard_normal(400), age + 0.1 * rng.standard_normal(400)
        self.assertGreater(sx.partial_spearman(x, y, []), 0.8)
        self.assertLess(abs(sx.partial_spearman(x, y, [age])), 0.15)

    def test_closer_counts_one_slot_per_mother(self):
        parents = np.asarray(["a", "a", "b", "c"])
        state = np.asarray([[0.1, 0.5, 0.9, 0.2],   # slot of a (row 0)
                            [0.1, 0.5, 0.9, 0.2],   # second slot of a, ignored
                            [0.3, 0.2, 0.4, 0.6],   # b
                            [0.9, 0.9, 0.1, 0.5]])  # c
        np.testing.assert_array_equal(sx.closer_counts(state, parents), [0, 1, 1, 1])

    def test_real_reference(self):
        real = sx.real_exit_reference()
        self.assertEqual(real["n"], 275)
        self.assertAlmostEqual(real["own_closest"], 0.16, places=2)
        self.assertAlmostEqual(real["coupling"], 0.138, places=3)
        self.assertEqual(real["own_closest_death"], 0.0)
        self.assertGreater(real["age_epithelial"], real["age_death"])
        self.assertGreater(real["age_death"], real["age_rest"])


if __name__ == "__main__":
    unittest.main()
