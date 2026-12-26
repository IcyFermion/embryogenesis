"""Tests for the pseudo-type depth comparison (``simulated_embryo_pseudotypes``).

Run from the repository root: ``python -m unittest terminal_pareto.test_simulated_embryo_pseudotypes``.
"""

import unittest

import numpy as np

from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_pseudotypes as pt


class PseudoTypeTest(unittest.TestCase):
    def test_group_sizes_keep_proportions_and_total(self):
        np.testing.assert_array_equal(pt.group_sizes([2, 1, 1], 8), [4, 2, 2])
        sizes = pt.group_sizes([86, 59, 53, 32, 20, 15], 500)
        self.assertEqual(sizes.sum(), 500)
        self.assertLess(np.abs(sizes - 500 * np.array([86, 59, 53, 32, 20, 15]) / 265).max(), 1)

    def test_sized_clusters_recover_separated_groups_of_unequal_size(self):
        rng = np.random.default_rng(0)
        truth = np.repeat([0, 1, 2], [40, 15, 5])
        states = np.eye(3)[truth] * 5 + rng.normal(0, .2, (60, 3))
        order = rng.permutation(60)
        labels = pt.sized_clusters(states[order], [40, 15, 5], starts=3)
        np.testing.assert_array_equal(labels, truth[order])

    def test_depth_and_radial_order_see_a_layered_ball(self):
        rng = np.random.default_rng(1)
        xyz = rng.normal(size=(600, 3))
        xyz *= (rng.random(600) ** (1 / 3) / np.linalg.norm(xyz, axis=1))[:, None]
        depth = pt.depth_percentile(xyz)
        layered = (np.linalg.norm(xyz, axis=1) > .8).astype(int)
        found = pt.readouts(depth, layered, 2, np.random.default_rng(2))
        self.assertGreater(found["radial_order"], .6)
        self.assertGreater(found["depth_1"], found["depth_0"])
        mixed = pt.readouts(depth, rng.permutation(layered), 2, np.random.default_rng(2))
        self.assertLess(abs(mixed["radial_order"]), .02)

    def test_simulated_embryo_is_reproducible_with_fixed_sizes(self):
        task = (3, 0.1, 0.9, 1.3, np.array([5, 3, 2]), se.Settings(n_cells=120))
        a, b = pt.simulated_embryo(task), pt.simulated_embryo(task)
        self.assertEqual(a[0], b[0])
        self.assertTrue(a[1].equals(b[1]))
        np.testing.assert_array_equal(np.bincount(a[1].type), pt.group_sizes([5, 3, 2], len(a[1])))


if __name__ == "__main__":
    unittest.main()
