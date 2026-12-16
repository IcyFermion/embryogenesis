import unittest

import numpy as np
import pandas as pd
from scipy.spatial.transform import Rotation

from terminal_pareto import simulated_embryo_spatial as ss


def blobs(n=60, seed=0):
    rng = np.random.default_rng(seed)
    xyz = np.vstack([rng.normal(-10, 1, (n, 3)), rng.normal(10, 1, (n, 3))])
    return xyz, np.repeat([0, 1], n)


class Statistics(unittest.TestCase):
    def test_normalize_fills_the_box_and_ignores_rotation(self):
        rng = np.random.default_rng(1)
        xyz = rng.normal(size=(300, 3)) * [25, 15, 12]
        moved = Rotation.from_euler("xyz", [0.3, -1.1, 2.0]).apply(xyz) + [5, -3, 8]
        a, b = ss.normalize(xyz), ss.normalize(moved)
        np.testing.assert_allclose(a.min(axis=0), -1)
        np.testing.assert_allclose(a.max(axis=0), 1)
        np.testing.assert_allclose(np.abs(a), np.abs(b), atol=1e-9)  # axes are defined up to sign

    def test_grid_information_is_one_for_a_split_and_zero_for_noise(self):
        rng = np.random.default_rng(2)
        coords = rng.uniform(-1, 1, (400, 3))
        perms = [rng.permutation(400) for _ in range(50)]
        split = (coords[:, 0] > 0).astype(int)
        self.assertGreater(ss.grid_information(coords, split, perms)["grid_info_2"], 0.97)
        noise = rng.integers(0, 4, 400)
        self.assertLess(abs(ss.grid_information(coords, noise, perms)["grid_info_mean"]), 0.05)

    def test_neighbour_enrichment_and_fragmentation_of_two_blobs(self):
        xyz, labels = blobs()
        enrich = ss.neighbour_enrichment(xyz, labels)
        expected = 2 * 60 * 59 / (120 * 119)
        self.assertAlmostEqual(enrich["nn_enrich_1"], 1 / expected)
        rng = np.random.default_rng(3)
        frag = ss.fragmentation(xyz, labels, [rng.permutation(120) for _ in range(20)])
        self.assertAlmostEqual(frag["components_per_cell"], 2 / 120)
        self.assertLess(frag["fragmentation"], 0.5)

    def test_radial_structure(self):
        rng = np.random.default_rng(4)
        direction = rng.normal(size=(300, 3))
        direction /= np.linalg.norm(direction, axis=1, keepdims=True)
        radius = rng.uniform(0, 1, 300)
        labels = (radius > np.median(radius)).astype(int)
        coords = direction * radius[:, None]
        out = ss.radial(coords, labels, [rng.permutation(300) for _ in range(50)], 2)
        self.assertGreater(out["radial_info"], 0.6)
        self.assertEqual(out["share_inner_0"], 1.0)
        self.assertEqual(out["share_outer_1"], 1.0)

    def test_state_clusters_are_deterministic_and_ordered_by_size(self):
        rng = np.random.default_rng(5)
        centres = rng.normal(size=(4, 20)) * 3
        sizes = [50, 30, 15, 5]
        states = np.vstack([c + rng.normal(size=(s, 20)) * 0.3 for c, s in zip(centres, sizes)])
        clusters = ss.state_clusters(states)
        np.testing.assert_array_equal(clusters, ss.state_clusters(states))
        self.assertEqual(np.bincount(clusters).tolist(), sizes)


class RealAndSimulated(unittest.TestCase):
    def test_real_leaves_and_prospective_fates(self):
        real = ss.real_embryos()
        self.assertEqual(len(real["labels"]), 491)
        self.assertEqual(int(real["terminal"].sum()), 275)
        self.assertTrue(np.all(real["purity"][real["terminal"]] == 1))
        self.assertEqual(real["xyz"].shape, (3, 491, 3))

    def test_prospective_fate_ties_go_to_the_earlier_class(self):
        terminals, below = ss.lineage_terminals()
        labels, purity, composition = ss.prospective_fates(terminals[:3])
        np.testing.assert_array_equal(composition.sum(axis=1), 1)
        self.assertTrue(np.all(purity == 1))
        for name, cells in below.items():
            if len(cells) == 2:
                l, p, c = ss.prospective_fates([name])
                if p[0] == 0.5:
                    self.assertEqual(l[0], int(np.flatnonzero(c[0])[0]))
                    break

    def test_simulation_reproduces_the_saved_runs(self):
        _, _, gate = ss._simulate_embryo(0)
        check = ss.gate_runs(pd.DataFrame([gate]))
        self.assertEqual(check["embryos"], 1)
        self.assertLess(check["max_abs_difference"], 1e-12)


if __name__ == "__main__":
    unittest.main()
