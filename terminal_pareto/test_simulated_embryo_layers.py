import unittest

import numpy as np

from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_layers as sl


class LayeredModelTest(unittest.TestCase):
    settings = se.Settings(n_cells=40)

    def test_one_diffusivity_reproduces_standard_growth(self):
        a = se.grow(0.2, 3, self.settings)
        b = sl.grow_layered(0.2, 3, self.settings)
        self.assertEqual(a.names, b.names)
        np.testing.assert_array_equal(a.position, b.position)
        np.testing.assert_array_equal(a.birth, b.birth)

    def test_layered_diffusivity_keeps_the_tree(self):
        a = se.grow(0.2, 3, self.settings)
        b = sl.grow_layered(np.linspace(0, 0.5, sl.MAX_DEPTH + 1), 3, self.settings)
        self.assertEqual(a.names, b.names)
        np.testing.assert_array_equal(a.birth, b.birth)
        self.assertFalse(np.allclose(a.position, b.position))

    def test_one_rho_reproduces_ar1(self):
        embryo = se.grow(0.1, 5, self.settings)
        noise = se.state_noise(embryo, self.settings)
        np.testing.assert_array_equal(se.ar1_states(embryo.parent, noise, 0.6), sl.ar1_layered(embryo, noise, 0.6))

    def test_layer_maps_to_next_generation(self):
        values = sl.depth_values({layer: float(layer) for layer in sl.LAYERS}, -1.0)
        self.assertEqual(values[4], 3.0)
        self.assertEqual(values[9], 8.0)
        np.testing.assert_array_equal(values[:4], 3.0)

    def test_sorting_without_movement_is_zero(self):
        rng = np.random.default_rng(0)
        start = rng.normal(size=(30, 3))
        composition = rng.dirichlet(np.ones(4), size=30)
        result = sl.sorting_test(start, start.copy(), composition, rng, draws=5)
        self.assertEqual(result["delta"], 0.0)
        self.assertAlmostEqual(result["rotation_mean"], 0.0)
        self.assertAlmostEqual(result["permutation_mean"], 0.0)


class ProspectiveFateTest(unittest.TestCase):
    def test_compositions(self):
        composition, classes, missing = sl.prospective_fates(["ABa", "ABplppppppa", "Ea"])
        self.assertFalse(missing.any())
        np.testing.assert_allclose(composition.sum(axis=1), 1.0)
        self.assertEqual(composition[1, classes.index("programmed_death")], 1.0)
        self.assertEqual(composition[2, classes.index("alimentary")], 1.0)
        self.assertGreater((composition[0] > 0).sum(), 3)


class RadialOrderTest(unittest.TestCase):
    def test_eta2_extremes(self):
        radius = np.linspace(0, 1, 40)
        self.assertGreater(sl.radial_eta2(radius, (radius > 0.5).astype(int)), 0.7)
        self.assertLess(sl.radial_eta2(radius, np.arange(40) % 2), 0.01)

    def test_no_movement_no_change(self):
        rng = np.random.default_rng(1)
        start = rng.normal(size=(40, 3))
        frame = sl.frame_of(start)
        labels, interior = rng.integers(0, 4, 40), rng.random(40)
        result = sl.radial_test(start, start.copy(), labels, interior, frame, rng, draws=3)
        self.assertEqual(result["delta"], 0.0)
        self.assertAlmostEqual(result["rotation_mean"], 0.0)

    def test_coarse_mapping(self):
        composition = np.array([[1.0, 0, 0], [0, 0.4, 0.6]])
        labels, interior = sl.coarse_of(composition, ["muscle", "neuron", "alimentary"])
        self.assertEqual(sl.st.CLASSES[labels[0]], "muscle")
        self.assertEqual(sl.st.CLASSES[labels[1]], "other")
        np.testing.assert_allclose(interior, [1.0, 0.6])


class LayerChimeraTest(unittest.TestCase):
    def test_forest_ar1_one_rho_matches_tree_ar1(self):
        embryo = se.grow(0.1, 2, se.Settings(n_cells=30))
        noise = se.state_noise(embryo, se.Settings(n_cells=30))
        layer = np.zeros(len(embryo.parent), int)
        states = sl.forest_ar1(embryo.parent, layer, noise, {l: 0.6 for l in sl.LAYERS})
        np.testing.assert_allclose(states, se.ar1_states(embryo.parent, noise, 0.6), atol=1e-12)

    def test_forest_layers_cover_edges(self):
        parents = np.array([-1, 0, 0, 1, 1])
        layer = sl.forest_layer_of(parents)
        self.assertEqual(layer[0], 0)
        self.assertEqual(list(layer[[3, 4]]), [8, 8])
        self.assertEqual(layer[2], 8)
        self.assertEqual(layer[1], 7)


if __name__ == "__main__":
    unittest.main()
