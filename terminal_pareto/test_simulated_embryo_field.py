"""Fast checks of the simulated-embryo variant with a positional field (small embryos only)."""

import unittest

import numpy as np

from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_field as sf
from terminal_pareto import simulated_embryo_types as st

SMALL = se.Settings(n_cells=128)
PROPORTIONS = [0.37, 0.22, 0.21, 0.20]


class FieldTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.embryos = [se.grow(0.1, seed, SMALL) for seed in range(6)]
        cls.prepared = [sf.FieldPrepared(e, st.assign_types(e, 5, 0.3, PROPORTIONS), SMALL, 60)
                        for e in cls.embryos]

    def test_no_field_is_the_types_state(self):
        p = self.prepared[0]
        for rho_p, rho_t, w in ((0.6, 0.6, 0.0), (0.95, 0.7, 0.2)):
            plain = st.type_states(p.embryo, p.noise, p.signatures, p.types, p.levels, rho_p, rho_t, w)
            np.testing.assert_array_equal(p.states(rho_p, rho_t, w, 0.0, 20.0), plain)
        np.testing.assert_array_equal(p.states(0.6, 0.6, 0.0),
                                      se.ar1_states(p.embryo.parent, p.noise, 0.6))

    def test_field_is_unit_variance_and_smooth_on_its_wavelength(self):
        rng = np.random.default_rng(0)
        points = rng.uniform(-200, 200, (4000, 3))
        directions, phases = sf.field_waves(3, 20)
        field = sf.positional_field(points, directions, phases, 10.0)
        self.assertAlmostEqual(float(field.var()), 1.0, delta=0.1)
        near = sf.positional_field(points + 0.5, directions, phases, 10.0)
        far = sf.positional_field(points + 5.0 / np.sqrt(3), directions, phases, 10.0)  # half a wavelength
        corr = lambda x, y: float(np.corrcoef(x.ravel(), y.ravel())[0, 1])  # noqa: E731
        self.assertGreater(corr(field, near), 0.9)
        self.assertLess(corr(field, far), 0.2)

    def test_field_stream_is_separate_from_growth_and_types(self):
        seeds = np.random.SeedSequence([se.SEED_BASE, 7]).spawn(8)
        first = np.random.default_rng(seeds[7]).standard_normal(3)
        others = [np.random.default_rng(s).standard_normal(3) for s in seeds[:7]]
        self.assertFalse(any(np.allclose(first, o) for o in others))
        a, b = sf.field_waves(7, 4), sf.field_waves(7, 4)
        np.testing.assert_array_equal(a[0], b[0])

    def test_field_couples_travel_and_state(self):
        low = sf.mean_field_stats(self.prepared, None, 0.6, 0.0, 0.0, 20.0)[2]
        high = sf.mean_field_stats(self.prepared, None, 0.6, 0.0, 0.8, 20.0)[2]
        self.assertGreater(high, low + 0.2)

    def test_neighbour_state_ratio(self):
        rng = np.random.default_rng(1)
        xyz = rng.uniform(0, 30, (300, 3))
        self.assertAlmostEqual(sf.neighbour_state_ratio(rng.standard_normal((300, 20)), xyz), 1.0, delta=0.1)
        smooth = np.column_stack([np.sin(xyz[:, 0] / 5 + k) for k in range(20)]) + 0.1 * rng.standard_normal((300, 20))
        self.assertLess(sf.neighbour_state_ratio(smooth, xyz), 0.3)

    def test_solve_field_meets_its_targets(self):
        fitted = sf.solve_field(self.prepared, None, None, 0.4, 0.15, 20.0)
        self.assertAlmostEqual(fitted["check_median"], 0.4, delta=0.005)
        self.assertAlmostEqual(fitted["check_coupling"], 0.15, delta=0.005)
        self.assertGreater(fitted["a"], 0.0)


if __name__ == "__main__":
    unittest.main()
