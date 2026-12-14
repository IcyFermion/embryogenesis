"""Focused scientific checks for pooling and endpoint-tied RNA comparisons."""

import itertools
import json
import unittest
from unittest import mock

import numpy as np

import fate_classes
from terminal_pareto import briggsae_terminal as briggsae
from terminal_pareto import cross_species_analysis as tcs
from terminal_pareto import cross_species_calibrated as calibrated
from terminal_pareto import data_loader as dl
from terminal_pareto.cross_species_analysis import analyze, endpoint_assignment, pool_matrices
from terminal_pareto.subtree_analysis import exact_cousin_stats


class CrossSpeciesTests(unittest.TestCase):
    def test_pooling_averages_distances_and_uses_fixed_reference_totals(self):
        a = np.array([[3., 9.], [6., 7.]])
        b = np.array([[8., 4.], [12., 12.]])
        pooled = pool_matrices({"a": a, "b": b}, {"a": 10., "b": 20.})
        self.assertAlmostEqual(np.trace(pooled), 1.)
        # Selecting a cohort must preserve global denominators, including a
        # natural total below one. Renormalizing the subset changes weights.
        restricted = pool_matrices({"a": a[:1, :1], "b": b[:1, :1]}, {"a": 10., "b": 20.})
        self.assertAlmostEqual(restricted[0, 0], .35)
        np.testing.assert_array_equal(restricted, pooled[:1, :1])

    def test_pooling_rejects_missing_or_nonpositive_denominator(self):
        for totals in ({}, {"a": 0}, {"a": np.nan}):
            with self.assertRaises(ValueError):
                pool_matrices({"a": np.ones((2, 2))}, totals)

    def test_endpoint_tie_selects_secondary_optimum(self):
        primary = np.zeros((2, 2))
        secondary = np.array([[5., 1.], [1., 5.]])
        chosen, record = endpoint_assignment(primary, secondary)
        np.testing.assert_array_equal(chosen, [1, 0])
        self.assertEqual(record["primary_gap"], 0)

    def test_secondary_cannot_replace_unique_primary_optimum(self):
        primary = np.array([[0., 1e-8, 1.], [1e-8, 0., 1.], [1., 1., 0.]])
        secondary = np.array([[10., 0., 10.], [0., 10., 10.], [10., 10., 0.]])
        chosen, record = endpoint_assignment(primary, secondary)
        np.testing.assert_array_equal(chosen, [0, 1, 2])
        self.assertEqual(record["primary_gap"], 0)

    def test_pooled_null_variance_includes_shared_assignment_covariance(self):
        a = np.array([[1., 4.], [3., 2.]])
        b = 2 * a
        state = np.array([[4., 1.], [2., 3.]])
        pooled = pool_matrices({"a": a, "b": b}, {"a": 3., "b": 6.})
        moments = exact_cousin_stats(pooled, state, [[0, 1]])
        draws = np.array([[pooled[np.arange(2), p].sum(), state[np.arange(2), p].sum()]
                          for p in itertools.permutations(range(2))])
        np.testing.assert_allclose(moments[:2], draws.mean(axis=0))
        np.testing.assert_allclose(moments[2:4], draws.var(axis=0))
        self.assertAlmostEqual(moments[4], np.cov(draws.T, ddof=0)[0, 1])
        independent_average_variance = sum(exact_cousin_stats(x / total, state, [[0, 1]])[2]
                                           for x, total in ((a, 3.), (b, 6.))) / 4
        self.assertGreater(moments[2], independent_average_variance)

    def test_retention_counts_biological_parents_and_metrics_attained_points(self):
        travel = np.array([[2., 1., 4.], [1., 2., 4.], [4., 4., 1.]])
        state = np.array([[1., 3., 2.], [3., 1., 2.], [2., 2., 1.]])
        parents = np.array(["same", "same", "other"])
        result = analyze(travel, state, parents, [[0, 1, 2]], intervals=12, identity="toy")
        curve, metric = result["curve"], result["metrics"]
        self.assertAlmostEqual(curve.iloc[-1].edge_retention, 1.)
        np.testing.assert_allclose(curve.iloc[[-1, 0]][["D1", "D2"]].to_numpy(float), [[0, 1], [1, 0]])
        nearest = curve.iloc[metric["nearest_index"]]
        self.assertAlmostEqual(np.hypot(nearest.D1 - metric["natural_D1"], nearest.D2 - metric["natural_D2"]), metric["d_LP"])


class CalibratedInputsTests(unittest.TestCase):
    def test_substitution_converts_voxels_to_um_and_restores_the_loaders(self):
        tracking = mock.Mock(return_value=({"ABa": np.array([2, 3, 4], dtype=object)}, ["ABa"]))
        selection = mock.Mock(return_value=["tf"])
        with mock.patch.object(dl, "load_briggsae_tracking", tracking), mock.patch.object(dl, "load_rna_sel", selection):
            with calibrated.substituted(dict(z=0.44, xy=0.09), "panel.tsv"):
                xyz, valid = dl.load_briggsae_tracking(10, "path")
                self.assertEqual(dl.load_rna_sel(), ["tf"])
            self.assertIs(dl.load_briggsae_tracking, tracking)
            self.assertIs(dl.load_rna_sel, selection)
        np.testing.assert_allclose(xyz["ABa"], [0.88, 0.27, 0.36], rtol=1e-15)
        self.assertEqual(valid, ["ABa"])
        tracking.assert_called_once_with(10, "path")
        selection.assert_called_once_with(calibrated.ROOT / "panel.tsv")

    def test_nonpositive_voxel_is_rejected(self):
        for voxel in (dict(z=0., xy=1.), dict(z=1., xy=-1.), dict(z=np.nan, xy=1.)):
            with self.assertRaises(ValueError), calibrated.substituted(voxel, calibrated.FEATURES):
                pass

    @unittest.skipUnless((tcs.run_path(tcs.DEFAULT_RUN) / "analysis/provenance.json").is_file(),
                         "published cross-species run not present")
    def test_unit_voxels_and_notebook_panel_reproduce_the_published_matrices(self):
        self.assertEqual(calibrated.reproduction_gate(), 22)


class BriggsaeTerminalTests(unittest.TestCase):
    def test_rna_zscore_matches_the_protein_scaling_and_the_panel_ranking(self):
        import pandas as pd
        from expression_embedding import cross_species_rna_feature_ranking as ranking
        frame = pd.DataFrame({"a": [0., 2., 4., 10.], "b": [1., 1., 3., 3.], "off": [0., 0., 0., 0.]})
        expected = frame[["a", "b"]].T.apply(lambda x: (x - x.mean()) / x.std(), axis=1).T  # s3_zscore, cell 8
        pd.testing.assert_frame_equal(briggsae.zscore(frame), expected)
        rna = dl.load_cb_rna(briggsae.ROOT / briggsae.RNA)
        pd.testing.assert_frame_equal(briggsae.zscore(rna), ranking.zscore(rna))

    @unittest.skipUnless((tcs.run_path(calibrated.DEFAULT_RUN) / "analysis/provenance.json").is_file(),
                         "µm cross-species run not present")
    def test_196_edges_restricted_to_the_shared_cohort_reproduce_the_um_run(self):
        self.assertEqual(briggsae.reproduction_gate(), 6)

    @unittest.skipUnless((briggsae.run_path(briggsae.DEFAULT_RUN) / "analysis/provenance.json").is_file(),
                         "C. briggsae terminal run not present")
    def test_run_replays_with_its_own_panel_and_no_elegans_inputs(self):
        report = briggsae.validate_run(briggsae.run_path(briggsae.DEFAULT_RUN))
        self.assertEqual(report["cohort_size"], briggsae.EDGES)
        self.assertEqual(report["rna_features"], briggsae.FEATURES)
        self.assertEqual(report["cb_voxel_um"], calibrated.CB_VOXEL_UM)
        self.assertEqual(report["rna_values"], "zscore")
        record = json.loads((briggsae.run_path(briggsae.DEFAULT_RUN) / "analysis/provenance.json").read_text())
        # The fate-class code only labels the cell manifest (fate_classes.py); no front or metric uses it.
        labels_only = {fate_classes.RANKING_SCRIPT}
        self.assertFalse([name for name in record["sources"]
                          if ("protein" in name or "c_elegans" in name) and name not in labels_only])


if __name__ == "__main__":
    unittest.main()
