"""Checks for the project's fate classes (``fate_classes.py``), the labels of the protein selection."""

import unittest

import fate_classes as fc
from terminal_pareto.subtree_analysis import build_type_map

COHORT = {"neuron": 86, "muscle": 59, "epithelium": 53, "programmed_death": 32, "alimentary": 20,
          "glial": 15, "excretory": 4, "other": 3, "reproduction": 2, "mesoderm": 1}
SELECTION = {"neuron": 167, "muscle": 110, "programmed_death": 76, "epithelium": 64, "glial": 40,
             "alimentary": 21, "other": 9, "excretory": 4, "reproduction": 2, "mesoderm": 1}
TAIL_SPIKE = ("ABplppppppa", "ABprppppppa")


def cohort():
    """The 275 terminal cells of the primary run."""
    from terminal_pareto.analysis_context import build_analysis_context
    from publication.adapters import terminal as adapter
    context = build_analysis_context(adapter.PRIMARY_PROFILE, run_id=adapter.PRIMARY_RUN,
                                     sweep_intervals=adapter.PRIMARY_INTERVALS)
    return context.terminal_nodes


def selection_cells():
    """The profiled cells that do not divide again: the classifier's training set."""
    import pandas as pd
    ranking = fc._ranking()
    _, descendants = ranking.lineage_terminals()
    protein = pd.read_csv(ranking.S3_PATH, index_col=0).T.fillna(0)
    protein = protein[~(protein == 0).all(axis=1)]
    cells = [ranking.map_names(n) for n in protein.columns]
    return [c for c in cells if not descendants[c]]


class FateClassTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cohort = cohort()

    def test_cohort_counts(self):
        self.assertEqual(fc.class_counts(self.cohort), COHORT)

    def test_selection_counts(self):
        cells = selection_cells()
        self.assertEqual(len(cells), 494)
        self.assertEqual(fc.class_counts(cells), SELECTION)

    def test_tail_spike_cells_are_programmed_deaths(self):
        self.assertEqual(fc.terminal_fate_classes(TAIL_SPIKE), {c: fc.DEATH for c in TAIL_SPIKE})

    def test_same_as_pinned_map_except_tail(self):
        old, new = build_type_map(self.cohort), fc.terminal_fate_classes(self.cohort)
        changed = {c for c in self.cohort if old[c] != new[c]}
        self.assertEqual(changed, set(TAIL_SPIKE))
        self.assertEqual({old[c] for c in changed}, {"tail"})

    def test_source_id_names_the_ranking_script(self):
        self.assertTrue(fc.source_id().startswith(fc.RANKING_SCRIPT + ":"))


if __name__ == "__main__":
    unittest.main()
