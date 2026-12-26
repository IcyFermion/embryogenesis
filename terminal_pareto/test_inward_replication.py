import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from terminal_pareto import inward_replication as ir


class LoaderTest(unittest.TestCase):
    def test_last_position_and_z_factor(self):
        text = "time\tcell_name\tX\tY\tZ\n1\tAB\t10\t20\t2\n2\tAB\t12\t22\t3\n2\tP1\t30\t40\t5\n"
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "WT-EMB99.txt"
            path.write_text(text)
            positions, final = ir.load_embryo(path, z_factor=4.5)
        np.testing.assert_allclose(positions["AB"], np.array([12, 22, 3 * 4.5]) * ir.SCALE)
        self.assertEqual(sorted(final), ["AB", "P1"])


class UsableTest(unittest.TestCase):
    def test_needs_mother_and_both_daughters(self):
        names = ["A", "Aa", "Ab"]
        parents = np.array([-1, 0, 0])
        children = {"Aa": ["Aaa", "Aap"], "Ab": ["Aba", "Abp"]}
        positions = {n: np.zeros(3) for n in ("A", "Aa", "Ab", "Aaa", "Aap", "Aba")}
        np.testing.assert_array_equal(ir.usable_cells([1, 2], names, parents, children, positions), [1])


class VerdictTest(unittest.TestCase):
    def table(self, z, partial, layer=6, tested=True):
        return pd.DataFrame(dict(layer=layer, tested=tested, rotation_z=z, inward_partial_spearman=partial))

    def test_rules(self):
        limits = {6: dict(z95=2.0, partial05=-0.1), 7: dict(z95=2.0, partial05=-0.1)}
        good = self.table([3.0] * 10, [-0.3] * 10)
        shares, words = ir.verdict(good, limits)
        self.assertEqual(words[6], "confirmed")
        self.assertEqual(words[7], "not testable")
        mixed = self.table([3.0] * 6 + [1.0] * 4, [-0.3] * 10)
        self.assertEqual(ir.verdict(mixed, limits)[1][6], "partial")
        bad = self.table([3.0] * 4 + [1.0] * 6, [-0.3] * 10)
        self.assertEqual(ir.verdict(bad, limits)[1][6], "not confirmed")


if __name__ == "__main__":
    unittest.main()
