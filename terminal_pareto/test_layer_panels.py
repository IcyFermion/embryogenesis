import unittest

import pandas as pd

from terminal_pareto import layer_panels as lp


def frames(real_adv, chim_adv, real_f, chim_f):
    real, chimera = [], []
    for panel in lp.PANELS:
        for layer in (5, 6, 7):
            real.append(dict(source=f"{panel}_pooled", panel=panel, layer=layer, state_advantage=real_adv[panel],
                             front_fraction=real_f))
            for k in (1, 2, 3):
                real.append(dict(source=f"{panel}_embryo{k}", panel=panel, layer=layer,
                                 state_advantage=real_adv[panel], front_fraction=real_f))
            for seed in range(20):
                chimera.append(dict(setting="chimera_layer_rho", panel=panel, layer=layer, seed=seed,
                                    state_advantage=chim_adv + 0.001 * seed, front_fraction=chim_f + 0.001 * seed))
    return pd.DataFrame(real), pd.DataFrame(chimera)


class VerdictTest(unittest.TestCase):
    def test_panel(self):
        v = lp.verdicts(*frames({"top20": 0.03, "hv105": 0.2, "all210": 0.25}, 0.18, 0.1, 0.02))
        self.assertEqual(v["A"], "the panel")
        self.assertTrue(all(v["B"].values()))

    def test_holds_across_panels(self):
        v = lp.verdicts(*frames({"top20": 0.03, "hv105": 0.04, "all210": 0.05}, 0.18, 0.01, 0.02))
        self.assertEqual(v["A"], "holds across panels")
        self.assertFalse(any(v["B"].values()))

    def test_mixed(self):
        v = lp.verdicts(*frames({"top20": 0.03, "hv105": 0.04, "all210": 0.25}, 0.18, 0.1, 0.02))
        self.assertEqual(v["A"], "mixed")


if __name__ == "__main__":
    unittest.main()
