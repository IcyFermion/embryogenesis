"""The Figure 6 layers with the 105- and 210-protein panels: is the weak early cousin distinction the panel?

At layers 5-8 real states barely tell a cell's own mother from its first cousins' mothers (state advantage
0.02-0.06 with the 20 selected proteins, against 0.19-0.27 for AR(1) states on the real forest at the same
overall state change); that sets the height of the front-fraction peak. The 20 proteins were chosen to tell
terminal fates apart and early cells express few of them. This module repeats the layer analysis with the
105 most variable proteins and all 210, under criteria written before any computation (``CRITERIA``):

- states as in Figure 6 (s3_zscore, missing values 0, cosine) with each panel's proteins; everything else
  unchanged (contraction layers, exact first-cousin means, 301-weight sweep, pooled and per-embryo travel);
- reference: the layers run's layer chimera (real forest and pooled positions, 20-dimensional AR(1) states,
  rho per layer fitted to the panel's real pooled loc_S, 50 draws), refitted per panel;
- A: "the panel" if at layers 5-7 the real state advantage lies at or above the chimera's 5th percentile for
  both larger panels; "holds across panels" if below it at layers 5-7 for both; otherwise "mixed";
- B: the departure holds for a panel if the real front fraction lies above its chimera's 95th percentile at
  layers 6 and 7 in all three embryos.

A gate first reproduces Figure 6's state matrix and the layers run's real rows with the 20-protein panel.
Run from the repository root (dev env)::

    python -m terminal_pareto.layer_panels --run-id NAME [--workers 12]
"""
from __future__ import annotations

import os

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import json
import time

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from full_tree_pareto import pooled_analysis as pa
from full_tree_pareto import round_references as rr
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_layers as sl
from terminal_pareto import simulated_embryo_panels as sp

VERSION = "layer-panels-v1"
LAYERS_RUN = se.RUN_ROOT / "layers_20261215/analysis"
ZSCORE = se.ROOT / "data/protein/aggregated_all/s3_zscore.csv"
PANELS = ("top20", "hv105", "all210")
LARGER = ("hv105", "all210")
CRITERIA = (
    "Written 2026-12-15 before any computation. States: Figure 6 construction (s3_zscore, missing 0, cosine) with "
    "the 105 most variable proteins (panel run's hv105) and all 210; everything else unchanged. Reference: the "
    "layers run's layer chimera (real forest, pooled positions, 20-dimensional AR(1), rho per layer fitted to the "
    "panel's real pooled loc_S, 50 draws), refitted per panel. Gate: the 20-protein states reproduce Figure 6's "
    "state matrix and the layers run's real rows. A (state advantage, pooled): 'the panel' if at layers 5, 6 and 7 "
    "the real value is at or above the panel chimera's 5th percentile for both larger panels; 'holds across "
    "panels' if below it at layers 5, 6 and 7 for both; otherwise 'mixed'. B: the departure holds for a panel if "
    "the real front fraction is above its chimera's 95th percentile at layers 6 and 7 in all three embryos. All "
    "layers 3-8 and missing-value shares reported. Caveat: reference states are 20-dimensional for every panel.")
SOURCES = ("terminal_pareto/layer_panels.py", "terminal_pareto/simulated_embryo_layers.py",
           "terminal_pareto/simulated_embryo_panels.py", "full_tree_pareto/pooled_analysis.py",
           "full_tree_pareto/round_references.py", "data/protein/aggregated_all/s3_zscore.csv")


def panel_keys():
    cohort = sp.RealCohort()
    return {name: list(cohort.keys(name)) for name in PANELS}


def panel_state(names, keys):
    """Cosine state cost of the Figure 6 construction with the given proteins, and missing shares per cell."""
    expression = pd.read_csv(ZSCORE, index_col=0).T
    block = expression.loc[names, keys]
    missing = block.isna().mean(axis=1).to_numpy()
    values = block.fillna(0).to_numpy(float)
    if not (np.linalg.norm(values, axis=1) > 0).all():
        raise ValueError("A cell has an all-zero profile in this panel")
    return cdist(values, values, metric="cosine"), missing


def real_rows(ctx, state, index, panel):
    rows = sl.layer_table(ctx.names, ctx.parents, ctx.travel, state, index, label=f"{panel}_pooled")
    for k in range(3):
        raw = cdist(ctx.xyz[k], ctx.xyz[k])
        travel = raw / raw[ctx.edges, ctx.parents[ctx.edges]].sum()
        rows += sl.layer_table(ctx.names, ctx.parents, travel, state, index, raw=raw, label=f"{panel}_embryo{k + 1}")
    for row in rows:
        row["panel"] = panel
    return rows


def gate(ctx, state20, rows20):
    worst_state = float(np.max(np.abs(state20 - ctx.state)))
    saved = pd.read_csv(LAYERS_RUN / "real_layers.csv")
    mine = pd.DataFrame(rows20)
    mine["source"] = mine["source"].str.replace("top20_", "real_")
    merged = saved.merge(mine, on=["source", "layer"], suffixes=("_saved", "_mine"))
    columns = ["natural_state", "fc_mean_state", "state_advantage", "loc_S", "front_fraction"]
    worst_rows = max(float(np.nanmax(np.abs(merged[f"{c}_saved"] - merged[f"{c}_mine"]))) for c in columns)
    if worst_state > 1e-12 or worst_rows > 1e-9 or len(merged) != len(saved):
        raise ValueError(f"Gate failed: state {worst_state}, rows {worst_rows}")
    return max(worst_state, worst_rows)


def verdicts(real, chimera):
    q = chimera[chimera.setting == "chimera_layer_rho"].groupby(["panel", "layer"])
    p05 = q.state_advantage.quantile(0.05)
    f95 = q.front_fraction.quantile(0.95)
    adv = real[real.source.str.endswith("_pooled")].set_index(["panel", "layer"]).state_advantage
    at_or_above = {p: all(adv[(p, l)] >= p05[(p, l)] for l in (5, 6, 7)) for p in PANELS}
    below = {p: all(adv[(p, l)] < p05[(p, l)] for l in (5, 6, 7)) for p in PANELS}
    a = ("the panel" if all(at_or_above[p] for p in LARGER) else
         "holds across panels" if all(below[p] for p in LARGER) else "mixed")
    single = real[~real.source.str.endswith("_pooled")].set_index(["panel", "layer"])
    b = {p: bool(all((single.loc[(p, l)].front_fraction > f95[(p, l)]).all() for l in (6, 7))) for p in PANELS}
    return dict(A=a, A_detail=dict(at_or_above=at_or_above, below=below), B=b)


def run(run_id, workers=12):
    out = se.RUN_ROOT / run_id / "analysis"
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    ctx = pa.build_context()
    index = rr.tree_index()
    keys = panel_keys()
    provenance_layers = json.loads((LAYERS_RUN / "provenance.json").read_text())
    rho_star = provenance_layers["rho_star"]
    real, chimeras, missing_rows, fits = [], [], [], {}
    layer_of = sl.forest_layer_of(ctx.parents)
    for panel in PANELS:
        state, missing = panel_state(ctx.names, keys[panel])
        rows = real_rows(ctx, state, index, panel)
        if panel == "top20":
            worst = gate(ctx, state, rows)
            print("gate", worst)
        real += rows
        for layer in sl.LAYERS:
            cells = layer_of == layer
            missing_rows.append(dict(panel=panel, layer=layer, proteins=len(keys[panel]),
                                     mean_missing=float(missing[cells].mean()),
                                     cells_half_missing=float(np.mean(missing[cells] >= 0.5))))
        pooled = {r["layer"]: r["loc_S"] for r in rows if r["source"] == f"{panel}_pooled"}
        frame, rho, achieved = sl.layer_chimera(ctx, pooled, rho_star, workers)
        frame["panel"] = panel
        chimeras.append(frame)
        fits[panel] = dict(rho_layers={str(k): v for k, v in rho.items()}, loc_S_target={str(k): v for k, v in pooled.items()},
                           loc_S_achieved={str(k): v for k, v in achieved.items()})
        print(panel, "done", round(time.time() - t0), "s")
    real = pd.DataFrame(real)
    chimera = pd.concat(chimeras, ignore_index=True)
    missing = pd.DataFrame(missing_rows)
    verdict = verdicts(real, chimera)
    summary = (chimera[chimera.setting == "chimera_layer_rho"].groupby(["panel", "layer"])
               .agg(f_p05=("front_fraction", lambda v: v.quantile(0.05)), f_p50=("front_fraction", "median"),
                    f_p95=("front_fraction", lambda v: v.quantile(0.95)),
                    adv_p05=("state_advantage", lambda v: v.quantile(0.05)), adv_p50=("state_advantage", "median"),
                    adv_p95=("state_advantage", lambda v: v.quantile(0.95)), loc_S=("loc_S", "median"))
               .reset_index())
    pooled = real[real.source.str.endswith("_pooled")][["panel", "layer", "front_fraction", "state_advantage",
                                                         "loc_S", "travel_advantage", "median_edge_state"]]
    summary = summary.merge(pooled.rename(columns={"front_fraction": "real_f", "state_advantage": "real_adv",
                                                   "loc_S": "real_loc_S"}), on=["panel", "layer"])
    real.to_csv(out / "real_layers.csv", index=False)
    chimera.to_csv(out / "chimera_layers.csv", index=False)
    missing.to_csv(out / "missing.csv", index=False)
    summary.to_csv(out / "summary.csv", index=False)
    (out / "provenance.json").write_text(json.dumps(dict(
        version=VERSION, run_id=run_id, criteria=CRITERIA, gate_max_abs_difference=worst, rho_star=rho_star,
        panels={p: len(k) for p, k in keys.items()}, fits=fits, verdict=verdict, seconds=time.time() - t0,
        sources={s: se.file_hash(se.ROOT / s) for s in SOURCES},
        files=["real_layers.csv", "chimera_layers.csv", "missing.csv", "summary.csv"]), indent=2, default=bool))
    print(missing.round(3).to_string())
    print(summary.round(4).to_string())
    print("verdict", verdict)
    return verdict


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args(argv)
    run(args.run_id, args.workers)


if __name__ == "__main__":
    main()
