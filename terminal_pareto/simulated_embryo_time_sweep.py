"""Pareto readouts against the inheritance strengths of the lineage-time model (supplementary calibration).

Decision (author and supervisor, 2026-12-17/18): the paper presents one simulation-based
calibration, in the supplement, with the lineage-time state model of ``simulated_embryo_cohort``.
This sweep maps how strongly a daughter inherits her mother's position and state onto the
framework's coordinates, so the figure can show what the distance to the front and the position
along it measure, and where the real lineage sits.

Design (fixed before the run, 2026-12-18):

* Embryos: the cohort run's 50 (seeds 0-49, ``cohort_check_20261208``): same trees, timing, division
  axes, Brownian increments and state noise. Positions change with D only; states with ell only.
* Positional inheritance: D at 0, 1/2, 1, 2 and 4 times D* (the travel calibration of the neutral
  run, as in ``strength_sweep_20261210``).
* State inheritance: the time scale ell at rho_L* (sister similarity at the real value). Fixed
  levels 0.25, 0.5, 0.75, 1, 2, 4 cycles and no time decay ("inf"), plus ell fitted on the cohort
  run's 10 calibration embryos to the real median edge cost (ell*, taken from the cohort run) and
  to the real lower and upper quartiles. A pilot on two calibration embryos gave edge costs of
  about 1.05 at 0.25 cycles to 0.11 with no decay, sisters at 0.18-0.21 throughout.
* Readouts per embryo and setting: the unchanged terminal analysis (``cross_species_analysis.analyze``,
  exact first-cousin scaling, 301 weights) for d_LP, d_CP, u, lineage similarity at the travel and
  cell-state optima and its maximum, natural z against first-cousin shuffles; the full-random cloud
  (seed 45, 2000 draws) for front_fraction = d_LP / d_full_random and cp_fraction = d_CP /
  d_full_random; per-edge travel and state medians and the sister median.
* Gate: at (D*, ell*) the sweep must reproduce the cohort run's lineage-time d_LP, d_CP,
  d_full_random and u_L for every embryo (relative difference at most 1e-9).
* Reported (a calibration, not a hypothesis test): mean and percentiles of each readout per
  setting; the share of embryos on their front (f = 0) and at least as far as the real pooled
  lineage; the edge cost at D* and the travel at ell* at which the mean front fraction reaches
  the real value (log-linear interpolation), as the old sweep reported for AR(1).

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_time_sweep --run-id NAME
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import time

import numpy as np
import pandas as pd

from terminal_pareto import lineage_metrics as lm
from terminal_pareto import pareto_engine as pe
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_types as st
from terminal_pareto.cross_species_analysis import analyze

VERSION = "simulated-embryo-time-sweep-v1"
COHORT_RUN = se.RUN_ROOT / "cohort_check_20261208/analysis"
NEUTRAL_RUN = se.RUN_ROOT / "neutral_ar1_20261207/analysis"
D_MULTIPLES = (0.0, 0.5, 1.0, 2.0, 4.0)
ELL_FIXED = (0.25, 0.5, 0.75, 1.0, 2.0, 4.0)
ELL_NO_DECAY = 1e6  # cycles; exp(-(dt / ell) ** 2) = 1 to double precision for dt < 10 cycles
GATE_TOL = 1e-9
SUMMARY = ("front_fraction", "cp_fraction", "u_L", "similarity_travel", "similarity_state", "max_similarity",
           "natural_travel_z", "natural_state_z", "travel_edge_median", "state_edge_median", "sister_cost")
SOURCES = sc.SOURCES + ("terminal_pareto/simulated_embryo_time_sweep.py",)


def light_readouts(travel, state, children, parents, tree_index, *, identity):
    """The front readouts of ``se.readouts`` without the second/third-cousin clouds and edge correlations."""
    parents = np.asarray(parents)
    groups = pe.build_ancestor_groups(list(children), tree_index, 2)
    result = analyze(travel, state, parents, groups, intervals=se.INTERVALS, identity=identity)
    m, curve, transform = result["metrics"], result["curve"], result["transform"]
    nearest = m["nearest_index"]
    _, seed, draws = se.FAMILIES["full_random"]
    rt, rs = pe.compute_group_shuffle_costs(travel, state, [list(range(len(parents)))], n_random=draws, seed=seed)
    dx, dy = transform.transform(rt, rs)
    d_random = float(np.hypot(dx.mean() - curve["D1"].to_numpy()[nearest], dy.mean() - curve["D2"].to_numpy()[nearest]))
    return dict(d_LP=m["d_LP"], d_CP=m["d_NP"], d_full_random=d_random, front_fraction=m["d_LP"] / d_random,
                cp_fraction=m["d_NP"] / d_random, u_L=m["u_L"], similarity_travel=m["retention_travel"],
                similarity_state=m["retention_state"], max_similarity=m["max_edge_retention"],
                natural_travel_z=(m["natural_travel"] - m["null_mean_travel"]) / m["travel_sigma"],
                natural_state_z=(m["natural_cell_state"] - m["null_mean_state"]) / m["state_sigma"])


def calibrate_ell(prepared, rho, target):
    """ell giving the mean (over calibration embryos) median edge cost ``target`` at rho_L ``rho``."""
    return st.bisect(lambda v: sc.mean_time_stats(prepared, rho, v)[0], 0.05, 20.0, False, target, steps=30)


def levels(D_star, ell):
    """D by multiple of D*; ell levels with labels, ordered from strong to weak state inheritance."""
    D = {multiple: multiple * D_star for multiple in D_MULTIPLES}
    ells = {f"{value:g}": value for value in ELL_FIXED}
    ells["inf"] = ELL_NO_DECAY
    ells.update(ell)
    return D, dict(sorted(ells.items(), key=lambda item: -item[1]))


def _sweep_embryo(task):
    seed, multiple, D, rho, ells, settings = task
    embryo = se.grow(D, seed, settings)
    tree_index = lm.build_lineage_tree_index(se.lineage_json(embryo))
    model = sc.LineageTime(embryo, settings)
    children = [embryo.names[k] for k in embryo.terminal]
    parents = [embryo.names[k] for k in embryo.parent[embryo.terminal]]
    rows = []
    for label, ell in ells.items():
        states = model.states(rho, ell)
        travel, state = se.cost_matrices(embryo, states)
        unit = states / np.linalg.norm(states, axis=1, keepdims=True)
        sisters = model.sisters
        row = dict(seed=seed, D_multiple=multiple, D=D, ell_label=label, ell=ell, rho_L=rho,
                   travel_edge_median=float(np.median(np.diag(travel))),
                   state_edge_median=float(np.median(np.diag(state))),
                   sister_cost=float(np.median(1 - (unit[sisters[:, 0]] * unit[sisters[:, 1]]).sum(axis=1))))
        try:
            row.update(light_readouts(travel, state, children, parents, tree_index,
                                      identity=f"{VERSION}:{seed}:{multiple}:{label}"), failure="")
        except ValueError as error:  # degenerate fronts are recorded, not dropped
            row["failure"] = f"{type(error).__name__}: {error}"
        rows.append(row)
    return rows


def gate(sims, cohort):
    """Largest relative difference from the cohort run's lineage-time rows at (D*, ell*)."""
    shared = sims[(sims.D_multiple == 1.0) & (sims.ell_label == "state_median")]
    reference = cohort[cohort.source == "lineage-time"]
    merged = shared.merge(reference, on="seed", suffixes=("", "_run"))
    if len(merged) != len(shared) or not len(merged):
        raise ValueError(f"Gate matched {len(merged)} of {len(shared)} embryos")
    worst = {name: float((np.abs(merged[name] - merged[f"{name}_run"]) / np.abs(merged[f"{name}_run"])).max())
             for name in ("d_LP", "d_CP", "d_full_random", "u_L")}
    return dict(embryos=len(merged), max_relative_difference=worst)


def crossing(x, y, target):
    """First x where y (log scale) reaches ``target`` along the given order; None if it never does."""
    x, y = np.asarray(x, float), np.log(np.maximum(np.asarray(y, float), 1e-12))
    t = np.log(target)
    for k in range(1, len(x)):
        if (y[k - 1] - t) * (y[k] - t) <= 0 and y[k] != y[k - 1]:
            return float(x[k - 1] + (t - y[k - 1]) * (x[k] - x[k - 1]) / (y[k] - y[k - 1]))
    return None


def summarize(sims, real_f):
    rows = []
    for (multiple, label), group in sims.groupby(["D_multiple", "ell_label"], sort=False):
        ok = group[group.failure == ""]
        row = dict(D_multiple=multiple, D=group.D.iloc[0], ell_label=label, ell=group.ell.iloc[0],
                   n_embryos=len(group), n_failed=int((group.failure != "").sum()),
                   front_fraction_mean=float(ok.front_fraction.mean()),
                   share_on_front=float((ok.front_fraction == 0).mean()),
                   share_as_far_as_real=float((ok.front_fraction >= real_f).mean()))
        for name in SUMMARY:
            q = np.percentile(ok[name], [5, 25, 50, 75, 95])
            row.update({f"{name}_p{p}": v for p, v in zip((5, 25, 50, 75, 95), q)})
        rows.append(row)
    return pd.DataFrame(rows).sort_values(["D_multiple", "ell"], ascending=[True, False]).reset_index(drop=True)


def reading(summary, real_f):
    """Edge cost at D* and travel at ell* where the mean front fraction reaches the real value."""
    at_D = summary[summary.D_multiple == 1.0].sort_values("state_edge_median_p50")
    at_ell = summary[summary.ell_label == "state_median"].sort_values("travel_edge_median_p50")
    return dict(real_front_fraction=real_f,
                edge_cost_at_real_f=crossing(at_D.state_edge_median_p50, at_D.front_fraction_mean, real_f),
                travel_at_real_f=crossing(at_ell.travel_edge_median_p50, at_ell.front_fraction_mean, real_f))


def run(run_id, *, n_embryos=50, workers=None, settings=se.Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = se.RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    cohort_record = json.loads((COHORT_RUN / "provenance.json").read_text())
    neutral_record = json.loads((NEUTRAL_RUN / "provenance.json").read_text())
    cohort = pd.read_csv(COHORT_RUN / "simulated_cohort.csv")
    real = pd.read_csv(NEUTRAL_RUN / "real_reference.csv").set_index("reference")
    real_pooled = real.loc["pooled"]
    real_f = float(real_pooled.d_LP / real_pooled.d_full_random)
    if n_embryos > cohort_record["n_embryos"]:
        raise ValueError(f"The cohort run has {cohort_record['n_embryos']} embryos")
    out.mkdir(parents=True, exist_ok=True)
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    started = time.time()
    D_star = neutral_record["calibration"]["D_star"]
    time_model = cohort_record["lineage_time"]
    rho = time_model["rho_L"]
    seeds = [se.CALIBRATION_OFFSET + k for k in range(cohort_record["calibration_embryos"])]
    with ProcessPoolExecutor(min(workers, len(seeds))) as pool:
        embryos = list(pool.map(se.grow, [D_star] * len(seeds), seeds, [settings] * len(seeds)))
    prepared = [sc.LineageTime(e, settings) for e in embryos]
    q1, q3 = neutral_record["targets"]["state_edge_quartiles"]
    fitted = dict(state_q1=calibrate_ell(prepared, rho, q1), state_median=time_model["ell"],
                  state_q3=calibrate_ell(prepared, rho, q3))
    fitted_check = {label: float(sc.mean_time_stats(prepared, rho, ell)[0]) for label, ell in fitted.items()}
    print("ell", fitted, "edge cost", fitted_check, flush=True)
    D_levels, ell_levels = levels(D_star, fitted)
    tasks = [(seed, multiple, D, rho, ell_levels, settings) for seed in range(n_embryos)
             for multiple, D in D_levels.items()]
    with ProcessPoolExecutor(workers) as pool:
        sims = pd.DataFrame([row for rows in pool.map(_sweep_embryo, tasks) for row in rows])
    sims.to_csv(out / "simulated_readouts.csv", index=False)
    check = gate(sims, cohort)
    if max(check["max_relative_difference"].values()) > GATE_TOL:
        raise ValueError(f"Sweep does not reproduce the cohort run: {check}")
    summary = summarize(sims, real_f)
    summary.to_csv(out / "summary.csv", index=False)
    real_row = dict(front_fraction=real_f, cp_fraction=float(real_pooled.d_CP / real_pooled.d_full_random),
                    **{name: float(real_pooled[name]) for name in (
                        "u_L", "similarity_travel", "similarity_state", "max_similarity", "natural_travel_z",
                        "natural_state_z", "travel_edge_median", "state_edge_median")})
    record = dict(version=VERSION, run_id=run_id, cohort_run=COHORT_RUN.parent.name,
                  neutral_run=NEUTRAL_RUN.parent.name, gate=check, lineage_time=time_model, D_star=D_star,
                  ell_fitted=fitted, ell_fitted_edge_cost=fitted_check, targets=neutral_record["targets"],
                  D_levels={str(k): v for k, v in D_levels.items()}, ell_levels=ell_levels, n_embryos=n_embryos,
                  real_pooled=real_row, reading=reading(summary, real_f), seed_base=se.SEED_BASE,
                  intervals=se.INTERVALS, failures=int((sims.failure != "").sum()),
                  seconds=round(time.time() - started, 1),
                  sources={name: se.file_hash(se.ROOT / name) for name in SOURCES},
                  files={p.name: se.file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    return out, record, summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--embryos", type=int, default=50)
    parser.add_argument("--workers", type=int, default=None)
    args = parser.parse_args(argv)
    out, record, summary = run(args.run_id, n_embryos=args.embryos, workers=args.workers)
    print(summary[["D_multiple", "ell_label", "n_failed", "front_fraction_mean", "front_fraction_p50", "u_L_p50",
                   "travel_edge_median_p50", "state_edge_median_p50", "sister_cost_p50"]].to_string(index=False))
    print(json.dumps(dict(out=str(out), gate=record["gate"], reading=record["reading"],
                          failures=record["failures"], seconds=record["seconds"]), indent=2))


if __name__ == "__main__":
    main()
