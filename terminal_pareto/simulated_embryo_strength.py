"""Front fraction against the two calibrated inheritance strengths (inheritance-only model).

Question (author, 2026-12-09): the simulations are calibrated on the real lineage, which sits near
its front; is the calibration circular? The calibration fits two per-edge magnitudes, never the
front fraction f = d(L, P*) / d(random, P*): how far a daughter travels from where her mother
divided (D) and how much her state changes (rho). This sweep shows how strongly f depends on
those two magnitudes, so the page can show what a calibrated model can and cannot test.

Model and readout: exactly the neutral run (``simulated_embryo``, run ``neutral_ar1_20261207``):
the same embryos (seeds 0 to n-1), the same noise, ``ar1_states``, and the unchanged analysis
with its full-random cloud (seed 45, 2000 draws). Grid: D at 0, 1/2, 1, 2 and 4 times the run's
D*; rho at 0, 0.2, 0.45, 0.7, 0.9, 0.95 and the run's three calibrated values (matching the real
per-edge state-cost quartiles and median). A gate checks that the shared settings (D/2, D*, 2D*
by the three calibrated rho) reproduce the neutral run's d_LP and d_full_random exactly.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_strength --run-id NAME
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
from terminal_pareto.cross_species_analysis import analyze

VERSION = "simulated-embryo-strength-v1"
NEUTRAL_RUN = se.RUN_ROOT / "neutral_ar1_20261207/analysis"
D_MULTIPLES = (0.0, 0.5, 1.0, 2.0, 4.0)
RHO_FIXED = (0.0, 0.2, 0.45, 0.7, 0.9, 0.95)
NEUTRAL_D = {0.5: "half", 1.0: "matched", 2.0: "double"}


def front_fraction(travel, state, children, parents, tree_index, identity):
    """d_LP and the full-random cloud's distance to the same front point, as ``se.readouts``."""
    parents = np.asarray(parents)
    groups = pe.build_ancestor_groups(list(children), tree_index, 2)
    result = analyze(travel, state, parents, groups, intervals=se.INTERVALS, identity=identity)
    m, curve, transform = result["metrics"], result["curve"], result["transform"]
    nearest = m["nearest_index"]
    _, seed, draws = se.FAMILIES["full_random"]
    rt, rs = pe.compute_group_shuffle_costs(travel, state, [list(range(len(parents)))], n_random=draws, seed=seed)
    dx, dy = transform.transform(rt, rs)
    d_random = float(np.hypot(dx.mean() - curve["D1"].to_numpy()[nearest], dy.mean() - curve["D2"].to_numpy()[nearest]))
    return dict(d_LP=m["d_LP"], d_full_random=d_random, front_fraction=m["d_LP"] / d_random, u_L=m["u_L"],
                similarity_state=m["retention_state"])


def levels(calibration):
    """The grid: D values by multiple of D*, rho values with their labels (calibrated ones named)."""
    D = {multiple: multiple * calibration["D_star"] for multiple in D_MULTIPLES}
    rho = {f"{value:g}": value for value in RHO_FIXED}
    rho.update({name: value for name, value in calibration["rho"].items()})
    return D, dict(sorted(rho.items(), key=lambda item: item[1]))


def _sweep_embryo(task):
    seed, multiple, D, rhos, settings = task
    embryo = se.grow(D, seed, settings)
    tree_index = lm.build_lineage_tree_index(se.lineage_json(embryo))
    noise = se.state_noise(embryo, settings)
    children = [embryo.names[k] for k in embryo.terminal]
    parents = [embryo.names[k] for k in embryo.parent[embryo.terminal]]
    rows = []
    for label, rho in rhos.items():
        travel, state = se.cost_matrices(embryo, se.ar1_states(embryo.parent, noise, rho))
        row = dict(seed=seed, D_multiple=multiple, D=D, rho_label=label, rho=rho,
                   travel_edge_median=float(np.median(np.diag(travel))),
                   state_edge_median=float(np.median(np.diag(state))))
        try:
            row.update(front_fraction(travel, state, children, parents, tree_index,
                                      identity=f"{VERSION}:{seed}:{multiple}:{label}"), failure="")
        except ValueError as error:  # degenerate fronts are recorded, not dropped
            row["failure"] = f"{type(error).__name__}: {error}"
        rows.append(row)
    return rows


def gate(sims, neutral):
    """Largest relative difference from the neutral run on the settings both contain."""
    shared = sims[sims.D_multiple.isin(NEUTRAL_D) & sims.rho_label.isin(["state_q1", "state_median", "state_q3"])].copy()
    shared["D_level"] = shared.D_multiple.map(NEUTRAL_D)
    shared["rho_level"] = shared.rho_label.replace({"state_median": "matched"})
    merged = shared.merge(neutral, on=["seed", "D_level", "rho_level"], suffixes=("", "_run"))
    if len(merged) != len(shared) or not len(merged):
        raise ValueError(f"Gate matched {len(merged)} of {len(shared)} settings")
    worst = {name: float((np.abs(merged[name] - merged[f"{name}_run"]) / np.abs(merged[f"{name}_run"])).max())
             for name in ("d_LP", "d_full_random")}
    return dict(settings=len(merged), max_relative_difference=worst)


def summarize(sims):
    rows = []
    for (multiple, label), group in sims.groupby(["D_multiple", "rho_label"], sort=False):
        ok = group[group.failure == ""]
        row = dict(D_multiple=multiple, D=group.D.iloc[0], rho_label=label, rho=group.rho.iloc[0],
                   n_embryos=len(group), n_failed=int((group.failure != "").sum()))
        for name in ("front_fraction", "travel_edge_median", "state_edge_median", "u_L", "similarity_state"):
            q = np.percentile(ok[name], [5, 25, 50, 75, 95])
            row.update({f"{name}_p{p}": v for p, v in zip((5, 25, 50, 75, 95), q)})
        rows.append(row)
    return pd.DataFrame(rows).sort_values(["D_multiple", "rho"]).reset_index(drop=True)


def run(run_id, *, n_embryos=20, workers=None, settings=se.Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = se.RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    neutral_record = json.loads((NEUTRAL_RUN / "provenance.json").read_text())
    neutral = pd.read_csv(NEUTRAL_RUN / "simulated_readouts.csv")
    if n_embryos > neutral_record["n_embryos"]:
        raise ValueError(f"The neutral run has {neutral_record['n_embryos']} embryos")
    out.mkdir(parents=True, exist_ok=True)
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    started = time.time()
    D_levels, rho_levels = levels(neutral_record["calibration"])
    tasks = [(seed, multiple, D, rho_levels, settings) for seed in range(n_embryos) for multiple, D in D_levels.items()]
    with ProcessPoolExecutor(workers) as pool:
        sims = pd.DataFrame([row for rows in pool.map(_sweep_embryo, tasks) for row in rows])
    sims.to_csv(out / "simulated_readouts.csv", index=False)
    check = gate(sims, neutral)
    if max(check["max_relative_difference"].values()) > 1e-9:
        raise ValueError(f"Sweep does not reproduce the neutral run: {check}")
    summary = summarize(sims)
    summary.to_csv(out / "summary.csv", index=False)
    record = dict(version=VERSION, run_id=run_id, neutral_run=NEUTRAL_RUN.parent.name, gate=check,
                  targets=neutral_record["targets"], calibration=neutral_record["calibration"],
                  D_levels={str(k): v for k, v in D_levels.items()}, rho_levels=rho_levels, n_embryos=n_embryos,
                  seed_base=se.SEED_BASE, intervals=se.INTERVALS, failures=int((sims.failure != "").sum()),
                  seconds=round(time.time() - started, 1),
                  files={p.name: se.file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    return out, record, summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--embryos", type=int, default=20)
    parser.add_argument("--workers", type=int, default=None)
    args = parser.parse_args(argv)
    out, record, summary = run(args.run_id, n_embryos=args.embryos, workers=args.workers)
    print(summary[["D_multiple", "rho_label", "rho", "n_failed", "front_fraction_p50", "travel_edge_median_p50",
                   "state_edge_median_p50"]].to_string(index=False))
    print(json.dumps(dict(out=str(out), gate=record["gate"], failures=record["failures"], seconds=record["seconds"]),
                     indent=2))


if __name__ == "__main__":
    main()
