"""One representative lineage-time embryo on its Pareto front, for the supplementary calibration figure.

The supplementary figure (``publication/v2``) shows one simulated embryo the way Figure 2A shows the
real lineage: its front, its lineage and its cousin-shuffle clouds, in the endpoint coordinates of
the terminal analysis. This module stores them, so the figure only reads a run.

Selection (fixed before the run, 2026-12-18): among the 50 embryos of ``time_sweep_20261218`` at
the fitted strengths (D*, ell*), the embryo ranked 25th of 50 by front fraction (the lower median;
ties by seed). Its tree, positions and states are regrown exactly; a gate requires its d_LP,
d_CP, d_full_random and u to equal the sweep's row (relative difference at most 1e-9).

Outputs: ``front.csv`` (the 301-weight sweep: alpha, costs, D1, D2, u, lineage similarity),
``clouds.csv`` (family, D1, D2: first-, second- and third-cousin shuffles, 1000 draws each, seeds
42-44, and the full-random shuffle, 2000 draws, seed 45, as ``simulated_embryo.FAMILIES``),
``example.json`` (seed, natural point, first-cousin mean, metrics) and ``provenance.json``.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_example --run-id NAME
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd

from terminal_pareto import lineage_metrics as lm
from terminal_pareto import pareto_engine as pe
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_time_sweep as ts
from terminal_pareto.cross_species_analysis import analyze

VERSION = "simulated-embryo-example-v1"
SWEEP_RUN = se.RUN_ROOT / "time_sweep_20261218/analysis"
RANK = 24  # zero-based: the 25th of 50, the lower median
GATED = ("d_LP", "d_CP", "d_full_random", "u_L")
SOURCES = ts.SOURCES + ("terminal_pareto/simulated_embryo_example.py",)


def select(sims, rank=RANK):
    """The embryo at ``rank`` by front fraction at (D*, ell*); ties broken by seed."""
    matched = sims[(sims.D_multiple == 1.0) & (sims.ell_label == "state_median")]
    ordered = matched.sort_values(["front_fraction", "seed"], kind="mergesort").reset_index(drop=True)
    return ordered.iloc[rank]


def example(seed, D, rho, ell, settings=se.Settings(), identity=VERSION):
    """Front, clouds and metrics of one lineage-time embryo in endpoint coordinates."""
    embryo = se.grow(D, seed, settings)
    states = sc.LineageTime(embryo, settings).states(rho, ell)
    travel, state = se.cost_matrices(embryo, states)
    children = [embryo.names[k] for k in embryo.terminal]
    parents = np.asarray([embryo.names[k] for k in embryo.parent[embryo.terminal]])
    tree_index = lm.build_lineage_tree_index(se.lineage_json(embryo))
    groups = {steps: pe.build_ancestor_groups(children, tree_index, steps) for steps in (2, 3, 4)}
    result = analyze(travel, state, parents, groups[2], intervals=se.INTERVALS, identity=identity)
    m, curve, transform = result["metrics"], result["curve"], result["transform"]
    nearest = m["nearest_index"]
    px, py = curve.D1.to_numpy()[nearest], curve.D2.to_numpy()[nearest]
    clouds, distances = [], {}
    for family, (steps, cloud_seed, draws) in se.FAMILIES.items():
        family_groups = [list(range(len(parents)))] if steps is None else groups[steps]
        rt, rs = pe.compute_group_shuffle_costs(travel, state, family_groups, n_random=draws, seed=cloud_seed)
        dx, dy = transform.transform(rt, rs)
        distances[family] = float(np.hypot(dx.mean() - px, dy.mean() - py))
        clouds.append(pd.DataFrame(dict(family=family, D1=dx, D2=dy)))
    metrics = dict(d_LP=m["d_LP"], d_CP=m["d_NP"], d_full_random=distances["full_random"], u_L=m["u_L"],
                   front_fraction=m["d_LP"] / distances["full_random"],
                   cp_fraction=m["d_NP"] / distances["full_random"],
                   similarity_travel=m["retention_travel"], similarity_state=m["retention_state"],
                   max_similarity=m["max_edge_retention"], natural_D1=m["natural_D1"], natural_D2=m["natural_D2"],
                   null_D1=m["null_D1"], null_D2=m["null_D2"], nearest_index=int(nearest),
                   maximum_index=int(m["maximum_index"]), n_edges=len(parents),
                   travel_edge_median=float(np.median(np.diag(travel))),
                   state_edge_median=float(np.median(np.diag(state))),
                   **{f"d_{family}": value for family, value in distances.items() if family != "full_random"})
    front = curve[["alpha_travel", "travel", "cell_state", "D1", "D2", "u", "edge_retention"]]
    return front, pd.concat(clouds, ignore_index=True), metrics


def gate(metrics, row):
    worst = {name: abs(metrics[name] - float(row[name])) / abs(float(row[name])) for name in GATED}
    if max(worst.values()) > ts.GATE_TOL:
        raise ValueError(f"Example does not reproduce the sweep: {worst}")
    return worst


def run(run_id, settings=se.Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = se.RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    sweep = json.loads((SWEEP_RUN / "provenance.json").read_text())
    for name, expected in sweep["files"].items():
        if se.file_hash(SWEEP_RUN / name) != expected:
            raise ValueError(f"Sweep file changed: {name}")
    sims = pd.read_csv(SWEEP_RUN / "simulated_readouts.csv")
    row = select(sims)
    started = time.time()
    seed = int(row.seed)
    front, clouds, metrics = example(seed, float(row.D), float(row.rho_L), float(row.ell), settings,
                                     identity=f"{VERSION}:{seed}")
    check = gate(metrics, row)
    out.mkdir(parents=True, exist_ok=True)
    front.to_csv(out / "front.csv", index=False)
    clouds.to_csv(out / "clouds.csv", index=False)
    matched = sims[(sims.D_multiple == 1.0) & (sims.ell_label == "state_median")]
    (out / "example.json").write_text(json.dumps(dict(
        seed=seed, D=float(row.D), rho_L=float(row.rho_L), ell=float(row.ell), rank=RANK, of=len(matched),
        sweep_front_fraction_median=float(matched.front_fraction.median()), real_pooled=sweep["real_pooled"],
        metrics=metrics), indent=2) + "\n")
    record = dict(version=VERSION, run_id=run_id, sweep_run=SWEEP_RUN.parent.name, selection=dict(rank=RANK, seed=seed),
                  gate=check, seconds=round(time.time() - started, 1),
                  sources={name: se.file_hash(se.ROOT / name) for name in SOURCES},
                  files={p.name: se.file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    return out, record, metrics


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    args = parser.parse_args(argv)
    out, record, metrics = run(args.run_id)
    print(json.dumps(dict(out=str(out), selection=record["selection"], gate=record["gate"],
                          front_fraction=metrics["front_fraction"], u_L=metrics["u_L"], seconds=record["seconds"]),
                     indent=2))


if __name__ == "__main__":
    main()
