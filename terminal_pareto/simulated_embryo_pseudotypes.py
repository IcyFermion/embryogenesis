"""Where cell types sit between centre and surface: the real embryo against pseudo-types of simulated embryos.

Request (author, 2026-12-26, after the supervisor's review): the supplementary figure should show what the
simulated embryos lack. They have no spatially structured cell types. The state model stays the lineage-time model
of Figure S3 with no preset types; types are read off the finished states.

Design (fixed before the run, 2026-12-26):

* Embryos: the 50 of ``time_sweep_20261218`` at the fitted strengths (D*, rho_L*, ell*), regrown. A gate requires
  each embryo's median travel and cell-state distance to equal the sweep's row (relative difference at most 1e-9).
* Real types: the fate classes (``fate_classes``) with at least 15 of the 275 terminal cells: six classes, 265 cells.
* Pseudo-types: each simulated embryo's 500 terminal cells are clustered on their unit state vectors into six groups
  whose sizes are fixed to the real class proportions (largest-remainder rounding). Size-constrained k-means:
  alternate cluster means and the optimal cell-to-place assignment; 10 k-means starts, lowest within-cluster sum of
  squares kept. Positions play no part. A pseudo-type is matched to a real class by size only.
* Depth: positions rotated to principal axes, centred, each axis scaled by its half-range
  (``simulated_embryo_spatial.normalize``); a cell's depth is the percentile of its distance from the centre among
  all cells present (491 tracked cells per real embryo, 500 per simulated embryo). 0 centre, 1 surface.
* Readouts: mean depth percentile per type; radial order, the share of the variance of depth percentiles explained by
  type minus its mean under 200 label permutations.
* Stated as a difference only if each of the three real embryos has a radial order above that of all 50 simulated.
* Controls: (a) the same clustering applied to the real cells' 20 measured proteins (types read off state in both);
  (b) unconstrained k-means with six clusters on the simulated states.

The simulations change the outcome of development: this shows what the model lacks; it is not a null.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_pseudotypes --run-id NAME
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import rankdata
from sklearn.cluster import KMeans

import fate_classes as fc
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_spatial as sp
from terminal_pareto import simulated_embryo_time_sweep as ts

VERSION = "simulated-embryo-pseudotypes-v1"
SWEEP_RUN = se.RUN_ROOT / "time_sweep_20261218/analysis"
MIN_CELLS = 15
STARTS = 10
N_PERM = 200
MAX_ROUNDS = 100
SEED_OFFSET = 26
SOURCES = tuple(dict.fromkeys(ts.SOURCES + sp.SOURCES + ("fate_classes.py", fc.RANKING_SCRIPT,
                              "terminal_pareto/simulated_embryo_pseudotypes.py")))


def group_sizes(counts, n):
    """``n`` cells split in the proportions of ``counts`` (largest remainder; ties to the earlier class)."""
    share = np.asarray(counts, float) / np.sum(counts) * n
    sizes = np.floor(share).astype(int)
    for k in np.argsort(-(share - sizes), kind="stable")[: n - sizes.sum()]:
        sizes[k] += 1
    return sizes


def unit_vectors(states):
    return states / np.linalg.norm(states, axis=1, keepdims=True)


def sized_clusters(states, sizes, starts=STARTS):
    """Cluster unit state vectors into groups of exactly ``sizes`` cells; label k has ``sizes[k]`` cells."""
    unit = unit_vectors(states)
    sizes = np.asarray(sizes)
    if sizes.sum() != len(unit):
        raise ValueError("Group sizes must add up to the number of cells")
    places = np.repeat(np.arange(len(sizes)), sizes)
    best, best_cost = None, np.inf
    for start in range(starts):
        raw = KMeans(len(sizes), n_init=1, random_state=start).fit(unit)
        found = np.bincount(raw.labels_, minlength=len(sizes))
        centres = np.empty_like(raw.cluster_centers_)
        centres[np.argsort(-sizes, kind="stable")] = raw.cluster_centers_[np.argsort(-found, kind="stable")]
        labels = None
        for _ in range(MAX_ROUNDS):
            cost = ((unit[:, None, :] - centres[None]) ** 2).sum(axis=2)
            _, place = linear_sum_assignment(cost[:, places])
            new = places[place]
            if labels is not None and np.array_equal(new, labels):
                break
            labels = new
            centres = np.stack([unit[labels == k].mean(axis=0) for k in range(len(sizes))])
        total = float(((unit - centres[labels]) ** 2).sum())
        if total < best_cost - 1e-12:
            best, best_cost = labels, total
    return best


def depth_percentile(xyz):
    """Percentile of each cell's normalized distance from the centre (0 centre, 1 surface)."""
    radius = np.linalg.norm(sp.normalize(xyz), axis=1)
    return (rankdata(radius) - 0.5) / len(radius)


def readouts(depth, labels, n_types, rng):
    """Mean depth per type and the permutation-corrected radial order."""
    chance = np.mean([sp.eta2(depth, labels[rng.permutation(len(labels))]) for _ in range(N_PERM)])
    return dict(n=len(labels), radial_order=sp.eta2(depth, labels) - float(chance),
                **{f"depth_{k}": float(depth[labels == k].mean()) for k in range(n_types)},
                **{f"cells_{k}": int((labels == k).sum()) for k in range(n_types)})


def rng_for(*key):
    return np.random.default_rng(np.random.SeedSequence([se.SEED_BASE, SEED_OFFSET, *key]))


def real_embryo():
    """Major classes (largest first), and per embryo the depth readouts of the fate classes and of state clusters."""
    real = sp.real_embryos()
    names = real["names"][real["terminal"]]
    fate = fc.terminal_fate_classes(list(names))
    counts = Counter(fate.values())
    classes = sorted((c for c in counts if counts[c] >= MIN_CELLS), key=lambda c: (-counts[c], c))
    keep = np.asarray([fate[c] in classes for c in names])
    labels = np.asarray([classes.index(fate[c]) for c in names[keep]])
    sizes = np.bincount(labels)
    clusters = sized_clusters(real["states"][real["terminal"]][keep], sizes)
    rows, cells = [], []
    for k in range(len(real["xyz"])):
        depth = depth_percentile(real["xyz"][k])[real["terminal"]][keep]
        for kind, values in (("fate", labels), ("state_clusters", clusters)):
            rows.append(dict(source="real", types=kind, embryo=k + 1,
                             **readouts(depth, values, len(classes), rng_for(1000 + k))))
        cells.append(pd.DataFrame(dict(embryo=k + 1, cell=names[keep], type=labels, state_cluster=clusters,
                                       depth=depth)))
    return classes, sizes, pd.DataFrame(rows), pd.concat(cells, ignore_index=True)


def simulated_embryo(task):
    seed, D, rho, ell, counts, settings = task
    embryo = se.grow(D, seed, settings)
    states = sc.LineageTime(embryo, settings).states(rho, ell)
    travel, state = se.cost_matrices(embryo, states)
    terminal = states[embryo.terminal]
    depth = depth_percentile(embryo.position[embryo.terminal])
    sized = sized_clusters(terminal, group_sizes(counts, len(terminal)))
    free = KMeans(len(counts), n_init=STARTS, random_state=0).fit_predict(unit_vectors(terminal))
    free = np.argsort(np.argsort(-np.bincount(free), kind="stable"), kind="stable")[free]  # largest cluster first
    rows = [dict(source="simulated", types=kind, seed=seed, **readouts(depth, labels, len(counts), rng_for(seed)))
            for kind, labels in (("pseudo_types", sized), ("kmeans", free))]
    cells = pd.DataFrame(dict(seed=seed, cell=[embryo.names[k] for k in embryo.terminal], type=sized, depth=depth))
    return rows, cells, dict(seed=seed, travel_edge_median=float(np.median(np.diag(travel))),
                             state_edge_median=float(np.median(np.diag(state))))


def gate(found, sweep):
    merged = pd.DataFrame(found).merge(sweep, on="seed", suffixes=("", "_sweep"))
    if len(merged) != len(sweep):
        raise ValueError(f"Gate matched {len(merged)} of {len(sweep)} embryos")
    worst = {c: float((merged[c] / merged[f"{c}_sweep"] - 1).abs().max())
             for c in ("travel_edge_median", "state_edge_median")}
    if max(worst.values()) > ts.GATE_TOL:
        raise ValueError(f"Simulated embryos do not reproduce the sweep: {worst}")
    return dict(embryos=len(merged), max_relative_difference=worst)


def summarize(real, sims, classes):
    """One row per type: real mean and range over embryos, simulated median and 5-95% range over embryos."""
    fate, pseudo = real[real.types == "fate"], sims[sims.types == "pseudo_types"]
    rows = []
    for k, name in enumerate(classes):
        r, s = fate[f"depth_{k}"], pseudo[f"depth_{k}"]
        rows.append(dict(type=name, cells_real=int(fate[f"cells_{k}"].iloc[0]), cells_simulated=int(pseudo[f"cells_{k}"].iloc[0]),
                         real_mean=r.mean(), real_low=r.min(), real_high=r.max(), simulated_p5=s.quantile(.05),
                         simulated_p50=s.median(), simulated_p95=s.quantile(.95)))
    return pd.DataFrame(rows)


def reading(real, sims):
    order = lambda frame, kind: frame[frame.types == kind].radial_order
    spread = lambda x: dict(p5=float(x.quantile(.05)), median=float(x.median()), p95=float(x.quantile(.95)), max=float(x.max()))
    fate, clusters, pseudo = order(real, "fate"), order(real, "state_clusters"), order(sims, "pseudo_types")
    return dict(real_fate=[float(v) for v in fate], real_state_clusters=[float(v) for v in clusters],
                pseudo_types=spread(pseudo), kmeans=spread(order(sims, "kmeans")),
                all_real_above_all_simulated=bool(fate.min() > pseudo.max()),
                all_real_state_clusters_above_all_simulated=bool(clusters.min() > pseudo.max()))


def run(run_id, *, workers=None, settings=se.Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = se.RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    sweep_record = json.loads((SWEEP_RUN / "provenance.json").read_text())
    for name, expected in sweep_record["files"].items():
        if se.file_hash(SWEEP_RUN / name) != expected:
            raise ValueError(f"Sweep file changed: {name}")
    sweep = pd.read_csv(SWEEP_RUN / "simulated_readouts.csv")
    sweep = sweep[(sweep.D_multiple == 1.0) & (sweep.ell_label == "state_median")]
    started = time.time()
    classes, counts, real, real_cells = real_embryo()
    tasks = [(int(r.seed), float(r.D), float(r.rho_L), float(r.ell), counts, settings) for r in sweep.itertuples()]
    with ProcessPoolExecutor(workers or min(16, os.cpu_count() or 1)) as pool:
        done = list(pool.map(simulated_embryo, tasks))
    check = gate([d[2] for d in done], sweep[["seed", "travel_edge_median", "state_edge_median"]])
    sims = pd.DataFrame([row for d in done for row in d[0]])
    out.mkdir(parents=True, exist_ok=True)
    real.to_csv(out / "real_readouts.csv", index=False)
    real_cells.to_csv(out / "real_cells.csv", index=False)
    sims.to_csv(out / "simulated_readouts.csv", index=False)
    pd.concat([d[1] for d in done], ignore_index=True).to_csv(out / "simulated_cells.csv", index=False)
    summary = summarize(real, sims, classes)
    summary.to_csv(out / "summary.csv", index=False)
    record = dict(version=VERSION, run_id=run_id, sweep_run=SWEEP_RUN.parent.name, classes=classes,
                  real_counts=[int(c) for c in counts], n_embryos=len(done), n_permutations=N_PERM, gate=check,
                  reading=reading(real, sims), seconds=round(time.time() - started, 1),
                  sources={name: se.file_hash(se.ROOT / name) for name in SOURCES},
                  files={p.name: se.file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    return out, record, summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--workers", type=int)
    args = parser.parse_args(argv)
    out, record, summary = run(args.run_id, workers=args.workers)
    print(summary.round(3).to_string(index=False))
    print(json.dumps(dict(out=str(out), gate=record["gate"], reading=record["reading"], seconds=record["seconds"]), indent=2))


if __name__ == "__main__":
    main()
