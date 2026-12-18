"""Does the simulated terminal cohort look like the real one? Whole-cohort statistics, and a lineage-time state model.

A sanity check asked for by the author's supervisor (2026-12-08): the simulated
terminal cohort should resemble the real embryo in how cell state and cell type
are distributed across the whole embryo, not only on the edges the calibration
uses. The same statistics are computed on the real 275-cell cohort (positions
from each tracked embryo) and on the simulated cohorts (a 275-cell subsample of
each embryo, the types module's neighbour subsample):

* type concordance and state similarity (median cosine cost over the median over
  all pairs) against spatial neighbour rank, in rank bins;
* mean cosine cost between terminal cells by lineage path length (sisters 2,
  first cousins 4), as in Figure 1D;
* quantiles of all pairwise costs, the participation ratio and the variance shares
  of the first and first three principal components of the unit state vectors,
  and the type R^2;
* how well each cell's mother is recognised: the share of cells whose own mother
  is the closest mother by state, and which mothers (aunts, the mother's cousins,
  more distant ones) are closer.

Settings: the four of ``positional_field_20261208`` (regenerated from its
provenance; a gate recomputes their edge coupling and neighbour state ratio
exactly), and a lineage-time model built to resemble the real cohort's
relatedness structure: every cell's state is drawn jointly (a Gaussian process
over lineage and time), with correlation rho_L ** path(i, j) *
exp(-((t_i - t_j) / ell) ** 2), where t is the middle of the cell's life in cell
cycles (mothers: birth to division; terminal cells: birth to the end). rho_L is
set to the real median terminal-sister cost, ell to the real median edge cost; the
lineage-time model also runs the full Pareto readouts.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_cohort --run-id NAME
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
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist, squareform

import fate_classes as fc
from terminal_pareto import data_loader as dl
from terminal_pareto import feature_sensitivity as fs
from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_field as sf
from terminal_pareto import simulated_embryo_types as st

VERSION = "simulated-embryo-cohort-v1"
ROOT = se.ROOT
RUN_ROOT = se.RUN_ROOT
FIELD_RUN = RUN_ROOT / "positional_field_20261208" / "analysis"
RANK_BINS = ((1, 5), (6, 10), (11, 20), (21, 40), (41, 80), (81, 160))
PATH_BINS = ((2, 2), (3, 4), (5, 6), (7, 8), (9, 10), (11, 12), (13, 14), (15, 16), (17, 20))
RELATIONS = ("aunt", "mother_cousin", "distant")
TIME_ROUNDS = 3
JITTER = 1e-8
SOURCES = sf.SOURCES + ("terminal_pareto/simulated_embryo_cohort.py",)


# ── Statistics shared by the real and the simulated cohorts ──

def path_lengths(chains):
    """Path lengths between cells given each cell's chain (itself, then its ancestors up to the root)."""
    index = [{name: k for k, name in enumerate(chain)} for chain in chains]
    out = np.zeros((len(chains), len(chains)), int)
    for i, chain in enumerate(chains):
        for j in range(i + 1, len(chains)):
            k = next(k for k, name in enumerate(chain) if name in index[j])
            out[i, j] = out[j, i] = k + index[j][chain[k]]
    return out


def name_chain(name):
    """Simulated names are binary strings from the root "S": ancestors are prefixes."""
    return [name[:k] for k in range(len(name), 0, -1)]


def cohort_stats(vectors, xyz, labels, paths):
    unit = vectors / np.linalg.norm(vectors, axis=1, keepdims=True)
    cost = squareform(pdist(unit, "cosine"))
    upper = np.triu_indices(len(unit), 1)
    pairs, pair_paths = cost[upper], paths[upper]
    overall = np.median(pairs)
    _, near = cKDTree(xyz).query(xyz, RANK_BINS[-1][1] + 1)
    rows = np.arange(len(unit))[:, None]
    out = {}
    for lo, hi in RANK_BINS:
        cols = near[:, lo:hi + 1]
        out[f"type_rank_{lo}_{hi}"] = float(np.mean(labels[cols] == labels[:, None]))
        out[f"state_rank_{lo}_{hi}"] = float(np.median(cost[rows, cols]) / overall)
    for lo, hi in PATH_BINS:
        chosen = (pair_paths >= lo) & (pair_paths <= hi)
        out[f"path_{lo}_{hi}"] = float(pairs[chosen].mean()) if chosen.any() else np.nan
    out.update({f"pair_q{q}": float(np.percentile(pairs, q)) for q in (5, 25, 50, 75, 95)})
    eigen = np.sort(np.linalg.eigvalsh(np.cov(unit.T)))[::-1]
    out.update(participation=float(eigen.sum() ** 2 / (eigen ** 2).sum()), pc1=float(eigen[0] / eigen.sum()),
               pc3=float(eigen[:3].sum() / eigen.sum()), type_r2=st.type_r2(vectors, labels))
    return out


def mother_recognition(state, parents, chain):
    """Own mother closest by state (share of cells), median count of closer mothers, and closer mothers
    per cell by relation to the own mother. ``state`` has mother slots in rows (one per distinct mother
    is used), terminal cells in columns."""
    parents = np.asarray(parents)
    _, first = np.unique(parents, return_index=True)
    slots = np.sort(first)
    mothers, cost = parents[slots], state[slots]
    chains = {m: chain(m) for m in mothers}
    counts, relations = [], dict.fromkeys(RELATIONS, 0)
    for j in range(cost.shape[1]):
        own = int(np.flatnonzero(mothers == parents[j])[0])
        closer = np.flatnonzero(cost[:, j] < cost[own, j])
        counts.append(len(closer))
        own_chain = chains[mothers[own]]
        for k in closer:
            other = {name: i for i, name in enumerate(chains[mothers[k]])}
            depth = next(i for i, name in enumerate(own_chain) if name in other)
            same = depth == other[own_chain[depth]]  # same generation: aunt (1) or the mother's cousin (2)
            relations["aunt" if same and depth == 1 else "mother_cousin" if same and depth == 2 else "distant"] += 1
    counts = np.asarray(counts)
    return dict(own_closest=float(np.mean(counts == 0)), closer_median=float(np.median(counts)),
                closer_share=float(np.mean(counts) / (len(mothers) - 1)),
                **{f"closer_{name}": value / len(counts) for name, value in relations.items()})


def relative_ancestry(unit, terminal, parent):
    """Median cost from each terminal cell to its grandmother, and mean cost between sister mothers."""
    mothers = parent[terminal]
    grand = parent[mothers]
    distinct = np.unique(mothers)
    sisters = [(a, b) for i, a in enumerate(distinct) for b in distinct[i + 1:] if parent[a] == parent[b]]
    return dict(grandmother_cost=float(np.median(1 - (unit[grand] * unit[terminal]).sum(axis=1))),
                mother_sisters_cost=float(np.mean([1 - unit[a] @ unit[b] for a, b in sisters])) if sisters else np.nan)


# ── Real cohort ──

def real_cohort():
    index = lm.build_lineage_tree_index(dl.load_json(str(ROOT / "data/cell_lineage.json")))
    primary, state = fs.load_primary(index)
    children = [c for c, _ in primary.terms]
    fine = fc.terminal_fate_classes(children)
    labels = np.asarray([st.CLASSES.index(st.COARSE.get(fine[c], "other")) for c in children])
    protein = dl.load_protein_expression(str(ROOT / fs.PROTEIN_ZSCORE))
    features = dl.load_prot_sel(str(ROOT / fs.PROTEIN_TOP20))
    vectors = protein.loc[children, features].to_numpy(float)
    chain = lambda name: [name] + index[name]["ancestors"]  # noqa: E731
    paths = path_lengths([chain(c) for c in children])
    shared = mother_recognition(state, primary.parents, chain)
    parents = np.asarray(primary.parents)
    names = sorted(set(protein.index))
    unit = protein.loc[names, features].to_numpy(float)
    unit = pd.DataFrame(unit / np.linalg.norm(unit, axis=1, keepdims=True), index=names)
    cost = lambda a, b: 1 - (unit.loc[list(a)].to_numpy() * unit.loc[list(b)].to_numpy()).sum(axis=1)  # noqa: E731
    distinct = sorted(set(parents))
    mother_sisters = [(a, b) for i, a in enumerate(distinct) for b in distinct[i + 1:]
                      if index[a]["parent"] == index[b]["parent"]]
    sisters = [(children[i], children[j]) for i in range(len(children)) for j in range(i + 1, len(children))
               if parents[i] == parents[j]]
    shared.update(grandmother_cost=float(np.median(cost([index[c]["ancestors"][1] for c in children], children))),
                  mother_sisters_cost=float(np.mean(cost(*zip(*mother_sisters)))),
                  sister_cost=float(np.median(cost(*zip(*sisters)))), edge_cost=float(np.median(np.diag(state))))
    rows = []
    for label, path, cutoff in dl.CE_REPLICATES:
        xyz, _ = dl.load_elegans_tracking(cutoff, path)
        positions = np.asarray([np.asarray(xyz[c], float) for c in children])
        rows.append(dict(source="real", embryo=label, **cohort_stats(vectors, positions, labels, paths), **shared))
    by_class = []
    _, first = np.unique(parents, return_index=True)
    slots = np.sort(first)
    for j, child in enumerate(children):
        own = int(np.flatnonzero(parents[slots] == parents[j])[0])
        column = state[slots, j]
        by_class.append(dict(cell=child, fate=fine[child], edge_cost=float(column[own]),
                             closer_mothers=int((column < column[own]).sum())))
    by_class = pd.DataFrame(by_class).groupby("fate").agg(
        cells=("cell", "size"), edge_cost_median=("edge_cost", "median"),
        closer_mothers_median=("closer_mothers", "median"),
        own_closest=("closer_mothers", lambda x: float(np.mean(x == 0)))).reset_index()
    return pd.DataFrame(rows), by_class


# ── Lineage-time state model ──

class LineageTime:
    """Path lengths and measurement times of every cell of one embryo; states for (rho_L, ell)."""

    def __init__(self, embryo, settings):
        n = len(embryo.names)
        depth = np.asarray([len(name) - 1 for name in embryo.names])
        ancestor = np.zeros((n, n), bool)  # ancestor[i, k]: k is i or one of its ancestors
        for i in range(n):
            k = i
            while k >= 0:
                ancestor[i, k] = True
                k = embryo.parent[k]
        lca = np.full((n, n), -1)
        for d in range(depth.max() + 1):
            columns = ancestor[:, depth == d].astype(np.float32)
            lca[(columns @ columns.T) > 0] = d
        self.path = depth[:, None] + depth[None, :] - 2 * lca
        division = np.full(n, embryo.t_end)
        division[embryo.parent[1:]] = embryo.birth[1:]
        self.time = (embryo.birth + division) / 2 / settings.cycle_mean
        self.gap2 = (self.time[:, None] - self.time[None, :]) ** 2
        self.embryo, self.noise = embryo, se.state_noise(embryo, settings)
        self.mothers = embryo.parent[embryo.terminal]
        pairs = {}
        for k in embryo.terminal:
            pairs.setdefault(embryo.parent[k], []).append(k)
        self.sisters = np.asarray([v for v in pairs.values() if len(v) == 2])

    def covariance(self, rho, ell):
        return rho ** self.path * np.exp(-self.gap2 / ell ** 2)

    def states(self, rho, ell):
        factor = np.linalg.cholesky(self.covariance(rho, ell) + JITTER * np.eye(len(self.path)))
        states = factor @ self.noise
        return (states - states.mean(axis=0)) / states.std(axis=0)

    def stats(self, rho, ell):
        unit = self.states(rho, ell)
        unit /= np.linalg.norm(unit, axis=1, keepdims=True)
        edge = 1 - (unit[self.mothers] * unit[self.embryo.terminal]).sum(axis=1)
        sisters = 1 - (unit[self.sisters[:, 0]] * unit[self.sisters[:, 1]]).sum(axis=1)
        return float(np.median(edge)), float(np.median(sisters))


def mean_time_stats(prepared, rho, ell):
    return np.mean([p.stats(rho, ell) for p in prepared], axis=0)


def calibrate_lineage_time(prepared, edge_target, sister_target):
    """rho_L to the sister cost (sisters are measured at the same time), then ell to the edge cost."""
    rho, ell = 0.85, 1.0
    for _ in range(TIME_ROUNDS):
        rho = st.bisect(lambda r: mean_time_stats(prepared, r, ell)[1], 0.3, 0.999, False, sister_target, steps=30)
        ell = st.bisect(lambda v: mean_time_stats(prepared, rho, v)[0], 0.05, 20.0, False, edge_target, steps=30)
    edge, sisters = mean_time_stats(prepared, rho, ell)
    return dict(rho_L=rho, ell=ell, check_edge=float(edge), check_sisters=float(sisters))


# ── Simulated cohorts ──

def _simulate_embryo(task):
    seed, record, time_model, settings = task
    embryo = se.grow(record["D_star"], seed, settings)
    types = st.assign_types(embryo, record["n_founders"], record["split"], record["real_types"]["proportions"])
    prepared = sf.FieldPrepared(embryo, types, settings, record["real_types"]["n"])
    cohort = embryo.terminal[prepared.subsample]
    paths = path_lengths([name_chain(embryo.names[k]) for k in cohort])
    labels, xyz = types[cohort], embryo.position[cohort]
    children = [embryo.names[k] for k in embryo.terminal]
    parents = [embryo.names[k] for k in prepared.mothers]
    candidates = []
    for key, values in record["states"].items():
        base, _ = key.split("/")
        rho_p = st.PROGENITOR_LEVELS[sf.BASES[base][0]]
        rho_p = values["rho_t"] if rho_p is None else rho_p
        candidates.append((key, prepared.states(rho_p, values["rho_t"], values["w"], values["a"], values["wavelength"])))
    lineage_time = LineageTime(embryo, settings)
    candidates.append(("lineage-time", lineage_time.states(time_model["rho_L"], time_model["ell"])))
    rows = []
    for key, states in candidates:
        travel, state = se.cost_matrices(embryo, states)
        unit = states / np.linalg.norm(states, axis=1, keepdims=True)
        sisters = lineage_time.sisters
        row = dict(source=key, seed=seed, **cohort_stats(states[cohort], xyz, labels, paths),
                   **mother_recognition(state, parents, name_chain),
                   **relative_ancestry(unit, embryo.terminal, embryo.parent),
                   sister_cost=float(np.median(1 - (unit[sisters[:, 0]] * unit[sisters[:, 1]]).sum(axis=1))),
                   edge_cost=float(np.median(np.diag(state))),
                   edge_coupling=sf.edge_coupling(np.diag(travel), np.diag(state)),
                   neighbour_state_ratio=sf.neighbour_state_ratio(states[cohort], xyz))
        if key == "lineage-time":
            index = lm.build_lineage_tree_index(se.lineage_json(embryo))
            readouts = se.readouts(travel, state, children, parents, index, identity=f"{VERSION}:{seed}:{key}")
            row.update({name: readouts[name] for name in (
                "d_LP", "d_CP", "d_full_random", "u_L", "similarity_travel", "similarity_state", "max_similarity",
                "natural_travel_z", "natural_state_z", "edge_corr_first_cousin_median",
                "edge_corr_first_cousin_frac_le_lineage")})
            row.update(front_fraction=row["d_LP"] / row["d_full_random"],
                       cp_fraction=row["d_CP"] / row["d_full_random"],
                       **st.relative_costs(state, np.asarray(parents),
                                           np.asarray([embryo.names[embryo.parent[m]] for m in prepared.mothers])))
        rows.append(row)
    return rows


def gate_field_run(sims):
    """Regenerated field-run states must give that run's edge coupling and neighbour state ratio."""
    theirs = pd.read_csv(FIELD_RUN / "simulated_readouts.csv")
    theirs["source"] = theirs.base + "/" + theirs.field
    merged = sims.merge(theirs, on=["source", "seed"], suffixes=("", "_field_run"))
    if len(merged) != (sims.source != "lineage-time").sum():
        raise ValueError("Field-run rows missing")
    worst = max(float(np.max(np.abs(merged.edge_coupling - merged.edge_corr_lineage))),
                float(np.max(np.abs(merged.neighbour_state_ratio - merged.neighbour_state_ratio_field_run))))
    if worst > se.TOL:
        raise ValueError(f"Regenerated field-run states differ: {worst}")
    return worst


def summarize(sims):
    numeric = [c for c in sims.columns if c not in ("source", "seed")]
    out = []
    for source, group in sims.groupby("source", sort=False):
        row = dict(source=source, n_embryos=len(group))
        for name in numeric:
            values = group[name].dropna()
            if len(values):
                q = np.percentile(values, [5, 50, 95])
                row.update({f"{name}_p5": q[0], f"{name}_p50": q[1], f"{name}_p95": q[2]})
        out.append(row)
    return pd.DataFrame(out)


def run(run_id, *, n_embryos=50, calibration_embryos=10, workers=None, settings=se.Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    out.mkdir(parents=True, exist_ok=True)
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    started = time.time()
    record = json.loads((FIELD_RUN / "provenance.json").read_text())
    real, by_class = real_cohort()
    real.to_csv(out / "real_cohort.csv", index=False)
    by_class.to_csv(out / "real_recognition_by_fate.csv", index=False)
    targets = dict(edge_cost=float(real.edge_cost.iloc[0]), sister_cost=float(real.sister_cost.iloc[0]))
    if abs(targets["edge_cost"] - record["targets"]["state_edge_median"]) > se.TOL:
        raise ValueError("Real edge cost differs from the field run's target")
    seeds = [se.CALIBRATION_OFFSET + k for k in range(calibration_embryos)]
    with ProcessPoolExecutor(min(workers, len(seeds))) as pool:
        embryos = list(pool.map(se.grow, [record["D_star"]] * len(seeds), seeds, [settings] * len(seeds)))
    time_model = calibrate_lineage_time([LineageTime(e, settings) for e in embryos],
                                        targets["edge_cost"], targets["sister_cost"])
    print("lineage-time", time_model, flush=True)
    tasks = [(seed, record, time_model, settings) for seed in range(n_embryos)]
    with ProcessPoolExecutor(workers) as pool:
        sims = pd.DataFrame([row for rows in pool.map(_simulate_embryo, tasks) for row in rows])
    gate = gate_field_run(sims)
    sims.to_csv(out / "simulated_cohort.csv", index=False)
    summarize(sims).to_csv(out / "summary.csv", index=False)
    provenance = dict(version=VERSION, run_id=run_id, field_run=str(FIELD_RUN.relative_to(ROOT)),
                      field_run_gate=gate, targets=targets, lineage_time=time_model, n_embryos=n_embryos,
                      calibration_embryos=calibration_embryos, rank_bins=RANK_BINS, path_bins=PATH_BINS,
                      seconds=round(time.time() - started, 1),
                      sources={name: se.file_hash(ROOT / name) for name in SOURCES},
                      files={p.name: se.file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    return out, provenance


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--embryos", type=int, default=50)
    parser.add_argument("--calibration-embryos", type=int, default=10)
    parser.add_argument("--workers", type=int, default=None)
    args = parser.parse_args(argv)
    out, provenance = run(args.run_id, n_embryos=args.embryos, calibration_embryos=args.calibration_embryos,
                          workers=args.workers)
    print(json.dumps(dict(out=str(out), lineage_time=provenance["lineage_time"], gate=provenance["field_run_gate"],
                          seconds=provenance["seconds"]), indent=2))


if __name__ == "__main__":
    main()
