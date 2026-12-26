"""Simulated-embryo negative control: is closeness to the front free with division and inheritance?

Question (author and colleagues, after the 2026-12-02 group talk): does plain
cell division with neutral, local inheritance already put a lineage close to
its Pareto front? A simulated embryo grows from a zygote to 500 cells; every
cell alive at the end is terminal, and the unchanged terminal analysis
(``cross_species_analysis.analyze``: exact first-cousin scaling, 301 weights)
runs on the edges from each terminal cell to its mother.

Model (decisions of 2026-12-07, see the README section):

* Geometry: a spherical shell with the eggshell's volume (R = 17.78 um), soft
  spheres whose volume halves at each division, packing fraction 0.65.
* Mechanics: overdamped; pairwise repulsion where cells overlap, an inward
  force at the shell, Brownian noise with diffusivity D (um^2 per time unit).
  Daughters sit one daughter radius either side of the mother along a random
  axis.
* Timing: one mean cycle (40 time units) with 15% lognormal variation per
  cell; the run stops just before the division that would exceed 500 cells.
* Cell state: 20 features, AR(1) along the tree (daughter = rho * mother +
  sqrt(1 - rho^2) * noise), z-scored over all cells, cosine cost.
* Calibration: D to the real single-embryo per-edge travel median, rho to the
  real per-edge cell-state median; nothing is fitted to the readouts. A 3 x 3
  grid (D/2, D, 2D) x (rho matching the real state-cost quartiles and median)
  checks sensitivity. All edges of each simulated embryo are analyzed.

Timing, division axes, Brownian increments and state noise come from separate
random streams per embryo, so the 50 embryos keep the same tree, division
times and noise in every grid setting (paired comparison).

A reproduction gate first recomputes the primary 275-edge metrics (Figure 5)
with the same readout code; the real pooled lineage and each single embryo
are the references.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo --run-id NAME
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
import hashlib
import json
import os
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.stats import rankdata

from terminal_pareto import data_loader as dl
from terminal_pareto import feature_sensitivity as fs
from terminal_pareto import lineage_metrics as lm
from terminal_pareto import pareto_engine as pe
from terminal_pareto.cross_species_analysis import analyze, spatial_matrix

VERSION = "simulated-embryo-v1"
ROOT = Path(__file__).resolve().parents[1]
RUN_ROOT = ROOT / "terminal_pareto/output/runs/simulated_embryo_v1"
PRIMARY_METRICS = fs.PRIMARY_ANALYSIS / "ce_subtree_canonical_metrics.csv"
INTERVALS = 300
TOL = 1e-9
# Cloud families as in cross_species_analysis.write_analysis: (ancestor steps, seed, draws).
FAMILIES = {"first_cousin": (2, 42, 1000), "second_cousin": (3, 43, 1000),
            "third_cousin": (4, 44, 1000), "full_random": (None, 45, 2000)}
SEED_BASE = 20261207
CALIBRATION_OFFSET = 100_000
D_GRID = (0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4)
SOURCES = ("data/cell_lineage.json", fs.PROTEIN_ZSCORE, fs.PROTEIN_TOP20,
           *(str(Path(path).relative_to(ROOT)) for _, path, _ in dl.CE_REPLICATES),
           "terminal_pareto/simulated_embryo.py", "terminal_pareto/cross_species_analysis.py",
           "terminal_pareto/pareto_engine.py", "terminal_pareto/front_coordinates.py",
           "terminal_pareto/subtree_analysis.py")


@dataclass(frozen=True)
class Settings:
    n_cells: int = 500
    shell_radius: float = (25.0 * 15.0 * 15.0) ** (1 / 3)  # um, volume of a 50 x 30 x 30 um ellipsoid
    packing: float = 0.65
    cycle_mean: float = 40.0  # time units
    cycle_cv: float = 0.15
    relax_rate: float = 1.0  # mobility x stiffness, per time unit
    dt: float = 0.05
    n_features: int = 20


@dataclass
class Embryo:
    """One simulated lineage. Cells are indexed in creation order (mothers first)."""
    seed: int
    D: float
    names: list
    parent: np.ndarray  # -1 for the zygote
    position: np.ndarray  # mothers: at division; terminal cells: at the end
    radius: np.ndarray
    birth: np.ndarray
    terminal: np.ndarray  # alive at the end, in depth-first (name) order
    t_end: float


def file_hash(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def streams(seed):
    """Independent generators: timing, division axes, Brownian increments, state noise."""
    return [np.random.default_rng(s) for s in np.random.SeedSequence([SEED_BASE, seed]).spawn(4)]


def grow(D, seed, settings=Settings()):
    """Grow one embryo to ``settings.n_cells`` cells; the tree does not depend on D."""
    timing, axes, brownian, _ = streams(seed)
    sigma = np.sqrt(np.log1p(settings.cycle_cv ** 2))

    def cycle():
        return settings.cycle_mean * np.exp(sigma * timing.standard_normal() - sigma ** 2 / 2)

    cap = 2 * settings.n_cells
    pos, last = np.zeros((cap, 3)), np.full((cap, 3), np.nan)
    rad, birth, due = np.zeros(cap), np.zeros(cap), np.full(cap, np.inf)
    parent, names = np.full(cap, -1), ["S"]
    rad[0], due[0] = settings.shell_radius * settings.packing ** (1 / 3), cycle()
    alive, n, t = [0], 1, 0.0
    noise = np.sqrt(2 * D * settings.dt)
    shrink = 2 ** (-1 / 3)
    while True:
        current = np.asarray(alive)
        ready = current[due[current] <= t]
        ready = ready[np.argsort(due[ready], kind="stable")]
        if len(ready) and len(alive) >= settings.n_cells:
            break  # stop just before the division that would exceed the target
        for mother in ready:
            if len(alive) >= settings.n_cells:
                break
            last[mother] = pos[mother]
            axis = axes.standard_normal(3)
            axis /= np.linalg.norm(axis)
            for sign, suffix in ((1, "0"), (-1, "1")):
                pos[n] = pos[mother] + sign * rad[mother] * shrink * axis
                rad[n], parent[n], birth[n], due[n] = rad[mother] * shrink, mother, t, t + cycle()
                names.append(names[mother] + suffix)
                alive.append(n)
                n += 1
            alive.remove(mother)
        current = np.asarray(alive)
        p, r = pos[current], rad[current]
        force = np.zeros_like(p)
        if len(current) > 1:
            pairs = cKDTree(p).query_pairs(2 * r.max(), output_type="ndarray")
            if len(pairs):
                i, j = pairs.T
                delta = p[j] - p[i]
                dist = np.linalg.norm(delta, axis=1)
                overlap = r[i] + r[j] - dist
                keep = overlap > 0
                push = (overlap[keep] / dist[keep])[:, None] * delta[keep]
                np.add.at(force, j[keep], push)
                np.add.at(force, i[keep], -push)
        centre = np.linalg.norm(p, axis=1)
        outside = centre + r - settings.shell_radius
        wall = outside > 0
        force[wall] -= (outside[wall] / centre[wall])[:, None] * p[wall]
        pos[current] = p + settings.dt * settings.relax_rate * force + noise * brownian.standard_normal(p.shape)
        t += settings.dt
    current = np.asarray(alive)
    last[current] = pos[current]
    terminal = np.asarray(sorted(current, key=lambda k: names[k]))
    return Embryo(seed, float(D), names, parent[:n].copy(), last[:n].copy(), rad[:n].copy(),
                  birth[:n].copy(), terminal, float(t))


def lineage_json(embryo):
    """The simulated lineage in the ``did/children`` format of ``data/cell_lineage.json``."""
    children = {k: [] for k in range(len(embryo.names))}
    for k, p in enumerate(embryo.parent):
        if p >= 0:
            children[p].append(k)

    def node(k):
        return dict(did=embryo.names[k], children=[node(c) for c in children[k]])
    return node(0)


def state_noise(embryo, settings=Settings()):
    return streams(embryo.seed)[3].standard_normal((len(embryo.names), settings.n_features))


def ar1_states(parent, noise, rho):
    """AR(1) along the tree, z-scored per feature over all cells (mothers precede daughters)."""
    states = np.empty_like(noise)
    states[0] = noise[0]
    scale = np.sqrt(1 - rho ** 2)
    for k in range(1, len(parent)):
        states[k] = rho * states[parent[k]] + scale * noise[k]
    return (states - states.mean(axis=0)) / states.std(axis=0)


def cost_matrices(embryo, states):
    """Parent slots in rows, terminal cells in columns (the pipeline's convention)."""
    mothers = embryo.parent[embryo.terminal]
    travel = cdist(embryo.position[mothers], embryo.position[embryo.terminal])
    state = cdist(states[mothers], states[embryo.terminal], metric="cosine")
    return travel, state


def shuffle_permutations(groups, n, draws, seed):
    """The permutations drawn by ``pareto_engine.compute_group_shuffle_costs`` (same stream)."""
    rng = np.random.default_rng(seed)
    out = np.empty((draws, n), dtype=int)
    for sample in range(draws):
        perm = np.arange(n)
        for group in groups:
            shuffled = np.asarray(group).copy()
            rng.shuffle(shuffled)
            perm[group] = shuffled
        out[sample] = perm
    return out


def spearman_rows(a, b):
    ra, rb = rankdata(a, axis=1), rankdata(b, axis=1)
    ra -= ra.mean(axis=1, keepdims=True)
    rb -= rb.mean(axis=1, keepdims=True)
    return (ra * rb).sum(axis=1) / np.sqrt((ra ** 2).sum(axis=1) * (rb ** 2).sum(axis=1))


def readouts(travel, state, children, parents, tree_index, *, identity):
    """Front readouts, shuffle clouds and edge-level travel/state correlations."""
    parents = np.asarray(parents)
    n = len(parents)
    rows = np.arange(n)
    groups = {steps: pe.build_ancestor_groups(list(children), tree_index, steps) for steps in (2, 3, 4)}
    result = analyze(travel, state, parents, groups[2], intervals=INTERVALS, identity=identity)
    m, curve, transform = result["metrics"], result["curve"], result["transform"]
    nearest = m["nearest_index"]
    px, py = curve["D1"].to_numpy()[nearest], curve["D2"].to_numpy()[nearest]
    sx, ss = m["travel_sigma"], m["state_sigma"]
    t, s = curve["travel"].to_numpy(), curve["cell_state"].to_numpy()
    counts = np.unique(np.unique(parents, return_counts=True)[1], return_counts=True)
    out = dict(n=n, mothers_two=int(dict(zip(*counts)).get(2, 0)), mothers_one=int(dict(zip(*counts)).get(1, 0)),
               first_cousin_groups=len(groups[2]),
               travel_edge_median=float(np.median(np.diag(travel))),
               state_edge_median=float(np.median(np.diag(state))),
               d_LP=m["d_LP"], d_CP=m["d_NP"], u_L=m["u_L"],
               similarity_travel=m["retention_travel"], similarity_state=m["retention_state"],
               max_similarity=m["max_edge_retention"], similarity_nearest=m["retention_at_nearest"],
               natural_travel_z=(m["natural_travel"] - m["null_mean_travel"]) / sx,
               natural_state_z=(m["natural_cell_state"] - m["null_mean_state"]) / ss,
               d_LP_null_sd=float(np.min(np.hypot((t - m["natural_travel"]) / sx,
                                                  (s - m["natural_cell_state"]) / ss))))
    out["d_ratio"] = out["d_LP"] / out["d_CP"]
    natural = float(spearman_rows(np.diag(travel)[None], np.diag(state)[None])[0])
    front = spearman_rows(travel[rows, result["permutations"]], state[rows, result["permutations"]])
    out.update(edge_corr_lineage=natural, edge_corr_front_nearest=float(front[nearest]),
               edge_corr_front_min=float(front.min()), edge_corr_front_max=float(front.max()),
               edge_corr_state_optimum=float(front[0]), edge_corr_travel_optimum=float(front[-1]))
    for family, (steps, seed, draws) in FAMILIES.items():
        family_groups = [list(range(n))] if steps is None else groups[steps]
        rt, rs = pe.compute_group_shuffle_costs(travel, state, family_groups, n_random=draws, seed=seed)
        perms = shuffle_permutations(family_groups, n, draws, seed)
        np.testing.assert_allclose(travel[rows, perms].sum(axis=1), rt, rtol=1e-12, atol=1e-9)
        dx, dy = transform.transform(rt, rs)
        corr = spearman_rows(travel[rows, perms], state[rows, perms])
        out[f"d_{family}"] = float(np.hypot(dx.mean() - px, dy.mean() - py))
        out[f"edge_corr_{family}_median"] = float(np.median(corr))
        out[f"edge_corr_{family}_frac_le_lineage"] = float(np.mean(corr <= natural))
    return out


# ── Real reference ──

def real_reference():
    """Pooled primary lineage (gated against Figure 5) and each single embryo, same readout code."""
    lineage = dl.load_json(str(ROOT / "data/cell_lineage.json"))
    tree_index = lm.build_lineage_tree_index(lineage)
    primary, state = fs.load_primary(tree_index)
    children = [c for c, _ in primary.terms]
    rows = [dict(reference="pooled", **readouts(primary.travel["raw3d"], state, children, primary.parents,
                                               tree_index, identity=f"{VERSION}:real:pooled"))]
    canonical = pd.read_csv(PRIMARY_METRICS).set_index("subtree").loc["P0"]
    gate = {name: abs(rows[0][ours] - canonical[cached]) for name, ours, cached in (
        ("d_LP", "d_LP", "d_lp"), ("d_CP", "d_CP", "d_np"), ("u_L", "u_L", "u_lineage_lp"),
        ("max_similarity", "max_similarity", "max_er"))}
    if max(gate.values()) > TOL:
        raise ValueError(f"Primary metrics do not reproduce: {gate}")
    for label, path, cutoff in dl.CE_REPLICATES:
        xyz, _ = dl.load_elegans_tracking(cutoff, path)
        travel = spatial_matrix({k: np.asarray(v, float) for k, v in xyz.items()}, primary.terms, "raw3d")
        rows.append(dict(reference=label, **readouts(travel, state, children, primary.parents, tree_index,
                                                     identity=f"{VERSION}:real:{label}")))
    table = pd.DataFrame(rows)
    single = table[table.reference != "pooled"]
    targets = dict(travel_edge_median=float(single.travel_edge_median.mean()),
                   state_edge_median=float(np.median(np.diag(state))),
                   state_edge_quartiles=[float(q) for q in np.percentile(np.diag(state), [25, 75])])
    return table, gate, targets


# ── Calibration ──

def _calibration_embryo(task):
    seed, settings = task
    rows = []
    for D in D_GRID:
        embryo = grow(D, seed, settings)
        mothers = embryo.parent[embryo.terminal]
        travel = np.linalg.norm(embryo.position[embryo.terminal] - embryo.position[mothers], axis=1)
        rows.append(dict(seed=seed, D=D, travel_edge_median=float(np.median(travel))))
    return rows, embryo


def state_median(embryos, rho, settings):
    medians = []
    for embryo in embryos:
        states = ar1_states(embryo.parent, state_noise(embryo, settings), rho)
        mothers = embryo.parent[embryo.terminal]
        a, b = states[mothers], states[embryo.terminal]
        cos = (a * b).sum(axis=1) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1)
        medians.append(float(np.median(1 - cos)))
    return float(np.mean(medians))


def solve_rho(embryos, target, settings):
    lo, hi = 0.0, 0.999  # the median state cost falls as rho rises
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if state_median(embryos, mid, settings) > target else (lo, mid)
    return (lo + hi) / 2


def calibrate(targets, n_embryos, workers, settings):
    tasks = [(CALIBRATION_OFFSET + k, settings) for k in range(n_embryos)]
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(_calibration_embryo, tasks))
    travel = pd.DataFrame([row for rows, _ in results for row in rows])
    embryos = [embryo for _, embryo in results]
    curve = travel.groupby("D").travel_edge_median.mean()
    if not curve.is_monotonic_increasing or not curve.iloc[0] < targets["travel_edge_median"] < curve.iloc[-1]:
        raise ValueError(f"Travel target {targets['travel_edge_median']:.3f} not bracketed: {curve.to_dict()}")
    D_star = float(np.interp(targets["travel_edge_median"], curve.to_numpy(), curve.index.to_numpy()))
    rhos = {name: solve_rho(embryos, value, settings) for name, value in (
        ("state_q1", targets["state_edge_quartiles"][0]), ("state_median", targets["state_edge_median"]),
        ("state_q3", targets["state_edge_quartiles"][1]))}
    record = dict(D_star=D_star, rho=rhos, travel_curve={str(k): float(v) for k, v in curve.items()},
                  rho_check={name: state_median(embryos, rho, settings) for name, rho in rhos.items()},
                  n_embryos=n_embryos)
    return travel, record


# ── Simulated grid ──

def _simulate_embryo(task):
    seed, D_levels, rho_levels, settings = task
    rows, lineage = [], None
    for D_label, D in D_levels.items():
        embryo = grow(D, seed, settings)
        if lineage is None:
            lineage = lineage_json(embryo)
            tree_index = lm.build_lineage_tree_index(lineage)
            noise = state_noise(embryo, settings)
            children = [embryo.names[k] for k in embryo.terminal]
            parents = [embryo.names[k] for k in embryo.parent[embryo.terminal]]
        for rho_label, rho in rho_levels.items():
            travel, state = cost_matrices(embryo, ar1_states(embryo.parent, noise, rho))
            row = dict(seed=seed, D_level=D_label, D=D, rho_level=rho_label, rho=rho, t_end=embryo.t_end)
            try:
                row.update(readouts(travel, state, children, parents, tree_index,
                                    identity=f"{VERSION}:{seed}:{D_label}:{rho_label}"), failure="")
            except ValueError as error:  # degenerate fronts are recorded, not dropped
                row["failure"] = f"{type(error).__name__}: {error}"
            rows.append(row)
    return rows, lineage


def summarize(sims, real):
    """Per setting: readout quantiles and where the real values fall among the simulations."""
    out = []
    for (D_level, rho_level), group in sims.groupby(["D_level", "rho_level"], sort=False):
        ok = group[group.failure == ""]
        row = dict(D_level=D_level, rho_level=rho_level, D=group.D.iloc[0], rho=group.rho.iloc[0],
                   n_embryos=len(group), n_failed=int((group.failure != "").sum()))
        for name in ("d_LP", "d_CP", "d_ratio", "d_LP_null_sd", "u_L", "similarity_travel", "similarity_state",
                     "max_similarity", "natural_travel_z", "natural_state_z", "d_second_cousin",
                     "d_third_cousin", "d_full_random", "edge_corr_lineage", "edge_corr_front_nearest",
                     "edge_corr_first_cousin_median", "edge_corr_full_random_median",
                     "edge_corr_first_cousin_frac_le_lineage", "edge_corr_full_random_frac_le_lineage",
                     "travel_edge_median", "state_edge_median", "mothers_two", "mothers_one"):
            q = np.percentile(ok[name], [5, 25, 50, 75, 95])
            row.update({f"{name}_p{p}": v for p, v in zip((5, 25, 50, 75, 95), q)})
        # Share of simulations at least as close to the front as the real lineage (lower tail).
        for _, ref in real.iterrows():
            label = ref["reference"]
            row[f"frac_sims_d_LP_le_{label}"] = float(np.mean(ok.d_LP <= ref["d_LP"]))
            row[f"frac_sims_d_ratio_le_{label}"] = float(np.mean(ok.d_ratio <= ref["d_ratio"]))
            row[f"frac_sims_d_LP_null_sd_le_{label}"] = float(np.mean(ok.d_LP_null_sd <= ref["d_LP_null_sd"]))
        out.append(row)
    return pd.DataFrame(out)


def run(run_id, *, n_embryos=50, calibration_embryos=20, workers=None, settings=Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    out.mkdir(parents=True, exist_ok=True)
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    started = time.time()
    real, gate, targets = real_reference()
    real.to_csv(out / "real_reference.csv", index=False)
    print("reproduction gate", gate, "targets", targets, flush=True)
    travel_curve, calibration = calibrate(targets, calibration_embryos, workers, settings)
    travel_curve.to_csv(out / "calibration_travel.csv", index=False)
    print("calibration", calibration, flush=True)
    D_levels = {"half": calibration["D_star"] / 2, "matched": calibration["D_star"], "double": 2 * calibration["D_star"]}
    rho_levels = {"state_q1": calibration["rho"]["state_q1"], "matched": calibration["rho"]["state_median"],
                  "state_q3": calibration["rho"]["state_q3"]}
    tasks = [(seed, D_levels, rho_levels, settings) for seed in range(n_embryos)]
    rows, lineages = [], {}
    with ProcessPoolExecutor(workers) as pool:
        for seed, (embryo_rows, lineage) in zip(range(n_embryos), pool.map(_simulate_embryo, tasks)):
            rows.extend(embryo_rows)
            lineages[str(seed)] = lineage
    sims = pd.DataFrame(rows)
    sims.to_csv(out / "simulated_readouts.csv", index=False)
    (out / "simulated_lineages.json").write_text(json.dumps(lineages) + "\n")
    summary = summarize(sims, real)
    summary.to_csv(out / "summary.csv", index=False)
    record = dict(version=VERSION, run_id=run_id, reproduction=gate, targets=targets, calibration=calibration,
                  settings=asdict(settings), D_levels=D_levels, rho_levels=rho_levels, n_embryos=n_embryos,
                  seed_base=SEED_BASE, intervals=INTERVALS, families={k: list(v) for k, v in FAMILIES.items()},
                  failures=int((sims.failure != "").sum()), seconds=round(time.time() - started, 1),
                  sources={name: file_hash(ROOT / name) for name in SOURCES},
                  files={p.name: file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    return out, record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--embryos", type=int, default=50)
    parser.add_argument("--calibration-embryos", type=int, default=20)
    parser.add_argument("--workers", type=int, default=None)
    args = parser.parse_args(argv)
    out, record = run(args.run_id, n_embryos=args.embryos, calibration_embryos=args.calibration_embryos,
                      workers=args.workers)
    print(json.dumps(dict(out=str(out), reproduction=record["reproduction"], calibration=record["calibration"],
                          failures=record["failures"], seconds=record["seconds"]), indent=2))


if __name__ == "__main__":
    main()
