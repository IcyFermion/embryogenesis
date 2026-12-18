"""Simulated-embryo control with terminal cell types: founder clones and splits at the last division.

Extends ``simulated_embryo`` (growth, mechanics, travel calibration and readouts
unchanged) with four coarse cell types and a state model in which progenitor
divisions can preserve state more than the last division (author's decisions,
2026-12-07):

* Types: the four coarse classes of the real cohort (``fate_classes``: neural =
  neuron + glial, muscle = muscle + mesoderm, epithelial = epithelium + excretory,
  other = programmed death, alimentary, reproduction, other), drawn with the real
  proportions (redrawn until all four are present, as in the real cohort) on the
  cells alive when the embryo has ``n_founders`` cells and inherited by their
  clones. At the division that makes a terminal cell, a share
  ``split`` of sister pairs takes two different types (one daughter, chosen at
  random, switches; a lone terminal daughter switches at half that rate).
  ``split`` = 1 - real sister concordance; ``n_founders`` is set to the real
  5-nearest-neighbour type concordance (a line in log founder count fitted to a
  scan, since the concordance changes slowly with it). Real first-cousin concordance is left
  as a check.
* State: lineage component by AR(1) with ``rho_p`` at progenitor divisions and
  ``rho_t`` at the division that makes a terminal cell; every cell from the
  founders on adds its type's signature (a random 20-vector per type) with
  weight ``w``: state = sqrt(1 - w) * lineage + sqrt(w) * signature, then
  z-scored over all cells and costed by cosine. ``w`` is set so type explains
  the real share of terminal-state variance (unit vectors; "strong" doubles it),
  and ``rho_t`` so the median edge cost is the real one. ``rho_p`` is a grid,
  not fitted: tied to ``rho_t`` (one rho, as in the first run), 0.8, 0.95.

The grid's no-type tied cell is the first run's matched setting and must
reproduce it exactly. Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_types --run-id NAME
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import json
import os
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

import fate_classes as fc
from terminal_pareto import data_loader as dl
from terminal_pareto import feature_sensitivity as fs
from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se

VERSION = "simulated-embryo-types-v1"
ROOT = se.ROOT
RUN_ROOT = se.RUN_ROOT
FIRST_RUN = RUN_ROOT / "neutral_ar1_20261207" / "analysis"
CLASSES = ("neural", "muscle", "epithelial", "other")
COARSE = {"neuron": "neural", "glial": "neural", "muscle": "muscle", "mesoderm": "muscle",
          "epithelium": "epithelial", "excretory": "epithelial"}
PROGENITOR_LEVELS = {"tied": None, "0.8": 0.8, "0.95": 0.95}
TYPE_LEVELS = {"none": 0.0, "matched": 1.0, "strong": 2.0}  # multiples of the real type R^2
FOUNDER_RANGE = range(4, 65)
NEIGHBOURS = 5
SOURCES = se.SOURCES + ("terminal_pareto/simulated_embryo_types.py", "fate_classes.py", fc.RANKING_SCRIPT)


def type_streams(seed):
    """Type assignment, type signatures, neighbour subsample: children 4-6 of the embryo's seed
    (children 0-3 are the growth and state streams of ``simulated_embryo``)."""
    return [np.random.default_rng(s) for s in np.random.SeedSequence([se.SEED_BASE, seed]).spawn(7)[4:]]


# ── Type statistics shared by the real cohort and the simulations ──

def concordance(labels, parents, grandparents):
    same = labels[:, None] == labels[None]
    upper = np.triu(np.ones_like(same), 1)
    sisters = (parents[:, None] == parents[None]) & upper
    cousins = (grandparents[:, None] == grandparents[None]) & ~(parents[:, None] == parents[None]) & upper
    return float(same[sisters].mean()), float(same[cousins].mean())


def neighbour_concordance(labels, xyz):
    _, index = cKDTree(xyz).query(xyz, NEIGHBOURS + 1)
    return float(np.mean(labels[index[:, 1:]] == labels[:, None]))


def type_r2(vectors, labels):
    """Share of the variance of unit state vectors explained by type (cosine geometry)."""
    unit = vectors / np.linalg.norm(vectors, axis=1, keepdims=True)
    total = ((unit - unit.mean(axis=0)) ** 2).sum()
    within = sum(((unit[labels == k] - unit[labels == k].mean(axis=0)) ** 2).sum() for k in np.unique(labels))
    return float(1 - within / total)


def relative_costs(state, parents, grandparents):
    """Median cell-state cost from each terminal cell to its own mother, to its aunts (mothers of
    first cousins) and to unrelated mothers; one slot per distinct mother."""
    _, first = np.unique(parents, return_index=True)
    slots = np.sort(first)
    own = parents[None, :] == parents[slots, None]
    aunt = (grandparents[None, :] == grandparents[slots, None]) & ~own
    block = state[slots]
    return dict(cost_own=float(np.median(block[own])), cost_aunt=float(np.median(block[aunt])),
                cost_unrelated=float(np.median(block[~own & ~aunt])))


def real_type_reference():
    lineage = dl.load_json(str(ROOT / "data/cell_lineage.json"))
    index = lm.build_lineage_tree_index(lineage)
    primary, state = fs.load_primary(index)
    children = [c for c, _ in primary.terms]
    fine = fc.terminal_fate_classes(children)
    labels = np.asarray([CLASSES.index(COARSE.get(fine[c], "other")) for c in children])
    parents = np.asarray(primary.parents)
    grandparents = np.asarray([index[c]["ancestors"][1] for c in children])
    sisters, cousins = concordance(labels, parents, grandparents)
    knn = []
    for _, path, cutoff in dl.CE_REPLICATES:
        xyz, _ = dl.load_elegans_tracking(cutoff, path)
        knn.append(neighbour_concordance(labels, np.asarray([np.asarray(xyz[c], float) for c in children])))
    protein = dl.load_protein_expression(str(ROOT / fs.PROTEIN_ZSCORE))
    features = dl.load_prot_sel(str(ROOT / fs.PROTEIN_TOP20))
    vectors = protein.loc[children, features].to_numpy(float)
    proportions = np.bincount(labels, minlength=len(CLASSES)) / len(labels)
    return dict(n=len(children), counts=dict(zip(CLASSES, np.bincount(labels, minlength=4).tolist())),
                proportions=proportions.tolist(), chance=float((proportions ** 2).sum()),
                sisters=sisters, cousins=cousins, neighbours=float(np.mean(knn)), neighbours_by_embryo=knn,
                r2=type_r2(vectors, labels), **relative_costs(state, parents, grandparents))


# ── Simulated types and states ──

def founders(embryo, n_founders):
    """Cells alive when the embryo first has ``n_founders`` cells (daughters are created in pairs)."""
    created = 2 * (n_founders - 1) + 1
    divided = {p for p in embryo.parent[1:created]}
    return [k for k in range(created) if k not in divided]


def assign_types(embryo, n_founders, split, proportions):
    rng = type_streams(embryo.seed)[0]
    proportions = np.asarray(proportions)
    types = np.full(len(embryo.names), -1)
    cells = founders(embryo, n_founders)
    for _ in range(10_000):  # every type present among the founders
        drawn = rng.choice(len(proportions), size=len(cells), p=proportions)
        if len(np.unique(drawn)) == len(proportions):
            break
    else:
        raise ValueError(f"Could not draw all types on {len(cells)} founders")
    types[cells] = drawn
    for k in range(1, len(types)):  # mothers precede daughters
        if types[k] < 0 and types[embryo.parent[k]] >= 0:
            types[k] = types[embryo.parent[k]]
    terminal_by_mother = {}
    for k in embryo.terminal:
        terminal_by_mother.setdefault(embryo.parent[k], []).append(k)

    def switch(k):
        others = [t for t in range(len(proportions)) if t != types[k]]
        p = proportions[others] / proportions[others].sum()
        types[k] = others[rng.choice(len(others), p=p)]

    for mother in sorted(terminal_by_mother):
        daughters = sorted(terminal_by_mother[mother])
        if len(daughters) == 2:
            if rng.random() < split:
                switch(daughters[rng.integers(2)])
        elif rng.random() < split / 2:
            switch(daughters[0])
    return types


def depth_order(embryo):
    depth = np.asarray([len(name) - 1 for name in embryo.names])
    return [np.flatnonzero(depth == d) for d in range(1, depth.max() + 1)]


def type_states(embryo, noise, signatures, types, levels, rho_p, rho_t, w, field=None, a=0.0):
    """Lineage AR(1) (rho_p at progenitor divisions, rho_t at terminal ones) plus type signatures,
    optionally mixed with a positional field (share ``a``, see ``simulated_embryo_field``).
    With rho_p == rho_t, w == 0 and a == 0 this equals ``simulated_embryo.ar1_states``."""
    terminal = np.zeros(len(embryo.names), bool)
    terminal[embryo.terminal] = True
    states = np.empty_like(noise)
    states[0] = noise[0]
    for cells in levels:
        rho = np.where(terminal[cells], rho_t, rho_p)[:, None]
        states[cells] = rho * states[embryo.parent[cells]] + np.sqrt(1 - rho ** 2) * noise[cells]
    if w > 0:
        typed = types >= 0
        states[typed] = np.sqrt(1 - w) * states[typed] + np.sqrt(w) * signatures[types[typed]]
    if a > 0:
        states = np.sqrt(1 - a) * states + np.sqrt(a) * field
    return (states - states.mean(axis=0)) / states.std(axis=0)


class Prepared:
    """Per-embryo inputs reused across settings and calibration steps."""

    def __init__(self, embryo, types, settings):
        self.embryo, self.types = embryo, types
        self.noise = se.state_noise(embryo, settings)
        self.signatures = type_streams(embryo.seed)[1].standard_normal((len(CLASSES), settings.n_features))
        self.levels = depth_order(embryo)
        self.mothers = embryo.parent[embryo.terminal]

    def states(self, rho_p, rho_t, w):
        return type_states(self.embryo, self.noise, self.signatures, self.types, self.levels, rho_p, rho_t, w)

    def stats(self, rho_p, rho_t, w):
        states = self.states(rho_p, rho_t, w)
        a, b = states[self.mothers], states[self.embryo.terminal]
        cos = (a * b).sum(axis=1) / np.linalg.norm(a, axis=1) / np.linalg.norm(b, axis=1)
        return float(np.median(1 - cos)), type_r2(b, self.types[self.embryo.terminal])


def mean_stats(prepared, rho_p, rho_t, w):
    values = np.asarray([p.stats(rho_t if rho_p is None else rho_p, rho_t, w) for p in prepared])
    return values.mean(axis=0)


def bisect(function, lo, hi, increasing, target, steps=40):
    for _ in range(steps):
        mid = (lo + hi) / 2
        if (function(mid) < target) == increasing:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def solve_state(prepared, rho_p, r2_target, median_target, rounds=4):
    """``rho_t`` to the median edge cost and ``w`` to the type R^2 (alternating bisection)."""
    rho_t, w = 0.6, 0.0
    for _ in range(rounds if r2_target is not None else 1):
        rho_t = bisect(lambda r: mean_stats(prepared, rho_p, r, w)[0], 0.0, 0.999, False, median_target)
        if r2_target is None:
            break
        if mean_stats(prepared, rho_p, rho_t, 0.0)[1] >= r2_target:
            w = 0.0
        else:
            w = bisect(lambda v: mean_stats(prepared, rho_p, rho_t, v)[1], 0.0, 0.95, True, r2_target)
    median, r2 = mean_stats(prepared, rho_p, rho_t, w)
    return dict(rho_t=rho_t, w=w, check_median=float(median), check_r2=float(r2))


def calibrate_founders(real_types, D_star, n_embryos, workers, settings):
    """Calibration embryos, the split rate and the founder count fitted to the real neighbour concordance."""
    seeds = [se.CALIBRATION_OFFSET + k for k in range(n_embryos)]
    with ProcessPoolExecutor(workers) as pool:
        embryos = list(pool.map(se.grow, [D_star] * len(seeds), seeds, [settings] * len(seeds)))
    split = 1 - real_types["sisters"]
    scan = []
    for n_founders in FOUNDER_RANGE:
        values = []
        for embryo in embryos:
            labels = assign_types(embryo, n_founders, split, real_types["proportions"])[embryo.terminal]
            subsample = type_streams(embryo.seed)[2].choice(len(labels), real_types["n"], replace=False)
            values.append(neighbour_concordance(labels[subsample], embryo.position[embryo.terminal][subsample]))
        scan.append(dict(n_founders=n_founders, neighbours=float(np.mean(values))))
    scan = pd.DataFrame(scan)
    slope, intercept = np.polyfit(np.log(scan.n_founders), scan.neighbours, 1)
    if slope >= 0:
        raise ValueError("Neighbour concordance does not fall with the founder count")
    fitted = float(np.exp((real_types["neighbours"] - intercept) / slope))
    n_founders = int(np.clip(round(fitted), min(FOUNDER_RANGE), max(FOUNDER_RANGE)))
    return dict(embryos=embryos, split=split, n_founders=n_founders,
                founder_fit=dict(slope=float(slope), intercept=float(intercept), fitted=fitted), founder_scan=scan)


def calibrate_types(targets, real_types, D_star, n_embryos, workers, settings):
    """Founder count to the real neighbour concordance, then (rho_t, w) for every setting."""
    founding = calibrate_founders(real_types, D_star, n_embryos, workers, settings)
    embryos, split, n_founders = founding["embryos"], founding["split"], founding["n_founders"]
    prepared = [Prepared(e, assign_types(e, n_founders, split, real_types["proportions"]), settings) for e in embryos]
    states = {}
    for p_label, rho_p in PROGENITOR_LEVELS.items():
        for t_label, factor in TYPE_LEVELS.items():
            if rho_p is None and factor == 0:  # the first run's calibration, exactly
                rho = se.solve_rho(embryos, targets["state_edge_median"], settings)
                states[p_label, t_label] = dict(rho_t=rho, w=0.0)
                states[p_label, t_label].update(zip(("check_median", "check_r2"),
                                                    map(float, mean_stats(prepared, None, rho, 0.0))))
            else:
                states[p_label, t_label] = solve_state(prepared, rho_p, factor * real_types["r2"] or None,
                                                       targets["state_edge_median"])
    return dict(split=split, n_founders=n_founders, founder_fit=founding["founder_fit"],
                founder_scan=founding["founder_scan"], states=states)


# ── Simulated grid ──

def _simulate_embryo(task):
    seed, D_star, n_founders, split, proportions, states, n_real, settings = task
    embryo = se.grow(D_star, seed, settings)
    types = assign_types(embryo, n_founders, split, proportions)
    prepared = Prepared(embryo, types, settings)
    index = lm.build_lineage_tree_index(se.lineage_json(embryo))
    children = [embryo.names[k] for k in embryo.terminal]
    parents = np.asarray([embryo.names[k] for k in prepared.mothers])
    grandparents = np.asarray([embryo.names[embryo.parent[k]] for k in prepared.mothers])
    labels = types[embryo.terminal]
    sisters, cousins = concordance(labels, parents, grandparents)
    subsample = type_streams(seed)[2].choice(len(labels), n_real, replace=False)
    base = dict(seed=seed, D=D_star, sisters=sisters, cousins=cousins,
                neighbours=neighbour_concordance(labels[subsample], embryo.position[embryo.terminal][subsample]),
                **{f"n_{c}": int((labels == k).sum()) for k, c in enumerate(CLASSES)})
    rows = []
    for (p_label, t_label), values in states.items():
        rho_p = PROGENITOR_LEVELS[p_label]
        rho_p = values["rho_t"] if rho_p is None else rho_p
        cell_states = prepared.states(rho_p, values["rho_t"], values["w"])
        travel, state = se.cost_matrices(embryo, cell_states)
        row = dict(base, progenitor=p_label, types=t_label, rho_p=rho_p, rho_t=values["rho_t"], w=values["w"],
                   r2=type_r2(cell_states[embryo.terminal], labels), **relative_costs(state, parents, grandparents))
        try:
            row.update(se.readouts(travel, state, children, parents, index,
                                   identity=f"{VERSION}:{seed}:{p_label}:{t_label}"), failure="")
        except ValueError as error:  # degenerate fronts are recorded, not dropped
            row["failure"] = f"{type(error).__name__}: {error}"
        rows.append(row)
    return rows


SUMMARY = ("d_LP", "d_CP", "d_ratio", "d_LP_null_sd", "u_L", "similarity_travel", "similarity_state",
           "max_similarity", "natural_travel_z", "natural_state_z", "d_second_cousin", "d_third_cousin",
           "d_full_random", "edge_corr_lineage", "edge_corr_front_nearest", "edge_corr_first_cousin_median",
           "edge_corr_full_random_median", "edge_corr_first_cousin_frac_le_lineage",
           "edge_corr_full_random_frac_le_lineage", "state_edge_median", "r2", "cost_own", "cost_aunt",
           "cost_unrelated", "sisters", "cousins", "neighbours")


def summarize(sims, real):
    out = []
    for (p_label, t_label), group in sims.groupby(["progenitor", "types"], sort=False):
        ok = group[group.failure == ""]
        row = dict(progenitor=p_label, types=t_label, rho_p=group.rho_p.iloc[0], rho_t=group.rho_t.iloc[0],
                   w=group.w.iloc[0], n_embryos=len(group), n_failed=int((group.failure != "").sum()))
        for name in SUMMARY:
            q = np.percentile(ok[name], [5, 25, 50, 75, 95])
            row.update({f"{name}_p{p}": v for p, v in zip((5, 25, 50, 75, 95), q)})
        for _, ref in real.iterrows():
            label = ref["reference"]
            for name in ("d_LP", "d_ratio", "d_LP_null_sd"):
                row[f"frac_sims_{name}_le_{label}"] = float(np.mean(ok[name] <= ref[name]))
        out.append(row)
    return pd.DataFrame(out)


def reproduce_first_run(sims, D_star, rho):
    """The no-type tied cell against the first run's matched setting, where that run is present
    and was calibrated to the same D and rho (same calibration embryos)."""
    path = FIRST_RUN / "simulated_readouts.csv"
    if not path.exists():
        return None
    record = json.loads((FIRST_RUN / "provenance.json").read_text())
    if record["calibration"]["D_star"] != D_star or record["calibration"]["rho"]["state_median"] != rho:
        return dict(comparable=False, D_star_first=record["calibration"]["D_star"], D_star=D_star)
    first = pd.read_csv(path)
    first = first[(first.D_level == "matched") & (first.rho_level == "matched")].set_index("seed")
    ours = sims[(sims.progenitor == "tied") & (sims.types == "none")].set_index("seed")
    shared = ours.index.intersection(first.index)
    columns = ["d_LP", "d_CP", "u_L", "max_similarity", "natural_state_z", "edge_corr_lineage", "d_full_random"]
    return dict(comparable=True, embryos=len(shared), max_abs_difference=float(
        np.max(np.abs(ours.loc[shared, columns].to_numpy() - first.loc[shared, columns].to_numpy()))))


def run(run_id, *, n_embryos=50, calibration_embryos=20, workers=None, settings=se.Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    out.mkdir(parents=True, exist_ok=True)
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    started = time.time()
    real, gate, targets = se.real_reference()
    real.to_csv(out / "real_reference.csv", index=False)
    real_types = real_type_reference()
    (out / "real_types.json").write_text(json.dumps(real_types, indent=2) + "\n")
    print("reproduction gate", gate, "\nreal types", real_types, flush=True)
    travel_curve, travel_calibration = se.calibrate(targets, calibration_embryos, workers, settings)
    travel_curve.to_csv(out / "calibration_travel.csv", index=False)
    D_star = travel_calibration["D_star"]
    calibration = calibrate_types(targets, real_types, D_star, calibration_embryos, workers, settings)
    calibration["founder_scan"].to_csv(out / "calibration_founders.csv", index=False)
    states = calibration["states"]
    print("D*", D_star, "founders", calibration["n_founders"], "split", calibration["split"], flush=True)
    for key, value in states.items():
        print("  ", key, {k: round(v, 4) for k, v in value.items()}, flush=True)
    tasks = [(seed, D_star, calibration["n_founders"], calibration["split"], real_types["proportions"], states,
              real_types["n"], settings) for seed in range(n_embryos)]
    with ProcessPoolExecutor(workers) as pool:
        sims = pd.DataFrame([row for rows in pool.map(_simulate_embryo, tasks) for row in rows])
    sims.to_csv(out / "simulated_readouts.csv", index=False)
    summary = summarize(sims, real)
    summary.to_csv(out / "summary.csv", index=False)
    reproduction = reproduce_first_run(sims, D_star, states["tied", "none"]["rho_t"])
    print("first-run reproduction", reproduction, flush=True)
    if reproduction is not None and reproduction["comparable"] and reproduction["max_abs_difference"] > se.TOL:
        raise ValueError(f"No-type tied cell does not reproduce the first run: {reproduction}")
    record = dict(version=VERSION, run_id=run_id, reproduction=gate, first_run_reproduction=reproduction,
                  targets=targets, real_types=real_types, D_star=D_star, travel_calibration=travel_calibration,
                  n_founders=calibration["n_founders"], founder_fit=calibration["founder_fit"],
                  split=calibration["split"],
                  states={f"{p}/{t}": v for (p, t), v in states.items()}, settings=asdict(settings),
                  n_embryos=n_embryos, seed_base=se.SEED_BASE, failures=int((sims.failure != "").sum()),
                  seconds=round(time.time() - started, 1),
                  sources={name: se.file_hash(ROOT / name) for name in SOURCES},
                  files={p.name: se.file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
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
    print(json.dumps(dict(out=str(out), n_founders=record["n_founders"], split=record["split"],
                          first_run_reproduction=record["first_run_reproduction"], failures=record["failures"],
                          seconds=record["seconds"]), indent=2))


if __name__ == "__main__":
    main()
