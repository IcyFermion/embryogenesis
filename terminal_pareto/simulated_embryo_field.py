"""Simulated-embryo control with a positional field: inherited state plus a share set by position.

Extends ``simulated_embryo_types`` (growth, mechanics, types, lineage state model,
calibrations and readouts unchanged) with a smooth random field of position
that every cell reads where it is: at division for mothers, at the end for
terminal cells (author's request, 2026-12-08). Inheritance and type models alone
leave the real lineage's travel/cell-state coupling along edges at about 0
(real +0.14); a state that partly follows position couples the two.

* Field: per feature, a sum of ``MODES`` plane waves of one wavelength with
  random directions and phases (unit variance; directions and phases are fixed
  per embryo, so the wavelength only rescales them).
* State: the types module's state (lineage AR(1) plus type signatures), mixed
  as sqrt(1 - a) * state + sqrt(a) * field, then z-scored and costed by cosine.
* Calibration, at the travel calibration's D: ``a`` to the real edge coupling
  (Spearman, pooled lineage), ``rho_t`` to the real median edge cost, ``w`` to
  the real type R^2 (typed base), and the wavelength to the real spatial
  structure of terminal state (the neighbour state ratio: median cosine cost to
  the 5 nearest terminal cells over the median over all pairs, mean of the
  three tracked embryos; simulations on the 275-cell neighbour subsample of the
  types module). The wavelength comes from a scan, interpolated in log
  wavelength and solved again there.
* Bases: neutral (one rho, no types: the first run's matched setting) and
  typed (progenitor 0.95, types matched: the types run's setting nearest the real aunt
  cost). Field levels: none (the types run's cells, reproduced exactly) and
  fitted. The readouts the field is not fitted to (how well the mother is
  recognised by state, aunt costs, distances to the front) are the check.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_field --run-id NAME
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
from scipy.spatial.distance import pdist

from terminal_pareto import data_loader as dl
from terminal_pareto import feature_sensitivity as fs
from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_types as st

VERSION = "simulated-embryo-field-v1"
ROOT = se.ROOT
RUN_ROOT = se.RUN_ROOT
TYPES_RUN = RUN_ROOT / "fate_types_20261207" / "analysis"
BASES = {"neutral": ("tied", "none"), "typed": ("0.95", "matched")}  # types-run (progenitor, types) levels
FIELD_LEVELS = ("none", "fitted")
WAVELENGTHS = (8.0, 11.0, 16.0, 23.0, 32.0, 45.0, 64.0)  # um; the embryo is 35.6 um across
MODES = 8
ROUNDS = 8
CHECK_TOL = 0.005  # the fitted setting must meet the median-cost and coupling targets this closely
SOURCES = st.SOURCES + ("terminal_pareto/simulated_embryo_field.py",)


# ── Field and spatial state structure ──

def field_waves(seed, n_features, modes=MODES):
    """Unit wave directions and phases: child 7 of the embryo's seed (0-3 growth and state, 4-6 types)."""
    rng = np.random.default_rng(np.random.SeedSequence([se.SEED_BASE, seed]).spawn(8)[7])
    directions = rng.standard_normal((n_features, modes, 3))
    directions /= np.linalg.norm(directions, axis=2, keepdims=True)
    return directions, rng.uniform(0, 2 * np.pi, (n_features, modes))


def positional_field(position, directions, phases, wavelength):
    """Cells x features; each feature a sum of plane waves, unit variance over many wavelengths."""
    argument = (2 * np.pi / wavelength) * np.einsum("nd,fmd->nfm", position, directions) + phases[None]
    return np.cos(argument).sum(axis=2) / np.sqrt(directions.shape[1] / 2)


def neighbour_state_ratio(vectors, xyz):
    """Median cosine cost to the 5 nearest cells over the median over all pairs (1: no spatial structure)."""
    unit = vectors / np.linalg.norm(vectors, axis=1, keepdims=True)
    _, index = cKDTree(xyz).query(xyz, st.NEIGHBOURS + 1)
    near = 1 - (unit[:, None] * unit[index[:, 1:]]).sum(axis=2)
    return float(np.median(near) / np.median(pdist(unit, "cosine")))


def edge_coupling(travel, cost):
    return float(se.spearman_rows(np.asarray(travel)[None], np.asarray(cost)[None])[0])


def real_field_reference():
    """Edge coupling of the pooled lineage and the neighbour state ratio in each tracked embryo."""
    index = lm.build_lineage_tree_index(dl.load_json(str(ROOT / "data/cell_lineage.json")))
    primary, state = fs.load_primary(index)
    children = [c for c, _ in primary.terms]
    protein = dl.load_protein_expression(str(ROOT / fs.PROTEIN_ZSCORE))
    features = dl.load_prot_sel(str(ROOT / fs.PROTEIN_TOP20))
    vectors = protein.loc[children, features].to_numpy(float)
    mothers = protein.loc[list(primary.parents), features].to_numpy(float)
    cost = 1 - (mothers * vectors).sum(axis=1) / np.linalg.norm(mothers, axis=1) / np.linalg.norm(vectors, axis=1)
    if np.max(np.abs(cost - np.diag(state))) > se.TOL:
        raise ValueError("Protein vectors do not reproduce the primary cell-state costs")
    ratios = {}
    for label, path, cutoff in dl.CE_REPLICATES:
        xyz, _ = dl.load_elegans_tracking(cutoff, path)
        ratios[label] = neighbour_state_ratio(vectors, np.asarray([np.asarray(xyz[c], float) for c in children]))
    return dict(edge_coupling=edge_coupling(np.diag(primary.travel["raw3d"]), np.diag(state)),
                neighbour_state_ratio=float(np.mean(list(ratios.values()))), neighbour_state_ratio_by_embryo=ratios)


# ── States with a field ──

class FieldPrepared(st.Prepared):
    """The types module's per-embryo inputs plus the field waves and the neighbour subsample."""

    def __init__(self, embryo, types, settings, n_real):
        super().__init__(embryo, types, settings)
        self.waves = field_waves(embryo.seed, settings.n_features)
        self.subsample = st.type_streams(embryo.seed)[2].choice(len(embryo.terminal), n_real, replace=False)
        self.travel = np.linalg.norm(embryo.position[self.mothers] - embryo.position[embryo.terminal], axis=1)
        self._field = {}

    def field(self, wavelength):
        if wavelength not in self._field:
            self._field = {wavelength: positional_field(self.embryo.position, *self.waves, wavelength)}
        return self._field[wavelength]

    def states(self, rho_p, rho_t, w, a=0.0, wavelength=None):
        field = self.field(wavelength) if a > 0 else None
        return st.type_states(self.embryo, self.noise, self.signatures, self.types, self.levels,
                              rho_p, rho_t, w, field, a)

    def field_stats(self, rho_p, rho_t, w, a, wavelength, spatial=False):
        """Median edge cost, type R^2, edge coupling (and the neighbour state ratio)."""
        states = self.states(rho_p, rho_t, w, a, wavelength)
        x, y = states[self.mothers], states[self.embryo.terminal]
        cost = 1 - (x * y).sum(axis=1) / np.linalg.norm(x, axis=1) / np.linalg.norm(y, axis=1)
        out = [float(np.median(cost)), st.type_r2(y, self.types[self.embryo.terminal]),
               edge_coupling(self.travel, cost)]
        if spatial:
            out.append(neighbour_state_ratio(y[self.subsample], self.embryo.position[self.embryo.terminal][self.subsample]))
        return out


def mean_field_stats(prepared, rho_p, rho_t, w, a, wavelength, spatial=False):
    return np.mean([p.field_stats(rho_t if rho_p is None else rho_p, rho_t, w, a, wavelength, spatial)
                    for p in prepared], axis=0)


def solve_field(prepared, rho_p, r2_target, median_target, coupling_target, wavelength):
    """``rho_t`` to the median edge cost, ``w`` to the type R^2 (if typed) and ``a`` to the coupling."""
    rho_t, w, a = 0.6, 0.0, 0.0

    def stat(k, **change):
        values = dict(rho_t=rho_t, w=w, a=a) | change
        return mean_field_stats(prepared, rho_p, values["rho_t"], values["w"], values["a"], wavelength)[k]

    for _ in range(ROUNDS):
        rho_t = st.bisect(lambda r: stat(0, rho_t=r), 0.0, 0.999, False, median_target)
        if r2_target is not None:
            w = 0.0 if stat(1, w=0.0) >= r2_target else st.bisect(lambda v: stat(1, w=v), 0.0, 0.95, True, r2_target)
        a = 0.0 if stat(2, a=0.0) >= coupling_target else \
            st.bisect(lambda v: stat(2, a=v), 0.0, 0.999, True, coupling_target)
    check = mean_field_stats(prepared, rho_p, rho_t, w, a, wavelength, spatial=True)
    return dict(wavelength=wavelength, rho_t=rho_t, w=w, a=a, **dict(zip(
        ("check_median", "check_r2", "check_coupling", "check_neighbour_ratio"), map(float, check))))


def _solve_task(task):
    return solve_field(*task)


def fit_wavelength(prepared, rho_p, r2_target, targets, real_field, workers):
    """Scan the wavelength at the fitted (rho_t, w, a), interpolate the real neighbour ratio in
    log wavelength, and solve again there."""
    tasks = [(prepared, rho_p, r2_target, targets["state_edge_median"], real_field["edge_coupling"], wl)
             for wl in WAVELENGTHS]
    with ProcessPoolExecutor(min(workers, len(tasks))) as pool:
        scan = pd.DataFrame(list(pool.map(_solve_task, tasks)))
    target = real_field["neighbour_state_ratio"]
    ratio, log_wl = scan.check_neighbour_ratio.to_numpy(), np.log(scan.wavelength.to_numpy())
    brackets = np.flatnonzero((ratio[:-1] - target) * (ratio[1:] - target) <= 0)
    if not len(brackets):
        raise ValueError(f"Neighbour state ratio {target:.3f} outside the scan {ratio.min():.3f}-{ratio.max():.3f}")
    k = brackets[0]
    fraction = (target - ratio[k]) / (ratio[k + 1] - ratio[k])
    wavelength = float(np.exp(log_wl[k] + fraction * (log_wl[k + 1] - log_wl[k])))
    fitted = solve_field(prepared, rho_p, r2_target, targets["state_edge_median"], real_field["edge_coupling"],
                         wavelength)
    for name, goal in (("check_median", targets["state_edge_median"]), ("check_coupling", real_field["edge_coupling"])):
        if abs(fitted[name] - goal) > CHECK_TOL:
            raise ValueError(f"Field calibration missed {name}: {fitted[name]:.4f} vs {goal:.4f}")
    return scan, fitted


def calibrate_field(targets, real_types, real_field, D_star, n_embryos, workers, settings):
    """Founders as in the types run; for each base the types run's no-field state, then the fitted field."""
    founding = st.calibrate_founders(real_types, D_star, n_embryos, workers, settings)
    embryos, split, n_founders = founding["embryos"], founding["split"], founding["n_founders"]
    plain = [st.Prepared(e, st.assign_types(e, n_founders, split, real_types["proportions"]), settings)
             for e in embryos]
    prepared = [FieldPrepared(p.embryo, p.types, settings, real_types["n"]) for p in plain]
    states, scans = {}, []
    for base, (p_label, t_label) in BASES.items():
        rho_p = st.PROGENITOR_LEVELS[p_label]
        r2_target = st.TYPE_LEVELS[t_label] * real_types["r2"] or None
        if rho_p is None and r2_target is None:  # the first run's calibration, exactly
            rho = se.solve_rho(embryos, targets["state_edge_median"], settings)
            none = dict(rho_t=rho, w=0.0)
        else:
            none = st.solve_state(plain, rho_p, r2_target, targets["state_edge_median"])
        check = mean_field_stats(prepared, rho_p, none["rho_t"], none["w"], 0.0, None, spatial=True)
        states[base, "none"] = dict(wavelength=None, rho_t=none["rho_t"], w=none["w"], a=0.0, **dict(zip(
            ("check_median", "check_r2", "check_coupling", "check_neighbour_ratio"), map(float, check))))
        scan, fitted = fit_wavelength(prepared, rho_p, r2_target, targets, real_field, workers)
        states[base, "fitted"] = fitted
        scans.append(scan.assign(base=base))
    return dict(split=split, n_founders=n_founders, founder_fit=founding["founder_fit"],
                founder_scan=founding["founder_scan"], wavelength_scan=pd.concat(scans, ignore_index=True),
                states=states)


# ── Simulated grid ──

def _simulate_embryo(task):
    seed, D_star, n_founders, split, proportions, states, n_real, settings = task
    embryo = se.grow(D_star, seed, settings)
    types = st.assign_types(embryo, n_founders, split, proportions)
    prepared = FieldPrepared(embryo, types, settings, n_real)
    index = lm.build_lineage_tree_index(se.lineage_json(embryo))
    children = [embryo.names[k] for k in embryo.terminal]
    parents = np.asarray([embryo.names[k] for k in prepared.mothers])
    grandparents = np.asarray([embryo.names[embryo.parent[k]] for k in prepared.mothers])
    labels = types[embryo.terminal]
    sisters, cousins = st.concordance(labels, parents, grandparents)
    xyz = embryo.position[embryo.terminal][prepared.subsample]
    base_row = dict(seed=seed, D=D_star, sisters=sisters, cousins=cousins,
                    neighbours=st.neighbour_concordance(labels[prepared.subsample], xyz),
                    **{f"n_{c}": int((labels == k).sum()) for k, c in enumerate(st.CLASSES)})
    rows = []
    for (base, level), values in states.items():
        p_label, _ = BASES[base]
        rho_p = st.PROGENITOR_LEVELS[p_label]
        rho_p = values["rho_t"] if rho_p is None else rho_p
        cell_states = prepared.states(rho_p, values["rho_t"], values["w"], values["a"], values["wavelength"])
        travel, state = se.cost_matrices(embryo, cell_states)
        terminal_states = cell_states[embryo.terminal]
        row = dict(base_row, base=base, field=level, rho_p=rho_p, rho_t=values["rho_t"], w=values["w"],
                   a=values["a"], wavelength=values["wavelength"], r2=st.type_r2(terminal_states, labels),
                   neighbour_state_ratio=neighbour_state_ratio(terminal_states[prepared.subsample], xyz),
                   **st.relative_costs(state, parents, grandparents))
        try:
            row.update(se.readouts(travel, state, children, parents, index,
                                   identity=f"{VERSION}:{seed}:{base}:{level}"), failure="")
            row["front_fraction"] = row["d_LP"] / row["d_full_random"]
        except ValueError as error:  # degenerate fronts are recorded, not dropped
            row["failure"] = f"{type(error).__name__}: {error}"
        rows.append(row)
    return rows


SUMMARY = st.SUMMARY + ("front_fraction", "neighbour_state_ratio")


def summarize(sims, real):
    out = []
    for (base, level), group in sims.groupby(["base", "field"], sort=False):
        ok = group[group.failure == ""]
        row = dict(base=base, field=level, rho_p=group.rho_p.iloc[0], rho_t=group.rho_t.iloc[0], w=group.w.iloc[0],
                   a=group.a.iloc[0], wavelength=group.wavelength.iloc[0], n_embryos=len(group),
                   n_failed=int((group.failure != "").sum()))
        for name in SUMMARY:
            q = np.percentile(ok[name], [5, 25, 50, 75, 95])
            row.update({f"{name}_p{p}": v for p, v in zip((5, 25, 50, 75, 95), q)})
        for _, ref in real.iterrows():
            label = ref["reference"]
            for name in ("d_LP", "d_ratio", "d_LP_null_sd", "front_fraction"):
                row[f"frac_sims_{name}_le_{label}"] = float(np.mean(ok[name] <= ref[name]))
        out.append(row)
    return pd.DataFrame(out)


def reproduce_types_run(sims, D_star, states):
    """The no-field cells against the types run's (tied, none) and (0.95, matched) cells, where that run
    is present and was calibrated to the same D and states."""
    path = TYPES_RUN / "simulated_readouts.csv"
    if not path.exists():
        return None
    record = json.loads((TYPES_RUN / "provenance.json").read_text())
    for base, (p_label, t_label) in BASES.items():
        theirs = record["states"][f"{p_label}/{t_label}"]
        if record["D_star"] != D_star or theirs["rho_t"] != states[base, "none"]["rho_t"] \
                or theirs["w"] != states[base, "none"]["w"]:
            return dict(comparable=False, base=base)
    first = pd.read_csv(path)
    columns = ["d_LP", "d_CP", "u_L", "max_similarity", "natural_state_z", "edge_corr_lineage", "d_full_random",
               "cost_aunt", "r2", "neighbours"]
    worst, embryos = 0.0, 0
    for base, (p_label, t_label) in BASES.items():
        theirs = first[(first.progenitor == p_label) & (first.types == t_label)].set_index("seed")
        ours = sims[(sims.base == base) & (sims.field == "none")].set_index("seed")
        shared = ours.index.intersection(theirs.index)
        embryos = len(shared)
        worst = max(worst, float(np.max(np.abs(ours.loc[shared, columns].to_numpy()
                                               - theirs.loc[shared, columns].to_numpy()))))
    return dict(comparable=True, embryos=embryos, max_abs_difference=worst)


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
    real_field = real_field_reference()
    pooled = real.reference == "pooled"
    if abs(real.loc[pooled, "edge_corr_lineage"].item() - real_field["edge_coupling"]) > se.TOL:
        raise ValueError("Edge coupling differs from the readouts' pooled lineage value")
    real["front_fraction"] = real.d_LP / real.d_full_random
    real["neighbour_state_ratio"] = [real_field["neighbour_state_ratio"] if r == "pooled"
                                     else real_field["neighbour_state_ratio_by_embryo"][r] for r in real.reference]
    real.to_csv(out / "real_reference.csv", index=False)
    real_types = st.real_type_reference()
    (out / "real_types.json").write_text(json.dumps(real_types, indent=2) + "\n")
    (out / "real_field.json").write_text(json.dumps(real_field, indent=2) + "\n")
    print("reproduction gate", gate, "\nreal field", real_field, flush=True)
    travel_curve, travel_calibration = se.calibrate(targets, calibration_embryos, workers, settings)
    travel_curve.to_csv(out / "calibration_travel.csv", index=False)
    D_star = travel_calibration["D_star"]
    calibration = calibrate_field(targets, real_types, real_field, D_star, calibration_embryos, workers, settings)
    calibration["founder_scan"].to_csv(out / "calibration_founders.csv", index=False)
    calibration["wavelength_scan"].to_csv(out / "calibration_wavelength.csv", index=False)
    states = calibration["states"]
    print("D*", D_star, "founders", calibration["n_founders"], "split", calibration["split"], flush=True)
    for key, value in states.items():
        print("  ", key, {k: (round(v, 4) if v is not None else v) for k, v in value.items()}, flush=True)
    tasks = [(seed, D_star, calibration["n_founders"], calibration["split"], real_types["proportions"], states,
              real_types["n"], settings) for seed in range(n_embryos)]
    with ProcessPoolExecutor(workers) as pool:
        sims = pd.DataFrame([row for rows in pool.map(_simulate_embryo, tasks) for row in rows])
    sims.to_csv(out / "simulated_readouts.csv", index=False)
    summary = summarize(sims, real)
    summary.to_csv(out / "summary.csv", index=False)
    reproduction = reproduce_types_run(sims, D_star, states)
    print("types-run reproduction", reproduction, flush=True)
    if reproduction is not None and reproduction["comparable"] and reproduction["max_abs_difference"] > se.TOL:
        raise ValueError(f"No-field cells do not reproduce the types run: {reproduction}")
    record = dict(version=VERSION, run_id=run_id, reproduction=gate, types_run_reproduction=reproduction,
                  targets=targets, real_types=real_types, real_field=real_field, D_star=D_star,
                  travel_calibration=travel_calibration, n_founders=calibration["n_founders"],
                  founder_fit=calibration["founder_fit"], split=calibration["split"],
                  states={f"{b}/{f}": v for (b, f), v in states.items()}, settings=asdict(settings),
                  modes=MODES, wavelengths=WAVELENGTHS, rounds=ROUNDS, n_embryos=n_embryos,
                  seed_base=se.SEED_BASE, failures=int((sims.failure != "").sum()),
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
    print(json.dumps(dict(out=str(out), states=record["states"], types_run_reproduction=record["types_run_reproduction"],
                          failures=record["failures"], seconds=record["seconds"]), indent=2))


if __name__ == "__main__":
    main()
