"""Panel-matched mother recognition: does the weak recognition survive realistic representation?

Question (after the PR #13 review, 2026-12-15): in the real cohort a daughter's own mother
is the closest mother by cell state for 16% of daughters with the 20 selected proteins, but
for about 45% with the 105 highly variable or all 210 proteins. The simulated embryos used 20
independent Gaussian features, so the "recognition gap" between them and the data may
come from how the measurements represent cell state rather than from the biology.

This module compares the real cohort with the neutral AR(1) and lineage-time models, each
represented like one protein panel (top 20, highly variable 105, all 210, and random
20-protein draws from the 105). Every simulated state is built in four representations,
recalibrated each time so that the median edge cost equals the real median for that panel:

* ``gaussian``: d independent Gaussian features (d = panel size), as in the PR #13 runs.
* ``marginals``: each feature rank-mapped onto the panel protein's real values, separately for
  mothers and daughters (the review's control and Check 2).
* ``correlated``: features coloured with the real cross-protein correlation (Ledoit-Wolf
  shrinkage over the cohort's mothers and daughters).
* ``represented``: correlation, then the real marginals (a Gaussian copula of the panel).
* ``spectrum``: like ``represented``, but coloured with the real (unshrunk) correlation's
  eigenvectors and eigenvalues raised to a power ``gamma``, fitted so the participation ratio of
  the represented daughters' unit vectors equals the real one (effective dimensionality matched;
  ``gamma`` = 1 is the real correlation, larger values concentrate the spectrum).

Simulated cohorts match the real slot structure: 103 sister pairs and 69 single daughters
from distinct mothers (the review's sampler, ``matched_cohort``). Neutral rho is fitted to
the panel's median edge cost; lineage-time rho_L to the sister median and ell to the edge
median (as ``simulated_embryo_cohort.calibrate_lineage_time``). The models change the
terminal outcome, so they calibrate what the readouts can show; they are not nulls.

Gates: the real readouts reproduce the review's counts (44, 125 and 120 of 275 daughters with
the own mother closest) and the pipeline's top-20 edge and sister medians; the original
20-feature states reproduce the cohort run's own-mother recognition for every seed.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_panels --run-id NAME
"""

from __future__ import annotations

import os

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import json
import time

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from sklearn.covariance import LedoitWolf

from terminal_pareto import data_loader as dl
from terminal_pareto import feature_sensitivity as fs
from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_types as st

VERSION = "simulated-embryo-panels-v1"
ROOT = se.ROOT
RUN_ROOT = se.RUN_ROOT
FIELD_RUN = RUN_ROOT / "positional_field_20261208" / "analysis"
COHORT_RUN = RUN_ROOT / "cohort_check_20261208" / "analysis"
PANELS = ("top20", "hv105", "all210")
REPRESENTATIONS = ("gaussian", "marginals", "correlated", "represented", "spectrum")
MODELS = ("neutral", "lineage-time")
READOUTS = ("own_closest", "median_rank", "closer_share", "retention_state", "edge_cost", "sister_cost",
            "participation")
COHORT_SEED = 20261213  # the PR #13 review's matched-cohort sampler
RANDOM_PANEL_SEED = 20261108  # the review's (and publication/v2/data.py's) random-panel sampler
N_RANDOM_PANELS = 200
N_RANDOM_SIMULATED = 10
N_PAIRS, N_SINGLES = 103, 69
REVIEW_OWN_CLOSEST = {"top20": 44, "hv105": 125, "all210": 120}  # artifacts/pr13_review/results/panels.csv
REVIEW_RETENTION = {"top20": 52 / 275, "hv105": 175 / 275, "all210": 154 / 275}
TIME_ROUNDS = 3
STEPS = 24
SPECTRUM_ROUNDS = 3
GAMMA_RANGE = (0.0, 8.0)
PARTICIPATION_TOLERANCE = 0.10
SOURCES = sc.SOURCES + (fs.PROTEIN_RAW, fs.PROTEIN_RANKING, "terminal_pareto/simulated_embryo_panels.py")


# ── Readouts shared by the real and the simulated cohorts ──

def recognition_readouts(mothers, daughters, inverse, sisters):
    """Own-mother recognition on one cohort.

    ``mothers``: distinct mothers' vectors; ``daughters``: one row per daughter; ``inverse``:
    each daughter's mother (row of ``mothers``); ``sisters``: daughter index pairs. Retention is
    the share of daughters keeping their own mother at the capacity-constrained state-only
    optimum (each mother takes as many daughters as it has)."""
    distance = cdist(mothers, daughters, "cosine")
    if not np.isfinite(distance).all():
        raise ValueError("Cosine cost needs finite, nonzero vectors")
    n = len(daughters)
    edge = distance[inverse, np.arange(n)]
    closer = (distance < edge).sum(axis=0)
    rows, cols = linear_sum_assignment(distance[inverse])
    unit = daughters / np.linalg.norm(daughters, axis=1, keepdims=True)
    sister = 1 - (unit[sisters[:, 0]] * unit[sisters[:, 1]]).sum(axis=1)
    eig = np.linalg.eigvalsh(np.cov(unit.T))
    return dict(own_closest=float(np.mean(closer == 0)), median_rank=float(np.median(closer) + 1),
                closer_share=float(closer.mean() / (len(mothers) - 1)),
                retention_state=float(np.mean(inverse[rows] == inverse[cols])),
                edge_cost=float(np.median(edge)), sister_cost=float(np.median(sister)),
                participation=float(eig.sum() ** 2 / (eig @ eig)))


def sister_pairs(inverse):
    pairs = [np.flatnonzero(inverse == m) for m in np.unique(inverse)]
    return np.asarray([p for p in pairs if len(p) == 2])


def rank_map(values, sorted_marginals):
    """Replace each column by the real values in the same rank order (exact empirical marginals)."""
    ranks = values.argsort(axis=0).argsort(axis=0)
    return np.take_along_axis(sorted_marginals, ranks, axis=0)


def matched_cohort(parents, seed):
    """103 complete sister pairs and 69 single daughters of other mothers, uniformly at random
    without cost information (the PR #13 review's ``subset``); None if the embryo is too small."""
    rng = np.random.default_rng([COHORT_SEED, seed])
    mothers, counts = np.unique(parents, return_counts=True)
    if len(mothers) < N_PAIRS + N_SINGLES or np.sum(counts == 2) < N_PAIRS:
        return None
    both = rng.choice(mothers[counts == 2], N_PAIRS, replace=False)
    other = rng.choice(np.setdiff1d(mothers, both), N_SINGLES, replace=False)
    single = [rng.choice(np.flatnonzero(parents == m)) for m in other]
    index = np.sort(np.r_[np.flatnonzero(np.isin(parents, both)), single])
    assert len(index) == 2 * N_PAIRS + N_SINGLES and len(np.unique(parents[index])) == N_PAIRS + N_SINGLES
    return index


# ── The real cohort and its panels ──

@dataclass
class Panel:
    name: str
    keys: list
    mothers: np.ndarray  # distinct mothers x proteins (real)
    daughters: np.ndarray  # daughters x proteins (real)
    mother_sorted: np.ndarray
    daughter_sorted: np.ndarray
    colour: np.ndarray  # Cholesky factor of the real cross-protein correlation
    shrinkage: float
    spectrum_vectors: np.ndarray  # eigenvectors of the real (unshrunk) correlation
    spectrum_values: np.ndarray

    def spectrum(self, gamma):
        """Colouring matrix with the real correlation's eigenvalues raised to ``gamma``."""
        return (self.spectrum_vectors * self.spectrum_values ** (gamma / 2)) @ self.spectrum_vectors.T


def correlation_factor(values):
    """Cholesky factor of the Ledoit-Wolf shrunk correlation across cells; constant columns stay
    independent."""
    sd = values.std(axis=0)
    keep = sd > 1e-12
    corr = np.eye(values.shape[1])
    z = (values[:, keep] - values[:, keep].mean(axis=0)) / sd[keep]
    lw = LedoitWolf().fit(z)
    cov = lw.covariance_
    d = np.sqrt(np.diag(cov))
    corr[np.ix_(keep, keep)] = cov / np.outer(d, d)
    return np.linalg.cholesky(corr), float(lw.shrinkage_)


def spectrum_factor(values):
    """Eigenvectors and eigenvalues of the unshrunk correlation across cells; constant columns
    stay independent (eigenvalue 1)."""
    sd = values.std(axis=0)
    keep = sd > 1e-12
    corr = np.eye(values.shape[1])
    corr[np.ix_(keep, keep)] = np.corrcoef(values[:, keep], rowvar=False)
    eigenvalues, eigenvectors = np.linalg.eigh(corr)
    return eigenvectors, np.clip(eigenvalues, 1e-12, None)


class RealCohort:
    def __init__(self):
        tree = lm.build_lineage_tree_index(dl.load_json(str(ROOT / "data/cell_lineage.json")))
        cohort, self.pipeline_state = fs.load_primary(tree)
        self.child, self.parent = map(np.asarray, zip(*cohort.terms))
        self.mothers, self.inverse = np.unique(self.parent, return_inverse=True)
        self.sisters = sister_pairs(self.inverse)
        self.protein = dl.load_protein_expression(str(ROOT / fs.PROTEIN_ZSCORE))
        self.top = dl.load_prot_sel(str(ROOT / fs.PROTEIN_TOP20))
        self.rank = pd.read_csv(ROOT / fs.PROTEIN_RANKING)["protein"].tolist()
        raw = pd.read_csv(ROOT / fs.PROTEIN_RAW, index_col=0).fillna(0)
        self.hv = fs.variability_scores({"s3": raw}, self.rank, cohort.cells).query("in_hv_pool").feature.tolist()
        self.terms = cohort.terms
        if len(self.child) != 2 * N_PAIRS + N_SINGLES or len(self.sisters) != N_PAIRS:
            raise ValueError("Unexpected cohort slot structure")

    def keys(self, name):
        return {"top20": self.top, "hv105": self.hv, "all210": self.rank}[name]

    def random_keys(self):
        rng = np.random.default_rng(RANDOM_PANEL_SEED)
        return [list(rng.choice(self.hv, 20, replace=False)) for _ in range(N_RANDOM_PANELS)]

    def panel(self, name, keys=None):
        keys = list(self.keys(name) if keys is None else keys)
        mothers = self.protein.loc[self.mothers, keys].to_numpy(float)
        daughters = self.protein.loc[self.child, keys].to_numpy(float)
        cells = np.vstack([mothers, daughters])
        colour, shrinkage = correlation_factor(cells)
        vectors, values = spectrum_factor(cells)
        return Panel(name, keys, mothers, daughters, np.sort(mothers, axis=0), np.sort(daughters, axis=0),
                     colour, shrinkage, vectors, values)

    def readouts(self, panel):
        return recognition_readouts(panel.mothers, panel.daughters, self.inverse, self.sisters)


def real_gate(real, panels, rows):
    """The review's own-mother counts and retention; the pipeline's top-20 cost and medians."""
    failures = []
    for name in PANELS:
        row = rows[name]
        if round(row["own_closest"] * len(real.child)) != REVIEW_OWN_CLOSEST[name]:
            failures.append(f"{name}: own mother closest {row['own_closest']}")
        if abs(row["retention_state"] - REVIEW_RETENTION[name]) > 1e-12:
            failures.append(f"{name}: retention {row['retention_state']}")
    target = json.loads((COHORT_RUN / "provenance.json").read_text())["targets"]
    top = panels["top20"]
    pipeline = fs.state_matrix(real.protein, top.keys, real.terms)
    deviation = float(np.abs(pipeline - real.pipeline_state).max())
    if deviation > 1e-12:
        failures.append(f"top20 cost differs from the pipeline by {deviation}")
    for key in ("edge_cost", "sister_cost"):
        if abs(rows["top20"][key] - target[key]) > 1e-12:
            failures.append(f"top20 {key} {rows['top20'][key]} against {target[key]}")
    if failures:
        raise AssertionError("Real gate failed: " + "; ".join(failures))
    return dict(own_closest=REVIEW_OWN_CLOSEST, pipeline_cost_deviation=deviation, targets=target)


# ── Simulated cohorts ──

@dataclass
class SimCohort:
    seed: int
    embryo: se.Embryo
    daughters: np.ndarray  # cell indices
    mother_cells: np.ndarray  # distinct mothers, cell indices
    inverse: np.ndarray
    sisters: np.ndarray


def sim_cohort(embryo, seed):
    parents = embryo.parent[embryo.terminal]
    index = matched_cohort(parents, seed)
    if index is None:
        return None
    mothers, inverse = np.unique(parents[index], return_inverse=True)
    return SimCohort(seed, embryo, embryo.terminal[index], mothers, inverse, sister_pairs(inverse))


class Generator:
    """States of one embryo in d features for both models (shared noise, as the PR #13 runs)."""

    def __init__(self, embryo, d):
        self.embryo = embryo
        self.settings = se.Settings(n_features=d)
        self.time = sc.LineageTime(embryo, self.settings)
        self.noise = self.time.noise

    def states(self, model, params):
        if model == "neutral":
            return se.ar1_states(self.embryo.parent, self.noise, params["rho"])
        return self.time.states(params["rho_L"], params["ell"])


def represent(states, cohort, panel, how, gamma=None):
    if how in ("correlated", "represented"):
        x = states @ panel.colour.T
    elif how == "spectrum":
        x = states @ panel.spectrum(gamma)
    else:
        x = states
    mothers, daughters = x[cohort.mother_cells], x[cohort.daughters]
    if how in ("marginals", "represented", "spectrum"):
        mothers, daughters = rank_map(mothers, panel.mother_sorted), rank_map(daughters, panel.daughter_sorted)
    return mothers, daughters


def cohort_readouts(generator, cohort, panel, how, model, params):
    mothers, daughters = represent(generator.states(model, params), cohort, panel, how, params.get("gamma"))
    return recognition_readouts(mothers, daughters, cohort.inverse, cohort.sisters)


def edge_and_sister(prepared, panel, how, model, params, participation=False):
    """Mean over calibration embryos of the median edge and sister costs (the fitting targets),
    and optionally of the daughters' participation ratio."""
    edges, sisters, ratios = [], [], []
    for generator, cohort in prepared:
        mothers, daughters = represent(generator.states(model, params), cohort, panel, how, params.get("gamma"))
        mu = mothers / np.linalg.norm(mothers, axis=1, keepdims=True)
        du = daughters / np.linalg.norm(daughters, axis=1, keepdims=True)
        edges.append(np.median(1 - (mu[cohort.inverse] * du).sum(axis=1)))
        sisters.append(np.median(1 - (du[cohort.sisters[:, 0]] * du[cohort.sisters[:, 1]]).sum(axis=1)))
        if participation:
            eig = np.linalg.eigvalsh(np.cov(du.T))
            ratios.append(eig.sum() ** 2 / (eig @ eig))
    out = (float(np.mean(edges)), float(np.mean(sisters)))
    return out + (float(np.mean(ratios)),) if participation else out


def calibrate(task):
    """Fit the model to the panel's real edge (and, for lineage-time, sister) median."""
    model, panel, how, embryos, targets = task
    prepared = []
    for embryo in embryos:
        cohort = sim_cohort(embryo, embryo.seed)
        if cohort is not None:
            prepared.append((Generator(embryo, len(panel.keys)), cohort))
    extra = {}

    def fit(extra):
        if model == "neutral":
            rho = st.bisect(lambda r: edge_and_sister(prepared, panel, how, model, dict(rho=r, **extra))[0],
                            0.0, 0.999, False, targets["edge_cost"], steps=STEPS)
            return dict(rho=rho, **extra)
        rho, ell = 0.85, 1.0
        for _ in range(TIME_ROUNDS):
            rho = st.bisect(lambda r: edge_and_sister(prepared, panel, how, model,
                                                      dict(rho_L=r, ell=ell, **extra))[1],
                            0.3, 0.999, False, targets["sister_cost"], steps=STEPS)
            ell = st.bisect(lambda v: edge_and_sister(prepared, panel, how, model,
                                                      dict(rho_L=rho, ell=v, **extra))[0],
                            0.05, 20.0, False, targets["edge_cost"], steps=STEPS)
        return dict(rho_L=rho, ell=ell, **extra)

    if how == "spectrum":  # alternate: model to the cost targets, gamma to the participation ratio
        gamma = 1.0
        for _ in range(SPECTRUM_ROUNDS):
            params = fit(dict(gamma=gamma))
            gamma = st.bisect(lambda g: edge_and_sister(prepared, panel, how, model, {**params, "gamma": g},
                                                        participation=True)[2],
                              *GAMMA_RANGE, False, targets["participation"], steps=STEPS)
        extra = dict(gamma=gamma)
    params = fit(extra)
    edge, sister, ratio = edge_and_sister(prepared, panel, how, model, params, participation=True)
    return dict(model=model, panel=panel.name, representation=how, n_embryos=len(prepared), **params,
                check_edge=edge, check_sister=sister, check_participation=ratio,
                target_edge=targets["edge_cost"], target_sister=targets["sister_cost"],
                target_participation=targets["participation"])


def original_params():
    field = json.loads((FIELD_RUN / "provenance.json").read_text())
    time_model = json.loads((COHORT_RUN / "provenance.json").read_text())["lineage_time"]
    return field["D_star"], {"neutral": dict(rho=field["states"]["neutral/none"]["rho_t"]),
                             "lineage-time": dict(rho_L=time_model["rho_L"], ell=time_model["ell"])}


def full_recognition(generator, model, params):
    """Own mother closest on every terminal cell of the embryo (the cohort run's readout)."""
    embryo = generator.embryo
    states = generator.states(model, params)
    parents = embryo.parent[embryo.terminal]
    mothers, inverse = np.unique(parents, return_inverse=True)
    distance = cdist(states[mothers], states[embryo.terminal], "cosine")
    edge = distance[inverse, np.arange(len(inverse))]
    return float(np.mean((distance < edge).sum(axis=0) == 0))


def _simulate_embryo(task):
    seed, D, panels, fits, original, n_random = task
    embryo = se.grow(D, seed)
    cohort = sim_cohort(embryo, seed)
    rows, gate = [], {}
    base = Generator(embryo, 20)
    for model in MODELS:
        gate[model] = full_recognition(base, model, original[model])
    if cohort is None:
        return rows, gate, seed
    for panel in panels:
        if panel.name.startswith("random") and seed >= n_random:
            continue
        generator = base if len(panel.keys) == 20 else Generator(embryo, len(panel.keys))
        for model in MODELS:
            for how in REPRESENTATIONS:
                key = (model, panel.name, how)
                if key not in fits:
                    continue
                rows.append(dict(model=model, panel=panel.name, representation=how, seed=seed,
                                 **cohort_readouts(generator, cohort, panel, how, model, fits[key])))
        if panel.name == "top20":
            for model in MODELS:  # the PR #13 parameters, for the review's matched check
                rows.append(dict(model=model, panel="top20", representation="original", seed=seed,
                                 **cohort_readouts(base, cohort, panel, "gaussian", model, original[model])))
    return rows, gate, seed


def sim_gate(gates):
    """Own-mother recognition with the original states must equal the cohort run's rows."""
    saved = pd.read_csv(COHORT_RUN / "simulated_cohort.csv").set_index(["source", "seed"])["own_closest"]
    worst = 0.0
    for seed, values in gates.items():
        for model, source in (("neutral", "neutral/none"), ("lineage-time", "lineage-time")):
            worst = max(worst, abs(values[model] - saved.loc[(source, seed)]))
    if worst > 1e-12:
        raise AssertionError(f"Simulation gate failed: own-mother recognition differs by {worst}")
    return dict(seeds=len(gates), max_abs_difference=worst)


def review_matched_check(sims):
    """Compare the original-parameter matched cohorts with the review's model_bounds.csv, if present."""
    path = ROOT / "artifacts/pr13_review/results/model_bounds.csv"
    if not path.exists():
        return None
    review = pd.read_csv(path).query("cohort == 'matched'")
    review = review[review.source.isin(["neutral/none", "lineage-time"])]
    review["model"] = review.source.map({"neutral/none": "neutral", "lineage-time": "lineage-time"})
    ours = sims.query("representation == 'original'").set_index(["model", "seed"])["own_closest"]
    theirs = review.set_index(["model", "seed"])["own_closest"]
    common = ours.index.intersection(theirs.index)
    return dict(rows=len(common), max_abs_difference=float((ours[common] - theirs[common]).abs().max()))


# ── Summary ──

def summarize(sims, real_rows):
    records = []
    for (model, panel, how), group in sims.groupby(["model", "panel", "representation"], sort=False):
        real = real_rows.get(panel)
        for readout in READOUTS:
            values = group[readout].to_numpy(float)
            record = dict(model=model, panel=panel, representation=how, readout=readout, n=len(values),
                          median=float(np.median(values)), p5=float(np.quantile(values, 0.05)),
                          p95=float(np.quantile(values, 0.95)))
            if real is not None:
                record.update(real=real[readout], share_le_real=float(np.mean(values <= real[readout])))
            records.append(record)
    return pd.DataFrame(records)


def verdicts(summary):
    out = {}
    for how in ("represented", "spectrum"):
        rep = summary[(summary.representation == how) & summary.readout.isin(["own_closest", "retention_state"])]
        for panel in PANELS:
            lines = {}
            for readout in ("own_closest", "retention_state"):
                sub = rep[(rep.panel == panel) & (rep.readout == readout)]
                below = all(r.real < r.p5 for r in sub.itertuples())
                above = all(r.real > r.p95 for r in sub.itertuples())
                lines[readout] = ("real below every model's 5-95% range" if below else
                                  "real above every model's 5-95% range" if above else
                                  "real within at least one model's 5-95% range")
            out.setdefault(how, {})[panel] = lines
    return out


def spectrum_check(calibration):
    """Participation ratio reached by the spectrum fits, relative to the real one."""
    rows = calibration[calibration.representation == "spectrum"]
    rel = (rows.check_participation / rows.target_participation - 1).abs()
    return dict(max_relative_error=float(rel.max()), within_tolerance=bool((rel <= PARTICIPATION_TOLERANCE).all()),
                tolerance=PARTICIPATION_TOLERANCE,
                fits={f"{r.model}|{r.panel}": dict(gamma=round(r.gamma, 4), participation=round(r.check_participation, 3),
                                                  real=round(r.target_participation, 3))
                      for r in rows.itertuples()})


def page_summary(real_rows, random_real, calibration, summary, verdict):
    def pick(model, panel, how):
        sub = summary[(summary.model == model) & (summary.panel == panel) & (summary.representation == how)]
        return {r.readout: [round(r.median, 4), round(r.p5, 4), round(r.p95, 4)] for r in sub.itertuples()}

    random_names = sorted({p for p in summary.panel if p.startswith("random")})
    random_sim = {}
    for model in MODELS:
        meds = summary[(summary.model == model) & summary.panel.isin(random_names)
                       & (summary.representation == "represented") & (summary.readout == "own_closest")]
        random_sim[model] = dict(panels=len(meds), median_of_medians=round(float(meds["median"].median()), 4),
                                 range_of_medians=[round(float(meds["median"].min()), 4),
                                                   round(float(meds["median"].max()), 4)],
                                 real_range=[round(float(meds["real"].min()), 4), round(float(meds["real"].max()), 4)])
    q = random_real["own_closest"].quantile([0.05, 0.5, 0.95]).round(4).tolist()
    return dict(
        version=VERSION,
        panels={p: dict(size={"top20": 20, "hv105": 105, "all210": 210}[p],
                        real={k: round(v, 4) for k, v in real_rows[p].items()},
                        models={m: {how: pick(m, p, how) for how in REPRESENTATIONS} for m in MODELS})
                for p in PANELS},
        random20=dict(real_own_closest_p5_p50_p95=q, n=len(random_real), simulated=random_sim),
        calibration=[{k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()
                      if not (isinstance(v, float) and np.isnan(v))}
                     for row in calibration.to_dict("records") if not str(row["panel"]).startswith("random")],
        verdicts=verdict,
        readout_order=list(READOUTS))


def run(run_id, *, n_embryos=50, calibration_embryos=10, workers=8, n_random_simulated=N_RANDOM_SIMULATED,
        random_embryos=20):
    start = time.time()
    out = RUN_ROOT / run_id / "analysis"
    out.mkdir(parents=True, exist_ok=False)
    real = RealCohort()
    panels = {name: real.panel(name) for name in PANELS}
    real_rows = {name: real.readouts(panels[name]) for name in PANELS}
    gate_real = real_gate(real, panels, real_rows)
    random_keys = real.random_keys()
    random_real = pd.DataFrame([dict(draw=i, proteins=" ".join(keys),
                                     **recognition_readouts(real.protein.loc[real.mothers, keys].to_numpy(float),
                                                            real.protein.loc[real.child, keys].to_numpy(float),
                                                            real.inverse, real.sisters))
                                for i, keys in enumerate(random_keys)])
    for i in range(n_random_simulated):
        name = f"random{i:02d}"
        panels[name] = real.panel(name, random_keys[i])
        real_rows[name] = real.readouts(panels[name])
    D, original = original_params()

    with ProcessPoolExecutor(workers) as pool:
        embryos = list(pool.map(se.grow, [D] * calibration_embryos,
                                [se.CALIBRATION_OFFSET + i for i in range(calibration_embryos)]))
        tasks = []
        for name, panel in panels.items():
            hows = REPRESENTATIONS if name in PANELS else ("represented",)
            for model in MODELS:
                for how in hows:
                    tasks.append((model, panel, how, embryos, real_rows[name]))
        calibration = pd.DataFrame(list(pool.map(calibrate, tasks)))
        fits = {}
        for r in calibration.itertuples():
            params = dict(rho=r.rho) if r.model == "neutral" else dict(rho_L=r.rho_L, ell=r.ell)
            if r.representation == "spectrum":
                params["gamma"] = r.gamma
            fits[(r.model, r.panel, r.representation)] = params
        sim_tasks = [(seed, D, list(panels.values()), fits, original, random_embryos) for seed in range(n_embryos)]
        results = list(pool.map(_simulate_embryo, sim_tasks))
    sims = pd.DataFrame([row for rows, _, _ in results for row in rows])
    gate_sim = sim_gate({seed: gate for _, gate, seed in results})
    skipped = sorted(set(range(n_embryos)) - set(sims.seed))
    review_check = review_matched_check(sims)

    real_table = pd.DataFrame([dict(panel=name, proteins=len(panels[name].keys),
                                    shrinkage=panels[name].shrinkage, **real_rows[name]) for name in panels])
    summary = summarize(sims, real_rows)
    verdict = verdicts(summary)
    real_table.to_csv(out / "real_panels.csv", index=False)
    random_real.to_csv(out / "real_random_panels.csv", index=False)
    calibration.to_csv(out / "calibration.csv", index=False)
    sims.to_csv(out / "simulated_panels.csv", index=False)
    summary.to_csv(out / "summary.csv", index=False)
    (out / "page_summary.json").write_text(json.dumps(page_summary(real_rows, random_real, calibration,
                                                                   summary, verdict), indent=1))
    provenance = dict(
        version=VERSION, run_id=run_id, D_star=D, original_params=original, n_embryos=n_embryos,
        calibration_embryos=calibration_embryos, random_panels_simulated=n_random_simulated,
        random_panel_embryos=random_embryos, skipped_seeds=skipped, cohort_seed=COHORT_SEED,
        random_panel_seed=RANDOM_PANEL_SEED, representations=REPRESENTATIONS, panels=PANELS,
        real_gate=gate_real, simulation_gate=gate_sim, review_matched_check=review_check,
        spectrum_check=spectrum_check(calibration),
        verdicts=verdict, seconds=round(time.time() - start, 1),
        sources={s: se.file_hash(ROOT / s) for s in SOURCES},
        files={p.name: se.file_hash(p) for p in sorted(out.glob("*.csv"))} | {
            "page_summary.json": se.file_hash(out / "page_summary.json")})
    (out / "provenance.json").write_text(json.dumps(provenance, indent=1, default=float))
    return dict(out=out, summary=summary, verdicts=verdict, provenance=provenance)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--n-embryos", type=int, default=50)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    result = run(args.run_id, n_embryos=args.n_embryos, workers=args.workers)
    summary = result["summary"]
    view = summary[summary.readout.isin(["own_closest", "retention_state"]) & summary.panel.isin(PANELS)]
    print(view.round(3).to_string(index=False))
    print(json.dumps(result["verdicts"], indent=1))
    print("simulation gate", result["provenance"]["simulation_gate"])
    print("review matched check", result["provenance"]["review_matched_check"])
    print("spectrum check", json.dumps(result["provenance"]["spectrum_check"], indent=1))


if __name__ == "__main__":
    main()
