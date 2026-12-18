"""Chimeric embryos: the real lineage, timing and positions with model cell states.

Question (author and colleagues, 2026-12-15): the simulated embryos lack most of the real
embryo's biology (mechanics, signalling, migration, the real tree and its timing). Can that
be addressed without modelling it? A chimera keeps the real embryo's own components and
replaces only the cell states: the 275-edge cohort keeps its real tree, its tracked division
times and its pooled positions (so the travel matrix is the real one), and every cell gets a
state drawn from a model. Three levels then separate the two sources of difference:

* simulated embryo: model tree, timing, positions and states (the existing runs);
* chimera: real tree, timing and positions, model states;
* real: everything real.

Simulated -> chimera is what the missing tree, space and timing biology changes; chimera ->
real is what the missing state biology changes.

Models on the real tree (cells: the 275 terminal cells, their mothers and every ancestor up
to P0, 688 cells; states z-scored per feature over them, cosine cost, 20 features):

* lineage-time (``simulated_embryo_cohort``): correlation rho_L ** path * exp(-(dt / ell)^2),
  path = divisions between two cells in the real tree, t = middle of the cell's tracked
  life (terminal cells: birth to the cutoff), time points relative to each embryo's cutoff,
  averaged over the three embryos, in units of the median mother cycle (the early-exit run's
  age unit). rho_L to the real median sister cost and ell to the real median edge cost, as
  ``simulated_embryo_cohort.calibrate_lineage_time`` does, on 10 calibration draws.
* neutral AR(1) (``simulated_embryo``): rho to the real median edge cost.

Cells missing from a track (P0 in all three, AB and P1 in two) divide one time point before
their first daughter appears and live as long as in the tracks that have them (P0: the mean
life of its daughters).

Readouts (one function for the real cohort and the chimeras; the simulated rows are
regenerated with ``simulated_embryo_exit.readout_row``): the standard front readouts, mother
recognition, the coupling checks with age and the mother's cycle, sister and ancestry costs,
the neighbour state ratio (mean over the three tracked embryos), state dimensionality and
type R^2. Real cells keep their real fates (age, epithelium, deaths) in the chimeras; the
simulated rows use their own founder types, so their type R^2 is not comparable.

Gates: with the real protein vectors in place of model states, the chimera readout function
reproduces the real reference of the neutral run, the cohort check's real cohort, the
early-exit run's real reference, the field run's neighbour state ratio and type R^2. The
regenerated simulated rows reproduce the cohort check's lineage-time and neutral rows and the
neutral run's matched rows.

Full-tree layers: the same chimera states on the 978-cell tracked forest (lineage-time and
neutral, the cohort's fitted parameters) through the Figure 6 per-round analysis with the
real pooled travel; with the real states the round analysis reproduces the cached round
references. This asks whether the layer 6-7 departure needs the real states or follows from
the real positions with model states.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_chimera --run-id NAME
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
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

import fate_classes as fc
from full_tree_pareto import pooled_analysis as pa
from full_tree_pareto import round_references as rr
from terminal_pareto import data_loader as dl
from terminal_pareto import feature_sensitivity as fs
from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_exit as sx
from terminal_pareto import simulated_embryo_field as sf
from terminal_pareto import simulated_embryo_types as st
from terminal_pareto.subtree_analysis import exact_cousin_stats

VERSION = "simulated-embryo-chimera-v1"
ROOT = se.ROOT
RUN_ROOT = se.RUN_ROOT
NEUTRAL_RUN = RUN_ROOT / "neutral_ar1_20261207" / "analysis"
FIELD_RUN = RUN_ROOT / "positional_field_20261208" / "analysis"
COHORT_RUN = RUN_ROOT / "cohort_check_20261208" / "analysis"
EXIT_RUN = RUN_ROOT / "exit_switch_20261209" / "analysis"
SEED_BASE = 20261215
N_FEATURES = 20
JITTER = sc.JITTER
ALPHAS = np.linspace(0.0, 1.0, 301)
SOURCES = sx.SOURCES + ("terminal_pareto/simulated_embryo_chimera.py", "full_tree_pareto/pooled_analysis.py",
                        "full_tree_pareto/round_references.py")
GATE_TOL = 1e-9

# Readouts compared across the five levels (the page and the comparison table)
COMPARED = ("front_fraction", "d_LP", "cp_fraction", "u_L", "similarity_travel", "similarity_state",
            "max_similarity", "natural_travel_z", "natural_state_z", "own_closest", "closer_median",
            "closer_distant", "own_closest_epithelial", "own_closest_death", "own_closest_rest",
            "edge_cost_epithelial", "edge_cost_death", "edge_cost_rest", "coupling", "coupling_age_fixed",
            "coupling_without", "age_cost", "edge_cost", "sister_cost", "grandmother_cost", "mother_sisters_cost",
            "neighbour_state_ratio", "state_rank_1_5", "participation", "pc1", "type_r2")


# ── The real tree ──

def closed_set(names, index):
    """``names`` and all their ancestors, mothers first (by depth, then name)."""
    cells = set()
    for name in names:
        cells.update([name] + index[name]["ancestors"])
    return sorted(cells, key=lambda n: (index[n]["depth"], n))


def path_matrix(parent):
    """Divisions between every pair of cells of one rooted, ancestor-closed tree (mothers first)."""
    n = len(parent)
    depth = np.zeros(n, int)
    for k in range(n):
        depth[k] = 0 if parent[k] < 0 else depth[parent[k]] + 1
    if (parent < 0).sum() != 1:
        raise ValueError("Path lengths need one root")
    ancestor = np.zeros((n, n), bool)
    for i in range(n):
        k = i
        while k >= 0:
            ancestor[i, k] = True
            k = parent[k]
    lca = np.full((n, n), -1)
    for d in range(depth.max() + 1):
        columns = ancestor[:, depth == d].astype(np.float32)
        lca[(columns @ columns.T) > 0] = d
    return depth[:, None] + depth[None, :] - 2 * lca


def track_frames():
    """Per tracked embryo: (cutoff, first and last time point of every tracked cell up to the cutoff)."""
    out = []
    for _, path, cutoff in dl.CE_REPLICATES:
        tracks = pd.read_csv(path, sep="\t")
        tracks = tracks[tracks.t <= cutoff]
        out.append((cutoff, tracks.groupby("name").t.min().to_dict(), tracks.groupby("name").t.max().to_dict()))
    return out


def middle_times(cells, parent, ends_at_cutoff, frames):
    """Middle of each cell's life in time points relative to the cutoff, averaged over the embryos.
    Cells missing from a track (the earliest ones) are filled from their daughters: they divide one
    time point before the first daughter appears and live as long as in the tracks that have them."""
    n = len(cells)
    daughters = [np.flatnonzero(parent == k) for k in range(n)]
    lengths = {}
    for _, first, last in frames:
        for k, name in enumerate(cells):
            if name in first:
                lengths.setdefault(k, []).append(last[name] - first[name] + 1)
    out = []
    for cutoff, first, last in frames:
        start, stop = np.full(n, np.nan), np.full(n, np.nan)
        for k in range(n - 1, -1, -1):  # daughters before mothers
            name = cells[k]
            if name in first:
                start[k], stop[k] = first[name], last[name]
            else:
                if not len(daughters[k]) or np.isnan(start[daughters[k]]).any():
                    raise ValueError(f"Cannot place untracked cell {name}")
                stop[k] = start[daughters[k]].min() - 1
                length = np.mean(lengths[k]) if k in lengths else np.mean(stop[daughters[k]] - start[daughters[k]] + 1)
                start[k] = stop[k] - length + 1
            if ends_at_cutoff[k]:
                stop[k] = cutoff
        out.append((start + stop) / 2 - cutoff)
    return np.mean(out, axis=0)


class RealTree:
    """The 275-edge cohort with its ancestor-closed tree, times, positions and fates."""

    def __init__(self):
        lineage = dl.load_json(str(ROOT / "data/cell_lineage.json"))
        self.index = lm.build_lineage_tree_index(lineage)
        primary, self.state = fs.load_primary(self.index)
        self.children = [c for c, _ in primary.terms]
        self.parents = list(primary.parents)
        self.travel = primary.travel["raw3d"]
        self.cells = closed_set(self.children, self.index)
        position = {name: k for k, name in enumerate(self.cells)}
        self.parent = np.asarray([position.get(self.index[n]["parent"], -1) for n in self.cells])
        self.terminal = np.asarray([position[c] for c in self.children])
        self.mothers = np.asarray([position[p] for p in self.parents])
        self.path = path_matrix(self.parent)
        frames = track_frames()
        cycles = [[last[p] - first[p] + 1 for p in self.parents] for _, first, last in frames]
        mother_cycle = np.mean(cycles, axis=0)
        self.unit = float(np.median(mother_cycle))  # time points per cycle, as sx.real_exit_reference
        self.age = np.mean([[cutoff - first[c] for c in self.children] for cutoff, first, _ in frames], axis=0) / self.unit
        self.mother_cycle = mother_cycle / self.unit
        ends = np.zeros(len(self.cells), bool)
        ends[self.terminal] = True
        self.time = middle_times(self.cells, self.parent, ends, frames) / self.unit
        self.gap2 = (self.time[:, None] - self.time[None, :]) ** 2
        pairs = {}
        for j, p in enumerate(self.parents):
            pairs.setdefault(p, []).append(j)
        self.sisters = np.asarray([v for v in pairs.values() if len(v) == 2])  # positions among the children
        self.terminal_paths = self.path[np.ix_(self.terminal, self.terminal)]
        fine = fc.terminal_fate_classes(self.children)
        self.coarse = np.asarray([st.CLASSES.index(st.COARSE.get(fine[c], "other")) for c in self.children])
        death = np.asarray([fine[c] == fc.DEATH for c in self.children])
        self.groups = sx.terminal_groups(self.coarse, death)
        self.xyz = []
        for _, path, cutoff in dl.CE_REPLICATES:
            xyz, _ = dl.load_elegans_tracking(cutoff, path)
            self.xyz.append(np.asarray([np.asarray(xyz[c], float) for c in self.children]))

    def chain(self, name):
        return [name] + self.index[name]["ancestors"]

    def protein_states(self):
        """Real top-20 protein z-scores for every cell (NaN where unprofiled), for the gate."""
        protein = dl.load_protein_expression(str(ROOT / fs.PROTEIN_ZSCORE))
        features = dl.load_prot_sel(str(ROOT / fs.PROTEIN_TOP20))
        out = np.full((len(self.cells), len(features)), np.nan)
        for k, name in enumerate(self.cells):
            if name in protein.index:
                out[k] = protein.loc[name, features].to_numpy(float)
        return out


# ── Model states on a real tree ──

def zscore(states):
    return (states - states.mean(axis=0)) / states.std(axis=0)


def lineage_time_factor(path, gap2, rho, ell):
    return np.linalg.cholesky(rho ** path * np.exp(-gap2 / ell ** 2) + JITTER * np.eye(len(path)))


def lineage_time_states(path, gap2, noise, rho, ell):
    """``noise`` may hold several draws side by side (columns): z-scoring is per column."""
    return zscore(lineage_time_factor(path, gap2, rho, ell) @ noise)


def noise(n_cells, seed, n_features=N_FEATURES):
    return np.random.default_rng(np.random.SeedSequence([SEED_BASE, seed])).standard_normal((n_cells, n_features))


def edge_and_sister_medians(states, mothers, terminal, sisters, n_features=N_FEATURES):
    """Mean over draws (states holds draws side by side) of the median edge and sister costs."""
    out = []
    for d in range(states.shape[1] // n_features):
        unit = states[:, d * n_features:(d + 1) * n_features]
        unit = unit / np.linalg.norm(unit, axis=1, keepdims=True)
        edge = 1 - (unit[mothers] * unit[terminal]).sum(axis=1)
        sister = 1 - (unit[terminal[sisters[:, 0]]] * unit[terminal[sisters[:, 1]]]).sum(axis=1)
        out.append((np.median(edge), np.median(sister)))
    return np.mean(out, axis=0)


def calibrate(tree, edge_target, sister_target, draws):
    """Lineage-time (rho_L to sisters, ell to edges, ``sc.TIME_ROUNDS`` rounds) and neutral AR(1)
    (rho to edges) on the real tree, averaged over calibration draws."""
    stacked = np.hstack([noise(len(tree.cells), se.CALIBRATION_OFFSET + k) for k in range(draws)])

    def time_stats(rho, ell):
        return edge_and_sister_medians(lineage_time_states(tree.path, tree.gap2, stacked, rho, ell),
                                       tree.mothers, tree.terminal, tree.sisters)

    rho, ell = 0.85, 1.0
    for _ in range(sc.TIME_ROUNDS):
        rho = st.bisect(lambda r: time_stats(r, ell)[1], 0.3, 0.999, False, sister_target, steps=30)
        ell = st.bisect(lambda v: time_stats(rho, v)[0], 0.05, 20.0, False, edge_target, steps=30)
    edge, sisters = time_stats(rho, ell)
    parts = np.split(stacked, draws, axis=1)

    def neutral_edge(r):
        return edge_and_sister_medians(np.hstack([se.ar1_states(tree.parent, p, r) for p in parts]),
                                       tree.mothers, tree.terminal, tree.sisters)[0]

    rho_n = st.bisect(neutral_edge, 0.01, 0.999, False, edge_target, steps=40)
    n_edge, n_sisters = edge_and_sister_medians(np.hstack([se.ar1_states(tree.parent, p, rho_n) for p in parts]),
                                                tree.mothers, tree.terminal, tree.sisters)
    return dict(lineage_time=dict(rho_L=rho, ell=ell, check_edge=float(edge), check_sisters=float(sisters)),
                neutral=dict(rho=rho_n, check_edge=float(n_edge), check_sisters=float(n_sisters)),
                targets=dict(edge_cost=edge_target, sister_cost=sister_target), draws=draws)


# ── Readouts on the real tree (real states or model states) ──

def readout_row(source, seed, tree, states):
    """The early-exit run's readouts (``sx.readout_row``) for the real cohort with ``states`` per cell."""
    vectors = states[tree.terminal]
    mother_vectors = states[tree.mothers]
    state = cdist(mother_vectors, vectors, metric="cosine")
    readouts = se.readouts(tree.travel, state, tree.children, tree.parents, tree.index,
                           identity=f"{VERSION}:{source}:{seed}")
    unit = states / np.linalg.norm(states, axis=1, keepdims=True)
    spatial = pd.DataFrame([sc.cohort_stats(vectors, xyz, tree.coarse, tree.terminal_paths) for xyz in tree.xyz])
    sisters = tree.sisters
    counts = sx.closer_counts(state, tree.parents)
    row = dict(source=source, seed=seed, **spatial.mean().to_dict(),
               **sc.mother_recognition(state, tree.parents, tree.chain),
               **sc.relative_ancestry(unit, tree.terminal, tree.parent),
               sister_cost=float(np.median(1 - (unit[tree.terminal[sisters[:, 0]]] *
                                                unit[tree.terminal[sisters[:, 1]]]).sum(axis=1))),
               edge_cost=float(np.median(np.diag(state))),
               edge_coupling=sf.edge_coupling(np.diag(tree.travel), np.diag(state)),
               neighbour_state_ratio=float(np.mean([sf.neighbour_state_ratio(vectors, xyz) for xyz in tree.xyz])),
               type_r2_all=st.type_r2(vectors, tree.coarse),
               **sx.fate_readouts(np.diag(tree.travel), np.diag(state), tree.age, tree.mother_cycle, tree.groups,
                                  counts))
    row.update({name: readouts[name] for name in (
        "d_LP", "d_CP", "d_full_random", "u_L", "similarity_travel", "similarity_state", "max_similarity",
        "natural_travel_z", "natural_state_z", "travel_edge_median", "edge_corr_first_cousin_median",
        "edge_corr_first_cousin_frac_le_lineage")})
    row.update(front_fraction=row["d_LP"] / row["d_full_random"], cp_fraction=row["d_CP"] / row["d_full_random"])
    return row, readouts


def gate_real(tree):
    """With the real protein vectors the chimera readouts must equal the stored real references."""
    states = tree.protein_states()
    used = np.unique(np.r_[tree.terminal, tree.mothers, tree.parent[tree.mothers]])
    if np.isnan(states[used]).any():
        raise ValueError("Unprofiled cell among the cohort, its mothers or grandmothers")
    cost = cdist(states[tree.mothers], states[tree.terminal], metric="cosine")
    worst = dict(state_matrix=float(np.max(np.abs(cost - tree.state))))
    row, readouts = readout_row("real", -1, tree, states)
    reference = pd.read_csv(NEUTRAL_RUN / "real_reference.csv").set_index("reference").loc["pooled"]
    worst["real_reference"] = max(abs(readouts[c] - reference[c]) for c in reference.index
                                  if isinstance(readouts.get(c), (int, float, np.floating)))
    cohort = pd.read_csv(COHORT_RUN / "real_cohort.csv")
    shared = [c for c in cohort.columns if c not in ("source", "embryo") and c in row]
    worst["real_cohort"] = max(abs(row[c] - cohort[c].mean()) for c in shared)
    exit_ref = pd.read_csv(EXIT_RUN / "real_exit_reference.csv").iloc[0]
    worst["real_exit"] = max(abs(row[c] - exit_ref[c]) for c in exit_ref.index if c in row and pd.notna(exit_ref[c]))
    field = json.loads((FIELD_RUN / "real_field.json").read_text())
    types = json.loads((FIELD_RUN / "real_types.json").read_text())
    worst["real_field"] = max(abs(row["neighbour_state_ratio"] - field["neighbour_state_ratio"]),
                              abs(row["edge_coupling"] - field["edge_coupling"]),
                              abs(row["type_r2_all"] - types["r2"]))
    if max(worst.values()) > GATE_TOL:
        raise ValueError(f"Chimera readouts with real states do not reproduce the real references: {worst}")
    return row, worst


def _chimera_task(task):
    source, seed, params = task
    tree = _tree()
    z = noise(len(tree.cells), seed)
    if source == "chimera lineage-time":
        states = lineage_time_states(tree.path, tree.gap2, z, params["rho_L"], params["ell"])
    else:
        states = se.ar1_states(tree.parent, z, params["rho"])
    return readout_row(source, seed, tree, states)[0]


_TREE = None


def _tree():
    global _TREE
    if _TREE is None:
        _TREE = RealTree()
    return _TREE


# ── Simulated embryos (regenerated from the runs' provenances) ──

def _simulated_task(task):
    seed, record, time_model, rho_neutral, settings = task
    embryo = se.grow(record["D_star"], seed, settings)
    types = st.assign_types(embryo, record["n_founders"], record["split"], record["real_types"]["proportions"])
    death = np.zeros(len(embryo.names), bool)
    lineage_time = sc.LineageTime(embryo, settings).states(time_model["rho_L"], time_model["ell"])
    neutral = se.ar1_states(embryo.parent, se.state_noise(embryo, settings), rho_neutral)
    return [sx.readout_row(name, seed, embryo, types, death, states, settings, record["real_types"]["n"])
            for name, states in (("simulated lineage-time", lineage_time), ("simulated neutral", neutral))]


def gate_simulated(sims):
    """Regenerated rows must equal the cohort check's lineage-time and neutral rows and the neutral run's
    matched rows."""
    cohort = pd.read_csv(COHORT_RUN / "simulated_cohort.csv")
    worst = {}
    for ours, theirs, columns in (
            ("simulated lineage-time", "lineage-time", ("own_closest", "sister_cost", "edge_cost", "edge_coupling",
                                                        "neighbour_state_ratio", "type_r2", "participation",
                                                        "d_LP", "front_fraction", "u_L", "similarity_state")),
            ("simulated neutral", "neutral/none", ("own_closest", "sister_cost", "edge_cost", "edge_coupling",
                                                   "neighbour_state_ratio", "type_r2", "participation"))):
        a = sims[sims.source == ours].set_index("seed").sort_index()
        b = cohort[cohort.source == theirs].set_index("seed").loc[a.index]
        worst[theirs] = float(max(np.max(np.abs(a[c] - b[c])) for c in columns))
    neutral = pd.read_csv(NEUTRAL_RUN / "simulated_readouts.csv")
    neutral = neutral[(neutral.D_level == "matched") & (neutral.rho_level == "matched")].set_index("seed")
    a = sims[sims.source == "simulated neutral"].set_index("seed").sort_index()
    b = neutral.loc[a.index]
    worst["neutral_run"] = float(max(np.max(np.abs(a[c] - b[c])) for c in (
        "d_LP", "d_CP", "d_full_random", "u_L", "similarity_travel", "similarity_state", "max_similarity",
        "natural_travel_z", "natural_state_z")))
    if max(worst.values()) > GATE_TOL:
        raise ValueError(f"Regenerated simulated rows differ from the runs: {worst}")
    return worst


# ── Full-tree layers (Figure 6 per-round analysis) ──

def solve_forest_layers(names, parents, travel, state, tree_index, label, max_round=6):
    """Per-round natural costs, first-cousin advantages and front readouts of one four-root forest,
    with the leaves' first-cousin scaling (as ``full_tree_pareto.round_references``)."""
    edges = np.flatnonzero(parents >= 0)
    counts = np.bincount(parents[edges], minlength=len(names))
    leaves = np.flatnonzero(counts == 0)
    leaf_groups = [g for g in rr.round_groups(names, leaves, tree_index, "first_cousin") if len(g) > 1]
    scales = np.sqrt(np.asarray(exact_cousin_stats(*rr.round_blocks(travel, state, parents, leaves),
                                                   leaf_groups)[2:4], float))
    rows = []
    for r, children in enumerate(pa.contraction_layers(parents), 1):
        slots = parents[children]
        bt, bs = travel[np.ix_(children, slots)], state[np.ix_(children, slots)]
        nat = np.array([np.trace(bt), np.trace(bs)])
        groups = [g for g in rr.round_groups(names, children, tree_index, "first_cousin") if len(g) > 1]
        stats = np.asarray(exact_cousin_stats(bt, bs, groups), float) if groups else np.r_[nat, 0.0, 0.0, 0.0]
        random_mean = np.array([bt.mean(axis=1).sum(), bs.mean(axis=1).sum()])
        row = dict(source=label, round=r, layer=9 - r, edges=len(children), natural_travel=nat[0],
                   natural_state=nat[1], fc_mean_travel=stats[0], fc_mean_state=stats[1],
                   random_mean_travel=random_mean[0], random_mean_state=random_mean[1],
                   travel_advantage=1 - nat[0] / stats[0] if stats[0] > 0 else 0.0,
                   state_advantage=1 - nat[1] / stats[1] if stats[1] > 0 else 0.0,
                   travel_locality=nat[0] / random_mean[0], state_locality=nat[1] / random_mean[1],
                   degenerate=True)
        if r <= max_round and len(children) >= 4:
            costs = np.empty((len(ALPHAS), 2))
            retention = np.empty(len(ALPHAS))
            for i, a in enumerate(ALPHAS):
                ri, ci = linear_sum_assignment(a * bt / scales[0] + (1 - a) * bs / scales[1])
                costs[i] = bt[ri, ci].sum(), bs[ri, ci].sum()
                retention[i] = np.mean(slots[ci] == slots)
            _, metric, transform = rr.landmarks(costs, nat, stats[:2], retention, f"{label}:r{r}")
            if not metric.get("degenerate", True):
                rx, ry = map(float, transform.transform(*random_mean))
                px, py = map(float, transform.transform(*costs[metric["nearest_index"]]))
                d_random = float(np.hypot(rx - px, ry - py))
                row.update(degenerate=False, d_LP=metric["d_LP"], d_CP=metric["d_NP"], u_L=metric["u_L"],
                           max_edge_retention=metric["max_edge_retention"], d_full_random=d_random,
                           front_fraction=metric["d_LP"] / d_random if d_random > 0 else np.nan)
        rows.append(row)
    return rows


class RealForest:
    """The 978-cell tracked forest with its ancestor-closed tree (adds AB, P1, P0) and times."""

    def __init__(self, unit):
        self.ctx = pa.build_context()
        self.tree_index = rr.tree_index()
        names = list(self.ctx.names)
        self.cells = closed_set(names, self.tree_index)
        position = {name: k for k, name in enumerate(self.cells)}
        self.parent = np.asarray([position.get(self.tree_index[n]["parent"], -1) for n in self.cells])
        self.rows = np.asarray([position[n] for n in names])
        self.path = path_matrix(self.parent)
        counts = np.bincount(self.ctx.parents[self.ctx.parents >= 0], minlength=len(names))
        ends = np.zeros(len(self.cells), bool)
        ends[self.rows[counts == 0]] = True
        self.time = middle_times(self.cells, self.parent, ends, track_frames()) / unit
        self.gap2 = (self.time[:, None] - self.time[None, :]) ** 2

    def layers(self, states, label):
        state = cdist(states[self.rows], states[self.rows], metric="cosine")
        return solve_forest_layers(list(self.ctx.names), self.ctx.parents, self.ctx.travel, state,
                                   self.tree_index, label)


_FOREST = None


def _forest_task(task):
    global _FOREST
    source, seed, params, unit = task
    if _FOREST is None:
        _FOREST = RealForest(unit)
    forest = _FOREST
    z = noise(len(forest.cells), seed)
    if source == "chimera lineage-time":
        states = lineage_time_states(forest.path, forest.gap2, z, params["rho_L"], params["ell"])
    else:
        states = se.ar1_states(forest.parent, z, params["rho"])
    rows = forest.layers(states, source)
    for row in rows:
        row["seed"] = seed
    return rows


def gate_forest(forest):
    """With the real states the per-round analysis reproduces the cached pooled round references."""
    ctx = forest.ctx
    rows = solve_forest_layers(list(ctx.names), ctx.parents, ctx.travel, ctx.state, forest.tree_index, "real")
    cached = rr.load(pa.DEFAULT_RUN, "pooled")["metrics"].set_index("round")
    worst = 0.0
    for row in rows:
        ref = cached.loc[row["round"]]
        pairs = [(row["natural_travel"], ref["natural_travel"]), (row["natural_state"], ref["natural_state"]),
                 (row["fc_mean_travel"], ref["null_mean_travel"]), (row["fc_mean_state"], ref["null_mean_state"])]
        if not row["degenerate"] and not ref["degenerate"]:
            pairs += [(row["d_LP"], ref["d_LP"]), (row["d_CP"], ref["d_NP"]),
                      (row["max_edge_retention"], ref["max_edge_retention"])]
        worst = max(worst, max(abs(a - b) for a, b in pairs))
    if worst > GATE_TOL:
        raise ValueError(f"Round analysis does not reproduce the cached round references: {worst}")
    for row in rows:
        row["seed"] = -1
    return rows, worst


# ── Summaries ──

def summarize(table, keys=("source",)):
    numeric = [c for c in table.columns if c not in (*keys, "seed") and pd.api.types.is_numeric_dtype(table[c])]
    out = []
    for key, group in table.groupby(list(keys), sort=False):
        row = dict(zip(keys, key if isinstance(key, tuple) else (key,)), n=len(group))
        for name in numeric:
            values = group[name].dropna()
            if len(values):
                q = np.percentile(values, [5, 50, 95])
                row.update({f"{name}_p5": q[0], f"{name}_p50": q[1], f"{name}_p95": q[2]})
        out.append(row)
    return pd.DataFrame(out)


def comparison(real, chimeras, sims):
    """One row per readout: real, the two chimeras and the two simulated models (median, 5-95%), and
    for lineage-time the part of the simulated-real difference the real tree, space and timing make
    (chimera - simulated) and the part the states leave (real - chimera)."""
    table = pd.concat([chimeras, sims])
    rows = []
    for column in COMPARED:
        row = dict(readout=column, real=real.get(column, np.nan))
        for source, group in table.groupby("source", sort=False):
            values = group[column].dropna()
            q = np.percentile(values, [5, 50, 95]) if len(values) else [np.nan] * 3
            row.update({f"{source}_p50": q[1], f"{source}_p5": q[0], f"{source}_p95": q[2]})
        row["tree_space_timing_effect"] = row["chimera lineage-time_p50"] - row["simulated lineage-time_p50"]
        row["state_effect"] = row["real"] - row["chimera lineage-time_p50"]
        values = chimeras.loc[chimeras.source == "chimera lineage-time", column].dropna()
        row["chimera_lineage_time_share_below_real"] = float(np.mean(values < row["real"])) if len(values) else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def page_summary(real, comp, layers_summary, calibration, gates):
    def pick(row, source):
        return [round(float(row[f"{source}_{q}"]), 6) for q in ("p50", "p5", "p95")]
    sources = ("chimera lineage-time", "chimera neutral", "simulated lineage-time", "simulated neutral")
    readouts = {r["readout"]: dict(real=round(float(r["real"]), 6), **{s: pick(r, s) for s in sources},
                                   tree_space_timing=round(float(r["tree_space_timing_effect"]), 6),
                                   states=round(float(r["state_effect"]), 6),
                                   chimera_below_real=round(float(r["chimera_lineage_time_share_below_real"]), 3))
                for r in comp.to_dict("records") if pd.notna(r["real"])}
    layers = {}
    if layers_summary is not None:
        for source, group in layers_summary.groupby("source", sort=False):
            layers[source] = [{k: (round(float(v), 6) if isinstance(v, (int, float, np.floating)) else v)
                               for k, v in row.items() if k in (
                                   "layer", "edges_p50", "travel_advantage_p50", "state_advantage_p50",
                                   "front_fraction_p50", "front_fraction_p5", "front_fraction_p95",
                                   "d_LP_p50", "u_L_p50", "travel_locality_p50", "state_locality_p50")}
                              for row in group.sort_values("layer").to_dict("records") if 4 <= row["layer"] <= 8]
    return dict(version=VERSION, calibration=calibration, gates=gates, readouts=readouts, layers=layers)


# ── Run ──

def run(run_id, *, n_draws=50, calibration_draws=10, workers=8, layer_draws=50, settings=se.Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    out.mkdir(parents=True, exist_ok=True)
    started = time.time()
    tree = _tree()
    real, gates = gate_real(tree)
    gates = dict(real=gates)
    pd.DataFrame([real]).to_csv(out / "real_readouts.csv", index=False)
    print("real gate", gates["real"], flush=True)
    calibration = calibrate(tree, real["edge_cost"], real["sister_cost"], calibration_draws)
    calibration["unit_time_points"] = tree.unit
    print("calibration", calibration, flush=True)

    record = json.loads((FIELD_RUN / "provenance.json").read_text())
    time_model = json.loads((COHORT_RUN / "provenance.json").read_text())["lineage_time"]
    neutral = pd.read_csv(NEUTRAL_RUN / "simulated_readouts.csv")
    matched = neutral[(neutral.D_level == "matched") & (neutral.rho_level == "matched")]
    rho_neutral, d_neutral = float(matched.rho.iloc[0]), float(matched.D.iloc[0])
    if abs(d_neutral - record["D_star"]) > se.TOL:
        raise ValueError("Neutral run and field run use different D*")

    tasks = [(s, seed, calibration["lineage_time"] if s == "chimera lineage-time" else calibration["neutral"])
             for s in ("chimera lineage-time", "chimera neutral") for seed in range(n_draws)]
    with ProcessPoolExecutor(workers) as pool:
        chimeras = pd.DataFrame(list(pool.map(_chimera_task, tasks)))
        sims = pd.DataFrame([row for rows in pool.map(
            _simulated_task, [(seed, record, time_model, rho_neutral, settings) for seed in range(n_draws)])
            for row in rows])
    gates["simulated"] = gate_simulated(sims)
    print("simulated gate", gates["simulated"], flush=True)
    chimeras.to_csv(out / "chimera_readouts.csv", index=False)
    sims.to_csv(out / "simulated_readouts.csv", index=False)
    summarize(pd.concat([pd.DataFrame([real]), chimeras, sims])).to_csv(out / "summary.csv", index=False)
    comp = comparison(real, chimeras, sims)
    comp.to_csv(out / "comparison.csv", index=False)
    print(f"cohort done {time.time() - started:.0f}s", flush=True)

    layers_summary = None
    if layer_draws:
        forest = RealForest(tree.unit)
        real_layers, gates["forest"] = gate_forest(forest)
        print("forest gate", gates["forest"], flush=True)
        tasks = [(s, seed, calibration["lineage_time"] if s == "chimera lineage-time" else calibration["neutral"],
                  tree.unit) for s in ("chimera lineage-time", "chimera neutral") for seed in range(layer_draws)]
        with ProcessPoolExecutor(workers) as pool:
            layer_rows = [row for rows in pool.map(_forest_task, tasks) for row in rows]
        layers = pd.DataFrame(real_layers + layer_rows)
        layers.to_csv(out / "layers.csv", index=False)
        layers_summary = summarize(layers.drop(columns=["round", "degenerate"]), keys=("source", "layer"))
        layers_summary.to_csv(out / "layers_summary.csv", index=False)
        print(f"layers done {time.time() - started:.0f}s", flush=True)

    summary = page_summary(real, comp, layers_summary, calibration, gates)
    (out / "page_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    provenance = dict(version=VERSION, run_id=run_id, gates=gates, calibration=calibration, n_draws=n_draws,
                      calibration_draws=calibration_draws, layer_draws=layer_draws, seed_base=SEED_BASE,
                      simulated=dict(lineage_time=time_model, neutral_rho=rho_neutral, D_star=record["D_star"]),
                      cells=len(tree.cells), seconds=round(time.time() - started, 1),
                      sources={name: se.file_hash(ROOT / name) for name in SOURCES},
                      files={p.name: se.file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2, default=float) + "\n")
    return out, provenance


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--draws", type=int, default=50)
    parser.add_argument("--layer-draws", type=int, default=50)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    out, provenance = run(args.run_id, n_draws=args.draws, workers=args.workers, layer_draws=args.layer_draws)
    print(out, provenance["seconds"], "s")


if __name__ == "__main__":
    main()
