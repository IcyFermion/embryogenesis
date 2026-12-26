"""Layer departure: does a layer-calibrated neutral embryo reproduce the real full tree's layers?

Question (author, 2026-12-15, after the narrative proposal's Check 1): the real full
tree sits farther from its front in layers 6-7 (100-200 cells) and loses part of its
travel advantage over first cousins there, while simulated embryos calibrated on the
terminal edges stay on their fronts in every layer. Those simulations were never
calibrated layer by layer; this module does that and adds a direction test.

* Locality per layer: own-mother cost over the exact mean cost of a random mother in the
  same layer, for travel (``loc_T``) and cell state (``loc_S``). It is scale-free, so the
  sphere and the real ellipsoid compare, and it is the per-axis signal strength that the
  strength sweep showed sets the front fraction.
* Layer-calibrated neutral embryo: the standard growth with a diffusivity per generation
  (``grow_layered``) and AR(1) states with a rho per generation (``ar1_layered``); layer l
  of the four-root forest holds generation l + 1. D is fitted so every layer's loc_T
  matches the real pooled one, rho so every loc_S does (layers 3-8; generations above
  layer 3 take layer 3's value). With one D and one rho both reduce to the standard
  model exactly (tests).
* Factorial on the 50 standard embryos: terminal-calibrated (D*, rho*), travel per layer,
  state per layer, both; plus the lineage-time states (the cohort run's fit; they give the
  real full tree's small state advantage over cousins, which AR(1) does not) with D* and
  with D per layer. Each runs the Figure 6 layer construction (contraction rounds,
  exact first-cousin means, 301-weight fronts with leaf first-cousin scaling, as
  ``full_tree_pareto.round_references``); the real pooled rows must reproduce the cached
  round references.
* Inside-outside order (fixed outcome): per layer, the share of the variance of normalized
  radius ranks explained by the cells' majority prospective coarse fate (the spatial run's
  radial information) at the start and at the end of the layer, with the same nulls, and
  the partial Spearman correlation of radial movement with the share of interior fates
  (muscle, other), start radius held fixed. It dates when the real inside-outside fate
  order, which no simulated embryo has, forms.
* Layer chimera: the real full tree's pooled travel with AR(1) states on the real forest, one
  rho everywhere (the terminal fit) or one rho per layer fitted to the real loc_S. With real
  positions fixed, it asks whether per-layer state inheritance alone gives the real layer
  profile of the front fraction.
* Direction test (fixed outcome, real embryos only need the data): within each layer,
  the Spearman correlation between pairwise distance and pairwise prospective-fate
  distance (Hellinger distance between the fate-class compositions of the cells' terminal
  descendants) at the cells' end positions minus at their start positions (the mother's
  division position). Nulls keep every displacement's length: a random rotation per
  cell, and displacements permuted within the layer. The same test on simulated embryos
  (types-model labels, no directed movement) shows whether the nulls are calibrated.

The layer-calibrated embryos change the outcome, so they are calibrations, not nulls.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_layers --run-id NAME
"""

from __future__ import annotations

import os

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import importlib.util
import json
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist, pdist
from scipy.spatial.transform import Rotation
from scipy.stats import rankdata

from full_tree_pareto import pooled_analysis as pa
from full_tree_pareto import round_references as rr
from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_types as st
from terminal_pareto.subtree_analysis import exact_cousin_stats

VERSION = "simulated-embryo-layers-v1"
NEUTRAL_RUN = se.RUN_ROOT / "neutral_ar1_20261207/analysis"
FIELD_RUN = se.RUN_ROOT / "positional_field_20261208/analysis"
COHORT_RUN = se.RUN_ROOT / "cohort_check_20261208/analysis"
LAYERS = (3, 4, 5, 6, 7, 8)  # Figure 6 claims start at layer 3; layer = 9 - round
ALPHAS = np.linspace(0.0, 1.0, 301)
MAX_DEPTH = 9
SORT_DRAWS = 500
SORT_SEED = 20261215
SETTINGS_NAMES = ("terminal", "travel_layers", "state_layers", "both_layers", "lineage_time", "lineage_time_travel_layers")
SOURCES = ("terminal_pareto/simulated_embryo_layers.py", "terminal_pareto/simulated_embryo.py",
           "terminal_pareto/simulated_embryo_cohort.py",
           "terminal_pareto/simulated_embryo_types.py", "full_tree_pareto/pooled_analysis.py",
           "full_tree_pareto/round_references.py", "data/cell_lineage.json",
           "data/2023-06-29_entropy_cell_key_V2.csv", "expression_embedding/elegans_protein_feature_ranking.py")


# ── Growth and states with one value per generation ──

def per_depth(values):
    """A per-generation array (index = depth) from a scalar or a sequence; deeper cells take the last value."""
    values = np.atleast_1d(np.asarray(values, float))
    if len(values) == 1:
        values = np.repeat(values, MAX_DEPTH + 1)
    return values


def grow_layered(D_depth, seed, settings=se.Settings()):
    """``se.grow`` with the Brownian diffusivity of each cell set by its generation."""
    D_depth = per_depth(D_depth)
    timing, axes, brownian, _ = se.streams(seed)
    sigma = np.sqrt(np.log1p(settings.cycle_cv ** 2))

    def cycle():
        return settings.cycle_mean * np.exp(sigma * timing.standard_normal() - sigma ** 2 / 2)

    def noise_of(depth):
        return np.sqrt(2 * D_depth[min(depth, len(D_depth) - 1)] * settings.dt)

    cap = 2 * settings.n_cells
    pos, last = np.zeros((cap, 3)), np.full((cap, 3), np.nan)
    rad, birth, due = np.zeros(cap), np.zeros(cap), np.full(cap, np.inf)
    parent, names, noise = np.full(cap, -1), ["S"], np.zeros(cap)
    rad[0], due[0], noise[0] = settings.shell_radius * settings.packing ** (1 / 3), cycle(), noise_of(0)
    alive, n, t = [0], 1, 0.0
    shrink = 2 ** (-1 / 3)
    while True:
        current = np.asarray(alive)
        ready = current[due[current] <= t]
        ready = ready[np.argsort(due[ready], kind="stable")]
        if len(ready) and len(alive) >= settings.n_cells:
            break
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
                noise[n] = noise_of(len(names[-1]) - 1)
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
        pos[current] = (p + settings.dt * settings.relax_rate * force
                        + noise[current][:, None] * brownian.standard_normal(p.shape))
        t += settings.dt
    current = np.asarray(alive)
    last[current] = pos[current]
    terminal = np.asarray(sorted(current, key=lambda k: names[k]))
    D_label = float(D_depth[0]) if np.all(D_depth == D_depth[0]) else float("nan")
    return se.Embryo(seed, D_label, names, parent[:n].copy(), last[:n].copy(), rad[:n].copy(),
                     birth[:n].copy(), terminal, float(t))


def ar1_layered(embryo, noise, rho_depth):
    """AR(1) along the tree with rho set by the daughter's generation, z-scored over all cells."""
    rho_depth = per_depth(rho_depth)
    states = np.empty_like(noise)
    states[0] = noise[0]
    for k in range(1, len(embryo.parent)):
        rho = rho_depth[min(len(embryo.names[k]) - 1, len(rho_depth) - 1)]
        states[k] = rho * states[embryo.parent[k]] + np.sqrt(1 - rho ** 2) * noise[k]
    return (states - states.mean(axis=0)) / states.std(axis=0)


def forest(embryo, states):
    """The four-root forest from generation 2 (as ABa, ABp, EMS, P2) with Figure 6 cost matrices."""
    keep = [i for i, name in enumerate(embryo.names) if len(name) >= 3]
    old_to_new = {old: new for new, old in enumerate(keep)}
    names = [embryo.names[old] for old in keep]
    parents = np.array([old_to_new.get(int(embryo.parent[old]), -1) for old in keep], dtype=int)
    raw = cdist(embryo.position[keep], embryo.position[keep])
    edges = np.flatnonzero(parents >= 0)
    travel = raw / raw[edges, parents[edges]].sum()
    state = cdist(states[keep], states[keep], metric="cosine")
    return dict(names=names, parents=parents, travel=travel, state=state, raw=raw,
                position=embryo.position[keep], keep=np.asarray(keep))


# ── The Figure 6 layer construction ──

def layer_table(names, parents, travel, state, tree_index, *, raw=None, fronts=True, label=""):
    """One row per contraction round (layer = 9 - round): locality, cousin advantages, front."""
    edges = np.flatnonzero(parents >= 0)
    counts = np.bincount(parents[edges], minlength=len(names))
    leaves = np.flatnonzero(counts == 0)
    leaf_groups = [g for g in rr.round_groups(names, leaves, tree_index, "first_cousin") if len(g) > 1]
    leaf_stats = exact_cousin_stats(*rr.round_blocks(travel, state, parents, leaves), leaf_groups)
    scales = np.sqrt(np.asarray(leaf_stats[2:4], float))
    rows = []
    for r, children in enumerate(pa.contraction_layers(parents), 1):
        layer = 9 - r
        if layer not in LAYERS:
            continue
        slots = parents[children]
        bt, bs = travel[np.ix_(children, slots)], state[np.ix_(children, slots)]
        nat = np.array([np.trace(bt), np.trace(bs)])
        rand = np.array([bt.mean(axis=1).sum(), bs.mean(axis=1).sum()])
        groups = [g for g in rr.round_groups(names, children, tree_index, "first_cousin") if len(g) > 1]
        fc = np.asarray(exact_cousin_stats(bt, bs, groups), float) if groups else np.r_[nat, 0, 0, 0]
        row = dict(source=label, round=r, layer=layer, edges=len(children),
                   natural_travel=nat[0], natural_state=nat[1], fc_mean_travel=fc[0], fc_mean_state=fc[1],
                   rand_mean_travel=rand[0], rand_mean_state=rand[1],
                   loc_T=nat[0] / rand[0], loc_S=nat[1] / rand[1],
                   travel_advantage=1 - nat[0] / fc[0] if fc[0] > 0 else 0.0,
                   state_advantage=1 - nat[1] / fc[1] if fc[1] > 0 else 0.0,
                   median_edge_state=float(np.median(np.diag(bs))))
        if raw is not None:
            row["median_edge_um"] = float(np.median(raw[children, slots]))
        row.update(d_LP=np.nan, d_CP=np.nan, d_full_random=np.nan, front_fraction=np.nan,
                   u_L=np.nan, max_edge_retention=np.nan, degenerate=True)
        if fronts and len(children) >= 4 and np.all(scales > 0):
            costs = np.empty((len(ALPHAS), 2))
            retention = np.empty(len(ALPHAS))
            for a_i, a in enumerate(ALPHAS):
                ri, ci = linear_sum_assignment(a * bt / scales[0] + (1 - a) * bs / scales[1])
                costs[a_i] = bt[ri, ci].sum(), bs[ri, ci].sum()
                retention[a_i] = np.mean(slots[ci] == slots)
            _, metric, transform = rr.landmarks(costs, nat, fc[:2], retention, f"{label}:r{r}")
            if not metric.get("degenerate", True):
                rx, ry = map(float, transform.transform(*rand))
                near = costs[metric["nearest_index"]]
                px, py = map(float, transform.transform(near[0], near[1]))
                d_rand = float(np.hypot(rx - px, ry - py))
                row.update(d_LP=metric["d_LP"], d_CP=metric["d_NP"], d_full_random=d_rand,
                           front_fraction=metric["d_LP"] / d_rand if d_rand > 0 else np.nan,
                           u_L=metric["u_L"], max_edge_retention=metric["max_edge_retention"], degenerate=False)
        rows.append(row)
    return rows


def real_layers():
    """Pooled and single-embryo rows of the real full tree; the pooled rows are gated on the cache."""
    ctx = pa.build_context()
    index = rr.tree_index()
    rows = layer_table(ctx.names, ctx.parents, ctx.travel, ctx.state, index, label="real_pooled")
    cached = rr.load(pa.DEFAULT_RUN, "pooled")["metrics"].set_index("round")
    worst = 0.0
    for row in rows:
        ref = cached.loc[row["round"]]
        mine = [row["natural_travel"], row["natural_state"], row["fc_mean_travel"], row["fc_mean_state"]]
        theirs = [ref["natural_travel"], ref["natural_state"], ref["null_mean_travel"], ref["null_mean_state"]]
        if not ref["degenerate"]:
            mine += [row["d_LP"], row["d_CP"], row["max_edge_retention"]]
            theirs += [ref["d_LP"], ref["d_NP"], ref["max_edge_retention"]]
        worst = max(worst, float(np.max(np.abs(np.subtract(mine, theirs)))))
    if worst > 1e-9:
        raise AssertionError(f"Real layer rows differ from the cached round references by {worst:.2e}")
    for k in range(3):
        raw = cdist(ctx.xyz[k], ctx.xyz[k])
        travel = raw / raw[ctx.edges, ctx.parents[ctx.edges]].sum()
        rows += layer_table(ctx.names, ctx.parents, travel, ctx.state, index, raw=raw, label=f"real_embryo{k + 1}")
    return pd.DataFrame(rows), ctx, worst


# ── Prospective fates and the direction test ──

def prospective_fates(names):
    """Fate-class composition of each cell's terminal descendants (classes of ``fate_classes``,
    plus ``blast`` for postembryonic blasts, which the classification leaves out)."""
    spec = importlib.util.spec_from_file_location("ranking", se.ROOT / "expression_embedding/elegans_protein_feature_ranking.py")
    ranking = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ranking)
    terminals, descendants = ranking.lineage_terminals()
    key = pd.read_csv(ranking.CELL_TYPE_PATH)
    raw = {}
    for cell in terminals:
        types = key.loc[key["wormweb.lineage"] == cell, "wormweb.type"].dropna().unique()
        raw[cell] = types[0] if len(types) else ranking.DEATH_LABEL
    label = {cell: ranking.MERGE_MAP_D.get(t, t) for cell, t in raw.items()}
    classes = sorted(set(label.values()))
    column = {c: i for i, c in enumerate(classes)}
    terminal_set = set(terminals)
    composition = np.zeros((len(names), len(classes)))
    for i, name in enumerate(names):
        cells = [name] if name in terminal_set else descendants.get(name, [])
        for cell in cells:
            composition[i, column[label[cell]]] += 1
    missing = composition.sum(axis=1) == 0
    composition[~missing] /= composition[~missing].sum(axis=1, keepdims=True)
    return composition, classes, missing


def hellinger(composition):
    return pdist(np.sqrt(composition), "euclidean") / np.sqrt(2)


def spearman_pairs(spatial, fate_rank):
    """Spearman correlation of condensed distance vectors; ``fate_rank`` is pre-ranked."""
    a = rankdata(spatial)
    a = a - a.mean()
    b = fate_rank - fate_rank.mean()
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def sorting_test(start, end, composition, rng, draws=SORT_DRAWS):
    """Change in space-fate correlation over a layer, against displacement-preserving nulls."""
    fate_rank = rankdata(hellinger(composition))
    r_start = spearman_pairs(pdist(start), fate_rank)
    r_end = spearman_pairs(pdist(end), fate_rank)
    move = end - start
    rotated, permuted = np.empty(draws), np.empty(draws)
    for d in range(draws):
        spin = Rotation.random(len(move), random_state=rng).apply(move)
        rotated[d] = spearman_pairs(pdist(start + spin), fate_rank) - r_start
        permuted[d] = spearman_pairs(pdist(start + move[rng.permutation(len(move))]), fate_rank) - r_start
    delta = r_end - r_start
    return dict(cells=len(start), r_start=r_start, r_end=r_end, delta=delta,
                rotation_mean=float(rotated.mean()), rotation_sd=float(rotated.std()),
                rotation_z=float((delta - rotated.mean()) / rotated.std()),
                rotation_share_ge=float(np.mean(rotated >= delta)),
                permutation_mean=float(permuted.mean()), permutation_sd=float(permuted.std()),
                permutation_z=float((delta - permuted.mean()) / permuted.std()),
                permutation_share_ge=float(np.mean(permuted >= delta)),
                median_move_um=float(np.median(np.linalg.norm(move, axis=1))))


def layer_cells(parents):
    return {9 - r: children for r, children in enumerate(pa.contraction_layers(parents), 1) if 9 - r in LAYERS}


def real_sorting(ctx, seed=SORT_SEED):
    composition, classes, missing = prospective_fates(ctx.names)
    if missing.any():
        raise ValueError(f"No terminal descendants for {np.asarray(ctx.names)[missing][:5]}")
    rows = []
    for layer, cells in layer_cells(ctx.parents).items():
        for k in range(3):
            rng = np.random.default_rng([seed, layer, k])
            rows.append(dict(source=f"real_embryo{k + 1}", layer=layer,
                             **sorting_test(ctx.xyz[k][ctx.parents[cells]], ctx.xyz[k][cells], composition[cells], rng)))
    return pd.DataFrame(rows), classes


def simulated_composition(embryo, keep, field_record):
    """Type composition of each kept cell's terminal descendants, types as the types model draws them."""
    types = st.assign_types(embryo, field_record["n_founders"], field_record["split"],
                            field_record["real_types"]["proportions"])
    n_types = len(field_record["real_types"]["proportions"])
    composition = np.zeros((len(embryo.names), n_types))
    for k in embryo.terminal:
        j = k
        while j >= 0:
            composition[j, types[k]] += 1
            j = embryo.parent[j]
    composition = composition[keep]
    return composition / composition.sum(axis=1, keepdims=True)


# ── Inside-outside order: when does it form? ──

def frame_of(points):
    """Centre, principal axes and half-ranges of a configuration (the shell, from the final cells)."""
    centre = points.mean(axis=0)
    _, _, axes = np.linalg.svd(points - centre, full_matrices=False)
    projected = (points - centre) @ axes.T
    return centre, axes, (projected.max(axis=0) - projected.min(axis=0)) / 2


def normalized_radius(points, frame):
    centre, axes, half = frame
    return np.linalg.norm(((points - centre) @ axes.T) / half, axis=1)


def radial_eta2(radius, labels):
    """Share of the variance of radius ranks explained by label (the spatial run's radial information)."""
    ranks = rankdata(radius)
    ranks = ranks - ranks.mean()
    between = sum(ranks[labels == g].sum() ** 2 / (labels == g).sum() for g in np.unique(labels))
    return float(between / (ranks @ ranks))


def coarse_of(composition, classes):
    """Majority coarse class (the types model's four) and the share of interior classes (muscle, other)."""
    columns = np.zeros((len(classes), len(st.CLASSES)))
    for i, c in enumerate(classes):
        columns[i, st.CLASSES.index(st.COARSE.get(c, "other"))] = 1
    coarse = composition @ columns
    return coarse.argmax(axis=1), coarse[:, [st.CLASSES.index("muscle"), st.CLASSES.index("other")]].sum(axis=1)


def radial_test(start, end, labels, interior, frame, rng, draws=SORT_DRAWS):
    """Radial order by fate at the start and end of a layer, against displacement-preserving nulls,
    and the partial Spearman correlation of radial movement with the interior share (start radius held)."""
    r0, r1 = normalized_radius(start, frame), normalized_radius(end, frame)
    eta0, eta1 = radial_eta2(r0, labels), radial_eta2(r1, labels)
    move = end - start
    rotated, permuted = np.empty(draws), np.empty(draws)
    for d in range(draws):
        spin = Rotation.random(len(move), random_state=rng).apply(move)
        rotated[d] = radial_eta2(normalized_radius(start + spin, frame), labels) - eta0
        permuted[d] = radial_eta2(normalized_radius(start + move[rng.permutation(len(move))], frame), labels) - eta0
    delta = eta1 - eta0
    a, b, c = (rankdata(v) for v in (r1 - r0, interior, r0))
    rab, rac, rbc = (np.corrcoef(x, y)[0, 1] for x, y in ((a, b), (a, c), (b, c)))
    partial = (rab - rac * rbc) / np.sqrt((1 - rac ** 2) * (1 - rbc ** 2))
    return dict(cells=len(start), eta_start=eta0, eta_end=eta1, delta=delta,
                rotation_mean=float(rotated.mean()), rotation_sd=float(rotated.std()),
                rotation_z=float((delta - rotated.mean()) / rotated.std()),
                rotation_share_ge=float(np.mean(rotated >= delta)),
                permutation_mean=float(permuted.mean()), permutation_sd=float(permuted.std()),
                permutation_z=float((delta - permuted.mean()) / permuted.std()),
                permutation_share_ge=float(np.mean(permuted >= delta)),
                inward_partial_spearman=float(partial),
                interior_mean_radius_change=float(np.mean((r1 - r0)[interior > 0.5])) if (interior > 0.5).any() else np.nan,
                surface_mean_radius_change=float(np.mean((r1 - r0)[interior <= 0.5])) if (interior <= 0.5).any() else np.nan)


def real_radial(ctx, seed=SORT_SEED):
    composition, classes, _ = prospective_fates(ctx.names)
    labels, interior = coarse_of(composition, classes)
    edges = np.flatnonzero(ctx.parents >= 0)
    leaves = np.setdiff1d(edges, ctx.parents[edges])
    rows = []
    for k in range(3):
        frame = frame_of(ctx.xyz[k][leaves])
        for layer, cells in layer_cells(ctx.parents).items():
            rng = np.random.default_rng([seed, 7, layer, k])
            rows.append(dict(source=f"real_embryo{k + 1}", layer=layer, **radial_test(
                ctx.xyz[k][ctx.parents[cells]], ctx.xyz[k][cells], labels[cells], interior[cells], frame, rng)))
    return pd.DataFrame(rows)


# ── Real positions with per-layer state inheritance (layer chimera) ──

def forest_layer_of(parents):
    """Contraction layer (9 - round) of every non-root cell of a forest; roots get 0."""
    layer = np.zeros(len(parents), int)
    for r, children in enumerate(pa.contraction_layers(parents), 1):
        layer[children] = 9 - r
    return layer


def forest_ar1(parents, layer, noise, rho_by_layer):
    """AR(1) down a root-to-tip ordered forest, rho set by the daughter's layer (layers above 3 take
    layer 3's value); independent roots; z-scored over all cells."""
    states = np.empty_like(noise)
    for k in range(len(parents)):
        if parents[k] < 0:
            states[k] = noise[k]
        else:
            rho = rho_by_layer[max(layer[k], LAYERS[0])]
            states[k] = rho * states[parents[k]] + np.sqrt(1 - rho ** 2) * noise[k]
    return (states - states.mean(axis=0)) / states.std(axis=0)


def _chimera_layer_task(task):
    ctx_parts, rho_by_layer, seed, fronts = task
    names, parents, travel, index = ctx_parts
    noise = np.random.default_rng([SORT_SEED, 11, seed]).standard_normal((len(names), 20))
    state = cdist(*(2 * [forest_ar1(parents, forest_layer_of(parents), noise, rho_by_layer)]), metric="cosine")
    return [dict(seed=seed, **row) for row in layer_table(names, parents, travel, state, index, fronts=fronts)]


def layer_chimera(ctx, targets_S, rho_star, workers, draws=50, calibration_draws=20, steps=30):
    """Real full-tree positions (pooled travel) with AR(1) states: one rho everywhere (the terminal fit)
    and one rho per layer fitted to the real loc_S; front fraction per layer over ``draws`` noise draws."""
    index = rr.tree_index()
    parts = (ctx.names, ctx.parents, ctx.travel, index)
    layer = forest_layer_of(ctx.parents)
    noises = [np.random.default_rng([SORT_SEED, 11, 10_000 + s]).standard_normal((len(ctx.names), 20))
              for s in range(calibration_draws)]
    cells = {l: np.flatnonzero(layer == l) for l in LAYERS}

    def loc_s(rho_by_layer, l):
        values = []
        for noise in noises:
            states = forest_ar1(ctx.parents, layer, noise, rho_by_layer)
            unit = states / np.linalg.norm(states, axis=1, keepdims=True)
            c = cells[l]
            block = 1 - unit[c] @ unit[ctx.parents[c]].T
            values.append(np.trace(block) / block.mean(axis=1).sum())
        return float(np.mean(values))

    rho = {l: rho_star for l in LAYERS}
    for _ in range(2):
        for l in LAYERS:
            lo, hi = 0.0, 0.999
            for _ in range(steps):
                mid = (lo + hi) / 2
                if loc_s({**rho, l: mid}, l) > targets_S[l]:
                    lo = mid
                else:
                    hi = mid
            rho[l] = (lo + hi) / 2
    achieved = {l: loc_s(rho, l) for l in LAYERS}
    rows = []
    with ProcessPoolExecutor(workers) as pool:
        for name, values in (("chimera_terminal_rho", {l: rho_star for l in LAYERS}), ("chimera_layer_rho", rho)):
            for result in pool.map(_chimera_layer_task, [(parts, values, s, True) for s in range(draws)]):
                rows += [dict(setting=name, **row) for row in result]
    return pd.DataFrame(rows), rho, achieved


# ── Calibration ──

def _locality_task(task):
    D_depth, rho_depth, seed, settings = task
    embryo = grow_layered(D_depth, seed, settings)
    noise = se.state_noise(embryo, settings)
    states = ar1_layered(embryo, noise, rho_depth)
    f = forest(embryo, states)
    index = lm.build_lineage_tree_index(se.lineage_json(embryo))
    rows = layer_table(f["names"], f["parents"], f["travel"], f["state"], index, fronts=False)
    return {row["layer"]: (row["loc_T"], row["loc_S"]) for row in rows}, embryo


def mean_locality(results):
    return {layer: np.mean([r[0][layer] for r in results], axis=0) for layer in LAYERS}


def depth_values(by_layer, fallback):
    """Per-generation array from per-layer values (layer l -> generation l + 1)."""
    values = np.full(MAX_DEPTH + 1, fallback, float)
    for layer in LAYERS:
        values[layer + 1] = by_layer[layer]
    values[: LAYERS[0] + 1] = by_layer[LAYERS[0]]
    return values


def calibrate_travel(targets, D_star, rho, seeds, workers, settings, rounds=5, tol=0.02):
    """Fit one D per layer so the mean loc_T matches the real one; secant steps on loc_T^2 against D."""
    history = {layer: [] for layer in LAYERS}
    trial = {layer: 0.0 for layer in LAYERS}
    log = []
    with ProcessPoolExecutor(workers) as pool:
        for step in range(rounds + 2):
            if step == 1:
                trial = {layer: D_star for layer in LAYERS}
            D_depth = depth_values(trial, D_star)
            results = list(pool.map(_locality_task, [(D_depth, rho, s, settings) for s in seeds]))
            loc = mean_locality(results)
            for layer in LAYERS:
                history[layer].append((trial[layer], loc[layer][0]))
            gap = max(abs(loc[l][0] / targets[l] - 1) for l in LAYERS)
            log.append(dict(step=step, max_relative_gap=gap, **{f"D_L{l}": trial[l] for l in LAYERS},
                            **{f"locT_L{l}": loc[l][0] for l in LAYERS}))
            if step >= 1 and gap < tol:
                break
            if step >= 1:
                for layer in LAYERS:
                    (d0, l0), (d1, l1) = history[layer][-2], history[layer][-1]
                    slope = (l1 ** 2 - l0 ** 2) / (d1 - d0) if d1 != d0 else np.nan
                    if not np.isfinite(slope) or slope <= 0:
                        continue
                    trial[layer] = max(0.0, d1 + (targets[layer] ** 2 - l1 ** 2) / slope)
    return {layer: history[layer][-1][0] for layer in LAYERS}, log


def calibrate_state(targets, embryos, settings, passes=2, steps=30):
    """Fit one rho per layer (bisection) so the mean loc_S over ``embryos`` matches the real one."""
    noises = [se.state_noise(e, settings) for e in embryos]
    indices = [lm.build_lineage_tree_index(se.lineage_json(e)) for e in embryos]
    rho = {layer: 0.6 for layer in LAYERS}

    def loc_s(rho_depth, layer):
        values = []
        for embryo, noise, index in zip(embryos, noises, indices):
            f = forest(embryo, ar1_layered(embryo, noise, rho_depth))
            cells = layer_cells(f["parents"])[layer]
            bs = f["state"][np.ix_(cells, f["parents"][cells])]
            values.append(np.trace(bs) / bs.mean(axis=1).sum())
        return float(np.mean(values))

    for _ in range(passes):
        for layer in LAYERS:
            lo, hi = 0.0, 0.999
            for _ in range(steps):
                mid = (lo + hi) / 2
                if loc_s(depth_values({**rho, layer: mid}, 0.6), layer) > targets[layer]:
                    lo = mid  # too little locality: inherit more
                else:
                    hi = mid
            rho[layer] = (lo + hi) / 2
    achieved = {layer: loc_s(depth_values(rho, 0.6), layer) for layer in LAYERS}
    return rho, achieved


# ── Simulation factorial ──

def _simulate_task(task):
    seed, settings_list, settings, field_record = task
    rows, sorting = [], []
    grown = {}
    for name, D_depth, spec in settings_list:
        key = tuple(np.round(D_depth, 12))
        if key not in grown:
            grown[key] = grow_layered(D_depth, seed, settings)
        embryo = grown[key]
        if spec[0] == "ar1":
            states = ar1_layered(embryo, se.state_noise(embryo, settings), spec[1])
        else:
            states = sc.LineageTime(embryo, settings).states(*spec[1:])
        f = forest(embryo, states)
        index = lm.build_lineage_tree_index(se.lineage_json(embryo))
        for row in layer_table(f["names"], f["parents"], f["travel"], f["state"], index, raw=f["raw"], label=name):
            rows.append(dict(seed=seed, **row))
        if name in ("terminal", "travel_layers"):
            composition = simulated_composition(embryo, f["keep"], field_record)
            labels = composition.argmax(axis=1)
            interior = composition[:, [st.CLASSES.index("muscle"), st.CLASSES.index("other")]].sum(axis=1)
            frame = frame_of(embryo.position[embryo.terminal])
            for layer, cells in layer_cells(f["parents"]).items():
                rng = np.random.default_rng([SORT_SEED, seed, layer, SETTINGS_NAMES.index(name)])
                start, end = f["position"][f["parents"][cells]], f["position"][cells]
                sorting.append(dict(test="fate_distance", source=name, seed=seed, layer=layer, **sorting_test(
                    start, end, composition[cells], rng, draws=100)))
                sorting.append(dict(test="radial", source=name, seed=seed, layer=layer, **radial_test(
                    start, end, labels[cells], interior[cells], frame, rng, draws=100)))
    return rows, sorting


def summarize(sim, real):
    real_pooled = real[real.source == "real_pooled"].set_index("layer")
    out = []
    for (name, layer), g in sim.groupby(["source", "layer"]):
        rec = dict(setting=name, layer=layer, n=len(g))
        for col in ("loc_T", "loc_S", "travel_advantage", "state_advantage", "front_fraction", "d_LP",
                    "median_edge_um", "median_edge_state", "edges"):
            v = g[col].dropna()
            rec[f"{col}_p50"] = float(v.median()) if len(v) else np.nan
            rec[f"{col}_p05"] = float(v.quantile(0.05)) if len(v) else np.nan
            rec[f"{col}_p95"] = float(v.quantile(0.95)) if len(v) else np.nan
        for col in ("front_fraction", "travel_advantage"):
            target = real_pooled.loc[layer, col]
            v = g[col].dropna()
            rec[f"{col}_share_ge_real"] = float(np.mean(v >= target)) if len(v) else np.nan
        out.append(rec)
    return pd.DataFrame(out)


def run(run_id, *, n_embryos=50, calibration_embryos=20, workers=8, settings=se.Settings()):
    t0 = time.time()
    out = se.RUN_ROOT / run_id / "analysis"
    out.mkdir(parents=True, exist_ok=True)
    neutral = json.loads((NEUTRAL_RUN / "provenance.json").read_text())["calibration"]
    field_record = json.loads((FIELD_RUN / "provenance.json").read_text())
    D_star, rho_star = neutral["D_star"], neutral["rho"]["state_median"]

    real, ctx, gate = real_layers()
    real.to_csv(out / "real_layers.csv", index=False)
    pooled = real[real.source == "real_pooled"].set_index("layer")
    targets_T = {l: float(pooled.loc[l, "loc_T"]) for l in LAYERS}
    targets_S = {l: float(pooled.loc[l, "loc_S"]) for l in LAYERS}
    print(f"gate {gate:.1e}; targets loc_T {targets_T}; loc_S {targets_S}", flush=True)

    sorting_real, classes = real_sorting(ctx)
    sorting_real.to_csv(out / "sorting_real.csv", index=False)
    radial = real_radial(ctx)
    radial.to_csv(out / "radial_real.csv", index=False)
    print(radial[["source", "layer", "eta_start", "eta_end", "delta", "rotation_z", "inward_partial_spearman"]].round(3).to_string(), flush=True)
    print(sorting_real[["source", "layer", "delta", "rotation_z", "permutation_z"]].round(3).to_string(), flush=True)

    seeds = [se.CALIBRATION_OFFSET + k for k in range(calibration_embryos)]
    D_layers, travel_log = calibrate_travel(targets_T, D_star, rho_star, seeds, workers, settings)
    pd.DataFrame(travel_log).to_csv(out / "calibration_travel.csv", index=False)
    print("D per layer", D_layers, flush=True)
    with ProcessPoolExecutor(workers) as pool:
        embryos = [r[1] for r in pool.map(_locality_task, [(D_star, rho_star, s, settings) for s in seeds])]
    rho_layers, achieved = calibrate_state(targets_S, embryos, settings)
    print("rho per layer", rho_layers, achieved, flush=True)

    D_depth, rho_depth = depth_values(D_layers, D_star), depth_values(rho_layers, rho_star)
    lineage_time = json.loads((COHORT_RUN / "provenance.json").read_text())["lineage_time"]
    lt = ("lt", lineage_time["rho_L"], lineage_time["ell"])
    settings_list = [("terminal", per_depth(D_star), ("ar1", per_depth(rho_star))),
                     ("travel_layers", D_depth, ("ar1", per_depth(rho_star))),
                     ("state_layers", per_depth(D_star), ("ar1", rho_depth)),
                     ("both_layers", D_depth, ("ar1", rho_depth)),
                     ("lineage_time", per_depth(D_star), lt),
                     ("lineage_time_travel_layers", D_depth, lt)]
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(_simulate_task, [(s, settings_list, settings, field_record) for s in range(n_embryos)]))
    sim = pd.DataFrame([row for rows, _ in results for row in rows])
    sorting_sim = pd.DataFrame([row for _, rows in results for row in rows])
    sim.to_csv(out / "simulated_layers.csv", index=False)
    sorting_sim.to_csv(out / "sorting_simulated.csv", index=False)
    summary = summarize(sim, real)
    summary.to_csv(out / "summary.csv", index=False)
    chimera, chimera_rho, chimera_achieved = layer_chimera(ctx, targets_S, rho_star, workers)
    chimera.to_csv(out / "chimera_layers.csv", index=False)

    provenance = dict(
        version=VERSION, run_id=run_id, gate_max_abs_difference=gate, D_star=D_star, rho_star=rho_star,
        lineage_time=dict(rho_L=lineage_time["rho_L"], ell=lineage_time["ell"]),
        targets=dict(loc_T=targets_T, loc_S=targets_S),
        calibration=dict(D_layers=D_layers, rho_layers=rho_layers, loc_S_achieved=achieved,
                         D_depth=D_depth.tolist(), rho_depth=rho_depth.tolist(), embryos=calibration_embryos,
                         seeds=seeds),
        layer_chimera=dict(rho_layers=chimera_rho, loc_S_achieved=chimera_achieved, draws=50, calibration_draws=20),
        fate_classes=classes, sorting=dict(draws_real=SORT_DRAWS, draws_simulated=100, seed=SORT_SEED),
        settings=asdict(settings), n_embryos=n_embryos, alphas=len(ALPHAS), seconds=time.time() - t0,
        sources={p: se.file_hash(se.ROOT / p) for p in SOURCES},
        files=sorted(p.name for p in out.iterdir()))
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2, default=float))
    return real, sim, summary, sorting_real, sorting_sim


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--embryos", type=int, default=50)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    run(args.run_id, n_embryos=args.embryos, workers=args.workers)


if __name__ == "__main__":
    main()
