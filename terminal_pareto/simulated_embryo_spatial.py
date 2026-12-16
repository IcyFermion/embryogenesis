"""Spatial structure of fates: the real embryo against the simulated embryos.

Question (biologists, via the author, 2026-12-15): the models connect cell state to cell
fate somehow, but how? And do the simulated fates have a spatial structure like the real
embryo's? This module compares the fate map of the real embryo with the simulated fate
maps on alignment-free statistics, and measures how well fate can be read off state.

Fates.
* Real: the leaves of the full tracked tree at the cutoff (``full_tree_pareto.
  pooled_analysis.build_context``; 491 cells in each of three embryos). 275 are terminal
  and have a fate class (``fate_classes``); the other 216 still divide, so each gets a
  prospective fate: the majority coarse class of its terminal descendants in
  ``data/cell_lineage.json`` (ties go to the earlier class). The four coarse classes are the
  types model's (``simulated_embryo_types.CLASSES``).
* Simulated, labelled: the types model's founder-clone labels on the standard growth
  (shared by "types" and "types + field") and the exit model's labels on the early-exit
  growth (shared by "early exit" and "early exit + switch"; deaths are "other"). Labels are
  drawn on the founder clones and do not depend on position or state.
* Simulated and real, read off state: k-means (k = 4, fixed seed) on unit terminal state
  vectors, for every model and for the real leaves' 20 measured proteins, so that the rule
  state -> cluster -> space is the same everywhere. Inheritance only and lineage-time have
  no fates at all; for them these clusters are the only "fates".

Statistics per embryo and label set (alignment-free).
1. Grid information: positions centred and rotated to principal axes, each axis scaled
   by its half-range (both the real ellipsoid and the simulated sphere fill [-1, 1]); cubic
   grids of 2 to 6 bins per axis; the mutual information between voxel and label minus its
   mean under label permutation, divided by the label entropy.
2. Radial structure: normalized radius (ellipsoidal for the real embryo); fraction of each
   label in the inner, middle and outer third of cells; the radial information, the share
   of the variance of radius ranks explained by label minus its permutation mean; each
   label's mean radius percentile.
3. Same-label neighbour enrichment: the share of each cell's k nearest neighbours (k = 1 to
   20, in micrometres) that share its label, over the exact expectation under permutation.
4. Fragmentation: connected components of each label on the symmetric 5-nearest-neighbour
   graph, summed over labels, per cell; over the same under label permutation (1 = salt and
   pepper, low = few contiguous territories).
Two scales: "full" (real 491 leaves; simulated all terminal cells) and "cohort" (real 275
terminal cells with their own fates; simulated the 275-cell subsample the runs use).

State-fate link: 5-fold kNN accuracy (k = 5, cosine) of the labels from terminal states,
against the same with permuted labels; the type R^2 of ``simulated_embryo_types``; the
adjusted Rand index between state clusters and labels.

Simulations: the runs' fitted settings (``positional_field_20261208``,
``cohort_check_20261208``, ``exit_switch_20261209``), seeds 0-49. A gate first reproduces
the saved per-embryo edge costs, type neighbour concordance and type composition.

Like the other simulations, these change the outcome: they calibrate what the statistics
show; they are not nulls.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_spatial --run-id NAME
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import json
import os
from pathlib import Path
import time
import warnings

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from sklearn.model_selection import StratifiedKFold
from sklearn.neighbors import KNeighborsClassifier

import fate_classes as fc
from full_tree_pareto import pooled_analysis as pa
from terminal_pareto import data_loader as dl
from terminal_pareto import feature_sensitivity as fs
from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_exit as sx
from terminal_pareto import simulated_embryo_field as sf
from terminal_pareto import simulated_embryo_types as st

VERSION = "simulated-embryo-spatial-v1"
ROOT = se.ROOT
FIELD_RUN = se.RUN_ROOT / "positional_field_20261208" / "analysis"
COHORT_RUN = se.RUN_ROOT / "cohort_check_20261208" / "analysis"
EXIT_RUN = se.RUN_ROOT / "exit_switch_20261209" / "analysis"
CLASSES = st.CLASSES
GRID_BINS = (2, 3, 4, 5, 6)
KNN_MAX = 20
FRAGMENT_K = 5
N_PERM = 200
K_CLUSTERS = 4
CV_FOLDS = 5
CV_NEIGHBOURS = 5
CV_PERM = 10
SEED_OFFSET = 15  # permutation streams: SeedSequence([SEED_BASE, seed, SEED_OFFSET])
STANDARD = ("neutral/none", "lineage-time", "typed/none", "neutral/fitted", "typed/fitted")
EXIT_MODELS = ("exit", "exit+switch")
MODELS = ("neutral/none", "lineage-time", "typed/none", "exit", "exit+switch", "neutral/fitted", "typed/fitted")
DISPLAY = {"neutral/none": "Inheritance only", "lineage-time": "Lineage-time", "typed/none": "Types",
           "exit": "Early exit", "exit+switch": "Early exit + switch", "neutral/fitted": "Inheritance + field",
           "typed/fitted": "Types + field"}
GROWTH = {m: "standard" for m in STANDARD} | {m: "exit" for m in EXIT_MODELS}
LABELLED = {"standard": "types labels (types, types + field)", "exit": "exit labels (early exit, + switch)"}
LINK = {
    "real": "Fates are anatomical cell types (WormBase), merged into four classes; states are 20 measured "
            "transcription-factor levels. Fate and state are both measured, independently.",
    "neutral/none": "No fates. A daughter's state is her mother's times rho plus fresh noise (AR(1)); "
                    "position plays no part. Any fate must be read off the state afterwards.",
    "lineage-time": "No fates. States are correlated by lineage distance and by the gap between the two "
                    "cells' times (a Gaussian process); position plays no part.",
    "typed/none": "Four fate labels are drawn at random (real proportions) on the five founder clones and "
                  "inherited; a third of sister pairs split at the last division. Every cell's state is its "
                  "inherited part plus its label's signature (weight fitted to the real type R^2). The label "
                  "pushes the state; it is not read from state or position.",
    "exit": "As types, on a growth where epithelial clones stop dividing a generation early and deaths split "
            "off at the last divisions (labelled other).",
    "exit+switch": "As early exit, plus a fate switch: deaths' and epithelial cells' states move away from "
                   "the mother's after birth.",
    "neutral/fitted": "No fates. State mixes inheritance with a smooth positional field read at each cell's "
                      "position (wavelength fitted to the real edge coupling).",
    "typed/fitted": "Types plus the positional field: the clonal label's signature, inheritance and the field.",
}
SOURCES = sx.SOURCES + ("terminal_pareto/simulated_embryo_spatial.py", "full_tree_pareto/pooled_analysis.py",
                        "data/protein/aggregated_all/s3_zscore.csv",
                        "expression_embedding/results/elegans_protein_linear_baseline/top20_protein_names.csv",
                        "data/2023-06-29_entropy_cell_key_V2.csv")


# ── Coordinates and statistics ──

def normalize(xyz):
    """Rotate to principal axes, centre each axis at its mid-range and scale it by its half-range."""
    xyz = np.asarray(xyz, float)
    centred = xyz - xyz.mean(axis=0)
    _, _, vt = np.linalg.svd(centred, full_matrices=False)
    rotated = centred @ vt.T
    low, high = rotated.min(axis=0), rotated.max(axis=0)
    return (rotated - (low + high) / 2) / ((high - low) / 2)


def entropy(labels):
    p = np.bincount(labels) / len(labels)
    p = p[p > 0]
    return float(-(p * np.log2(p)).sum())


def mutual_information(groups, labels):
    """Plug-in mutual information (bits) between two integer labellings."""
    _, g = np.unique(groups, return_inverse=True)
    joint = np.bincount(g * (labels.max() + 1) + labels, minlength=(g.max() + 1) * (labels.max() + 1))
    joint = joint.reshape(g.max() + 1, labels.max() + 1) / len(labels)
    pg, pl = joint.sum(axis=1, keepdims=True), joint.sum(axis=0, keepdims=True)
    mask = joint > 0
    return float((joint[mask] * np.log2(joint[mask] / (pg @ pl)[mask])).sum())


def voxels(coords, bins):
    index = np.clip(((coords + 1) / 2 * bins).astype(int), 0, bins - 1)
    return (index[:, 0] * bins + index[:, 1]) * bins + index[:, 2]


def grid_information(coords, labels, perms):
    h = entropy(labels)
    out = {}
    for b in GRID_BINS:
        v = voxels(coords, b)
        observed = mutual_information(v, labels)
        expected = np.mean([mutual_information(v, labels[p]) for p in perms])
        out[f"grid_info_{b}"] = (observed - expected) / h if h > 0 else np.nan
    out["grid_info_mean"] = float(np.mean([out[f"grid_info_{b}"] for b in GRID_BINS]))
    return out


def eta2(values, labels):
    total = ((values - values.mean()) ** 2).sum()
    between = sum((labels == k).sum() * (values[labels == k].mean() - values.mean()) ** 2 for k in np.unique(labels))
    return float(between / total)


def radial(coords, labels, perms, n_classes):
    radius = np.linalg.norm(coords, axis=1)
    ranks = (rankdata(radius) - 0.5) / len(radius)
    third = np.minimum((ranks * 3).astype(int), 2)
    out = {"radial_info": eta2(ranks, labels) - np.mean([eta2(ranks, labels[p]) for p in perms])}
    for k in range(n_classes):
        here = labels == k
        out[f"radius_pct_{k}"] = float(ranks[here].mean()) if here.any() else np.nan
        for t, name in enumerate(("inner", "middle", "outer")):
            out[f"share_{name}_{k}"] = float(np.mean(labels[third == t] == k))
    return out


def neighbour_enrichment(xyz, labels):
    _, index = cKDTree(xyz).query(xyz, KNN_MAX + 1)
    same = labels[index[:, 1:]] == labels[:, None]
    observed = np.cumsum(same.mean(axis=0)) / np.arange(1, KNN_MAX + 1)
    counts = np.bincount(labels)
    expected = float((counts * (counts - 1)).sum() / (len(labels) * (len(labels) - 1)))
    return {f"nn_enrich_{k}": float(observed[k - 1] / expected) for k in range(1, KNN_MAX + 1)}


def knn_graph(xyz, k=FRAGMENT_K):
    _, index = cKDTree(xyz).query(xyz, k + 1)
    rows = np.repeat(np.arange(len(xyz)), k)
    graph = coo_matrix((np.ones(len(rows)), (rows, index[:, 1:].ravel())), shape=(len(xyz), len(xyz))).tocsr()
    return (graph + graph.T).tocsr()


def components(graph, labels):
    total = 0
    for k in np.unique(labels):
        cells = np.flatnonzero(labels == k)
        total += connected_components(graph[cells][:, cells], directed=False)[0]
    return total / len(labels)


def fragmentation(xyz, labels, perms):
    graph = knn_graph(xyz)
    observed = components(graph, labels)
    expected = np.mean([components(graph, labels[p]) for p in perms])
    return {"components_per_cell": observed, "fragmentation": observed / expected}


def spatial_stats(xyz, labels, rng, n_classes=len(CLASSES)):
    labels = np.asarray(labels)
    perms = [rng.permutation(len(labels)) for _ in range(N_PERM)]
    coords = normalize(xyz)
    return dict(n=len(labels), entropy=entropy(labels), **grid_information(coords, labels, perms),
                **radial(coords, labels, perms, n_classes), **neighbour_enrichment(np.asarray(xyz, float), labels),
                **fragmentation(np.asarray(xyz, float), labels, perms),
                **{f"composition_{k}": float(np.mean(labels == k)) for k in range(n_classes)})


def state_clusters(states):
    """k-means on unit state vectors; clusters numbered by decreasing size (ties by first cell)."""
    unit = states / np.linalg.norm(states, axis=1, keepdims=True)
    raw = KMeans(K_CLUSTERS, n_init=10, random_state=0).fit_predict(unit)
    order = sorted(range(K_CLUSTERS), key=lambda c: (-(raw == c).sum(), np.flatnonzero(raw == c)[0]))
    relabel = np.empty(K_CLUSTERS, int)
    relabel[order] = np.arange(K_CLUSTERS)
    return relabel[raw]


def knn_accuracy(states, labels, seed=0):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        folds = StratifiedKFold(CV_FOLDS, shuffle=True, random_state=seed)
        hits = 0
        for train, test in folds.split(states, labels):
            model = KNeighborsClassifier(CV_NEIGHBOURS, metric="cosine").fit(states[train], labels[train])
            hits += (model.predict(states[test]) == labels[test]).sum()
    return hits / len(labels)


def state_fate_link(states, labels, clusters, rng):
    labels = np.asarray(labels)
    chance = np.mean([knn_accuracy(states, labels[rng.permutation(len(labels))]) for _ in range(CV_PERM)])
    return dict(knn_accuracy=knn_accuracy(states, labels), knn_chance=float(chance), type_r2=st.type_r2(states, labels),
                cluster_ari=float(adjusted_rand_score(labels, clusters)))


# ── The real embryo ──

def lineage_terminals():
    """Terminal cells of ``data/cell_lineage.json`` and, per cell, its terminal descendants."""
    lineage = dl.load_json(str(ROOT / "data/cell_lineage.json"))
    terminals, below = [], {}

    def visit(node):
        name = dl.map_names(node["did"])
        children = node.get("children", [])
        found = [name] if not children else [t for child in children for t in visit(child)]
        if not children:
            terminals.append(name)
        below[name] = found
        return found
    visit(lineage)
    return terminals, below


def prospective_fates(cells):
    """Coarse class index (majority of terminal descendants, ties to the earlier class), purity, composition."""
    _, below = lineage_terminals()
    descendants = sorted({t for c in cells for t in below[c]})
    fine = fc.terminal_fate_classes(descendants)
    coarse = {t: CLASSES.index(st.COARSE.get(fine[t], "other")) for t in descendants}
    labels, purity, composition = [], [], []
    for c in cells:
        counts = np.bincount([coarse[t] for t in below[c]], minlength=len(CLASSES))
        labels.append(int(np.argmax(counts)))  # argmax keeps the first of tied classes
        purity.append(counts.max() / counts.sum())
        composition.append(counts)
    return np.asarray(labels), np.asarray(purity), np.asarray(composition)


def real_embryos():
    """Leaves, their prospective fates and the 275 terminal ones, positions per embryo, protein states."""
    ctx = pa.build_context()
    names = np.asarray(ctx.names)
    counts = np.bincount(ctx.parents[ctx.parents >= 0], minlength=len(names))
    leaves = np.flatnonzero(counts == 0)
    terminals, _ = lineage_terminals()
    terminal = np.isin(names[leaves], terminals)
    cohort, _ = fs.load_primary(lm.build_lineage_tree_index(dl.load_json(str(ROOT / "data/cell_lineage.json"))))
    cohort_children = {c for c, _ in cohort.terms}
    if set(names[leaves][terminal]) != cohort_children:
        raise ValueError("The terminal leaves of the full tree are not the 275-cell cohort")
    labels, purity, composition = prospective_fates(list(names[leaves]))
    return dict(names=names[leaves], terminal=terminal, labels=labels, purity=purity, composition=composition,
                xyz=ctx.xyz[:, leaves], states=np.asarray(ctx.expression)[leaves])


def real_rows(real):
    rows, link = [], []
    for scale, keep in (("full", np.ones(len(real["labels"]), bool)), ("cohort", real["terminal"])):
        states, labels = real["states"][keep], real["labels"][keep]
        clusters = state_clusters(states)
        rng = np.random.default_rng(np.random.SeedSequence([se.SEED_BASE, 999, SEED_OFFSET]))
        link.append(dict(source="real", scale=scale, **state_fate_link(states, labels, clusters, rng)))
        for k in range(real["xyz"].shape[0]):
            xyz = real["xyz"][k][keep]
            for label_set, values in (("fate", labels), ("state", clusters)):
                rng = np.random.default_rng(np.random.SeedSequence([se.SEED_BASE, 1000 + k, SEED_OFFSET]))
                rows.append(dict(source="real", embryo=k + 1, scale=scale, labels=label_set,
                                 **spatial_stats(xyz, values, rng)))
    return pd.DataFrame(rows), pd.DataFrame(link)


# ── The simulations ──

def records():
    return (json.loads((FIELD_RUN / "provenance.json").read_text()),
            json.loads((COHORT_RUN / "provenance.json").read_text())["lineage_time"],
            json.loads((EXIT_RUN / "provenance.json").read_text())["calibration"])


def grow_models(seed, settings=se.Settings()):
    """Both growths, their labels, the 275-cell subsample and every model's states (the runs' fitted settings)."""
    f, h, e = records()
    n_real = f["real_types"]["n"]
    embryo = se.grow(f["D_star"], seed, settings)
    types = st.assign_types(embryo, f["n_founders"], f["split"], f["real_types"]["proportions"])
    prepared = sf.FieldPrepared(embryo, types, settings, n_real)
    states = {}
    for key, cfg in f["states"].items():
        rho_p = st.PROGENITOR_LEVELS[sf.BASES[key.split("/")[0]][0]]
        rho_p = cfg["rho_t"] if rho_p is None else rho_p
        states[key] = prepared.states(rho_p, cfg["rho_t"], cfg["w"], cfg["a"], cfg["wavelength"])
    states["lineage-time"] = sc.LineageTime(embryo, settings).states(h["rho_L"], h["ell"])
    grown, exits = sx.grow_exit(e["D"], seed, n_founders=f["n_founders"], proportions=e["proportions"],
                                p_death=e["p_death"], t_stop=e["t_stop"], settings=settings)
    exit_labels = sx.exit_types(grown, exits, f["n_founders"], f["split"], e["proportions"])
    exit_prepared = sx.ExitPrepared(grown, exits, exit_labels, settings)
    for key in EXIT_MODELS:
        cfg = e["states"][key]
        states[key] = exit_prepared.states(**{k: cfg[k] for k in ("rho_p", "rho_t", "w", "rho_d", "tau")})
    growth = {"standard": (embryo, types, prepared.subsample),
              "exit": (grown, exit_labels, st.type_streams(seed)[2].choice(len(grown.terminal), n_real, replace=False))}
    return growth, states


def edge_cost(embryo, states):
    x, y = states[embryo.parent[embryo.terminal]], states[embryo.terminal]
    return float(np.median(1 - (x * y).sum(axis=1) / np.linalg.norm(x, axis=1) / np.linalg.norm(y, axis=1)))


def _simulate_embryo(seed, settings=se.Settings()):
    growth, states = grow_models(seed, settings)
    rows, link, gate = [], [], dict(seed=seed)
    for name, (embryo, types, subsample) in growth.items():
        labels = types[embryo.terminal]
        xyz = embryo.position[embryo.terminal]
        gate[f"neighbours_{name}"] = st.neighbour_concordance(labels[subsample], xyz[subsample])
        for k, c in enumerate(CLASSES):
            gate[f"composition_{name}_{c}"] = float(np.mean(labels == k))
        for scale, keep in (("full", np.arange(len(labels))), ("cohort", subsample)):
            rng = np.random.default_rng(np.random.SeedSequence([se.SEED_BASE, seed, SEED_OFFSET, len(rows)]))
            rows.append(dict(source=LABELLED[name], growth=name, seed=seed, scale=scale, labels="fate",
                             **spatial_stats(xyz[keep], labels[keep], rng)))
    for model in MODELS:
        embryo, types, subsample = growth[GROWTH[model]]
        gate[f"edge_cost_{model}"] = edge_cost(embryo, states[model])
        terminal_states = states[model][embryo.terminal]
        labels = types[embryo.terminal]
        xyz = embryo.position[embryo.terminal]
        for scale, keep in (("full", np.arange(len(labels))), ("cohort", subsample)):
            clusters = state_clusters(terminal_states[keep])
            rng = np.random.default_rng(np.random.SeedSequence([se.SEED_BASE, seed, SEED_OFFSET, len(rows)]))
            rows.append(dict(source=model, growth=GROWTH[model], seed=seed, scale=scale, labels="state",
                             **spatial_stats(xyz[keep], clusters, rng)))
            link.append(dict(source=model, seed=seed, scale=scale,
                             **state_fate_link(terminal_states[keep], labels[keep], clusters, rng)))
    return rows, link, gate


def gate_runs(gates):
    """Labels, subsample and states must reproduce the saved field, cohort and exit runs."""
    field = pd.read_csv(FIELD_RUN / "simulated_readouts.csv")
    cohort = pd.read_csv(COHORT_RUN / "simulated_cohort.csv")
    exits = pd.read_csv(EXIT_RUN / "simulated_readouts.csv")
    gates = gates.set_index("seed")
    differences = {}
    first = field[(field.base == "neutral") & (field.field == "none")].set_index("seed")
    seeds = gates.index.intersection(first.index)
    differences["neighbours"] = float((gates.loc[seeds, "neighbours_standard"] - first.loc[seeds, "neighbours"]).abs().max())
    for c in CLASSES:
        counts = first.loc[seeds, f"n_{c}"] / first.loc[seeds, "n"]
        differences[f"composition_{c}"] = float((gates.loc[seeds, f"composition_standard_{c}"] - counts).abs().max())
    for model in STANDARD:
        saved = cohort[cohort.source == model].set_index("seed")
        differences[f"edge_cost_{model}"] = float((gates.loc[seeds, f"edge_cost_{model}"] - saved.loc[seeds, "edge_cost"]).abs().max())
    for model in EXIT_MODELS:
        saved = exits[exits.source == model].set_index("seed")
        differences[f"edge_cost_{model}"] = float((gates.loc[seeds, f"edge_cost_{model}"] - saved.loc[seeds, "edge_cost"]).abs().max())
        for c in CLASSES:
            differences[f"composition_exit_{c}"] = float(
                (gates.loc[seeds, f"composition_exit_{c}"] - saved.loc[seeds, f"composition_{c}"]).abs().max())
    return dict(embryos=int(len(seeds)), max_abs_difference=max(differences.values()), differences=differences)


# ── Summaries and page data ──

STATISTICS = (("grid_info_mean", "grid information (mean over 2-6 bins)"), ("radial_info", "radial information"),
              ("nn_enrich_5", "same-label share of 5 nearest neighbours / chance"),
              ("fragmentation", "components per cell / chance"))


def summarize(sims, real):
    rows = []
    numeric = [c for c in sims.columns if c not in ("source", "growth", "seed", "scale", "labels")]
    for (source, scale, label_set), group in sims.groupby(["source", "scale", "labels"], sort=False):
        row = dict(source=source, scale=scale, labels=label_set, n_embryos=len(group))
        for c in numeric:
            values = group[c].dropna()
            if len(values):
                row[f"{c}_p5"], row[f"{c}_p50"], row[f"{c}_p95"] = np.percentile(values, [5, 50, 95])
        rows.append(row)
    for (scale, label_set), group in real.groupby(["scale", "labels"], sort=False):
        row = dict(source="real", scale=scale, labels=label_set, n_embryos=len(group))
        for c in numeric:
            if c in group:
                row[f"{c}_p5"], row[f"{c}_p50"], row[f"{c}_p95"] = group[c].min(), group[c].median(), group[c].max()
        rows.append(row)
    return pd.DataFrame(rows)


def maps(xyz, labels, bins=(6, 4)):
    """Counts per label on a coarse grid of the first two principal axes (summed over the third)."""
    coords = normalize(xyz)
    ix = np.clip(((coords[:, 0] + 1) / 2 * bins[0]).astype(int), 0, bins[0] - 1)
    iy = np.clip(((coords[:, 1] + 1) / 2 * bins[1]).astype(int), 0, bins[1] - 1)
    grid = np.zeros((bins[1], bins[0], len(CLASSES)), int)
    np.add.at(grid, (iy, ix, labels), 1)
    return grid.tolist()


def orient_real(xyz, names):
    """Principal-axis coordinates with AB descendants on the negative first axis (anterior left)."""
    coords = normalize(xyz)
    ab = np.asarray([n.startswith("AB") for n in names])
    if coords[ab, 0].mean() > 0:
        coords[:, 0] *= -1
        coords[:, 2] *= -1  # keep a proper rotation
    return coords


def page_summary(summary, link_summary, real, sims_example, gate, real_link):
    def entry(source, scale, label_set):
        row = summary[(summary.source == source) & (summary.scale == scale) & (summary.labels == label_set)]
        if row.empty:
            return None
        row = row.iloc[0]
        return {name: dict(p5=row.get(f"{name}_p5"), p50=row.get(f"{name}_p50"), p95=row.get(f"{name}_p95"))
                for name in [s for s, _ in STATISTICS] + [f"nn_enrich_{k}" for k in range(1, KNN_MAX + 1)]
                + [f"grid_info_{b}" for b in GRID_BINS] + [f"radius_pct_{k}" for k in range(len(CLASSES))]
                + [f"composition_{k}" for k in range(len(CLASSES))]}

    stats = {}
    for scale in ("full", "cohort"):
        stats[scale] = dict(real_fate=entry("real", scale, "fate"), real_state=entry("real", scale, "state"),
                            labelled={g: entry(LABELLED[g], scale, "fate") for g in LABELLED},
                            state={m: entry(m, scale, "state") for m in MODELS})
    real_coords = orient_real(real["xyz"][0], real["names"])
    clusters = state_clusters(real["states"])
    examples = dict(real=dict(xyz=np.round(real_coords, 3).tolist(), fate=real["labels"].tolist(),
                              state=clusters.tolist(), terminal=real["terminal"].astype(int).tolist(),
                              map_fate=maps(real["xyz"][0], real["labels"]), map_state=maps(real["xyz"][0], clusters)))
    examples.update(sims_example)
    return dict(version=VERSION, classes=list(CLASSES), statistics=dict(STATISTICS), models=list(MODELS),
                display=DISPLAY, link_text=LINK, labelled=LABELLED, grid_bins=list(GRID_BINS), n_perm=N_PERM,
                stats=stats, link=link_summary, real_link=real_link, gate=gate, examples=examples)


def example_embryo(seed=0, settings=se.Settings()):
    growth, states = grow_models(seed, settings)
    out = {}
    for name, (embryo, types, _) in growth.items():
        xyz = embryo.position[embryo.terminal]
        labels = types[embryo.terminal]
        clusters = {m: state_clusters(states[m][embryo.terminal]).tolist() for m in MODELS if GROWTH[m] == name}
        out[name] = dict(seed=seed, xyz=np.round(normalize(xyz), 3).tolist(), fate=labels.tolist(), state=clusters,
                         map_fate=maps(xyz, labels), map_state={m: maps(xyz, np.asarray(c)) for m, c in clusters.items()})
    return out


def link_summaries(link):
    out = {}
    for (source, scale), group in link.groupby(["source", "scale"], sort=False):
        out.setdefault(scale, {})[source] = {
            c: dict(p5=float(np.percentile(group[c], 5)), p50=float(np.median(group[c])), p95=float(np.percentile(group[c], 95)))
            for c in ("knn_accuracy", "knn_chance", "type_r2", "cluster_ari")}
    return out


def run(run_id, *, n_embryos=50, workers=None, settings=se.Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = se.RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    out.mkdir(parents=True, exist_ok=True)
    workers = workers or min(8, max(1, (os.cpu_count() or 2) - 2))
    started = time.time()
    real = real_embryos()
    real_spatial, real_link = real_rows(real)
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(_simulate_embryo, range(n_embryos)))
    sims = pd.DataFrame([r for rows, _, _ in results for r in rows])
    link = pd.DataFrame([r for _, rows, _ in results for r in rows])
    gates = pd.DataFrame([g for _, _, g in results])
    check = gate_runs(gates)
    if check["max_abs_difference"] > 1e-9:
        raise ValueError(f"Simulations do not reproduce the saved runs: {check}")
    real_spatial.to_csv(out / "real_spatial.csv", index=False)
    real_link.to_csv(out / "real_state_fate.csv", index=False)
    sims.to_csv(out / "simulated_spatial.csv", index=False)
    link.to_csv(out / "simulated_state_fate.csv", index=False)
    real_cells = pd.DataFrame(dict(cell=real["names"], terminal=real["terminal"],
                                   fate=[CLASSES[k] for k in real["labels"]], purity=real["purity"],
                                   **{f"descendants_{c}": real["composition"][:, k] for k, c in enumerate(CLASSES)}))
    real_cells.to_csv(out / "real_leaves.csv", index=False)
    summary = summarize(sims, real_spatial)
    summary.to_csv(out / "summary.csv", index=False)
    link_summary = link_summaries(link)
    page = page_summary(summary, link_summary, real, example_embryo(0, settings), check,
                        real_link.to_dict(orient="records"))
    (out / "page_summary.json").write_text(json.dumps(page, default=float) + "\n")
    f, h, e = records()
    record = dict(version=VERSION, run_id=run_id, field_run=FIELD_RUN.parent.name, cohort_run=COHORT_RUN.parent.name,
                  exit_run=EXIT_RUN.parent.name, gate=check, n_embryos=n_embryos, seed_base=se.SEED_BASE,
                  real=dict(leaves=int(len(real["labels"])), terminal=int(real["terminal"].sum()),
                            fates=dict(Counter(CLASSES[k] for k in real["labels"])),
                            share_pure=float(np.mean(real["purity"] == 1))),
                  statistics=dict(grid_bins=list(GRID_BINS), knn_max=KNN_MAX, fragment_k=FRAGMENT_K, n_perm=N_PERM,
                                  k_clusters=K_CLUSTERS, cv_folds=CV_FOLDS, cv_neighbours=CV_NEIGHBOURS,
                                  cv_perm=CV_PERM),
                  settings=asdict(settings), seconds=round(time.time() - started, 1),
                  sources={name: se.file_hash(ROOT / name) for name in dict.fromkeys(SOURCES)},
                  files={p.name: se.file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")
    return out, record, summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--embryos", type=int, default=50)
    parser.add_argument("--workers", type=int, default=None)
    args = parser.parse_args(argv)
    out, record, summary = run(args.run_id, n_embryos=args.embryos, workers=args.workers)
    cols = ["source", "scale", "labels"] + [f"{s}_p50" for s, _ in STATISTICS]
    print(summary[cols].to_string(index=False))
    print(json.dumps(dict(out=str(out), gate=record["gate"]["max_abs_difference"], seconds=record["seconds"]), indent=2))


if __name__ == "__main__":
    main()
