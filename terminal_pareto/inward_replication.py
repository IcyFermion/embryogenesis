"""Replication of the inward movement of interior fates in 28 independent C. elegans embryos.

The layers run (``simulated_embryo_layers``) found, in a test designed after seeing the three tracked
embryos (post hoc), that during layers 6 and 7 the inside-outside order of prospective fate grows by
more than random reorientation of the same movements, and that cells with interior prospective fates
move inward. This module repeats that test, unchanged, on 28 wild-type embryos tracked independently
(``data/more_embryo_du_lab``, about 370 cells each), under criteria written before any computation
(``CRITERIA`` below, also stored in the provenance):

- layer membership by cell name from Figure 6's contraction layers of the shared forest; start = the
  mother's last tracked position, end = the cell's last tracked position; prospective coarse fate and
  interior share as in the layers run; ``radial_test`` with 500 random rotations and permutations;
- a layer cell is used in an embryo only if it, its mother and both daughters are tracked there; the
  frame is the centre, principal axes and half-ranges of the cells present at the last time point;
  a layer is tested in an embryo only if at least 70% of its cells are usable;
- per-embryo pass at layers 6 and 7: rotation z above the simulated 95th percentile and the inward
  partial Spearman below the simulated 5th percentile (layers run); confirmed if at least 90% of the
  embryos tested pass both at layer 6 and at layer 7, not confirmed if fewer than 50% pass at either.
  The embryos end at about 370 cells, so only about half of layer 7 divides within the tracking: by the
  70% rule layer 7 is not testable, and the verdict is given per layer (an amendment made after a
  coverage check, before any test statistic was computed).

Positions follow ``pareto_core_du.ipynb``: X, Y and 4.5 Z, times 0.1625 um; 3 and 6 for the z factor
are a sensitivity check outside the verdict. A gate first reproduces the layers run's saved radial
rows for the three original embryos. Run from the repository root (dev env)::

    python -m terminal_pareto.inward_replication --run-id NAME [--workers 8]
"""
from __future__ import annotations

import os

for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from full_tree_pareto import pooled_analysis as pa
from full_tree_pareto.publication_analysis import _canonical_maps
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_layers as sl

VERSION = "inward-replication-v1"
DATA = se.ROOT / "data/more_embryo_du_lab"
LAYERS_RUN = se.RUN_ROOT / "layers_20261215/analysis"
SCALE, Z_FACTOR, SENSITIVITY = 0.1625, 4.5, (3.0, 6.0)
PRIMARY = (6, 7)
MIN_USABLE = 0.7
CONFIRM, REJECT = 0.9, 0.5
CRITERIA = (
    "Written 2026-12-15 before any computation. Hypothesis (post hoc in embryos 1-3): during layers 6 and 7 the "
    "inside-outside order of prospective fate grows by more than random reorientation of the same movements, and "
    "cells with interior prospective fates (muscle + other) move inward. Data: WT-EMB01..28, not used to design the "
    "test. Unchanged: layer membership by name (Figure 6 contraction layers of the shared forest), start = mother's "
    "last tracked position, end = cell's last tracked position, prospective coarse fate and interior share, "
    "radial_test with 500 rotations and permutations. Adapted: a cell is used only if it, its mother and both "
    "daughters are tracked; frame from the cells at the last time point; a layer is tested only if at least 70% of "
    "its cells are usable. Per-embryo pass at layers 6 and 7: rotation z above the simulated 95th percentile and "
    "inward partial Spearman below the simulated 5th percentile (layers_20261215). Confirmed if at least 90% of the "
    "embryos tested pass both at layer 6 and at layer 7; not confirmed if fewer than 50% pass at either; partial "
    "otherwise. Other layers reported, not used for the verdict. Sensitivity: z factor 3 and 6. Amendment after a "
    "coverage check, before any test statistic: the embryos end at about 370 cells, so only 46-52% of layer-7 cells "
    "divide within the tracking; by the 70% rule layer 7 is not testable, and the verdict is given per layer (layer "
    "6 by the rule; layer 7 not testable). The early-dividing half of layer 7 is a biased subset and is not used.")
SOURCES = ("terminal_pareto/inward_replication.py", "terminal_pareto/simulated_embryo_layers.py",
           "full_tree_pareto/pooled_analysis.py", "data/cell_lineage.json",
           "data/2023-06-29_entropy_cell_key_V2.csv", "expression_embedding/elegans_protein_feature_ranking.py")


def load_embryo(path, z_factor=Z_FACTOR):
    """Last tracked position of every cell (um) and the names present at the last time point."""
    tracks = pd.read_csv(path, sep="\t")
    tracks = tracks.sort_values(["cell_name", "time"])
    last = tracks.groupby("cell_name", sort=False).tail(1)
    xyz = last[["X", "Y", "Z"]].to_numpy(float) * np.array([1.0, 1.0, z_factor]) * SCALE
    positions = dict(zip(last["cell_name"], xyz))
    final = tracks[tracks["time"] == tracks["time"].max()]["cell_name"].tolist()
    return positions, final


def daughters_of():
    canonical_parent, _ = _canonical_maps(json.loads((se.ROOT / "data/cell_lineage.json").read_text()))
    children = {}
    for child, parent in canonical_parent.items():
        if parent is not None:
            children.setdefault(parent, []).append(child)
    return children


def usable_cells(cells, names, parents, children, positions):
    """Indices among ``cells`` whose cell, mother and both daughters are tracked."""
    keep = []
    for c in cells:
        name, mother = names[c], names[parents[c]]
        kids = children.get(name, [])
        if name in positions and mother in positions and len(kids) == 2 and all(k in positions for k in kids):
            keep.append(c)
    return np.asarray(keep, dtype=int)


def thresholds():
    sim = pd.read_csv(LAYERS_RUN / "sorting_simulated.csv")
    sim = sim[(sim.test == "radial") & (sim.source == "travel_layers")]
    return {int(l): dict(z95=float(g.rotation_z.quantile(0.95)), partial05=float(g.inward_partial_spearman.quantile(0.05)))
            for l, g in sim.groupby("layer")}


def verdict(table, limits, primary=PRIMARY):
    """Share of tested embryos passing both measures at each primary layer, and the verdict."""
    shares = {}
    for layer in primary:
        g = table[(table.layer == layer) & table.tested]
        if g.empty:
            shares[layer] = np.nan
            continue
        ok = (g.rotation_z > limits[layer]["z95"]) & (g.inward_partial_spearman < limits[layer]["partial05"])
        shares[layer] = float(ok.mean())
    words = {layer: "not testable" if np.isnan(v) else "confirmed" if v >= CONFIRM else
             "not confirmed" if v < REJECT else "partial" for layer, v in shares.items()}
    return shares, words


_CTX = {}


def _context():
    if not _CTX:
        ctx = pa.build_context()
        composition, classes, missing = sl.prospective_fates(ctx.names)
        if missing.any():
            raise ValueError("Cells without terminal descendants")
        labels, interior = sl.coarse_of(composition, classes)
        _CTX.update(names=list(ctx.names), parents=np.asarray(ctx.parents), labels=labels, interior=interior,
                    layers=sl.layer_cells(ctx.parents), children=daughters_of())
    return _CTX


def _embryo_task(task):
    path, number, z_factor = task
    c = _context()
    positions, final = load_embryo(path, z_factor)
    frame = sl.frame_of(np.array([positions[n] for n in final]))
    rows = []
    for layer, cells in sorted(c["layers"].items()):
        keep = usable_cells(cells, c["names"], c["parents"], c["children"], positions)
        share = len(keep) / len(cells)
        row = dict(embryo=number, z_factor=z_factor, layer=layer, layer_cells=len(cells), usable=len(keep),
                   usable_share=share, tested=share >= MIN_USABLE)
        if row["tested"]:
            rng = np.random.default_rng([sl.SORT_SEED, 7, layer, 100 + number])
            start = np.array([positions[c["names"][c["parents"][i]]] for i in keep])
            end = np.array([positions[c["names"][i]] for i in keep])
            row.update(sl.radial_test(start, end, c["labels"][keep], c["interior"][keep], frame, rng))
        rows.append(row)
    return rows


def gate():
    """Recompute the layers run's radial rows for embryos 1-3 with the same code."""
    saved = pd.read_csv(LAYERS_RUN / "radial_real.csv")
    fresh = sl.real_radial(pa.build_context())
    columns = ["eta_start", "eta_end", "rotation_z", "permutation_z", "inward_partial_spearman"]
    merged = saved.merge(fresh, on=["source", "layer"], suffixes=("_saved", "_fresh"))
    worst = max(float(np.max(np.abs(merged[f"{k}_saved"] - merged[f"{k}_fresh"]))) for k in columns)
    if len(merged) != len(saved) or worst > 1e-9:
        raise ValueError(f"Gate failed: {worst}")
    return worst


def run(run_id, workers=8):
    out = se.RUN_ROOT / run_id / "analysis"
    if out.exists() and any(out.iterdir()):
        raise FileExistsError(out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    worst = gate()
    print("gate", worst)
    files = sorted(DATA.glob("WT-EMB*.txt"))
    tasks = [(f, int(f.stem[-2:]), z) for z in (Z_FACTOR, *SENSITIVITY) for f in files]
    with ProcessPoolExecutor(workers) as pool:
        table = pd.DataFrame([row for rows in pool.map(_embryo_task, tasks) for row in rows])
    limits = thresholds()
    main = table[table.z_factor == Z_FACTOR]
    shares, word = verdict(main, limits)
    sensitivity = {str(z): dict(zip(("shares", "verdict"), verdict(table[table.z_factor == z], limits)))
                   for z in SENSITIVITY}
    table.to_csv(out / "per_embryo.csv", index=False)
    summary = (main[main.tested].groupby("layer")
               .agg(embryos=("embryo", "nunique"), usable_share=("usable_share", "median"),
                    eta_start=("eta_start", "median"), eta_end=("eta_end", "median"),
                    rotation_z=("rotation_z", "median"), rotation_z_min=("rotation_z", "min"),
                    partial=("inward_partial_spearman", "median"), partial_max=("inward_partial_spearman", "max"),
                    z_positive=("rotation_z", lambda v: float((v > 0).mean())))
               .reset_index())
    summary["z95_simulated"] = summary.layer.map(lambda l: limits[l]["z95"])
    summary["partial05_simulated"] = summary.layer.map(lambda l: limits[l]["partial05"])
    summary["pass_share"] = [float(((g.rotation_z > limits[l]["z95"]) & (g.inward_partial_spearman < limits[l]["partial05"])).mean())
                             for l, g in main[main.tested].groupby("layer")]
    summary.to_csv(out / "summary.csv", index=False)
    provenance = dict(version=VERSION, run_id=run_id, criteria=CRITERIA, gate_max_abs_difference=worst,
                      thresholds={str(k): v for k, v in limits.items()}, primary_layers=list(PRIMARY),
                      pass_shares={str(k): v for k, v in shares.items()}, verdict={str(k): v for k, v in word.items()},
                      sensitivity={z: dict(shares={str(k): v for k, v in d["shares"].items()},
                                           verdict={str(k): v for k, v in d["verdict"].items()}) for z, d in sensitivity.items()},
                      embryos=[f.name for f in files], z_factor=Z_FACTOR, scale=SCALE, seconds=time.time() - t0,
                      sources={s: se.file_hash(se.ROOT / s) for s in SOURCES},
                      files=["per_embryo.csv", "summary.csv"])
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2))
    print(summary.round(3).to_string())
    print("verdict", word, shares, "sensitivity", sensitivity)
    return provenance


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    run(args.run_id, args.workers)


if __name__ == "__main__":
    main()
