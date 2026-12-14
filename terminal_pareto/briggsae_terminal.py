"""Figure 7: the C. briggsae terminal front on its own 196 edges.

The cross-species comparison (``cross_species_analysis``, ``cross_species_calibrated``) restricts the
C. briggsae lineage to the 187 terminal edges it shares with the C. elegans cohort. Figure 7 no longer
compares the two species cell by cell (2026-11-30), so this analysis keeps every terminal edge whose two
cells are tracked in both AF16 embryos and have RNA profiles: 196 edges, the set the cross-species run used
as its C. briggsae normalization reference.

* **Travel.** Positions in µm (``cross_species_calibrated.CB_VOXEL_UM``: 0.44 µm per z slice, 0.09 µm
  per xy pixel). Each embryo's pairwise parent-child distances are divided by its natural total over the
  196 edges, and the two embryos are averaged (``cross_species_analysis.pool_matrices``).
* **Cell state.** As for C. elegans protein: each transcription factor's RNA level is z-scored across all
  1,063 C. briggsae profiles (``zscore``, the scaling of ``s3_zscore.csv``), and the distance is the cosine
  distance over 20 factors ranked on those z-scores of the 444 C. briggsae leaves
  (``expression_embedding/cross_species_rna_feature_ranking.py --species briggsae``), as the protein
  panel is ranked on C. elegans leaves. Until 2026-11-30 evening (commit 6378b33, run
  ``af16_196_um_20261130``) the distance used the stored RNA values and a panel ranked on log1p values.

Sweeps, cousin and full-random nulls and the dense grid are ``cross_species_analysis.write_analysis``
unchanged. ``validate_run`` replays every cached assignment. A reproduction gate first rebuilds the inputs
with the cross-species panel on stored RNA values and requires the 196-edge matrices, restricted to the 187
shared edges, and the normalization totals to equal the C. briggsae entries of the µm cross-species run exactly.

Run from the repository root in the dev environment::

    python -m terminal_pareto.briggsae_terminal --run-id af16_196_zscore_20261206
    python -m terminal_pareto.briggsae_terminal --verify-only
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import fate_classes
from terminal_pareto import cross_species_analysis as tcs
from terminal_pareto import cross_species_calibrated as tcc
from terminal_pareto import data_loader as dl
from terminal_pareto import lineage_metrics as lm
from terminal_pareto.front_coordinates import EndpointTransform

ROOT = tcs.ROOT
VERSION = "briggsae-terminal-v1"
RUN_ROOT = ROOT / "terminal_pareto/output/runs/briggsae_terminal_v1"
# 20261206: cell types from the project fate classes (fate_classes.py); fronts as in af16_196_zscore_20261130.
DEFAULT_RUN = "af16_196_zscore_20261206"
CONFIG = "cb_rna"
EDGES = 196
REPLICATES = ("210519ZZY0874p1", "210519ZZY0874p5")
FEATURES = "expression_embedding/results/briggsae_rna_zscore/rna_selected_features.tsv"
RNA_VALUES = ("zscore", "stored")
LINEAGE = "data/cell_lineage.json"
METADATA = "data/c_briggsae/yiming/metadata.csv"
RNA = "data/c_briggsae/science.adu8249/c_briggsae_tf.csv"
ANNOTATION = "data/c_briggsae/science.adu8249/shared/CellTable_20241027.txt"
CODE = [f"terminal_pareto/{name}" for name in (
    "briggsae_terminal.py", "cross_species_analysis.py", "data_loader.py", "front_coordinates.py",
    "pareto_engine.py", "subtree_analysis.py", "lineage_metrics.py")] + ["fate_classes.py", fate_classes.RANKING_SCRIPT]


def run_path(run_id):
    return RUN_ROOT / run_id


def zscore(frame):
    """Each factor (column) z-scored across all profiled cells (sample s.d.), all-zero factors dropped: the
    scaling of the C. elegans protein matrix (``protein_feature_select.ipynb`` cell 8, ``s3_zscore.csv``)."""
    frame = frame.loc[:, ~(frame == 0).all(axis=0)]
    return (frame - frame.mean()) / frame.std()


def load_inputs(voxel=tcc.CB_VOXEL_UM, features=FEATURES, values="zscore"):
    """``values``: "zscore" (Figure 7) or "stored" (the RNA table as it is; reproduction gate only)."""
    if values not in RNA_VALUES:
        raise ValueError(f"RNA values must be one of {RNA_VALUES}")
    scale = np.array([voxel["z"], voxel["xy"], voxel["xy"]], dtype=float)
    if not np.isfinite(scale).all() or (scale <= 0).any():
        raise ValueError("Voxel sizes must be positive")
    lineage = dl.load_json(str(ROOT / LINEAGE))
    rna, panel = dl.load_cb_rna(ROOT / RNA), dl.load_rna_sel(ROOT / features)
    rna = zscore(rna) if values == "zscore" else rna
    metadata = pd.read_csv(ROOT / METADATA).set_index("ID")
    xyz, edges, tracking = {}, {}, []
    for replicate in REPLICATES:
        _, path, cutoff = next(row for row in dl.CB_REPLICATES_NEW if row[0].startswith(replicate))
        if metadata.loc[replicate, "Type"] != "AF16":
            raise ValueError(f"Expected AF16 tracking: {replicate}")
        positions, valid = dl.load_briggsae_tracking(cutoff, path)
        children, parents = dl.collect_terminals(lineage, set(valid) & set(rna.index))
        xyz[replicate] = {name: np.asarray(value, dtype=float) * scale for name, value in positions.items()}
        edges[replicate] = set(zip(children, parents))
        tracking.append(dict(label=replicate, path=str(Path(path).relative_to(ROOT)), cutoff=cutoff,
                             terminal_edges=len(edges[replicate])))
    shared = set.intersection(*edges.values())
    children, parents = dl.collect_terminals(lineage, set(lm.build_lineage_tree_index(lineage)))
    terms = [edge for edge in zip(children, parents) if edge in shared]
    if len(terms) != EDGES or len({child for child, _ in terms}) != len(terms):
        raise ValueError(f"Inputs changed: expected {EDGES} distinct terminal edges, found {len(terms)}")
    state = tcs.expression_matrix(rna, panel, terms)
    matrices, totals, references = {}, {}, []
    for geometry in tcs.GEOMETRIES:
        components = {label: tcs.spatial_matrix(positions, terms, geometry) for label, positions in xyz.items()}
        totals[geometry] = {label: float(np.trace(matrix)) for label, matrix in components.items()}
        matrices[geometry, CONFIG] = (tcs.pool_matrices(components, totals[geometry]), state)
        for label, matrix in components.items():
            matrices[geometry, f"{CONFIG}__{label}"] = (matrix / totals[geometry][label], state)
            references.extend(dict(geometry=geometry, replicate=label, terminal=child, natural_parent=parent,
                                   normalization_total=totals[geometry][label]) for child, parent in terms)
    type_map = fate_classes.terminal_fate_classes([child for child, _ in terms])
    annotation = pd.read_csv(ROOT / ANNOTATION, sep="\t", keep_default_na=False).set_index("Lineage")
    manifest = []
    for child, parent in terms:
        if child in annotation.index and annotation.loc[child, "Parent"] != parent:
            raise ValueError(f"Annotation/tree parent mismatch for {child}")
        manifest.append(dict(terminal=child, natural_parent=parent, cell_type=type_map[child],
            child_annotation_missing=annotation.loc[child, "Missing"] if child in annotation.index else "absent",
            parent_annotation_missing=annotation.loc[parent, "Missing"] if parent in annotation.index else "absent"))
    sources = [LINEAGE, METADATA, RNA, ANNOTATION, features, *[row["path"] for row in tracking], *CODE]
    info = dict(version=VERSION, cohort_size=len(terms), parents=len({parent for _, parent in terms}),
        ordered_edges=terms, tracking=dict(cb=tracking), cb_voxel_um=dict(voxel),
        cb_z_per_xy=voxel["z"] / voxel["xy"], normalization_totals=totals,
        features=dict(cb_rna=panel), rna_features=features, rna_values=values,
        sources={name: tcs.file_hash(ROOT / name) for name in sorted(set(sources))},
        limitations=[f"CB positions in um: {voxel['z']:g} um per z slice (metadata), {voxel['xy']:g} um per xy "
                     "pixel (lab); the AF16 nuclei span about half the z depth of the she-1 embryos",
                     "Cutoff developmental alignment and RNA measured/aggregated/imputed provenance remain unresolved",
                     "Tracking replicates share one molecular matrix; their spread is not molecular replicate uncertainty",
                     "Fate classes of the panel's training labels and the null groups follow the shared lineage names",
                     "Weighted sweeps are sampled optima; interior tied optima are not enumerated"])
    coverage = pd.DataFrame([dict(replicate=row["label"], terminal_edges=row["terminal_edges"]) for row in tracking]
                            + [dict(replicate="both", terminal_edges=len(terms))])
    return tcs.Inputs(terms, lineage, matrices, info, pd.DataFrame(manifest), pd.DataFrame(references), coverage)


def reproduction_gate():
    """With the cross-species panel on stored RNA values, the 196-edge matrices restricted to the 187 shared
    edges, and the normalization totals, must equal the C. briggsae entries of the µm cross-species run exactly."""
    base = tcs.run_path(tcc.DEFAULT_RUN) / "analysis"
    record = json.loads((base / "provenance.json").read_text())
    if record["calibration"]["cb_voxel_um"] != tcc.CB_VOXEL_UM:
        raise ValueError("Reproduction gate: the cross-species run uses other voxel sizes")
    inputs = load_inputs(features=tcc.FEATURES, values="stored")
    for geometry in tcs.GEOMETRIES:
        if inputs.metadata["normalization_totals"][geometry] != record["normalization_totals"][geometry]["cb"]:
            raise ValueError(f"Reproduction gate: {geometry} normalization totals differ")
    index = {edge: i for i, edge in enumerate(inputs.terms)}
    shared = np.asarray([index[tuple(edge)] for edge in record["ordered_edges"]])
    restrict = np.ix_(shared, shared)
    with np.load(base / "assignments_and_costs.npz", allow_pickle=False) as arrays:
        for (geometry, config), (travel, state) in inputs.matrices.items():
            np.testing.assert_array_equal(travel[restrict], arrays[f"{geometry}__{config}__travel"])
            np.testing.assert_array_equal(state[restrict], arrays[f"{geometry}__{config}__state"])
    return len(inputs.matrices)


def validate_run(out, *, check_sources=True):
    """Replay every cached assignment and check hashes, transforms, null clouds and pooling."""
    analysis = out / "analysis"
    record = json.loads((analysis / "provenance.json").read_text())
    if record.get("version") != VERSION:
        raise ValueError(f"{out} is not a C. briggsae terminal run")
    for name, expected in record["files"].items():
        if tcs.file_hash(analysis / name) != expected:
            raise ValueError(f"Cache hash mismatch: {name}")
    if check_sources:
        for name, expected in record["sources"].items():
            if tcs.file_hash(ROOT / name) != expected:
                raise ValueError(f"Input/code changed since analysis: {name}; create a new numerical run")
    fronts, clouds = pd.read_csv(analysis / "fronts.csv"), pd.read_csv(analysis / "null_clouds.csv")
    metrics = pd.read_csv(analysis / "metrics.csv")
    count = 0
    with np.load(analysis / "assignments_and_costs.npz", allow_pickle=False) as arrays:
        parents, children = arrays["parents"], arrays["terminals"]
        rows = np.arange(len(parents))
        if [list(edge) for edge in zip(children, parents)] != record["ordered_edges"] or len(rows) != record["cohort_size"]:
            raise ValueError("Invalid cached cohort")
        for (geometry, config, cohort), frame in fronts.groupby(["geometry", "config", "cohort"]):
            key = f"{geometry}__{config}"
            perms = arrays[f"{key}__{'dense_permutations' if cohort == 'dense' else 'permutations'}"]
            frame = frame.sort_values("sweep_index")
            np.testing.assert_array_equal(np.sort(perms, axis=1), np.broadcast_to(rows, perms.shape))
            t, s = (arrays[f"{key}__{axis}"][rows, perms].sum(axis=1) for axis in ("travel", "state"))
            np.testing.assert_allclose(t, frame.travel, rtol=1e-12, atol=1e-10)
            np.testing.assert_allclose(s, frame.cell_state, rtol=1e-12, atol=1e-10)
            np.testing.assert_allclose((parents[None, :] == parents[perms]).mean(axis=1), frame.edge_retention,
                                       atol=1e-14, rtol=0)
            metadata = record["endpoint_transforms"][key]
            transform = EndpointTransform(**{k: v for k, v in metadata.items()
                                             if k not in ("display_mode", "clipping", "axis_limits")})
            x, y = transform.transform(t, s)
            np.testing.assert_allclose([x, y], [frame.D1, frame.D2], atol=1e-12, rtol=1e-12)
            np.testing.assert_allclose([[x[-1], y[-1]], [x[0], y[0]]], [[0, 1], [1, 0]], atol=1e-12)
            count += len(perms)
            if config == CONFIG and cohort == "base":
                null = clouds[(clouds.geometry == geometry) & (clouds.config == config)]
                qx, qy = transform.transform(null.travel.to_numpy(), null.cell_state.to_numpy())
                np.testing.assert_allclose([qx, qy], [null.D1, null.D2], atol=1e-12, rtol=1e-12)
                m = metrics[(metrics.geometry == geometry) & (metrics.config == config) & (metrics.cohort == cohort)].iloc[0]
                nearest = int(np.argmin(np.hypot(x - m.natural_D1, y - m.natural_D2)))
                np.testing.assert_allclose(np.hypot(x[nearest] - m.natural_D1, y[nearest] - m.natural_D2), m.d_LP,
                                           atol=1e-12)
        for geometry in tcs.GEOMETRIES:
            pooled = np.mean([arrays[f"{geometry}__{CONFIG}__{row['label']}__travel"] for row in record["tracking"]["cb"]],
                             axis=0)
            np.testing.assert_allclose(pooled, arrays[f"{geometry}__{CONFIG}__travel"], rtol=1e-14, atol=1e-14)
    return dict(verified_assignments=count, verified_source_hashes=len(record["sources"]),
                cohort_size=record["cohort_size"], analysis_id=record["analysis_id"],
                cb_voxel_um=record["cb_voxel_um"], rna_features=record["rna_features"],
                rna_values=record.get("rna_values", "stored"))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", default=DEFAULT_RUN)
    parser.add_argument("--z-um", type=float, default=tcc.CB_VOXEL_UM["z"], help="µm per C. briggsae z slice")
    parser.add_argument("--xy-um", type=float, default=tcc.CB_VOXEL_UM["xy"], help="µm per C. briggsae xy pixel")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args(argv)
    out = run_path(args.run_id)
    if not args.verify_only:
        print(f"Reproduction gate: {reproduction_gate()} matrix pairs match {tcc.DEFAULT_RUN}", flush=True)
        tcs.write_analysis(load_inputs(dict(z=args.z_um, xy=args.xy_um)), out)
    report = validate_run(out)
    print(json.dumps(report, indent=2), flush=True)
    if not args.verify_only:
        validation = out / "validation"
        validation.mkdir(exist_ok=True)
        (validation / "replay.json").write_text(json.dumps(report, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
