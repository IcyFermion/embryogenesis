"""Figure 7 comparison with C. briggsae z in xy-pixel units and the terminal-cell RNA panel.

Add-on to the hash-pinned ``cross_species_analysis.py``, whose run
``pooled_comparison_20260930`` drew Figure 7 until 2026-11-30. Two inputs
change; everything else (the 187-edge cohort, the 196-edge C. briggsae
normalization reference, sweeps, nulls, caches and replay validation) is that
module's own code, run through its ``load_inputs`` with two loaders replaced:

* **C. briggsae z.** The AF16 tracks give z as a slice index and x, y in
  pixels, and the original run took distances on them as they are, so a z
  slice counted as one pixel. The z step is about ``CB_Z_PER_XY`` = 5 xy
  pixels (Methods), and z is multiplied by it before distances are taken.
  Travel is normalized per embryo, so the ratio matters, not the size in µm.
  The XY geometry drops z and only changes through the panel.
* **RNA panel.** The 20 transcription factors ranked on lineage leaves only
  (``expression_embedding/cross_species_rna_feature_ranking.py``), as for the
  C. elegans protein panel, replace the notebook panel, which was also trained
  on internal cells. The panel is shared by C. elegans RNA and C. briggsae RNA.

A reproduction gate rebuilds the inputs with a scale of 1 and the notebook
panel and requires every cost matrix and normalization total of
``pooled_comparison_20260930`` exactly. The run keeps the record format of
``cross_species_analysis`` (validated by its ``validate_run``) and adds a
``calibration`` entry.

Run from the repository root in the dev environment::

    python -m terminal_pareto.cross_species_calibrated --run-id pooled_comparison_calibrated_20261130
    python -m terminal_pareto.cross_species_calibrated --verify-only
"""

from __future__ import annotations

import argparse
from contextlib import contextmanager
import json

import numpy as np

from terminal_pareto import cross_species_analysis as tcs
from terminal_pareto import data_loader as dl

ROOT = tcs.ROOT
DEFAULT_RUN = "pooled_comparison_calibrated_20261130"
BASE_RUN = tcs.DEFAULT_RUN
CB_Z_PER_XY = 5.0
NOTEBOOK_FEATURES = "expression_embedding/results/cross_species_rna_linear/rna_selected_features.tsv"
FEATURES = "expression_embedding/results/cross_species_rna_terminal/rna_selected_features.tsv"
MODULE = "terminal_pareto/cross_species_calibrated.py"


@contextmanager
def substituted(z_per_xy, features):
    """Scale C. briggsae z (column 0 of [z, x, y]) and read the RNA panel from ``features``."""
    if not np.isfinite(z_per_xy) or z_per_xy <= 0:
        raise ValueError("The z scale must be positive")
    tracking, selection = dl.load_briggsae_tracking, dl.load_rna_sel
    scale = np.array([z_per_xy, 1.0, 1.0])

    def scaled_tracking(tcut, path=dl.CB_TRACKS_PATH):
        xyz, valid = tracking(tcut, path)
        return {name: np.asarray(value, dtype=float) * scale for name, value in xyz.items()}, valid

    dl.load_briggsae_tracking = scaled_tracking
    dl.load_rna_sel = lambda path=None: selection(ROOT / features)
    try:
        yield
    finally:
        dl.load_briggsae_tracking, dl.load_rna_sel = tracking, selection


def load_inputs(z_per_xy=CB_Z_PER_XY, features=FEATURES):
    with substituted(z_per_xy, features):
        inputs = tcs.load_inputs()
    meta = inputs.metadata
    sources = {name: digest for name, digest in meta["sources"].items() if name != NOTEBOOK_FEATURES}
    for name in (features, MODULE):
        sources[name] = tcs.file_hash(ROOT / name)
    limitations = [f"CB z scaled by {z_per_xy:g} xy pixels per slice (nominal ratio; AF16 voxel size not "
                   "confirmed by the lab)"] + meta["limitations"][1:]
    meta.update(sources=sources, limitations=limitations,
                calibration=dict(module=MODULE, base_run=BASE_RUN, cb_z_per_xy=z_per_xy, rna_features=features))
    return inputs


def reproduction_gate():
    """Scale 1 and the notebook panel must give the base run's matrices and totals exactly."""
    base = tcs.run_path(BASE_RUN) / "analysis"
    with substituted(1.0, NOTEBOOK_FEATURES):
        inputs = tcs.load_inputs()
    record = json.loads((base / "provenance.json").read_text())
    if inputs.metadata["normalization_totals"] != record["normalization_totals"]:
        raise ValueError("Reproduction gate: normalization totals differ from the base run")
    with np.load(base / "assignments_and_costs.npz", allow_pickle=False) as arrays:
        for (geometry, config), (travel, state) in inputs.matrices.items():
            np.testing.assert_array_equal(travel, arrays[f"{geometry}__{config}__travel"])
            np.testing.assert_array_equal(state, arrays[f"{geometry}__{config}__state"])
    return len(inputs.matrices)


def validate_run(out, *, check_sources=True):
    report = tcs.validate_run(out, check_sources=check_sources)
    record = json.loads((out / "analysis/provenance.json").read_text())
    calibration = record.get("calibration")
    if not calibration or calibration["module"] != MODULE:
        raise ValueError(f"{out} is not a calibrated cross-species run")
    return dict(report, cb_z_per_xy=calibration["cb_z_per_xy"], rna_features=calibration["rna_features"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", default=DEFAULT_RUN)
    parser.add_argument("--z-per-xy", type=float, default=CB_Z_PER_XY)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args(argv)
    out = tcs.run_path(args.run_id)
    if not args.verify_only:
        print(f"Reproduction gate: {reproduction_gate()} matrix pairs match {BASE_RUN}", flush=True)
        tcs.write_analysis(load_inputs(args.z_per_xy), out)
    report = validate_run(out)
    print(json.dumps(report, indent=2), flush=True)
    if not args.verify_only:
        validation = out / "validation"
        validation.mkdir(exist_ok=True)
        (validation / "replay.json").write_text(json.dumps(report, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
