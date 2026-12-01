"""Cross-species RNA transcription-factor ranking on terminal cells (Figure 7 cell state).

The 20 transcription factors behind the RNA cell-state cost of Figure 7 were
first selected in ``cross_species_rna_linear_baseline.ipynb``
(``results/cross_species_rna_linear/rna_selected_features.tsv``). That
classifier was trained on every profiled cell whose terminal descendants all
share one fate class, internal cells included (656 profiles per species), with
a fifth of the depth-5 sublineages held out. The *C. elegans* protein ranking
(``elegans_protein_feature_ranking.py``) uses lineage leaves only. This script
ranks the RNA panel the same way:

* data as in the notebook: the 237 transcription factors profiled in both
  species (Large et al. 2025), log1p, each profile scaled to unit L2 norm,
  each factor z-scored within a species, the two species stacked;
* labels: Schema D fate class of each lineage leaf (cells that do not divide
  again); internal cells are not used;
* an L2 multinomial logistic regression (C = 1) fit on all leaf profiles of
  both species; a factor's importance is its largest |coefficient| over the
  classes; the top 20 form the selected panel;
* accuracy: five-fold cross-validation over cells (a cell's two species
  profiles stay in one fold), against always predicting the most common class.

A reproduction gate first re-fits the notebook's classifier (hard-labelled
cells of its training split) and requires the saved top 20 in order. Outputs
go to ``results/cross_species_rna_terminal/``; the notebook's results stay
as they are, because earlier runs hash them.

``--species briggsae`` ranks the panel of Figure 7, which shows *C. briggsae*
alone (2026-11-30), exactly as the *C. elegans* protein panel is ranked: each
factor z-scored across all 1,063 *C. briggsae* profiles (``zscore``, the
scaling of ``s3_zscore.csv``) and standardized, the same model fit on the 444
*C. briggsae* leaves, the top 20 by largest |coefficient|. Figure 7 takes its
cell-state distance on the same z-scores. It writes
``results/briggsae_rna_zscore/``. (The first *C. briggsae*-only panel, of
commit 6378b33, used the notebook's log1p and L2 scaling instead.)

Run from the repository root::

    python expression_embedding/cross_species_rna_feature_ranking.py
    python expression_embedding/cross_species_rna_feature_ranking.py --species briggsae
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

BUNDLE_DIR = Path(__file__).resolve().parent
ROOT_DIR = BUNDLE_DIR.parent
if str(BUNDLE_DIR) not in sys.path:
    sys.path.insert(0, str(BUNDLE_DIR))

from elegans_protein_feature_ranking import (  # noqa: E402
    CELL_LINEAGE_PATH, class_order, lineage_terminals, map_names, terminal_cell_types)

RNA_DIR = ROOT_DIR / "data" / "c_briggsae" / "science.adu8249"
ELEGANS_PATH = RNA_DIR / "c_elegans_tf.csv"
BRIGGSAE_PATH = RNA_DIR / "c_briggsae_tf.csv"
OLD_SELECTION = BUNDLE_DIR / "results" / "cross_species_rna_linear" / "rna_selected_features.tsv"
RUN_DIRS = {"both": BUNDLE_DIR / "results" / "cross_species_rna_terminal",
            "briggsae": BUNDLE_DIR / "results" / "briggsae_rna_zscore"}
SPECIES_ROWS = {"both": (0, 1), "briggsae": (1,)}
K_SELECT = 20
C_VALUE = 1.0
FOLDS = 5
SEED = 42


def model() -> LogisticRegression:
    return LogisticRegression(C=C_VALUE, max_iter=5000, tol=1e-4, random_state=SEED)


def profiles():
    """Stacked, preprocessed profiles of both species (notebook cell 6)."""
    elegans = pd.read_csv(ELEGANS_PATH, index_col=0).T
    briggsae = pd.read_csv(BRIGGSAE_PATH, index_col=0).T
    genes = sorted(set(elegans.columns) & set(briggsae.columns))
    blocks = []
    for frame in (elegans, briggsae):
        values = np.log1p(frame[genes].to_numpy(np.float64))
        norms = np.linalg.norm(values, axis=1, keepdims=True)
        norms[norms == 0] = 1.0
        blocks.append(StandardScaler().fit_transform(values / norms))
    names = np.array([map_names(n) for n in list(elegans.index) + list(briggsae.index)])
    species = np.array([0] * len(elegans) + [1] * len(briggsae))
    return np.vstack(blocks), names, species, np.array(genes), list(elegans.index)


def zscore(frame):
    """Each factor (column) z-scored across all profiled cells (sample s.d.), all-zero factors dropped: the
    scaling of the C. elegans protein matrix (``protein_feature_select.ipynb`` cell 8, ``s3_zscore.csv``)."""
    frame = frame.loc[:, ~(frame == 0).all(axis=0)]
    return (frame - frame.mean()) / frame.std()


def briggsae_profiles():
    """C. briggsae profiles scaled as ``elegans_protein_feature_ranking`` scales the protein: z-scores, then
    standardized."""
    frame = zscore(pd.read_csv(BRIGGSAE_PATH, index_col=0).T)
    names = np.array([map_names(n) for n in frame.index])
    return StandardScaler().fit_transform(frame.to_numpy(np.float64)), names, np.ones(len(names), int), np.array(frame.columns)


def notebook_mask(names, species, elegans_cells, terminals, descendants, types, classes):
    """Cells the notebook trained on: hard-labelled cells of its sublineage training split."""
    from timepoint_embedding import sublineage_split
    index = {c: i for i, c in enumerate(classes)}
    one_hot = {}
    for node in terminals:
        row = np.zeros(len(classes))
        row[index[types[node]]] = 1.0
        one_hot[node] = row
    for node, leaves in descendants.items():
        summed = np.sum([one_hot[leaf] for leaf in leaves], axis=0)
        one_hot[node] = summed / summed.sum()
    uniform = np.ones(len(classes)) / len(classes)
    labels = np.array([one_hot.get(n, uniform) for n in names])
    hard = labels.max(axis=1) >= 0.999
    train, _ = sublineage_split(str(CELL_LINEAGE_PATH), pd.DataFrame({"cell_name": elegans_cells}),
                                depth=5, val_fraction=0.2, seed=SEED)
    n = len(elegans_cells)
    in_train = np.zeros(len(names), bool)
    in_train[np.concatenate([np.asarray(train), n + np.asarray(train)])] = True
    return hard & in_train, labels.argmax(axis=1)


def rank(X, y, genes, classes):
    fit = model().fit(X, y)
    importance = np.abs(fit.coef_).max(axis=0)
    order = np.argsort(importance)[::-1]
    fitted = [classes[i] for i in fit.classes_]
    table = pd.DataFrame({
        "rank": np.arange(1, len(order) + 1),
        "tf": genes[order],
        "global_importance": importance[order],
        "top_class": [fitted[j] for j in np.abs(fit.coef_[:, order]).argmax(axis=0)],
    })
    for i, name in enumerate(fitted):
        table[f"{name}_coef"] = fit.coef_[i, order]
    return table, fitted


def cross_validated_accuracy(X, y, groups):
    folds = StratifiedGroupKFold(n_splits=FOLDS, shuffle=True, random_state=SEED)
    scores = [accuracy_score(y[test], model().fit(X[train], y[train]).predict(X[test]))
              for train, test in folds.split(X, y, groups)]
    return float(np.mean(scores)), float(np.std(scores))


def fit_ranking(mode="both"):
    terminals, descendants = lineage_terminals()
    types = terminal_cell_types(terminals)
    classes = class_order(types)
    X, names, species, genes, elegans_cells = profiles()

    old_mask, old_y = notebook_mask(names, species, elegans_cells, terminals, descendants, types, classes)
    old_table, _ = rank(X[old_mask], old_y[old_mask], genes, classes)
    saved = pd.read_csv(OLD_SELECTION, names=["tf"], sep="\t")["tf"].tolist()
    regenerated = old_table["tf"].head(len(saved)).tolist()
    if regenerated != saved:
        raise ValueError(f"Reproduction gate failed: the notebook's top 20 is {saved}, re-fit gives {regenerated}")

    stacked_leaf = np.array([n in types for n in names])
    notebook_profiles = dict(total=int(old_mask.sum()), internal=int((old_mask & ~stacked_leaf).sum()),
                             leaves=int((old_mask & stacked_leaf).sum()))
    per_species = int((species == 0).sum())
    if mode == "briggsae":
        X, names, species, genes = briggsae_profiles()
    leaf = np.array([n in types for n in names]) & np.isin(species, SPECIES_ROWS[mode])
    index = {c: i for i, c in enumerate(classes)}
    y = np.array([index[types[n]] if n in types else -1 for n in names])
    table, fitted = rank(X[leaf], y[leaf], genes, classes)
    accuracy, spread = cross_validated_accuracy(X[leaf], y[leaf], names[leaf])
    counts = pd.Series(y[leaf]).value_counts()
    selected = table["tf"].head(K_SELECT).tolist()
    info = dict(
        species=mode, scaling=("log1p, unit L2 per profile, standardized per species" if mode == "both"
                               else "z-scored per factor across all profiles, standardized"),
        genes=int(len(genes)), profiles_per_species=per_species,
        leaf_profiles=dict(elegans=int((leaf & (species == 0)).sum()), briggsae=int((leaf & (species == 1)).sum())),
        notebook_training_profiles=notebook_profiles,
        classes=fitted, class_counts={classes[i]: int(n) for i, n in counts.items()},
        cv_accuracy_mean=accuracy, cv_accuracy_sd=spread, cv_folds=FOLDS, cv_groups="cell (both species in one fold)" if mode == "both" else "cell",
        majority_baseline=float(counts.max() / counts.sum()),
        distinct_leaf_profiles={name: int(len(np.unique(X[leaf & (species == k)], axis=0)))
                                for k, name in enumerate(("elegans", "briggsae")) if k in SPECIES_ROWS[mode]},
        selected=selected, notebook_selected=saved,
        kept=sorted(set(selected) & set(saved)), added=sorted(set(selected) - set(saved)),
        dropped=sorted(set(saved) - set(selected)),
        importance_gap_at_20=float(table.global_importance.iloc[K_SELECT - 1] - table.global_importance.iloc[K_SELECT]),
    )
    both = RUN_DIRS["both"] / "rna_selected_features.tsv"
    if mode != "both" and both.is_file():
        stacked = pd.read_csv(both, names=["tf"], sep="\t")["tf"].tolist()
        info.update(both_species_selected=stacked, kept_from_both_species=sorted(set(selected) & set(stacked)))
    return table, info


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--species", choices=sorted(RUN_DIRS), default="both",
                        help="leaf profiles to fit: both species stacked, or C. briggsae alone")
    parser.add_argument("--dry-run", action="store_true", help="check only; do not write")
    args = parser.parse_args(argv)
    table, info = fit_ranking(args.species)
    run_dir = RUN_DIRS[args.species]
    print("Reproduction gate passed: the notebook's top 20 re-fits in order.")
    print(json.dumps(info, indent=2))
    if args.dry_run:
        return 0
    run_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(run_dir / "rna_feature_ranking.csv", index=False)
    pd.Series(info["selected"]).to_csv(run_dir / "rna_selected_features.tsv", sep="\t", index=False, header=False)
    (run_dir / "summary.json").write_text(json.dumps(info, indent=2) + "\n")
    print(f"Wrote {run_dir.relative_to(ROOT_DIR)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
