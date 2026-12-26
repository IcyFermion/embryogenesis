# Terminal-cell Pareto analysis

*C. elegans* terminal-cell analysis using pooled travel from three embryos and
endpoint-normalized Pareto displays, plus the 187-edge cross-species
comparison. This package is numerical only: figures, captions and Table 1 are
drawn by [`publication/`](../publication/README.md), whose manuscript set
(`publication/output/manuscript/current`) holds the manuscript's figures.
Backup figures and parked analyses are in
[`publication/BACKLOG.md`](../publication/BACKLOG.md).

## Start here

- **Working runs (numerical):** `output/runs/pooled_tracking_v1/migration_candidate_20260920/analysis/`
  (primary 275-edge analysis; the S1 projection table is in
  `analysis/s3_cross_geometry/`) and
  `output/runs/cross_species_terminal_v1/pooled_comparison_20260930/analysis/`.
  Run IDs are historical and retained to preserve cache identity.
- **Add-on runs read by the manuscript set:**
  `representation_criteria_v1/criteria_metric_20261014` (Figure S2) and the
  Track D runs `subtree_symmetry_v1/compare_20261015`,
  `apoptosis_20261019`, `apoptosis_subtrees_20261021` and
  `apoptosis_single_20261022` (Figure 4 and its ABplp note; the adapter loads
  them as `TRACK_D_RUNS`). Never delete these.
- **Archives:** `legacy/development_sources_20260923.tar.gz` (+ `.json`) holds
  the code, TeX and docs from before the 2026-09 consolidation;
  `output/legacy/development_outputs_20260923.tar.gz` holds prototypes,
  pilots, consensus, tracking-sensitivity and minimax outputs, and
  `output/legacy/pre_promotion_run_20260923.tar.gz` the run before the
  cleanup. Read members with `tar -xOf ARCHIVE MEMBER`; resume pilots only in a
  separate checkout. Consolidation is not permission to discard scientific
  inputs.

Run commands from the repository root in the `dev` Conda environment.

```bash
# Numerical pipeline (global front, subtrees, canonical metrics, cell types,
# within-type fronts, S1 projections) into the run's analysis/ folder.
python terminal_pareto/analysis_pipeline.py

# Validate scientific results, source identity and the legacy regression baseline.
python terminal_pareto/validate_pooled_migration.py   # writes validation/migration_validation.{json,md}
python terminal_pareto/test_analysis_context.py       # about 87 s

# Figures: see publication/README.md (the manuscript set and the backlog families).
```

Generated outputs, caches and archives are Git-ignored and need the
project's external backup.

## Analysis conventions

Terminal identities, measured positions, molecular states, and parent-slot
multiplicities are fixed. Hungarian bipartite matching assigns children to
parent slots across 301 weights (300 intervals including both endpoints).
These are sampled optimal assignments, not enumeration of the complete discrete
Pareto set. Duplicate slots of one biological parent are interchangeable;
edge retention (lineage similarity in the figures) compares biological parent
identity.

The primary cohort is the strict intersection of **275 natural terminal
parent–child edges** across embryo 1 (cutoff 255), embryo 2 (247), and embryo 3
(225). Both endpoints require tracking and the fixed protein representation.
Cutoffs are predefined stage matches, not equal elapsed developmental times.
A terminal cell is a leaf of `data/cell_lineage.json` observed, with its
parent, in all three embryos at the cutoffs and with protein data (Methods
definition; 46 cells that end embryogenesis undivided but are internal in the
reference tree are therefore excluded, see "Cohort" below).

Cell-state cost is cosine dissimilarity of the selected top-20 z-scored protein
features from `data/protein/aggregated_all/s3_zscore.csv`, with selection in
`expression_embedding/results/elegans_protein_linear_baseline/top20_protein_names.csv`
(cosine everywhere since 2026-10-14; see Track A below).
Travel is Euclidean displacement between the retained parent/child positions,
not integrated trajectory length or measured metabolic energy.

For embryo r, let T_r(L) be the natural lineage's total travel on the global
matched cohort. Pooled edge cost is

\[
\bar d_{ij}=\frac{1}{3}\sum_{r=1}^{3}\frac{d^{(r)}_{ij}}{T_r(L)}.
\]

The same global denominators are used for every subtree and null assignment.
Pooled natural total is one. Coordinates are not averaged into a synthetic
embryo. Pooling remains additive over edges and optimizes the equal-weight
mean of the three observed normalized geometries.

Profiles remain explicit: `pooled_tracking_v1` (primary, 275 edges/42 subtrees),
`embryo1_matched` (coverage control, 275/42), and `embryo1_legacy` (299/43).
Low-level loaders retain historical defaults for reproducibility. The main
pipeline defaults to the pooled profile. Historical no-profile figure commands
write to `output/legacy/rebuild/publication/`.

First-cousin assignment shuffling is the primary null, with seed 42 and 1,000
visualization draws. Figure 2 also shows second-/third-cousin and full-random
shuffles. Pooled/matched subtree means, variances, and covariance use exact
first-cousin moments. Nonpositive null SDs and invalid endpoint spans are
handled explicitly. Optimizer scaling and display normalization are separate.

## Display coordinates and canonical metrics

Let A minimize travel and B minimize cell-state cost. For any assignment a,

\[
D_1(a)=\frac{T(a)-T(A)}{T(B)-T(A)},\qquad
D_2(a)=\frac{S(a)-S(B)}{S(A)-S(B)}.
\]

A maps to (0, 1), B to (1, 0). Natural lineage and null samples use the same
anchors and can fall outside the endpoint box; they are not clipped. Competing
assignment sets in one panel share that panel's reference endpoints. Separate
subtree/type endpoint scales support shape comparisons, not absolute cost
comparisons between groups. Endpoint normalization is for display; it inflates
d_LP and d_CP for near-point fronts (for example a *C. briggsae* d_LP of 0.76
in P2 comes from a raw travel gap under 2%).

P* is the closest **attained sampled assignment** to natural lineage L in
endpoint coordinates. Canonical distance d_LP is its Euclidean distance to L;
d_CP (cache field `d_NP`) measures from first-cousin-null mean C (`N`) to that
same P*. Position u is normalized front arc length from A to P*. No
interpolated lineage is used. The maximum-edge-retention assignment need not be
P*. The cousin-relative statistic r uses separately null-standardized
geometry; it is a sensitivity statistic (Table 1), and d_LP/d_CP need not equal
r (ABplp 0.20 against 0.24).

Readouts measured from the null rather than the front:

- d̃_LP (cache `d_SD`, notation `natural_front_distance_sd`): distance to the
  nearest front point in first-cousin-null SD units; that point can differ
  from P*.
- z_T (`natural_travel_z`) and z_S (`natural_state_z`): the natural lineage's
  travel and cell-state costs as z-scores against the first-cousin null.
- d_CP explodes as a subtree's front span collapses (ABplpa 64; leave-one-out
  range 50-358), one reason for the subtree floor below.

## Subtrees, apoptotic cells and the cohort (Track D)

**Subtree floor (author, 2026-11-02).** The back-end caches keep the 12-cell
floor (`PRIMARY_MIN_CELLS = 12`, 42 subtrees). The manuscript shows only
subtrees of at least 24 cells (`SUBTREE_FLOOR = 24` in
`publication/adapters/terminal.py`): P0, AB, ABa, ABp, P1, EMS, ABal, MS, ABpl,
ABpr, ABar, ABprp, ABplp, ABalp, ABara, MSa, P2 and MSp. A subtree is resolved
when its first-cousin null shuffles at least 12 cells and its front spans at
least 1 null SD on both axes (`TINY_SPAN_SD`); the floor is the smallest size
above which every subtree is resolved. The largest unresolved subtrees are
ABala (22 cells, null on 9) and ABprpa (21, state span 0.91 SD); no subtree
has 23 or 24 cells. The floor was not moved to drop MSp or ABplp. The build
checks it against `compare_20261015`'s `subtree_metrics.csv`
(`publication/tests/test_terminal_floor.py`).

Why: readouts measured from the front (u, d_LP, d̃_LP, d_CP) can be decided by
one cell at 12-36 edges, while z_T is stable and z_S is stable unless null
support is 11 cells or fewer. The twin correlation of u is 0.42 at 24 cells,
0.49 at 48 and 0.62 at 96, so the text compares no u values between subtrees.

**Claims.** Every subtree of at least 24 cells favours travel (u < 0.5),
including P2, which holds the C and D lineages: all 18 have u < 0.5 (highest
MSp 0.38; ABalp and P2 at 0); at the 12-cell floor 41 of 42 do. Six disjoint
subtrees (ABal, ABar, ABpl, ABpr, MS, P2) cover 273 of 275 cells. 11 of 18 are
off their front; ABplp is farthest (d_LP 0.061), then MSp (0.046) and ABpl
(0.027). d_LP < d_CP in all 18. C (14 cells, resolved, u 0, on its front) and
D (12 cells, null on 8, unresolved) need no exception.

**ABplp and one apoptotic cell.** ABplp's distance from its front comes from
the endpoint of one apoptotic cell, ABplpppapp: holding that endpoint at the
cell's birth position, or dropping the cell, puts ABplp on its front, while
the same change to its other deaths (ABplpappap, ABplppaaap) does not. Matched
living controls: 0 of 1,000 draws (p = 0.001, 119 distinct control sets;
matching is weak, controls are one division deeper and born 23-68 frames
later). Its endpoint lies farther than its mirror ABprpppapp's in every embryo
(8.9/5.7, 4.8/3.4 and 7.0/4.4 µm). Removing the living ABplpppaaap or
ABplppppapa also closes the gap. The paper must not call this an artifact.

**Apoptotic cells stay in the analysis** (author, 2026-10-21). 30 of the 275
cohort cells die. Dropping them takes d̃_LP from 1.11 to 0.57, against a
matched-control median of 0.59 (p 0.47); holding their endpoints at birth gives
0.49 (p 0.31). The departure from the front therefore sits in late-born, deep
cells in general, not in deaths. No death times exist; the `as_is` and
`birth_endpoint` variants bracket any death-time endpoint, and many endpoints
are corpse positions.

**Cohort (author, 2026-11-09).** 46 cells end embryogenesis undivided but are
internal in the reference tree (10 E, 11 each in ABar, ABpl and ABpr, 3 in
MS); `data/embryonic_terminals.txt` was never used. Adding them (321 edges)
gives d_LP 0.031 instead of 0.015 and the lineage stays far better than its
first-cousin null; the 275-edge cohort was kept. Numbers and run are in
`publication/BACKLOG.md`.

**Cell keys.** Our key calls ABplpapppap "RECT HYP" where WormAtlas says K′
(whether this changes the fate-only variant was not checked); ABprpappap gives
rise to RIS and DB4.

**Fate classes (2026-12-06).** Every grouping of terminal cells by fate uses
`fate_classes.py` at the repository root: the labels the protein-selection classifier is
trained on (`expression_embedding/elegans_protein_feature_ranking.py`, schema D), so the
selection of the 20 proteins and everything downstream share one standard. The 275 cohort
cells fall in ten classes (neuron 86, muscle 59, epithelium 53, programmed death 32,
alimentary 20, glial 15, excretory 4, other 3, reproduction 2, mesoderm 1; the 494 cells the
classifier is trained on: 167, 110, 64, 76, 21, 40, 4, 9, 2, 1). The two tail-spike cells
(ABplppppppa, ABprppppppa, WormBase type `tail`) are programmed deaths. The hash-pinned
`subtree_analysis.build_type_map` kept them as a class `tail`, because neither is on the
apoptotic list it checks against; the authors chose the classifier's label anyway, since every
task that groups cells by fate must agree, even on two cells (2026-12-06). The old map stays unchanged for its
own caches (the subtree summary's `entropy_nats`, which the publication adapter recomputes)
and the backlog cross-species run; new code imports `fate_classes`. On 2026-12-06 the Figure 5
caches of the primary run were recomputed in place (programmed death 30 -> 32 cells; only
its rows changed). The checkpointed files are kept in
`validation/fate_classes_20261206/`, which the pre-organization check reads. The C. briggsae
run became `af16_196_zscore_20261206`: same fronts, with fate-class labels in its cell
manifest. Tests: `test_fate_classes.py`.

Left-right symmetry left the paper on 2026-11-02; its reviewer defense
(mirrored pairs, simulated twins, mirror geometry) is summarized in the
backlog.

## Figures in the manuscript set

| Figure | What this package supplies |
|---|---|
| 2 | Global front, nested cousin shuffles and full-random null of the primary run |
| 3 | Lineage similarity along the global sweep; rewiring at T, M and S (assignments replayed from the global analysis) |
| 4, Table 1 | Canonical metrics of the 18 subtrees of at least 24 cells, with the Track D runs |
| 5 | Cell-type lineage similarity, within-type fronts and the type-restricted aggregate (`fig6a_*`, `fig6bc_*` caches) |
| 7 | *C. briggsae* RNA, AF16 3D, from the cross-species run |
| S1 | The 4,816 S3 projections (four travel geometries) |
| S2 | Track A criteria run |

S1 measures travel in embryos 1–3 (A–C) and the pooled geometry (D). Color
identifies the source of optimization, solid lines the native front, dashed
lines transferred assignments, and X natural lineage. Every panel evaluates
all four saved 301-solution sweeps unchanged; its inset uses the same
coordinates. Overall front shapes are similar; near natural lineage, pooled
assignments form a compromise closer to each native front than assignments
transferred from another embryo. The pooled optimum's advantage in its own
objective alone is not independent support for pooling. Framing (author):
a shared global shape, local optima that depend on tracking and a pooled
compromise; keep the holdout result; claim neither isolated tracking error nor
a "correct" geometry. Fronts look alike while parent identities vary:
mixed-weight biological-parent agreement is about 0.76–0.79, and pure-travel
transfer penalties are much larger.

Development record (descriptive only; not the reason pooled travel was
adopted): the natural lineage lies on the sampled front in 16/43 subtrees
(legacy), 15/42 (matched) and 27/42 (pooled); global d_LP 0.0204, 0.0204 and
0.0150; maximum retention 0.8194, 0.8073 and 0.8327. At equal state cost,
pooled travel lowers mean travel by 2.984% but raises embryo 3 by 0.127%;
minimax lowers it by 2.334% with all three embryos lower (data only in the
development-outputs archive).

## Cross-species terminal comparison (2026-09-30)

`cross_species_analysis.py` builds CE protein, CE RNA and CB AF16 RNA on the
same **187 terminal parent--child edges**, with identical biological-parent
capacities and endpoint displays. Run:
`output/runs/cross_species_terminal_v1/pooled_comparison_20260930/`. The
manuscript set uses its *C. briggsae* RNA 3D front as Figure 7; the
comparisons with *C. elegans* (released Figures 8 and 9, family
`terminal-cross-species`) are in the backlog since 2026-11-10.

- CE uses the published three-embryo pooled matrix restricted from 275 to
  187 edges, retaining the original 275-edge normalization totals. Protein
  and RNA use identical travel matrices. The CE RNA-covered three-embryo
  cohort has 217 edges before CB matching.
- CB pools the two AF16 embryos at cutoffs 148/156. Fixed denominators are
  their natural totals on the 196-edge shared tracking/RNA reference before
  CE matching. Pooling averages normalized candidate-edge distances.
- The frozen protein panel and shared RNA 20-TF panel use the existing
  representations and cosine distance. Annotation `Missing` flags remain
  descriptive; their measurement meaning is unresolved.
- Exact first-cousin moments are computed on each pooled matrix, preserving
  dependence induced by applying the same assignment across embryos. The
  optimizer uses those SDs and 301 weights. A nested 1,201-weight check is
  saved for all six configuration/geometry combinations: maximum retention is
  unchanged, distances change by < 5e-16 and u by < 1.2e-7. Tied optima are
  not enumerated.
- XY recomputes pairwise distances and fixed reference totals on the same
  275/196 reference cohorts, then recomputes pooled matrices, nulls, optima,
  and endpoint coordinates. It is a separate projection sensitivity.

The run's `analysis/` holds raw matrices, assignments
(`assignments_and_costs.npz`, including each single embryo's optima),
fronts, metrics, exact null moments, null samples, coverage, normalization
reference edges, source hashes and transform metadata; `validation/replay.json`
replays 13,828 assignments and checks 20 source hashes.

| d_LP, maximum retention | CE protein | CE RNA | CB RNA |
|---|---|---|---|
| 3D | 0.0099, 0.8717 | 0.0107, 0.9198 | 0.0311, 0.7380 |
| XY | 0.0196, 0.7594 | 0.0494, 0.6471 | 0.0411, 0.6524 |

XY reverses the order of CE RNA and CB, so the comparison supports no species
ranking and no modality claim.

`cross_species_partitions.py` (`python -m terminal_pareto.cross_species_partitions`)
writes `analysis/partitions/` of the same run for the backlog sketches: 25
subtrees (at least 12 matched edges) and 4 cell types (`MIN_TYPE` 15), with
retention by type along the cached sweeps and no new solves; P0 reproduces the
cached comparison exactly. Alimentary's within-type first-cousin null has
zero variance, so it uses full-random scaling and has no d_CP.

```bash
# Generate a new numerical run (an existing completed run is never overwritten).
python terminal_pareto/cross_species_analysis.py --run-id YOUR_NEW_RUN_ID

# Replay every assignment and check source/cache hashes.
python terminal_pareto/cross_species_analysis.py --verify-only
python -m unittest terminal_pareto.test_cross_species_terminal
```

The *C. briggsae* 3D caveat belongs in captions, not plot titles: traditional
embryo-tracking techniques have limitations, particularly for z-axis
measurements. Stage alignment and RNA measurement provenance remain
unresolved. Endpoint displays compare relative front shapes and proximity; raw
costs and reference cohorts remain explicit. Protein/RNA panels differ, and
tracking embryos share molecular data.

**The *C. briggsae* z axis and RNA panel (found 2026-11-23, Figure 7 rerun 2026-11-30).**
`pooled_comparison_20260930` counts one z slice as one xy pixel:
`data_loader.load_briggsae_tracking` returns raw coordinates (z as a slice
index, x and y in pixels) and `spatial_matrix` takes Euclidean distances on
them. z carried about 1% of the squared terminal-edge displacement, against
about 27% in *C. elegans* (whose diSPIM tracks share one 0.1625 µm grid), so
its "3D" travel was close to an XY projection. Its RNA panel also came from a
classifier trained on internal cells (below).

**Figure 7 since 2026-11-30: *C. briggsae* alone on 196 edges.** The paper no
longer compares the two species cell by cell (supervisor, 2026-11-30), so
`briggsae_terminal.py` (run `briggsae_terminal_v1/af16_196_zscore_20261130`,
read by `publication/adapters/terminal.briggsae`) drops the match to the
*C. elegans* cohort and keeps every terminal edge whose two cells are tracked in
both AF16 embryos and have RNA profiles: 196 terminal cells and 124 parents (210
and 213 in the single embryos), the cross-species run's normalization reference.
Every step follows the *C. elegans* method, so the Methods can say so (author,
2026-11-30): positions in µm as below; travel normalized by each embryo's natural
total over the 196 edges and averaged over the two embryos; each factor's RNA
level z-scored across all 1,063 *C. briggsae* profiles (sample s.d.), as
`s3_zscore.csv` is for protein; cell state the cosine distance over 20 factors
ranked on those z-scores of the 444 *C. briggsae* leaves with the protein
ranking's model (`cross_species_rna_feature_ranking.py --species briggsae`,
`results/briggsae_rna_zscore/`; five-fold accuracy 0.97 against 0.41 for the
majority class, inflated because the 444 leaves carry 120 distinct profiles;
8 of the both-species panel's 20 factors stay). A test checks the z-scoring
against the protein notebook's. Sweeps, nulls and the dense grid are
`cross_species_analysis.write_analysis`; the module has its own replay
validator. Its reproduction gate rebuilds the inputs with the both-species panel
on stored RNA values and requires the 196-edge matrices, restricted to the 187
shared edges, and the normalization totals to equal the *C. briggsae* entries of
`pooled_comparison_um_20261130` exactly (also a unit test).

On stored RNA values (0 to about 42,000) one factor holds over 80% of the
squared norm of 160 of the 196 terminal cells' panel vectors, so the cosine
mostly tracked the most expressed factor; the protein Methods z-score for that
reason. Superseded: `af16_196_um_20261130` (stored values, panel ranked on
log1p values; set `v2_release_20261130c`, commit 6378b33).

`cross_species_calibrated.py` (run
`cross_species_terminal_v1/pooled_comparison_um_20261130`) is the 187-edge
cross-species comparison in µm, which Figure 7 read before (sets
`v2_release_20261130` and `v2_release_20261130b`) and the backlog cross-species
figures read now (`publication/adapters/terminal.cross_species`). It runs
`cross_species_analysis.load_inputs` with two loaders replaced, so the cohort,
the 196-edge normalization reference, sweeps, nulls and replay validation are
unchanged code (`cross_species_analysis.py` and `data_loader.py` stay
hash-pinned):

- **Voxels in µm.** *C. briggsae* positions are converted with `CB_VOXEL_UM`:
  0.44 µm per z slice (`data/c_briggsae/yiming/metadata.csv`) and 0.09 µm per
  xy pixel (Yiming Ma, confirmed 2026-11-30). Travel is normalized per
  embryo, so only the ratio (4.9) changes the analysis; XY results equal
  those in pixels. Other voxel sizes are a new run with `--z-um`/`--xy-um`.
- **The AF16 z step is 0.44 µm** (confirmed 2026-11-30). With 0.09 µm pixels
  the six she-1 embryos are as deep (21.6-27.3 µm) as their short xy axis
  (22.9-23.8 µm), while the two AF16 embryos of Figure 7 are wider in xy
  (short axis 27.5-29.2 µm, long 41-45 µm against 35-39) and only 12.8-15.0
  µm deep. With the step confirmed, that shallow depth comes from the embryos
  themselves (likely flattened in mounting; the volume, about 17,000 against
  21,000 µm³ for she-1, fits), not from the voxel size. The runs' limitation
  strings still mention it; they are part of the hashed run records.
- **RNA panel.** The top 20 of `expression_embedding/cross_species_rna_feature_ranking.py`
  (`results/cross_species_rna_terminal/`), fitted on lineage leaves only (444
  profiles per species) as for the *C. elegans* protein panel. The notebook
  panel (`cross_species_rna_linear`) was fitted on 1,142 profiles, 424 of them
  internal cells whose leaves share one class; 11 of its 20 factors stay.
- **Reproduction gate.** Unit voxels with the notebook panel rebuild all 22
  cost-matrix pairs and the normalization totals of `pooled_comparison_20260930`
  exactly (also a unit test).
- **Superseded:** `pooled_comparison_calibrated_20261130` (z x 5 pixels, same
  panel; set `v2_release_20261130`) validates only with the module of commit 261fe53.

| 3D, base cohort | d_LP | d_CP | u | max similarity |
|---|---|---|---|---|
| CB, `pooled_comparison_20260930` | 0.031 | 0.147 | 0.33 | 0.74 |
| CB, z x 5, notebook panel (exploratory) | 0.016 | 0.159 | 0.16 | 0.85 |
| CB, z x 1, terminal panel (exploratory) | 0.036 | 0.153 | 0.28 | 0.65 |
| CB, z x 5 (superseded run) | 0.022 | 0.127 | 0.13 | 0.80 |
| CB, µm run (0.44/0.09, terminal panel) | 0.022 | 0.128 | 0.12 | 0.80 |
| CB alone, 196 edges, both-species panel (exploratory) | 0.021 | 0.121 | 0.12 | 0.81 |
| CB alone, 196 edges, log1p CB panel, stored values (superseded run) | 0.014 | 0.159 | 0.24 | 0.92 |
| **CB alone, 196 edges, z-scored RNA and panel (Figure 7)** | 0.011 | 0.195 | 0.07 | 0.82 |
| CE RNA, µm run (terminal panel) | 0.014 | 0.132 | 0.17 | 0.87 |
| CE protein (unchanged) | 0.010 | 0.121 | 0.25 | 0.87 |

Exploratory scan of the ratio with the terminal panel (CB 3D, 1,200 weights):
d_LP 0.033, 0.022, 0.008, 0.010, 0.043 for 4, 5, 6.3, 8, 10 pixels per slice
(301 weights agree except at 8, 0.059), always far below d_CP (0.11-0.16); the lineage
sits at travel 0.013-0.019 in endpoint coordinates, beside the steep end of
the front, where the front's points are sparse.

Not rerun: the partial forest (`full_tree_pareto/cross_species_analysis.py`,
backlog 7C and the full-tree cross-species family, 187 matched cells; 7C's
caption says so) and the Track A feature survey, which still read the notebook
panel and z in slices.
The partial forest's run is hard-coded in `layer_hourglass` and `layer_stages`,
whose own runs feed Figure 6, and backlog 7C shares Figure 6B's d_LP axis, so
rerunning it means new Figure 6 runs as well.

The cohort alone barely moves the result (196 against 187 edges with the same
panel); the cell-state panel and scaling move it more, with the lineage always
far closer to the front than the null mean. XY, Figure 7 run: d_LP 0.054, d_CP
0.195, max similarity 0.56.

```bash
python expression_embedding/cross_species_rna_feature_ranking.py
python expression_embedding/cross_species_rna_feature_ranking.py --species briggsae
python -m terminal_pareto.cross_species_calibrated --run-id pooled_comparison_um_20261130
python -m terminal_pareto.briggsae_terminal --run-id af16_196_zscore_20261130
python -m terminal_pareto.briggsae_terminal --verify-only
```

## Cell-state representation (Track A, 2026-10-14)

Two compute-only add-ons support the choice of expression representation
behind the cell-state cost. The methods, parameters and results are in
[`METHODS_cell_state_representation.md`](METHODS_cell_state_representation.md),
written as the basis of the publication's methodology subsection; Figure S2
shows the selection. The rule is that the front is the outcome, never a
selection input.

- `feature_sensitivity.py` (A1, run `output/runs/feature_sensitivity_v1/survey_20261014/`)
  places the classifier top-k, bottom-k and bottom-k-within-HV-pool sets
  among 200 + 200 random sets for k in {5, 10, 20, 30}. It covers protein on
  275 edges and CE protein / CE RNA on the 217 RNA-covered edges, in 3D and
  XY.
- `representation_criteria.py` (A1b/A2, run `output/runs/representation_criteria_v1/criteria_metric_20261014/`)
  scores top-20, HV-pool and whole-panel candidates without the front:
  - sibling separation (fate discrimination);
  - lineage memory (same-type similarity by lineage distance, against a
    within-type shuffle);
  - measured vs fate-only fronts (children as fine-type means).
  - every criterion and front for cosine and Euclidean (A2, paired seeds).

  Protein uses the 275 primary edges. CE and CB RNA use the 187
  cross-species edges.

Both runs start only after the published top-20 metrics are reproduced. The
criteria run also reproduces the notebook's sibling separation. The outcome
is to keep the published top-20 sets, and protein remains the *C. elegans* gold
standard. RNA, which is resolved by type, is limited to the terminal
cross-species comparison. The fate-only front is the control for lineage
memory. Cosine replaced Euclidean everywhere because with Euclidean a few
highly expressed TFs dominate raw RNA (CE z_S −0.25 against −3.14 with
cosine).

```bash
python terminal_pareto/feature_sensitivity.py --run-id NEW_ID        # survey; --verify-only to replay
python terminal_pareto/representation_criteria.py --run-id NEW_ID    # criteria; --check-only runs the gates
python -m unittest terminal_pareto.test_feature_sensitivity terminal_pareto.test_representation_criteria
```

In a git worktree the context cache key (an absolute tracking path) differs,
so both modules check matrix and source hashes instead of the context
manifest. `data/embryo*` must be real copies there, not links.

## Simulated-embryo negative control (planned 2026-12-03, run 2026-12-07, closed 2026-12-18)

Question (author and colleagues, after the 2026-12-02 group talk): does plain cell division
with neutral, local inheritance already put a lineage close to its Pareto front? A simulated
embryo grows from a zygote to 500 cells; every cell alive at the end is terminal, and the
unchanged terminal analysis (`cross_species_analysis.analyze`, exact first-cousin scaling, 301
weights) runs on the edges from each terminal cell to its mother.

**Status (closed 2026-12-18).** Decided by the author and supervisor on 2026-12-17/18: the paper
takes a methods framing and presents one simulation result, a calibration of the front
coordinates, in the supplement. The entries below remain the full record.
- **In the paper (supplement):**
  - the lineage-time state model (whole-cohort check, run `cohort_check_20261208`);
  - its strength sweep (`time_sweep_20261218`).
  - The supplementary figure is Figure S3 of `publication/v2`. It reads the sweep and a
    representative embryo (`simulated_embryo_example.py`, run `example_embryo_20261218`: the
    embryo with the lower-median front fraction at the fitted strengths, seed 24, f 0.00045,
    u 0.45, gated against the sweep to 2e-14).
- **Kept for a follow-up study** on the mid-embryo layers and gastrulation (`publication/BACKLOG.md`,
  Parked analyses):
  - Figure 6 layers against per-layer calibrations (`layers_20261215`);
  - chimeras (`chimera_20261215`);
  - inward movement in 28 embryos (`inward_replication_20261215`);
  - the 105- and 210-protein layers (`layer_panels_20261215`).
- **Closed and kept for reviewers:**
  - AR(1), cell types, positional field, early exit and fate switch;
  - the AR(1) strength sweep;
  - pairwise swaps;
  - fate maps and panel-matched recognition.
  - Every added ingredient kept simulated lineages near their front.
- **Explainer page and scratch scripts.**
  - The explainer page is `simulated_embryo_v1/explainer_page/` (git-ignored; `build_page_data.py`
    writes `data.json`), shared as a private artifact.
  - The exploratory scripts cited below are git-ignored: `cohort_check_20261208/exploratory/`.

- **Model** (author's decisions 2026-12-07: AR(1) state, calibration to per-edge costs plus a
  grid, random timing only, all edges). A spherical shell with the eggshell's volume (R 17.78
  um), soft spheres whose volume halves at each division (packing fraction 0.65; 1.5-2.4 um at
  the end). Overdamped mechanics: repulsion where cells overlap, an inward force at the shell,
  Brownian noise with diffusivity D. Daughters sit one daughter radius either side of the mother
  along a random axis. Cycle 40 time units with 15% lognormal variation; the run stops just
  before the division that would exceed 500 cells (237 mothers with two terminal daughters, 26
  with one; real 103 and 69). Travel runs from the mother's position at division to the terminal
  cell's position at the end, as in the tracking data. Cell state: 20 features, daughter = rho *
  mother + sqrt(1 - rho^2) * noise, z-scored over all cells, cosine cost.
- **Calibration** on 20 separate embryos, from the real per-edge costs only: D = 0.115 um^2 per
  time unit gives the real single-embryo travel median (2.39 um; D = 0 already gives 1.89 um from
  the division offset), rho = 0.60 the real cell-state median (0.393). Grid: D/2, D, 2D times
  rho 0.79, 0.60, 0.32 (state-cost medians at the real quartiles 0.21, 0.39, 0.68). The same 50
  embryos (tree, timing, noise) are used in every setting. A gate first recomputes the Figure 5
  metrics with the same readout code (exact to 1e-15); the real references are the pooled
  lineage and each embryo alone.
- **Result at the matched setting** (median [5-95%] of 50 embryos; real pooled, then single
  embryos): d(L, P*) 0.001 [0.000-0.003] against 0.015 (0.013-0.029), all 50 closer than the
  real lineage. d(C, P*) 0.71 [0.63-0.85] against 0.136, so the cousin shuffles sit farther from
  the front. u 0.44 against 0.24. Similarity to the lineage at the travel optimum 0.66 (real
  0.71; 0.58-0.64), at the cell-state optimum 0.54 (0.19), maximum 0.996 (0.83).
- **Grid.** d(L, P*) stays at or below 0.008 in 8 of 9 settings, every simulation closer than the
  real lineage. Only the weakest-signal corner (2D, rho 0.32: similarity 0.45 at the travel
  optimum, 0.08 at the state optimum, both below the real) puts simulations farther: 0.032
  [0.027-0.039], all 50. u runs from 0.10 to 0.90 with the relative signal strength.
- **Edge-level correlation** (Q1). The neutral lineage has travel/state Spearman about 0 (+0.01;
  the two costs are independent given the tree), its cousin shuffles +0.38 to +0.62 (medians),
  and no first- or second-cousin shuffle is as low in any setting (real: 11% and 0.5%). The real
  lineage's drop below its shuffles is therefore what neutral inheritance gives; it is not
  evidence of a compromise. The full-random medians are about 0 (+0.01 to +0.07; real +0.23):
  the simulation has no global coupling of position and state.
- **Reading** (fixed in advance). Simulated lineages sit at least as close to their fronts as the
  real one, with cousin shuffles at least as far away: closeness to the front comes free with
  local division and inheritance. The real lineage is not closer than the simulations; it is
  farther in every setting but the weakest-signal corner. The simulated embryo has its own
  terminal outcome, so, like the neutral-inheritance calibration (`publication/BACKLOG.md`,
  Parked analyses), it calibrates what the readouts can show and is not a null for the paper's
  question; the two agree.
- **Mismatch left.** The simulated lineage stands out more from its first-cousin null (natural
  z about -15 in both costs; real -9.1 travel, -4.8 cell state, about -12 and -6.5 after scaling
  275 to 500 edges): in the real data a cousin's mother is nearly as similar in state as the
  cell's own mother, which AR(1) does not produce. An exploratory check (not in the run) that set
  D and rho so each single-cost optimum keeps the real share of mother edges (D 0.14, rho 0.42;
  0.60 and 0.18 against 0.60 and 0.19) still gave d(L, P*) 0.006 [0.003-0.009], all 50 closer,
  with d(C, P*) 0.45 and u 0.29. Later variants: the real ellipsoidal shell.
- **Variant with terminal cell types** (author's request and decisions, 2026-12-07). Four coarse
  classes from `fate_classes.py` (neural = neuron + glial 101, muscle + mesoderm 60, epithelial
  + excretory 57, other = deaths, alimentary, reproduction 57). In the real cohort sisters share a
  class 68%, first cousins 73%, the 5 nearest cohort neighbours 47% (chance 27%), and class
  explains 17% of the terminal-state variance (unit vectors). A cell's state cost is 0.39 to its
  mother, 0.52 to its aunts (mothers of first cousins) and 1.06 to unrelated mothers; AR(1) gives
  0.40, 0.78, 1.00, so real states persist through progenitor divisions. Model: types drawn with
  the real proportions on the cells alive at a founder count (all four present) and inherited by
  their clones; at the division that makes a terminal cell, 32% of sister pairs split into two
  types (1 - real sister concordance). A noisy spatial field on final positions was rejected
  because its sister and neighbour concordances come out equal. Founder count 5, from a line in
  log founder count fitted to the neighbour concordance. State: AR(1) with rho_p at progenitor
  divisions and rho_t at terminal ones, plus a random 20-vector signature per type in every cell
  from the founders on, with weight w; w to the real type R^2 ("matched", w 0.16-0.23) or twice it
  ("strong", 0.41-0.46), rho_t to the real median edge cost (0.45-0.74). The grid crosses rho_p
  (tied to rho_t, 0.8, 0.95; not fitted) with no, matched and strong types, at the matched D, on
  the same 50 embryos. The tied no-type cell reproduces the first run (to 2e-15).
  - Type structure: sisters 0.68, cousins 0.71 (not fitted; real 0.73), neighbours 0.45 (real
    0.47, about the most founder clones give). Aunt cost falls from 0.78 (tied, no types) to 0.46
    (0.95, strong); the real 0.52 lies between 0.8/strong and the 0.95 settings.
  - d(L, P*) rises with types and persistence from 0.001 to 0.009 [0.006-0.013] (0.95, strong),
    still below the real 0.015 (single embryos 0.013-0.029): every simulation is closer than
    every real reference in 8 settings, and 49 of 50 (48 against embryo3) at 0.95/strong. d(C, P*)
    falls from 0.71 to 0.19 (real 0.136); at 0.95/strong the second-cousin, third-cousin and
    full-random clouds sit at 0.43, 0.69, 2.7 (real 0.37, 0.61, 3.0), and u is 0.31 (0.24).
  - Edge correlation: the lineage stays near 0 (real +0.14). First-cousin shuffle medians fall
    to +0.11 and full-random medians rise to +0.13 (real +0.18, +0.23) as types couple position
    and state. At most 0.1% (median) of first-cousin shuffles are as low as the lineage (real 11%).
  - Reading: types and progenitor persistence move every readout toward the real values, and
    the conclusion stands: the simulations sit at least as close to their fronts, with cousin
    shuffles at least as far. Mismatch left: the lineage still stands out too much from its
    first-cousin null in state (z -10 to -16 against -4.8, about -6.5 at 500 edges), although
    the median aunt cost matches, because real per-cell costs vary more. Real terminal edges also
    couple travel and state change (+0.14), which the simulation, where the two are independent
    per edge, does not.
- **Which lineages sit far from their fronts** (exploratory sweep, 8 embryos, not in a run). Scale:
  d(L, P*) over the full-random cloud's distance, 0 on the front and 1 as far as random wirings
  (real 0.005; single embryos 0.004-0.010). Losing state inheritance alone (rho 0, real travel)
  gives 0.02, the lineage sliding to the travel end of the front; losing positional inheritance
  alone (16 um per edge, rho 0.6) gives 0.06, at the state end. Losing both reaches 0.73, and a
  state set by final position with migration 0.89, where the true mother loses on both costs at
  once. That state model was also the only one to couple travel and state along edges (+0.90 at
  real travel). A fully random lineage (author's request 2026-12-08; scratch, the 50 run embryos'
  trees and timing): daughters are placed at uniform random points in the shell at birth, and rho
  is 0. It sits as far as random wirings, 0.99 [0.97-1.02]; its cousin shuffles are as far (1.00)
  and its natural z is about 0 in both costs. Random placement with inherited state gives 0.08
  (state end), local placement without state inheritance 0.02 (travel end). The distance to the
  front thus measures how well the mother predicts both where and what her daughter is. Raw d(L, P*) also grows when the two costs agree and the front
  shrinks (state set by position at real travel: 3.1, full-random cloud at 59), so it is compared
  across models on this scale.
- **Variant with a positional field** (author's request, 2026-12-08). Every cell reads a smooth
  random field of position where it is (at division for mothers, at the end for terminal cells;
  per feature 8 plane waves of one wavelength): state = sqrt(1 - a) * (types-module state) +
  sqrt(a) * field, z-scored, cosine cost. a is set to the real edge coupling (+0.138, pooled), the
  wavelength to the real spatial structure of terminal state, rho_t and w as before. The spatial
  structure is the neighbour state ratio: median cosine cost to the 5 nearest terminal cells over
  the median over all pairs. It is 0.66 in the real embryos (0.65-0.68), against AR(1) 0.97 and
  types 0.90. The wavelength comes from a scan at 8-64 um (beyond 32 um rho_t hits 0 and the median
  cost cannot be met), interpolated in log wavelength; a prototype with a gridded wavelength had
  shown that the result turns on it. Bases: neutral (tied, no types) and typed (0.95, matched),
  each with no field (reproduces the types run to 2e-15) and the fitted field. Fitted: wavelength
  26 and 25 um (the embryo is 36 um across), a 0.39 and 0.31, rho_t 0.39 and 0.43, w 0.30 (typed).
  - Not fitted, and now at the real values (typed base): the share of the way to the full-random
    cloud is 0.006 [0.004-0.008] (real 0.005; 9 of 50 at or below it). u is 0.28 (0.24),
    maximum similarity 0.81 (0.83), aunt cost 0.53 (0.52), unrelated cost 1.04 (1.06). The neutral
    base gives 0.004, 0.31, 0.86, but an aunt cost of 0.70.
  - Not reproduced: how well the mother is recognised by state. Similarity at the cell-state
    optimum is 0.40 (neutral base 0.44; real 0.19), natural state z -12.7 (-14.8; real -4.8, about
    -6.5 at 500 edges). The cousin clouds stay too far from the front: d(C, P*) over the
    full-random cloud's distance is 0.10 against 0.045 (types alone 0.08). First-cousin shuffles
    couple travel and state more than real ones (median +0.39 against +0.18), and none is as low
    as the lineage (real 11%).
  - Raw d(L, P*) reverses: 0.040 [0.024-0.054] (typed), all 50 farther than the real 0.015, because
    the field makes the two costs agree and shrinks the front (full-random cloud at 6.2 against
    3.0). Whether the real lineage is closer or farther than neutral development in raw d(L, P*)
    therefore depends on the model, as in the neutral-inheritance calibration.
  - Reading: neutral inheritance with types and a positional field reproduces where the real
    lineage sits relative to its front, with no optimization in the model. It is calibrated on
    per-edge costs, type structure, edge coupling and the spatial structure of state. No model so
    far reproduces how hard real daughters are to tell from their cousins by state. Measurement
    noise in the stitched reporter profiles is the next candidate to check.
- **Whole-cohort check** (requested by the author's supervisor, 2026-12-08). The question: does the
  simulated terminal cohort resemble the real embryo in how state and type are spread across the
  whole embryo, not only on the calibrated edges? The same statistics were computed on the real
  275 cells (positions from each tracked embryo) and on 275 cells of each simulated embryo. That
  sample is the types module's neighbour subsample; values are medians of 50. The four field-run
  settings were regenerated from its provenance; a gate gives its edge coupling and neighbour
  state ratio to 1e-16.
  - Matched by the earlier models: type composition, same-type share among the 5 nearest cells
    (0.45 against 0.47), state similarity among spatial neighbours with the field (rank 1-5: 0.66),
    distant relatives (path 13-20: 0.92-1.0 against 0.90-0.97), and the aunt cost (typed).
  - Not matched: close relatives and time. In the real data sisters sit at 0.25 (median 0.19)
    and first cousins at 0.44; the models give 0.58-0.65 and 0.65-0.87 (mean cosine cost by
    path length, as in Figure 1D). Real states also change fast up the tree: a terminal cell is at
    0.39 from its mother, 0.89 from its grandmother and 1.14 from its great-grandmother, while
    sister mothers sit at 0.12. Same-time relatives are nearly identical, and the same lineage a
    generation apart is not; no Markov model along the tree gives both. Real type patches are
    smaller (same-type share among neighbours 21-40: 0.29 against 0.36). Real states vary in
    fewer directions (participation ratio 10.9 against 15-19; first component 20% against 8-13%).
  - A lineage-time state model built for the relatedness structure. Every cell's state is drawn
    jointly with correlation rho_L ** path * exp(-(dt / ell) ** 2), where t is the middle of the
    cell's life in cycles. rho_L 0.92 is set to the real median sister cost, ell 1.32 cycles to
    the median edge cost. It reproduces sisters 0.21, cousins 0.39, the relatedness curve,
    grandmother 0.99, sister mothers 0.22, the aunt cost 0.55 and the pairwise cost quantiles, and
    gives edge coupling +0.23 without a field (cells that lived longer both moved and changed
    more). Its lineage still sits on its front: front fraction 0.00045 [0.0001-0.001], all 50
    closer than the real 0.005. It lacks the field's spatial structure (rank 1-5: 0.87).
  - Mother recognition, broken down. The own mother is the closest mother by state for 16% of real
    cells and 36-54% in every model. Aunts and the mother's cousins sit closer equally often in
    real and simulated data (0.22 and 0.24 per real cell). The gap is unrelated mothers: 10% of
    other mothers are closer in the real data against 1.6-2.8% in the models. It is largest in
    two fates: epithelium (53 cells, median edge cost 0.79, own mother closest for 4%) and
    programmed deaths (32, 0.53, 0%); but neurons and muscle (19%), glia (27%) and alimentary
    cells (30%) also fall short of every model. The two fates change state sharply at their last
    division toward states that unrelated mothers resemble. The early-exit run below tests a fate
    switch; measurement noise is the alternative.
  - Reading: making the cohort's state structure realistic does not move the lineage off its front.
    The departure that remains is fate-specific.
  - Cell-age check (exploratory, 2026-12-09; prompted by the lineage-time model's coupling without a
    field). Age at measurement of a real terminal cell = cutoff minus its first tracked time point,
    averaged over the three embryos. Spearman partial correlations of travel and cell-state cost
    over the 275 edges, with the ranked controls regressed out:
    - Real: the edge coupling +0.138 falls to +0.028 with age held fixed, and to +0.028 with age
      and the mother's cycle length. Age correlates with travel (+0.50) and with cost (+0.23).
    - Simulated, 20 embryos (seeds 0-19), age and mother's cycle held fixed: types + field +0.146
      [0.056-0.208] (unadjusted +0.167); lineage-time +0.010 [-0.040-0.072] (unadjusted +0.213).
    - The coupling comes from epithelium and programmed deaths. Without them it is -0.075 (partial
      -0.058, 190 edges); among the remaining cells age still tracks travel (+0.31) but not cost
      (-0.07). These two fates are the oldest at measurement: median 67 and 32 tracking time points
      since birth, against 9 (neuron), 21 (muscle), 18 (alimentary).
    - Reading: the real travel-state coupling is an age-and-fate effect, not positional. The field
      model reproduces the number for a different reason; the field still uniquely reproduces the
      neighbour state ratio. No simulated terminal cell is much more than one cycle old, because
      every cell divides until the end; the models have no clone that stops dividing early.
      Scripts: `simulated_embryo_v1/cohort_check_20261208/exploratory/lifetime.py` and
      `age_fate.py` (git-ignored output folder; about 1 minute).
- **Early exit and a fate switch (author's request, 2026-12-09).** `simulated_embryo_exit.py`;
  model, knobs and checks in its docstring. Growth: epithelial founder clones stop dividing at
  generation 8 (one fewer, as real epithelium); at divisions into generation 8 elsewhere one
  daughter becomes a programmed death with probability p and stops (80% of simulated deaths end
  without a sister, real 78%); the run ends at a fixed time, the mean time a standard embryo
  reaches 500 cells (about 395 cells remain). State: the types model (rho_p 0.95) with a death
  switch (rho_death at a death's birth) and a post-birth drift of epithelial cells,
  c = exp(-age / tau). Fitted on 20 calibration embryos: p 0.50 (share of deaths 11.6%),
  epithelial founder weight 2.8 (share of epithelial cells 20.7%), D 0.080 (median travel),
  tau 1.08 cycles (epithelial edge cost 0.76), rho_death 0.74 (death edge cost 0.53), rho_t 0.78
  and w 0.15 (overall edge cost, type R^2). The "types" rows reproduce the cohort run's typed/none
  rows (gate 1.8e-15). Results, medians of 50 embryos [5-95%], full model against real:
  - Fitted or following from the fit: epithelial own-mother recognition 6% [3-12] (real 7%,
    coarse epithelial class with excretory); edge coupling +0.22 [0.09, 0.30] (real +0.14), from
    the age-driven drift.
  - Tests that pass: epithelial age 1.17 cycles (real 1.15); coupling with age and the mother's
    cycle held fixed +0.00 [-0.08, 0.09] (real +0.03; every model is near 0 here); front fraction
    0.0023 [0.00075, 0.0054] (types 0.00088, early exit without switch 0.00083; real 0.005).
  - Tests that fail: own mother closest 42% [34-46] (real 16%); other cells 55% (real 22%) with
    the same edge cost (0.32, real 0.30); deaths 23% (real 0%) and 1.45 cycles old (real 0.56);
    coupling without the two fates +0.05 [-0.06, 0.16] (real -0.08); sisters 0.60 (0.19) and
    participation 16 (10.9) unchanged.
  - Reading: the two fates and their age account for the travel-state coupling without a field.
    Weak own-mother recognition is not theirs alone: it runs through every real fate, because
    unrelated real cells are closer to each other than any model makes them. The fitted D also
    sets the front fraction: in the page's seed-0 embryo f rises with D for every model
    (inheritance only 0 at D = 0, 0.0003 at D*, 0.006 at 4 D*).
- **Is the calibration circular? (author's question, 2026-12-09).** `simulated_embryo_strength.py`,
  run `strength_sweep_20261210`. Every model is fitted to two per-edge magnitudes of the real
  lineage, the median travel (through D) and the median state change (through rho), never to the
  front fraction; but f depends steeply on those two. Sweep of the inheritance-only model on 20 of
  the neutral run's embryos: D at 0, 1/2, 1, 2 and 4 D*, by rho at 0, 0.2, 0.45, 0.7, 0.9, 0.95
  and the three calibrated values. It reproduces the neutral run's d_LP and d_full_random on the
  180 shared settings (largest relative difference 7e-13). Many embryos sit exactly on their front
  (f = 0), so means over embryos are reported.
  - At D*, f is 4e-7 at the state cost of the real lower quartile (95% of embryos on the front),
    0.00018 at the real median and 0.0062 at the upper quartile. At the real median state cost it
    is 7e-7 at D = 0, 0.00006 at D*/2, 0.0011 at 2 D* and 0.0050 at 4 D*. A neutral lineage as far
    from its front as the real one (0.005) needs a state cost of about 0.65 at the real travel, or
    about 4.3 um of travel per edge (1.8 times the real) at the real state cost.
  - At the real strengths the calibrated models span 0.00027 (inheritance only) to 0.0063 (types +
    field), means of 50 embryos. The real 0.005 lies within that range: farther from its front than
    six models, closer than types + field. Which side of the models it falls on depends on the
    model.
  - Reading: a calibrated model tests whether a lineage with inheritance of the observed strengths
    needs optimization on top to sit this close to its front; it does not. It cannot test whether
    the strengths themselves are optimized, because a model fitted to them takes that closeness
    over. The fixed-outcome shuffles stay the hypothesis tests; the simulations are calibrations.
- **Supplementary calibration: lineage-time strength sweep** (decision of the author and
  supervisor, 2026-12-17/18: the paper presents one calibration, in the supplement, with the
  lineage-time state model). `simulated_embryo_time_sweep.py`, run `time_sweep_20261218`; design
  fixed before the run (module docstring).
  - Setup:
    - the cohort run's 50 embryos;
    - D at 0, 1/2, 1, 2 and 4 D*;
    - ell at rho_L* (sisters 0.17-0.21 at every level) at 0.25, 0.5, 0.75, 1, 2 and 4 cycles, with
      no time decay, and fitted to the real edge-cost quartiles (2.35, 1.32 and 0.82 cycles).
  - The gate reproduces the cohort run's lineage-time d_LP, d_CP, d_full_random and u (6e-13). No
    setting failed; about 10 minutes on 30 workers.
  - f rises as either inheritance weakens.
    - At the real travel, 86-96% of embryos sit on their front up to a state change of 0.25. Mean
      f is 0.0005 at the real median state change, 0.0066 at the upper quartile and 0.027 without
      inheritance from the mother (ell 0.25).
    - At the real median state change, f is 0 at D = 0 (82% of embryos on the front), then 0.0002,
      0.0005, 0.0016 and 0.0063 at 1/2, 1, 2 and 4 D*.
  - The real f (0.005) is reached at a state change of 0.63 at the real travel, or at 4.1 um per
    edge (1.7 times the real) at the real state change. The AR(1) sweep gave 0.65 and 4.3 um, so
    the mapping from per-edge magnitudes to f does not depend on the state model.
  - u runs from 1 (the cell-state end: states barely change, similarity at the state optimum 1.0)
    to 0 (the travel end: no state inheritance from the mother). It rises with D at a fixed ell,
    so it measures how strongly position is inherited relative to state. AR(1) agrees at the real
    travel: 0.45 against 0.46 at the median state change, 0.17 against 0.20 at the upper quartile.
  - Post hoc (not among the readouts fixed before the run): at the real travel and a state change
    of 0.55-0.67, the model also gives the real u (0.31-0.20; real 0.24), similarity at the state
    optimum (0.33-0.16; 0.19) and maximum similarity (0.92-0.84; 0.83). The cousin cloud does not
    match (0.10 against 0.045). Read through the model, the real lineage's coordinates correspond
    to the real travel with an effective state change per division of about 0.6, above the measured
    median of 0.39. This agrees with the weak own-mother recognition above.
- **Edge-level trade-off: pairwise swaps (exploratory, 2026-12-10).** Colleagues asked what in the
  data suggests a trade-off between travel and cell-state cost.
  - Across the 275 real edges the extremes go the wrong way: the 10% of edges with the most travel
    have median cell-state cost 0.74, the 10% with the least 0.34 (Mann-Whitney p 0.01). The
    coupling (+0.14) is the cell-age effect above (+0.03 with age and depth held fixed). Comparing
    edges with each other cannot show a trade-off, which concerns alternative wirings of the same
    cells.
  - Test: swap the children of two natural edges with different mothers, a valid assignment next
    to the lineage, and record the change in total travel and in total cell-state cost. Real pooled
    cohort: of 37,572 swaps, 16 lower travel, 1,344 lower cell-state cost and none lowers both.
    Among first-cousin swaps 27% conflict (one cost down, the other up), and the lineage keeps the
    travel side in 38 of 41.
  - Calibration: the same counts on the seven calibrated models (the cohort run's four field-run
    settings and lineage-time, the exit run's exit and exit+switch), 50 embryos each (seeds 0-49),
    regenerated from the runs' provenances; a gate matches every model's edge coupling to the saved
    rows (1e-16). Fractions are compared within relatedness bins of the two mothers, since the
    cohorts differ in size (275 real edges, about 395-500 simulated). Local swaps (mothers at most
    third cousins), real pooled and single embryos against the models' medians:
    - lower cell-state cost: 16.5% against 0.3% (inheritance only) to 8.5% (exit+switch); all 350
      simulated embryos are lower;
    - conflicts: 17% against 1-9%, all lower;
    - lower travel: 0.74% pooled, within the models' 5-95% ranges; single embryos 1.3-1.6%, above
      every simulated embryo (largest 1.14%). Pooling removes this embryo-specific excess;
    - lower both: 0 pooled (1.2 expected from the two margins); single embryos 3-4 swaps each (2-2.5
      expected), more than nearly every simulated embryo;
    - travel side in conflicts: 96% (single embryos 93-94%) against 36% (inheritance only) to 94%
      (exit+switch).
    The excesses in lower cell-state cost and in conflicts hold in every relatedness bin.
  - Reading: around its own wiring the real lineage is no more optimal than inheritance on either
    cost. Cell state is far less tied to the own mother than any model makes it (the
    mother-recognition gap above), and the conflicts come from that side; resolving them toward
    travel is what the models with types or a fate switch also do. The data give no support for a
    trade-off the lineage balances beyond inheritance, and neither "no swap lowers both" nor the
    conflict side is evidence for one. Measurement noise in the stitched protein profiles could
    produce the state excess; if it does, the test says nothing about state optimization.
  - Scripts: `simulated_embryo_v1/cohort_check_20261208/exploratory/tradeoff_edge_check.py` (real
    cohort) and `swap_counts.py` (`python .../swap_counts.py OUT.csv`; real and simulated counts,
    about 16 s on 28 workers; results in `swap_counts.csv`), git-ignored.
- **Follow-ups: departures, fate maps and chimeras (author and colleagues, 2026-12-15).** Four runs
  follow a manuscript proposal (two departures from the models as the story) and biologists'
  questions (how the models link state to fate; what the missing biology changes). Every simple
  model misses some biology, so some departure is expected and shows only that a model is
  incomplete. Before the last two results were read, each got a rule: the measure named in
  advance and every layer reported; the real value outside the 5-95% range of every relevant
  calibrated model; all three embryos passing where each has its own value; tests designed after
  seeing data marked post hoc and checked independently (for example *C. briggsae*) before any
  claim. These are calibrations, not nulls.
  - **Spatial structure of fates** (`simulated_embryo_spatial.py`, run `spatial_fates_20261215`).
    Real: the 491 leaves of the tracked tree in each embryo (275 terminal cells with their fate, the
    rest with the majority coarse class of their terminal descendants, 79% pure). Simulated: the
    types and exit models' clonal labels (5 founders, a third of sister pairs split at the last
    division); models without labels (inheritance only, lineage-time) and the real embryo also
    through k-means state clusters (k = 4). Statistics in principal-axis coordinates scaled to the
    half-ranges, each against 200 label shuffles: grid information (2-6 cubes per axis), radial
    order (eta^2 of radius ranks by label), same-label 5-NN enrichment, fragmentation (same-label
    patches in the 5-NN graph). The gate reproduces the saved runs (3e-15). Simulated labels match
    the real patch scale (5-NN enrichment 1.69 against 1.57, the founder count was fitted to it),
    grid information (0.17 against 0.12) and fragmentation (0.49 against 0.54), but have no
    inside-outside order: radial order 0.01 (at most 0.08) against 0.32-0.41, none of 100
    simulated label sets as high. Real epidermis sits outside (radius percentile 0.68-0.71), muscle
    inside (0.22-0.23); simulated fates all at 0.5. Lineage-time state clusters match the real
    state clusters' patch scale, grid information and fragmentation, not their radial order (0.02
    against 0.14-0.23); only the positional field adds radial structure. Fate read off state
    (10-NN majority): real 0.72-0.74 (chance 0.31-0.38), ARI of state clusters 0.12-0.18; types
    models 0.81-0.84, ARI 0.44-0.62; lineage-time 0.67-0.72, ARI 0.17. In the models fate is a
    clonal label that never reads position: they reproduce the size and number of fate patches,
    not the body plan.
  - **Layers of Figure 6** (`simulated_embryo_layers.py`, run `layers_20261215`). The Figure 6
    layer construction (contraction rounds, exact first-cousin means, 301-weight sweep) on
    simulated embryos; the gate reproduces the cached pooled metrics (2.8e-14). Real per-layer
    travel is larger mid-embryo (6.2 um per edge at layer 6 against 2.8 at layer 8) and state
    inheritance weaker than the terminal strength gives (own-mother state cost 0.49-0.56 of a random
    mother's at layers 5-8 and 0.74-0.86 at 3-4, against about 0.42). Settings: terminal calibration; D per generation fitted to each layer's travel
    locality (layer 3 unreachable even at D = 0; layer 6 needs 5.2 D*); rho per generation fitted to
    each layer's state locality; both; lineage-time with and without the per-layer D; and a layer
    chimera (real forest and positions, AR(1) states with rho per layer fitted on the real forest).
    - Front fraction, real pooled by layer 3-8: 0, 0.031, 0.064, 0.115, 0.074, 0.027 (single
      embryos at layer 6: 0.125-0.128). Both-matched simulations: median 0.031 at layer 6 (95th
      percentile 0.051); lineage-time with matched travel 0.037 (0.059); layer chimera 0.029
      (0.017-0.044), 0.011 at layer 7 (95th 0.015). Rule (fixed before reading the chimera): real
      above the chimera's 95th percentile at layers 6 and 7 in all three embryos, so a departure
      beyond per-layer magnitudes; it also holds at layers 5 and 8. Descriptively, the chimera
      peaks at layer 6 like the real lineage but reaches at most 26% of the real height at layers
      5-8 (the layer-6 peak itself is specific to the 20 proteins; see larger panels below). Since the chimera keeps every real movement, what is missing lies in the states or in
      how they relate to position. Travel advantage over the first-cousin shuffle stays below
      every simulation at layers 4-8 (real 0.09 at layer 6, simulated lowest 5% 0.17).
    - Direction of movement, three embryos, against 500 random rotations of each cell's
      displacement and 50 simulated embryos (100 rotations each). Planned: movement toward cells
      with similar prospective fate composition (Spearman of distance against Hellinger fate
      distance, end minus start): none at layers 6-7 (z -0.5 to -1); z 1-2 at layers 4-5, within the
      simulated range (95th percentile 1.3-2.1), not adopted. Post hoc (designed after the spatial
      run and the null planned test): the radial order of prospective coarse fate grows during
      layers 5-8 beyond every simulated embryo in all three embryos (z 2.0-2.7, 5.8-7.1, 9.4-10.1,
      3.9-6.2 at layers 5, 6, 7, 8; simulated 95th percentile 1.4-2.7), with interior-fated cells
      moving inward at layers 6-7 (partial Spearman with start radius fixed -0.42 to -0.48 and
      -0.31 to -0.37; simulated 5th percentile -0.10 to -0.16).
    - Replication (`inward_replication.py`, run `inward_replication_20261215`): the two post hoc
      tests repeated unchanged on 28 wild-type embryos tracked independently
      (`data/more_embryo_du_lab`, about 370 cells each; X, Y and 4.5 Z as in
      `pareto_core_du.ipynb`), under criteria written before any computation and stored in the
      provenance. The rules: a cell is used if it, its mother and both daughters are tracked; frame
      from the cells at the last time point; a layer is tested if at least 70% of its cells are
      usable; per embryo, both tests beyond the simulated 95th/5th percentiles; confirmed if at least
      90% of embryos pass. A coverage check before any statistic showed the embryos stop before half
      of layer 7 divides, so layer 7 is not testable there and the verdict is per layer. A gate
      reproduces the layers run's radial rows (2e-15). Layer 6: confirmed, 28 of 28 pass (z median
      8.9, lowest 6.3, against 2.7; partial -0.50, highest -0.38, against -0.16), also with z factors
      3 and 6. Layer 5: 5 of 28 (z 2.2); layers 3-4: none. This is gastrulation, long described in
      *C. elegans*: the test recovers it rather than discovering it. About 2 minutes on 12 workers.
    - Movement against state at layer 6 (medians): terminal calibration 0; movement matched per
      layer alone 0.005; state change matched alone 0.0005; both 0.031; real positions with matched
      state change 0.029; real 0.115. The larger mid-embryo movement makes the peak, and real
      movement (gastrulation included) gives about what random movement of the same size gives. The
      remaining factor of 4 needs the real states: a real cell's state is barely closer to its own
      mother than to its first cousins' mothers (state advantage 0.05 against 0.19 in the model at
      the same overall state change). At layers 5-7 a cell has a median of 2 of the 20 proteins
      above their upper quartile (mean pairwise cosine distance 0.33, 0.61, 0.90 at layers 5, 6, 7,
      against 0.95 at layer 8), so early states mark sublineages more than mothers.
    - Larger panels (`layer_panels.py`, run `layer_panels_20261215`): the layer analysis with the 105
      most variable proteins and all 210 (states built as in Figure 6: z-scored, missing values 0,
      cosine; no value is missing at any layer), each with its own real-position reference (rho per
      layer fitted to that panel's real state locality, 50 draws), under criteria written before the
      run; a gate reproduces Figure 6's state matrix and the layers run's real rows (3e-14).
      - Weak cousin distinction, rule "the panel" if the larger panels reach the reference's range
        at layers 5-7: it holds across panels. State advantage at layers 5, 6, 7: 0.06, 0.05, 0.03
        (20 proteins), 0.14, 0.05, 0.03 (105), 0.14, 0.04, 0.02 (210), against reference 5th
        percentiles of 0.17-0.24. Independent per-reporter noise would average out as proteins are
        added; at layers 6-7 it does not, so neither the panel nor such noise explains it; noise
        shared by all reporters (for example their time alignment) remains possible.
      - Departure, rule all three embryos above the reference's 95th percentile at layers 6 and 7:
        holds for every panel (narrowly with 210 proteins at layer 6: 0.031-0.033 against 0.028).
      - The layer-6 peak of Figure 6 is specific to the 20-protein panel: with 105 or 210 proteins
        the real front fraction is 0.018-0.048 across layers 5-8, highest at layer 7 (0.043, 0.048),
        against 0.115 at layer 6 with the 20 proteins.
      - Outputs: `real_layers.csv` (pooled and per-embryo rows per panel), `chimera_layers.csv`,
        `missing.csv`, `summary.csv`, `provenance.json` (criteria, fits, verdicts); about 2 minutes on
        12 workers.
  - **Panel-matched mother recognition** (`simulated_embryo_panels.py`, run
    `panel_matched_20261215`). Real own-mother recognition depends on the panel: 16% with the 20
    selected proteins, 45.5% with the 105 most variable, 43.6% with all 210. Neutral and
    lineage-time states built in as many features as the panel and represented like it (real
    cross-protein correlation, then each protein's real values by rank; "spectrum" also matches the
    effective dimensionality, participation ratio within 1.1%), refitted to the panel's real edge
    median (and sister median for lineage-time), 50 matched cohorts each; gates reproduce the real
    counts and the cohort run. With correlation and marginals only the models stay far above the
    real values at 105 and 210 (0.63-0.74), being too high-dimensional (participation ratio
    28.7-66.9 against 21.7-34.2). At matched dimensionality: 0.49-0.51 against 0.455 (105, real at
    the 4% tail) and 0.436 (210, inside both models' ranges); at 20 proteins 0.23 against 0.16.
    Rule (fixed before reading): the gap survives only if real is below both models at 105 and 210;
    it is not, so on larger panels it reduces to real states being low-dimensional. Retention at
    the state optimum (secondary) stays below both models on every panel (0.64 against 0.72-0.76 at
    105; 0.19 against 0.35 at 20). Matching dimensionality may build in some convergence;
    lineage-time cannot reach the real sister similarity at 105 and 210 (rho_L at its bound).
  - **Chimeric embryos** (`simulated_embryo_chimera.py`, run `chimera_20261215`). Instead of
    modelling the missing biology, keep the real tree, tracked timing and pooled positions of the
    275-edge cohort and draw only the states: lineage-time (rho_L 0.914, ell 1.26 cycles, fitted on
    the real tree to the real sister and edge medians) or AR(1) (rho 0.599); 50 draws. Gates: real
    references from real states (5e-15), simulated rows regenerated (1.4e-14). The swap accounts
    for the travel z against first cousins (-15.5 to the real -9.1), half the state z (-15.1 to
    -9.1, real -4.8), part of the epithelial recognition (51% to 28%, real 7%), 40% of the
    neighbour state ratio gap (0.87 to 0.78, real 0.66); front fraction 0.00045 to 0.0011
    [0.00005-0.0026], below the real 0.005 in every draw. Left to the states: own mother closest 51%
    against 16%, u 0.42 against 0.24, similarity at the state optimum 0.62 against 0.19, sister
    mothers' state cost 0.22 against 0.12, coupling without epithelium and deaths +0.15 against
    -0.08. Ingredients that act on states (signals, asymmetric segregation, fate decisions) are out
    of its reach; a chimera with a positional signal on states would be one more calibration.
- **Pseudo-types by depth** (2026-12-26, author's request for Figure S3D; `simulated_embryo_pseudotypes.py`,
  run `pseudotypes_20261226`). Same 50 embryos and lineage-time states as the sweep at the fitted strengths
  (gate 5e-15), no preset types: the 500 terminal states are clustered into six groups with the relative
  sizes of the six major real fate classes (size-constrained k-means), without using positions. Depth is
  the percentile of the normalized distance from the centre. Type explains 48-53% of the variance in depth
  in the three real embryos (chance-corrected) and 3% (median; at most 12%) in the simulated ones; muscle
  and gut sit inside (0.18), epithelium and glia outside (0.67, 0.77), every pseudo-type at about 0.5.
  Controls: the same clustering of the real cells' 20 proteins still gives 17-21%, above every simulated
  embryo; unconstrained k-means on the simulated states gives 2% (at most 11%). The model's states never
  read position, so the absence of order is expected; the panel shows what the model leaves out.
- **Code and outputs.** `simulated_embryo.py` (tests `test_simulated_embryo.py`); run
  `output/runs/simulated_embryo_v1/neutral_ar1_20261207/analysis/` (`real_reference.csv`,
  `calibration_travel.csv`, `simulated_readouts.csv` one row per embryo and setting,
  `summary.csv`, `simulated_lineages.json` in the `did/children` format, `provenance.json`),
  about 2 minutes on 28 workers. Types: `simulated_embryo_types.py` (tests
  `test_simulated_embryo_types.py`), run `simulated_embryo_v1/fate_types_20261207/analysis/`
  (adds `real_types.json` and `calibration_founders.csv`), about 2.5 minutes. Field:
  `simulated_embryo_field.py` (tests `test_simulated_embryo_field.py`), run
  `simulated_embryo_v1/positional_field_20261208/analysis/` (adds `real_field.json` and
  `calibration_wavelength.csv`), about 2 minutes. Cohort check: `simulated_embryo_cohort.py`
  (tests `test_simulated_embryo_cohort.py`), run `simulated_embryo_v1/cohort_check_20261208/analysis/`
  (`real_cohort.csv` one row per tracked embryo, `real_recognition_by_fate.csv`,
  `simulated_cohort.csv` one row per embryo and setting, `summary.csv`, `provenance.json`), about
  1 minute. Early exit: `simulated_embryo_exit.py` (tests `test_simulated_embryo_exit.py`), run
  `simulated_embryo_v1/exit_switch_20261209/analysis/` (`real_exit_reference.csv`,
  `calibration_shares.csv`, `simulated_readouts.csv` one row per embryo and setting,
  `summary.csv`, `provenance.json`), about 2.5 minutes. Strength sweep:
  `simulated_embryo_strength.py` (tests `test_simulated_embryo_strength.py`), run
  `simulated_embryo_v1/strength_sweep_20261210/analysis/` (`simulated_readouts.csv` one row per
  embryo and setting, `summary.csv`, `provenance.json` with the gate), about 2 minutes.
  Lineage-time strength sweep (supplementary calibration): `simulated_embryo_time_sweep.py`
  (tests `test_simulated_embryo_time_sweep.py`), run `simulated_embryo_v1/time_sweep_20261218/analysis/`
  (`simulated_readouts.csv` one row per embryo and setting, `summary.csv`, `provenance.json`
  with the fitted ell, gate, real reference and reading), about 10 minutes. Representative embryo
  for Figure S3: `simulated_embryo_example.py` (tests `test_simulated_embryo_example.py`), run
  `simulated_embryo_v1/example_embryo_20261218/analysis/` (`front.csv`, `clouds.csv`,
  `example.json`, `provenance.json`), a few seconds. Pseudo-types for Figure S3D:
  `simulated_embryo_pseudotypes.py` (tests `test_simulated_embryo_pseudotypes.py`), run
  `simulated_embryo_v1/pseudotypes_20261226/analysis/` (`real_readouts.csv`, `real_cells.csv`,
  `simulated_readouts.csv`, `simulated_cells.csv`, `summary.csv`, `provenance.json` with the gate and
  reading), a few seconds.
  Follow-ups of 2026-12-15, each with its tests (`test_<module>.py`) and a `page_summary.json` or
  `findings.md`: spatial, run `spatial_fates_20261215` (`real_spatial.csv`, `simulated_spatial.csv`,
  `real_state_fate.csv`, `simulated_state_fate.csv`, `summary.csv`), about 1 minute; layers, run
  `layers_20261215` (`real_layers.csv`, `calibration_travel.csv`, `simulated_layers.csv`,
  `chimera_layers.csv`, `sorting_real.csv`, `radial_real.csv`, `sorting_simulated.csv`,
  `summary.csv`), about 5 minutes on 10 workers; panels, run `panel_matched_20261215`
  (`real_panels.csv`, `calibration.csv`, `simulated_panels.csv`, `real_random_panels.csv`,
  `summary.csv`), about 8 minutes; chimera, run `chimera_20261215` (`chimera_readouts.csv`,
  `comparison.csv`, `layers.csv`, `layers_summary.csv`), about 80 s on 8 workers; replication
  `inward_replication.py` (tests `test_inward_replication.py`), run `inward_replication_20261215`
  (`per_embryo.csv` one row per embryo, z factor and layer, `summary.csv`, `provenance.json` with
  the criteria and verdict), about 2 minutes; larger panels `layer_panels.py` (tests
  `test_layer_panels.py`), run `layer_panels_20261215`, about 2 minutes.
  Explainer page for the supervisor (claude.ai artifact "Simulated embryo findings"): source,
  data builder and data in `simulated_embryo_v1/explainer_page/` (`build_page_data.py` writes
  `data.json`, the lab's `lab_<scenario>_<i>.json`, one per growth rule and D of 0, 1/2, 1, 2
  and 4 times the fitted D, and `lab_<scenario>_<i>_<model>.json`, each knob of a state model moved
  alone with the others fitted; about 3.5 minutes on 28 workers; `--followups` refreshes only the
  sections read from the 2026-12-15 runs).

```bash
python -m terminal_pareto.simulated_embryo --run-id NEW_ID        # gate, calibration, 50 embryos x 9 settings
python -m terminal_pareto.simulated_embryo_types --run-id NEW_ID  # with types; checks the first run if present
python -m terminal_pareto.simulated_embryo_field --run-id NEW_ID  # with a positional field; checks the types run
python -m terminal_pareto.simulated_embryo_cohort --run-id NEW_ID # whole-cohort check, lineage-time model
python -m terminal_pareto.simulated_embryo_exit --run-id NEW_ID   # early exit and fate switch; checks the cohort run
python -m terminal_pareto.simulated_embryo_strength --run-id NEW_ID  # f against D and rho; checks the neutral run
python -m terminal_pareto.simulated_embryo_time_sweep --run-id NEW_ID  # lineage-time: readouts against D and ell (supplement)
python -m terminal_pareto.simulated_embryo_example --run-id NEW_ID  # Figure S3's representative embryo; reads the sweep
python -m terminal_pareto.simulated_embryo_spatial --run-id NEW_ID   # fate maps, real against simulated
python -m terminal_pareto.simulated_embryo_layers --run-id NEW_ID --workers 10  # Figure 6 layers, per-layer calibration
python -m terminal_pareto.simulated_embryo_panels --run-id NEW_ID    # panel-matched mother recognition
python -m terminal_pareto.simulated_embryo_chimera --run-id NEW_ID   # real tree, timing and positions, model states
python -m terminal_pareto.inward_replication --run-id NEW_ID --workers 12  # inward movement in 28 independent embryos
python -m terminal_pareto.layer_panels --run-id NEW_ID --workers 12  # Figure 6 layers with 105 and 210 proteins
python -m unittest terminal_pareto.test_simulated_embryo terminal_pareto.test_simulated_embryo_types \
    terminal_pareto.test_simulated_embryo_field terminal_pareto.test_simulated_embryo_cohort \
    terminal_pareto.test_simulated_embryo_exit terminal_pareto.test_simulated_embryo_strength \
    terminal_pareto.test_simulated_embryo_time_sweep terminal_pareto.test_simulated_embryo_example \
    terminal_pareto.test_simulated_embryo_spatial terminal_pareto.test_simulated_embryo_layers \
    terminal_pareto.test_simulated_embryo_panels terminal_pareto.test_simulated_embryo_chimera \
    terminal_pareto.test_inward_replication terminal_pareto.test_layer_panels
```

## Source map and reproducibility

Numerical code only; drawing, captions, notation (the cache field `d_NP` is
displayed as `d_CP`, null mean `C`) and Table 1 formatting are in
[`publication/`](../publication/README.md).

| Files | Role |
|---|---|
| `analysis_pipeline.py` | Compute-only orchestration of the pooled terminal caches |
| `analysis_context.py`, `global_analysis.py`, `front_coordinates.py` | Profiles, identity-checked caches, display transforms |
| `cross_species_analysis.py`, `test_cross_species_terminal.py` | Pooled molecular/species comparison and scientific checks (`fig_terminal_cross_species.py` only redirects `--render-only`) |
| `cross_species_partitions.py` | Cross-species comparison by subtree and cell type (backlog sketches) |
| `feature_sensitivity.py`, `representation_criteria.py` and their tests | Cell-state representation survey and criteria (compute-only; see `METHODS_cell_state_representation.md`) |
| `subtree_symmetry.py`, `subtree_symmetry_robustness.py` | Track D: mirrored pairs, subtree comparison and cell tables (runs `subtree_symmetry_v1/pairing_20261014`, `compare_20261015`, `cells_20261015`, `robustness_20261015`) |
| `apoptosis_sensitivity.py`, `apoptosis_subtree_control.py`, `apoptosis_single_deaths.py` | Track D4: apoptotic-cell variants and matched controls (runs `subtree_symmetry_v1/apoptosis_*`) |
| `cohort_sensitivity.py` | Track D7: the 321-edge cohort check (`cohort_sensitivity_v1/embryonic_terminals_20261108`) |
| `simulated_embryo.py`, `simulated_embryo_types.py`, `simulated_embryo_field.py`, `simulated_embryo_cohort.py`, `simulated_embryo_exit.py`, `simulated_embryo_strength.py`, `simulated_embryo_time_sweep.py`, `simulated_embryo_example.py` and their tests | Simulated-embryo negative control: neutral, with terminal cell types, with a positional field, whole-cohort check with a lineage-time model, early exit with a fate switch, front fraction against the calibrated strengths (`simulated_embryo_v1/neutral_ar1_20261207`, `fate_types_20261207`, `positional_field_20261208`, `cohort_check_20261208`, `exit_switch_20261209`, `strength_sweep_20261210`; supplementary calibration `time_sweep_20261218` and `example_embryo_20261218`) |
| `simulated_embryo_spatial.py`, `simulated_embryo_layers.py`, `simulated_embryo_panels.py`, `simulated_embryo_chimera.py`, `inward_replication.py`, `layer_panels.py` and their tests | Follow-ups of 2026-12-15: fate maps real against simulated, Figure 6 layers with per-layer calibration and direction tests, panel-matched mother recognition, chimeric embryos, replication of the inward movement in 28 independent embryos, Figure 6 layers with 105 and 210 proteins (`simulated_embryo_v1/spatial_fates_20261215`, `layers_20261215`, `panel_matched_20261215`, `chimera_20261215`, `inward_replication_20261215`, `layer_panels_20261215`) |
| `fig2_fig3_*.py`, `fig5_table1_*.py`, `fig6a_*.py`, `fig6bc_*.py`, `figS3_cross_geometry.py` | Analyses behind the figures (historical file names). `fig5_table1_*` and `figS3_cross_geometry.py` stay byte-identical because validators pin their source; they still write presentation side-files, which the pipeline discards |
| `data_loader.py`, `pareto_engine.py`, `lineage_metrics.py`, `subtree_analysis.py`, `subtree_explore.py` | Shared analysis support; `plot_style.py` re-exports `publication/style.py` for historical scripts |
| `tracking_geometry_sensitivity.py`, `figS3_ce_tracking_robustness.py` | Saved tracking sweeps and historical tracking audit support |
| `main.py` | Historical exploratory CLI, not the primary publication coordinator |
| `validate_pooled_migration.py`, `test_analysis_context.py` | Scientific and cache checks: 23 checks, including exact legacy reproduction and replay of all 4,816 S1 projections (max error 4.55e-13); figure checks are in `publication/tests` |

**Hash-pinned modules, never edit:** `analysis_context.py`, `data_loader.py`,
`lineage_metrics.py`, `pareto_engine.py`, `front_coordinates.py`,
`subtree_analysis.py` (it also pins the pooled full-tree caches),
`global_analysis.py`, `cross_species_analysis.py`,
`fig5_table1_ce_canonical_metrics.py`, `figS3_cross_geometry.py`,
`feature_sensitivity.py` and `representation_criteria.py`; each Track D add-on
pins its own run. Import them and write add-on modules with their own run
folder, source hashes, replay validation and tests (pattern:
`full_tree_pareto/cousin_references.py`). `solve_block_sweep` and
`exact_null_stats` are not pinned and are reusable. The cell-type code assumes
the 275-edge context.

Required local inputs beyond source datasets are the working run's `analysis/`
cache, `output/tracking_geometry_sensitivity/` (S1 assignments/provenance), and
`output/tracking_metric_comparison/` (audited pooled matrices and matched-subtree
validation fixtures). `output/runs/baseline_legacy_20260920/` is the immutable
numerical regression baseline. Keep these when clearing generated output.
Cache reuse checks profile, cohort/order, context identity, sweep, schema and
hashes. To change a scientific configuration, use a new explicit run/profile;
do not rename a run directory or rewrite manifests to force reuse.
Loose root-level CSV/NPZ tables are historical no-profile analysis caches,
retained for those entrypoints; the primary pooled tables are in the run's
`analysis/` directory.

## Interpretation

Distances are geometric and expression proxies, not direct energetic or
regulatory work. Three embryos mix biological and tracking variation; they do
not estimate population variability or isolate measurement error. Pooled travel
summarizes those three geometries. It does not establish denoising or
out-of-sample improvement: the earlier leave-one-geometry-out comparison
improved held-out travel in only 2 of 12 settings for each method.
Small cost margins can coexist with large changes in exact parent assignments.
Do not infer biological parent agreement from slot permutations or front shape.
Full-tree analysis has different costs and references and remains a separate
pipeline. Cross-species findings require acquisition/calibration and
expression-provenance review before scientific interpretation.
