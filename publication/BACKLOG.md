# Backlog: figures and analyses kept in reserve

Backups that are not in the manuscript set (`publication/output/manuscript/current`; see
[README.md](README.md)), ready if a reviewer or co-author asks. Figure files are not kept:
regenerate them on demand. Every command below was rerun against the current back end on
2026-11-13 (cosine cell-state distance, pooled tracking, current runs) and works. Released
figure numbers are the v1 numbering; the set's numbers are given where a figure moved.

## In the manuscript set's `backlog/`

- **Figure 7B-C**, *C. briggsae* counterparts of Figures 3A and 6B (the former 8B-C), with its
  caption. Moved out of Figure 7 on 2026-11-10: gaps in data resolution between the species make
  the comparisons hard to justify. Numbers: 7B lineage similarity at M 0.74, T 0.50, S 0.21; 7C
  d_LP 0.07, 0.04, 0.07, 0.09, 0.03 and lowest share of edges differing 22, 17, 52, 43 and 26%
  for layers 4-8. A *C. elegans* reference was considered and rejected (2026-11-09): on the same
  187 cells CE RNA gives d_LP 0.23 at layer 6 against 0.075, and the weaker *C. briggsae*
  tracking (z above all) makes the difference hard to claim.

- **Figure 5 with panel D** (`backlog/fig5_cell_types_alternative`), with its caption. D shows the
  largest saving below the natural lineage with any parent slot and within fate classes: travel
  0.27 of 2.23 first-cousin SD (12%), cell state 24.8 of 39.5 (63%; 24.4, 62% before the
  2026-12-06 fate classes), so almost all of the front's
  travel saving needs cells to take parent slots of other fate classes. C's printed endpoint
  penalties (+1.97, +15.10 SD), which read as if restriction cost little travel, were dropped
  from both versions the same day. The author wants D; it awaits the supervisor (2026-11-30). To switch, set
  `FIGURE5_PANEL_D = True` in `publication/v2/captions.py`, rebuild, assemble and promote a set,
  then upload its `fig5_cell_types_panel.pdf` to Overleaf and paste the caption's (D); the
  three-panel version becomes this reserve page.

## Released figures not in the set

`python -m publication build --family FAMILY --output-dir publication/output/candidates/NAME`
(cache-only, about 30 s for `--all`).

| Released | What it shows | Family | Why it is not in the set |
|---|---|---|---|
| 1 amendment | Endpoint-normalized coordinates | `terminal-primary` | Superseded by Figure 1D (the authors' file) |
| 2 | Terminal front, single panel | `terminal-primary` | Redrawn as Figure 2A |
| 3A | Nested null-model schematic | `terminal-primary` | Is Figure 2B |
| 3B | Tree distance of the edges that change along the front | `terminal-primary` | Not placed (once planned for the supplement) |
| 3C | Structural trade-off: retention along the front | `terminal-primary` | Not placed; Figure 3A shows lineage similarity |
| 4 | Subtree map, 42 subtrees at the 12-cell floor | `terminal-primary` | Superseded by Figure 4 (24-cell floor) |
| 5A-B | Canonical subtree summary | `terminal-primary` | Superseded by Figure 4 and Table 1 |
| 6, S3 | Cell types; four tracking geometries | `terminal-primary` | Redrawn in the v2 style as Figure 5 and S1 (same data and captions); Figure 5A draws lines since 2026-11-30, so the family's 6A is the only source of the heat map over u |
| S1 | Cousin-relative distance r by subtree | `terminal-primary` | Retired: Figure 4 draws d_LP and d_CP, r stays in Table 1 |
| S2 | Per-cell travel and cell-state changes by cell type at T, M and S | `terminal-primary` | Not placed |
| 7A | Full tree, layerwise fronts by round | `full-tree-pooled` | Redrawn as Figure 6A |
| 7B | Aggregate layerwise front with cousin clouds and a random-rebuild inset | `full-tree-pooled` | Not placed |
| S4 | Provisional full-tree heuristics: five reconstructions, seven reference families (with the terminal-clamped Gaussian), inventory; terminal-only withheld | `full-tree-pooled` | Not placed |
| 8, 9 | Terminal cross-species comparison and overlays (187 edges) | `terminal-cross-species` | *C. briggsae* vs *C. elegans* (2026-11-10); the *C. briggsae* 3D caveat stays provisional |
| 10, 11 | Partial-forest cross-species comparison and overlays (454 edges, 31 roots; not a complete tree) | `full-tree-cross-species` | *C. briggsae* vs *C. elegans* (2026-11-10) |
| S5 | Which travel cost moves in the mid-embryo layers | `full-tree-layers` | Not placed (Figure 6B-C carry the claim) |

## Sketches

`python -m publication.sketches --output-dir publication/output/sketches/NAME --only KEY`. They
use round numbering (layer = 9 − round) and say "edge retention".

- `full-tree-rounds` (10 figures): the full tree as eight Figure-2-style round panels, a grid,
  and u, d_LP, d_CP and retention by round. Input: the pooled run's
  `analysis/round_references/`. Figure 6A covers the per-layer fronts.
- `cross-species-rounds` (6): the partial forest by round in the Figure 8/10 layout, with
  per-round metrics against the aggregate; the degenerate round 6 is left out.
- `cross-species-partitions` (8): the 187-edge terminal comparison by subtree (map and metrics,
  3D and XY) and by cell type (retention along the front, within-type fronts, metrics). Input:
  `terminal_pareto/cross_species_partitions.py`, written to
  `cross_species_terminal_v1/pooled_comparison_20260930/analysis/partitions/`. Author decisions
  (2026-10-05): *C. elegans* fates are assumed for matched *C. briggsae* cells (caption caveat);
  within-type fronts only for types of at least 15 cells. It uses the 12-edge subtree floor (25
  subtrees; the 24-cell floor would leave 12).
- `layer-hourglass` (5): Track E candidates A-E (stacked, by layer, headline, dip forest,
  decomposition). Figure 6B-C came out of this work.
- `layer-hourglass-compact` (3): F (compact), G (decomposition) and H, an approximate timeline
  against Large et al. 2025 Figure 5E, kept in reserve.

## Reserve note

- **Note A** (`python -m publication.notes --output-dir publication/output/notes/NAME`): ABplp's
  distance from its front comes from one apoptotic cell's track endpoint (ABplpppapp), with the
  mirror subtree and cells as controls. Its sentences are checked against the Track D runs at
  build time.

## Ideas with data but no drawing code

- **Tracking-transfer companion** for the terminal cross-species comparison: each single
  embryo's optima scored under pooled costs. The per-embryo permutations are in
  `pooled_comparison_20260930`'s `assignments_and_costs.npz`; the drawing code was retired on
  2026-10-04.
- **Track A feature-set survey** (top-k against random k-sets from the panel and the HV pool):
  `terminal_pareto/output/runs/feature_sensitivity_v1/survey_20261014/analysis/summary.csv` (`terminal_pareto/feature_sensitivity.py`).
- **Fate-only control front** (Track A1b; every child replaced by its fine type's mean profile):
  `criteria_metric_20261014`'s `fronts.csv`.
- **S2 panel E**, same-type sister pairs against the within-type permutation null (rho 0.36
  against 0.16; dropped on 2026-11-09, the measure stays in Methods): `memory_curves.csv` of the
  same run.
- **301 against 1,201 weights**, for reviewers: the `cohort=dense` rows of both cross-species
  `metrics.csv` files (1,201 weights change no maximum retention; the largest shift is CE
  protein 3D, Δu −0.00145).

## Not kept: they depend on retired inputs

- Embryo-1 full-tree Figures 7-8 (Euclidean, 1,000 edges; the spanning-forest comparison), the
  six-method heuristics table and the three phylogenetic-reference methods PDFs (sources in
  `full_tree_pareto/methods/*.tex`). `fig7_fig8_ce_full_tree_pareto.py` and
  `heuristic_inventory.py` still write to `output/legacy/rebuild/` if rerun; their numerical
  inputs stay in `full_tree_pareto/output/`.
- Euclidean builds (the `rounds_v1` sketches, the Euclidean releases of Figures 7, 10 and 11).
- Mirrored-pair panels (released 5C, symmetry sketches, pair tags): the mirrored-pair layer was
  retired on 2026-11-04 (Track D6); the code is at `4e3bec0^:publication/figures/terminal_symmetry.py`.
- Back-end figures and diagnostics from before the 2026-10-04 refactor. All of these files,
  with the v1 production releases, were deleted on 2026-11-13.

## Parked analyses

- **Neutral-inheritance calibration of the terminal readouts** (2026-12-03, prompted by the
  group talk's null-model criticism; scratch, to discuss before any manuscript change). Keep the
  275 real mothers (positions in all three embryos, protein states) and rebuild each daughter as
  mother + a random change, so nothing is optimized; rerun the identical readouts on 200 such
  embryos per model (20 for the travel-matched null). **This changes the terminal outcome**
  (daughters are regenerated), so it breaks the analysis's rule that every terminal cell keeps
  its identity, position and state; it calibrates what the readouts can show, and is not a null
  for the paper's question (author, 2026-12-03). Two neutral models: real terminal changes
  reshuffled between mothers (space and state from one edge, sister pairs together; keeps the real
  step sizes, so travel matches are partly built in) and Gaussian changes with the same second
  moments (lighter tails). A readout counts as a departure only if the real value falls outside
  the middle 90% on the same side under both models. Real (reshuffled / Gaussian medians):
  - Real lineage better than inheritance under both models: none of ten readouts.
  - No better: d_LP 0.011 (0.008 / 0.002), z_T against first cousins −9.7 (−9.1 / −9.5),
    similarity at T 0.71 (0.71 / 0.93), travel above T 8.8% (8.4% / 0.7%).
  - Worse under both, all on cell state: maximum similarity 0.83 (0.92 / 0.985), cell-state cost
    above S 36.5% (23.4% / 17.5%), z_S −4.9 (−6.2 / −5.8), d_CP 0.127 (0.179 / 0.233).
  - Model-dependent, not findings: u 0.23 (0.34 / 0.15) and the travel-matched null's z −7.7
    (−10.1 / −3.0); that z also moves between runs (−11.3 and −7.7 for the real lineage).

  Reading: closeness to the front and the wins over cousin shuffles show inheritance, not a
  balance of two costs; real daughters are harder to recognise from their mother's state than
  inherited ones (one reading: states converge across lineages toward shared fates, untested).
  The September Brownian/Gaussian references (`full_tree_pareto/README.md`, `methods/*.tex`,
  `BRANCH_VARIABILITY_SENSITIVITY.md`) compared total costs on the fixed tree and were never
  wiring nulls; this reuses their ingredient as a calibration instead. Source (outside this repo,
  in the gitignored talk folder): `talks/2026-12-02-qbio-group/feedback/neutral_inheritance.py`,
  run from the repository root (about 13 min; writes `neutral_inheritance.json`); write-up in
  section 4 of the talk-feedback page. Fronts there scale costs by the lineage's totals, not by
  first-cousin-null SDs, so real readouts differ slightly from the official ones (u 0.232 against
  0.243).

  Fixed-outcome null (same day; keeps every mother and terminal cell, so it respects the rule
  above). A wiring is scored by the likelihood neutral inheritance gives the observed outcome:
  daughter = mother + change, sisters sharing part of it (shared change s and split +-h, fitted
  to the 103 sister pairs with Ledoit-Wolf shrinkage; the 69 single daughters as one daughter of
  a pair, scale refitted), Gaussian or Student t (nu 5.3 shared, 7.2 split). Each kind runs with
  one size of change for every cell (the simple neutral model) and with one size factor per
  founder group of the mother (AB; MS; C, D, E and P4 together), fitted with the rest. Local
  moves cannot sample this posterior globally (from random starts the chains stall in a glassy
  phase), so chains start at the real wiring and rewire it by likelihood; 40 outcomes per
  version simulated from the fitted model, refitted and run identically, calibrate it.
  Departure under a version: fewer than 5% of simulated outcomes as far out; finding: departs
  under all four.
  - The simple neutral model is rejected under both kinds of change: the rewiring moves 6.9%
    (Gaussian) / 15% (t) of daughters, simulated at most 1.0% / 6.2% (0 of 40); the real wiring
    is less plausible than all its rewirings (simulated 1 of 40 / 0 of 40). This shows the model
    misses something, not that the lineage is optimized (framing agreed 2026-12-03).
  - Founder sizes are real but do not rescue it: relative to AB, the variance of change is 0.40
    / 0.33 for MS and 0.62 / 0.50 for C, D, E and P4 (log-likelihood +87 / +20 for two
    parameters), and with them the rewiring moves more daughters, 9.6% / 18% (simulated at most
    2.5% / 5.2%, 0 of 40; real wiring less plausible than every rewiring, 0 of 40). Over 90% of
    moved AB and MS daughters stay within their founder group, so the misfit acts within
    lineages (sublineage rates, direction of change, or optimization).
  - Model-dependent, not findings: rewirings travel more (+1.5%, +4.1%, +12%, +15%) and sit
    further from the front, but under both Gaussian versions rewirings of simulated outcomes
    mostly travel more too (14 of 39 and 7 of 40 as consistently); under both t versions they
    trade travel for state (state −1.8% / −1.7%), which no simulated outcome shows. Rank tests
    alone overstate this (simulated chains barely move and tie with the truth); the direction
    check counts only rewirings that differ from the truth.
  - Caveats: local; under t, runs from shuffled starts reach likelihoods as high or higher and
    also travel more (1.12-1.26); t runs from the real wiring disagree with one size (R-hat up
    to 1.5), agree with founder sizes (1.02); the likelihood uses covariance-scaled changes, not
    the analysis costs. Source: `talks/2026-12-02-qbio-group/feedback/fixed_outcome.py` (about
    15 min on 32 cores; writes `fixed_outcome.json`); write-up in section 5 of the
    talk-feedback page.

  Open: which AB and MS daughters the fixed-outcome rewiring moves (cousins, shared fates); a
  global sampler (tempering over sister-pair assignments); port both tests as `terminal_pareto`
  add-on runs with pipeline scaling and cached seeds; subtrees (24 cells or more),
  *C. briggsae* and the full-tree layers; finer neutral models (sizes per sublineage or
  generation, a direction of change per founder; within-founder permutation and the lognormal
  branch mixture for the calibration); a direct test of the convergence reading; what the
  manuscript claims if this holds.
- **Mid-embryo layers and gastrulation (follow-up study)** (parked 2026-12-18, authors' decision;
  record and numbers in `terminal_pareto/README.md`, Simulated-embryo negative control, follow-ups
  of 2026-12-15). Criteria were fixed before each run.
  - At layers 5-8 of Figure 6, the real lineage sits farther from its front than every calibrated
    simulation. That includes a chimera with the real tree, timing and positions (all three
    embryos, 20, 105 and 210 proteins).
  - Movement of the mid-embryo's size is needed for the gap, but real movement adds no more than
    random movement of the same size. The height comes from states that barely distinguish a
    cell's own mother from its first cousins' mothers.
  - Interior fates move inward at layer 6, replicated in 28 Du-lab embryos. This is gastrulation,
    recovered rather than discovered.
  - The sharp layer-6 peak of Figure 6 is specific to the 20-protein panel. With 105 or 210
    proteins the profile is 0 at layers 3-4, highest at 5-7 and lower at 8.
  - The paper keeps the layer result as a hypothesis linked to gastrulation. Regenerate from the
    repository root:

    ```bash
    python -m terminal_pareto.simulated_embryo_layers --run-id NEW_ID --workers 10
    python -m terminal_pareto.simulated_embryo_chimera --run-id NEW_ID
    python -m terminal_pareto.inward_replication --run-id NEW_ID --workers 12
    python -m terminal_pareto.layer_panels --run-id NEW_ID --workers 12
    ```
- **Simulated-embryo variants beyond the supplementary calibration** (closed 2026-12-18; the
  reviewer defense for "the simulation lacks biology"; record in `terminal_pareto/README.md`).
  - Every ingredient added kept simulated lineages near their front, with front fractions of
    about 0.0003-0.006 against the real 0.005. The ingredients were AR(1) inheritance, inherited
    cell types, a positional signalling field, early exit with a fate switch at the last division,
    and realistic relatedness (lineage-time). Added biology moved them toward the real value.
  - Simulated fate maps lack the real inside-outside order of fates.
  - Real mothers are harder to recognise by state, but on the 105- and 210-protein panels this
    reduces to the real states' lower dimensionality. With the 20 proteins it is 16% against 23%
    at matched dimensionality.
  - Commands, from the repository root:

    ```bash
    python -m terminal_pareto.simulated_embryo --run-id NEW_ID
    python -m terminal_pareto.simulated_embryo_types --run-id NEW_ID
    python -m terminal_pareto.simulated_embryo_field --run-id NEW_ID
    python -m terminal_pareto.simulated_embryo_exit --run-id NEW_ID
    python -m terminal_pareto.simulated_embryo_strength --run-id NEW_ID
    python -m terminal_pareto.simulated_embryo_spatial --run-id NEW_ID
    python -m terminal_pareto.simulated_embryo_panels --run-id NEW_ID
    ```
- **How far rewired mothers move in the tree** (raised while drawing the 2026-12-02 group
  talk; to examine for the manuscript). Cells that change mother at the travel optimum T mostly
  take one from a distant branch, not a close relative: median tree distance between natural
  and assigned mother 9 divisions (IQR 5-13, max 18), only 14% within 2, for 81 of 275 cells.
  M: 46 cells, median 8 (IQR 4-13), 17% within 2. S: 223 cells, median 14 (IQR 8-16), 5% within
  2. Source: `data.edge_changes(t, w).tree_distance` in `publication/v2/data.py` at
  `t.travel_optimum`, `t.maximum` and `t.state_optimum`. Open: whether this contrast with the
  71% similarity at T is local (nearby cells on another branch) and what null to compare against.
- **Significance of sibling separation (S2).** Report Cohen's d with a p-value? Exploratory
  numbers (a scratch script; redo in an add-on module): one-sided Mann-Whitney AUC 0.76 / 0.69
  / 0.60 for the top-20, HV pool and whole panel. Plain permutation p of d: 0.0009 / 0.004 /
  0.05. Permutation within founder lineages: 0.021 / 0.11 / 0.36. Founder confound: 57 of 63
  different-type pairs are in AB, while 24 of 35 same-type pairs are in MS, C or D. The top-20
  does not beat the HV pool on the same pairs (ΔAUC 0.07, 95% CI −0.04 to 0.18). 27 of 200
  random 20-sets reach its d. The classifier was trained on these cells' Schema D labels.
  Proposal: keep d in S2C and add the within-founder p ("the top-20 separates discordant from
  concordant sisters within founder lineages (p = 0.02), as well as the HV pool does"). Methods
  must state that `cohen_d` pools the two variances unweighted (the n−1-weighted form gives
  0.68 / 0.57 / 0.34).
- **Terminal cohort of 321 edges** (Track D7, kept at 275 on 2026-11-09). 46 cells end
  embryogenesis undivided but are internal in the reference lineage (10 E, 11 each in ABar,
  ABpl and ABpr, 3 in MS). With them: u 0.204 (0.243), d_LP 0.031 (0.015), d_CP 0.141 (0.136),
  maximum similarity 0.75 (0.83), z_T/z_S −9.9/−5.1 (−9.1/−4.8), d̃_LP 3.22 (1.11). Run
  `terminal_pareto/output/runs/cohort_sensitivity_v1/embryonic_terminals_20261108`. If raised:
  find which of the 46 cells move the lineage off the front, by founder group.
- **Outlier subtrees** (Track C; dossier and literature session never run). ABplpa (17 cells),
  ABarp (15) and ABplppp (12) are all below the 24-cell floor. ABplpa's near-zero travel span is
  one swap of the dying ABplpappap with RMEV, within the MS-induced left-right asymmetry (Hutter
  and Schnabel 1995; Moskowitz and Rothman 1996). ABplppp is off its front only through the
  ABplpppapp endpoint. ABarp is unexplained: dropping its deaths gives 0, but holding the
  endpoints at birth leaves 0.73.
- **Left-right symmetry, reviewer defense** (Track D0-D5; symmetry left the paper on
  2026-11-02). No mirrored pair classifies as biological. Simulated twins: at 12-34 edges the
  lineage sets only a third to a half of u. The coarse lean is not evidence (P 0.83). A
  front-free check of the travel lean, θ = atan2(−z_S, −z_T), is below 45° in 41 of 42
  subtrees (median 32°). Mirror geometry: one reflection plane per embryo maps the 55 sided
  pairs to within 2.0-2.5 µm, against 11-13 µm left-right separation. Runs
  `subtree_symmetry_v1/pairing_20261014`, `compare_20261015`, `cells_20261015`,
  `robustness_20261015` (`terminal_pareto/README.md`).
- **Per-layer fronts, parked unless a reviewer asks** (Track E): fronts by division stage; a
  spatial-arrangement criterion; TAI per layer (Ma and Zheng 2023 phylostrata); a shared
  criterion-ranked feature set (beats the top-20 on held-out halves but carries more lineage
  memory); the mechanistic test of Schnabel et al. (each cell's distance to its fate region at
  the premorphogenetic stage).
- **1,001-weight sweeps** (approved 2026-09-28, not implemented). The exploratory code used
  1,001 weights and publication uses 301 (terminal `ae557ab`, full tree `d493499`, kept in
  `3b6c31f`); the reason is not established, so do not attribute it to runtime. Audit the
  terminal global, subtree, cell-type and tracking analyses and every full-tree heuristic;
  restore 1,001 consistently in builders, cache identities and captions under new run ids, with
  per-weight checkpoints for the full tree; keep the 301-weight caches as the baseline (the
  grids are not nested). Compare fronts, retention and metrics, and check anchors and raw-cost
  replay; a denser sweep still does not enumerate the Pareto set. Null draws do not depend on
  the resolution and can be reused only after checking cohort, objectives, reference, seeds and
  provenance. Promote only after review.
- **Full-tree reconstructions:** an audit of the terminal-only reconstruction (withheld: 998
  edges, roots not fixed); protein-rate heterogeneity models (block-diagonal, class-specific
  rates, heavy-tailed, residual bootstrap), proposed and never run.
- **Provenance check:** missing values in `s3.csv` were zero-filled before z-scoring, touching 3
  of the 50 largest outlier edges; reporter `Time` is not tracking `t`. Check whether
  `s3_zscore.csv` inherits the zero-fill.
- **Cross-species, with the collaborators:** stage alignment, RNA provenance and the wording of
  the *C. briggsae* z-axis caveat.
- **Not pursued:** a later MSpa cutoff; the ABalp/ABara fate-only lead.
