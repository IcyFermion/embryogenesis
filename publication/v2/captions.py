"""Captions of the revised layout's main figures, as TeX caption bodies (title sentence first).

Numbering of 2026-11-10: the cell-state feature figure is Supplementary Figure S2,
so the main figures are 1-7 again (as in draft 4). ``AGREED`` holds captions the
author has approved: Figure 6 (full tree by layer; agreed 2026-11-05, record:
``full_tree_pareto/LAYERWISE_HOURGLASS.md``). ``DRAFT`` holds captions written in
the style of the v1 baseline, for review:
- Figure 1 takes A-C from the manuscript draft and D from the released
  endpoint-coordinates amendment.
- Figures 2 and 4 adapt the released Figures 2-3A and 5 (4 draws d_LP and d_CP
  on one axis; r stays in Table 1).
- Figure 7 is the C. briggsae front alone (2026-11-10); since 2026-11-30 it takes
  the Overleaf caption and the C. briggsae-only run (its 196 terminal edges, positions
  in µm, RNA z-scored and its panel ranked on its own leaves as for C. elegans protein;
  nothing matched to C. elegans).
- Figure 3 is new; S2 takes its facts from Track A
  (``terminal_pareto/METHODS_cell_state_representation.md``).
- S3 (2026-12-18) is the simulated-embryo calibration that the authors chose for the
  supplement (lineage-time model; ``terminal_pareto/README.md``, simulated-embryo section).
``RELEASED`` holds the released captions of Figure 5 (released Figure 6, cell types)
and S1 (released S3, four tracking geometries), unchanged; they moved here on
2026-11-13, when both figures were redrawn in the v2 style. Figure 5A became lines
over Figure 3A's curve on 2026-11-30 (it was a heat map over u), and its (A) sentence
was rewritten to match.
``BACKLOG`` holds the captions of the backlog pages 7B-C (C. briggsae counterparts
of Figures 3A and 6B, the former 8B-C) and of the Figure 5 version that ``FIGURE5_PANEL_D``
does not choose (with or without panel D).
Counts are those of the released analyses; Figure 3's values were checked against the cached global sweep.
"""

from __future__ import annotations

from publication import notation as nt


def figure6() -> str:
    d = nt.tex("natural_front_distance")
    return rf"""\textbf{{Full-tree trade-offs by layer.}}
The tracked \emph{{C.\@ elegans}} lineage starts at the 4-cell stage (ABa, ABp, EMS and P2) and ends at 491
measured leaves (three embryos). Its 974 mother--daughter edges are split into eight layers, built bottom-up from
the leaves: the leaves form layer 8, and each layer above holds the mothers whose daughters have all been placed
below. A cell's layer is therefore set by its distance from the leaves, counted in generations along its longest
branch. Layer 1 holds five daughters of the 4-cell-stage cells (ABal, ABar, ABpl, ABpr and MS); E and P3 sit lower
because their branches are shorter. Within each layer, the daughters are reassigned to their mothers' slots with
every other layer fixed (Methods).
\textbf{{(A)}} Each layer's Pareto front (black) and the natural lineage (red cross), in that layer's endpoint
coordinates: travel optimum at \((0,1)\), cell-state optimum at \((1,0)\). The clouds permute daughters that share a
grandmother (first-cousin shuffle), a great-grandmother (second-cousin) or a great-great-grandmother (third-cousin)
among their mothers' slots. The insets permute all of the layer's daughters (full-random shuffle) on separately
scaled axes. Each cloud shows 600 of 2,000 draws. The fronts of layers 1 and 2 (5 and 10 cells) have only 2 and 6
distinct points, so B and C start at layer 3.
\textbf{{(B, C)}} One point per layer, at the median number of cells alive when the layer's cells are born (cell
table of Large et al.\ 2025); the top axis names the layer. \textbf{{(B)}} Top: distance {d} from the lineage to its
layer's front. Bottom: the lowest percentage of edges that differ from the lineage, across all assignments on the
front (100\% \(-\) maximum lineage similarity). Layer 3's front has only 5 distinct points and contains the lineage,
so both values are 0 there. \textbf{{(C)}} Natural travel and cell-state cost divided by the exact mean cost of the
first-cousin shuffle; 1 means no better than the shuffle. Error bars are 95\% bootstrap percentile intervals from
2,000 resamples of first-cousin groups within each layer (6 groups in layer 3). B has no intervals."""


def _symbols():
    keys = ("travel_optimum", "cell_state_optimum", "natural_lineage", "null_mean", "closest_point",
            "natural_front_distance", "null_front_distance", "canonical_position")
    return {key: nt.tex(key) for key in keys}


def figure1() -> str:
    m = _symbols()
    return rf"""\textbf{{Lineage structure creates a trade-off between cell positioning and fate specification.}}
\textbf{{(A)}} Schematic of a developmental lineage tree. A sequence of cell divisions generates terminal cells with
distinct positions and molecular identities that form different tissues and organs.
\textbf{{(B)}} Two alternative lineage organizations that produce the same terminal cell identities and final
positions. Left: daughters with similar molecular states are generated from the same parent, resulting in a small
cell-state distance but requiring some cells to travel farther to their final positions. Right: distinct cell types
are generated closer to their final positions, reducing travel distance but requiring larger parent-to-daughter
changes in molecular state.
\textbf{{(C)}} The space of all possible lineages, evaluated according to their total travel and cell-state distances.
The Pareto front contains the set of lineages for which neither objective can be improved without worsening the
other. Lineages away from the front are dominated by alternatives that achieve lower costs along both objectives and
would therefore be disfavored if these costs influence developmental performance or organismal fitness.
\textbf{{(D)}} Endpoint coordinates and canonical metrics. The travel optimum {m['travel_optimum']} maps to \((0,1)\) and
the cell-state optimum {m['cell_state_optimum']} to \((1,0)\); travel and cell-state costs are normalized by the spans
between these two attained endpoint assignments. The natural lineage {m['natural_lineage']} and the first-cousin null
mean {m['null_mean']} use the same anchors. {m['closest_point']} is the closest attained sampled-front assignment to
{m['natural_lineage']} in these coordinates; {m['natural_front_distance']} and {m['null_front_distance']} are measured
from {m['natural_lineage']} and {m['null_mean']} to this same assignment. Canonical position {m['canonical_position']}
is the fraction of front arc length from {m['travel_optimum']} to {m['closest_point']} (green arc; the orange arc runs
from {m['closest_point']} to {m['cell_state_optimum']}). Each subtree uses its own endpoints for shape summaries, while
assignment comparisons within a cost space share one reference. This display transformation leaves the optimization
and selected assignments unchanged."""


def figure_s2() -> str:
    return r"""\textbf{Choosing the reporter proteins of the cell-state cost.}
Cell-state distance is the cosine distance between protein-reporter profiles (z-scored intensities) of a parent slot
and a child, over 20 of the 210 reporters. The 20 are chosen by terminal fate alone, never by travel or by the
Pareto front. All panels use the 275-cell \emph{C.\@ elegans} terminal cohort.
\textbf{(A)} The 20 reporters with the largest coefficients in an L2-regularized multinomial logistic regression that
classifies terminal cells into fate classes; bar color gives the class of each reporter's largest coefficient.
Inset: importance of all 210 reporters by rank.
\textbf{(B)} Cosine distance between terminal sisters of the same fine cell type (35 pairs) and of different fine
types (63 pairs; WormBase cell descriptions), with the top-20 and with all 210 reporters. \(d\) is Cohen's \(d\) of
the difference, the sibling separation.
\textbf{(C)} Sibling separation with 95\% bootstrap intervals (2,000 resamples of sister pairs) for the top-20, the
more variable half of the panel (HV pool, 105 reporters) and all 210 reporters, against 200 random 20-reporter sets
drawn from the HV pool (violin; dot, median).
\textbf{(D)} Mean cosine distance between all pairs of cohort cells by lineage path length, the number of divisions
separating two cells through their last common ancestor (sisters 2, first cousins 4; lengths pooled in twos), for
the top-20, all 210 reporters and 200 random 20-reporter sets from the HV pool (band, 5--95\%)."""


def figure2() -> str:
    return r"""\textbf{The pooled terminal lineage lies near the travel--cell-state Pareto front.}
\textbf{(A)} The analysis uses the 275 natural terminal parent--child edges shared by three stage-matched
\emph{C.\@ elegans} tracking embryos. Travel is the equal mean of the three edge-distance matrices after division by
each embryo's global natural travel total; cell-state distance is top-20 protein cosine distance. The black curve
connects 301 weighted assignment solutions; connecting segments need not be attainable assignments. Axes are
fractions of the pooled front's endpoint cost spans, with the travel optimum at \((0,1)\) and the cell-state optimum
at \((1,0)\). The red cross marks the natural lineage, shown at its transformed position rather than forced to the
origin. First-, second- and third-cousin shuffles and the full-random inset use the same pooled endpoint reference;
the inset has its own axis limits.
\textbf{(B)} Nested cousin-shuffling null models progressively relax the lineage neighborhood within which terminal
parent assignments are permuted. Terminal cells (white circles) are permuted among the parent slots of cells that
share a grandparent (first-cousin shuffle), a great-grandparent (second-cousin) or a great-great-grandparent
(third-cousin); each shared ancestor takes the color of its shuffle, and brackets mark each shuffle's range. The
full-random shuffle permutes all terminal cells. Terminal identities, positions and molecular states remain fixed."""


def figure3() -> str:
    m = _symbols()
    return rf"""\textbf{{Lineage similarity and rewiring along the pooled terminal Pareto front.}}
Lineage similarity is the fraction of the 275 natural terminal parent--child edges that an assignment keeps.
\textbf{{(A)}} Lineage similarity along the pooled front of Figure~2A, against travel distance in the same endpoint
coordinates. The red cross marks the natural lineage (similarity 1). Squares mark the travel optimum
{m['travel_optimum']} and the cell-state optimum {m['cell_state_optimum']}; the circle marks the maximum-similarity
assignment M. \textbf{{(B--D)}} The natural lineage (top, founder lineages labelled) and one row each for
{m['travel_optimum']}, M and {m['cell_state_optimum']}. Each arc runs from a terminal cell that changes parent (black
dot, at its place in the natural lineage) to its assigned parent, drawn at the mean position of that parent's natural
daughters. Arc color gives the tree distance between the natural and the assigned parent, in divisions. Lineage
similarity is 0.71 at {m['travel_optimum']}, 0.83 at M and 0.19 at {m['cell_state_optimum']}, where 81, 46 and 223 of the
275 terminal cells change parent."""


def figure4() -> str:
    m = _symbols()
    return rf"""\textbf{{Canonical position and distances to the front for the pooled subtree fronts.}}
Each of the 18 subtrees with at least 24 of the 275 natural terminal edges appears once, the smallest size above
which every subtree's first-cousin null and front are resolved (Methods). Rows are grouped into the root and AB branch
and the ABa, ABp and P1 branches. Left-right counterparts sit in adjacent rows joined by a bracket: ABpl and ABpr,
ABplp and ABprp, MSa and MSp, and ABalp and ABara, which correspond by fate rather than by lineage position. Canonical
metrics and the attained closest assignment {m['closest_point']} are defined in Figure~1D; each subtree uses its own
two single-objective endpoint spans. Pies report the terminal fate composition of each subtree. Gray dots show
canonical position {m['canonical_position']}. On a shared axis, pink dots show the distance {m['natural_front_distance']}
from the natural lineage to {m['closest_point']} and gold dots the distance {m['null_front_distance']} from the
first-cousin null mean {m['null_mean']} to the same assignment; each dot sits on a stem from zero. In every subtree
the natural lineage lies closer to the front than its null mean. Column scales are shared across groups. A zero
distance places the natural lineage on its sampled front. These shape-normalized coordinates are not absolute
performance comparisons between subtrees; nested subtrees are not independent biological replicates.
\(\dagger\)~ABplp lies farthest from its front because of where the track of one apoptotic cell, ABplpppapp, ends: with
that endpoint held at the cell's birth position, ABplp lies on its front, whereas the same change to either of its
other two apoptotic cells, or to three living cells matched on depth and birth time (0 of 1000 draws), leaves it
off."""


def figure7() -> str:
    """Overleaf wording (2026-11-30), taken when Figure 7 moved to the calibrated run."""
    return r"""\textbf{The \emph{C.\@ briggsae} lineage is nearly Pareto optimal.} The black curve represents all of the
Pareto optimal lineages (assignments) that balance between minimizing travel distance ($x$-axis) and cell-state
distance ($y$-axis), parameterized by $\alpha\in [0,1]$. The red `X' marks the location of the actual
\emph{C.\@ briggsae} lineage. All of the null models (first-cousin shuffle, second-cousin shuffle, third-cousin
shuffle, and full-random shuffle in the inset) lie significantly further away from the Pareto front."""


def backlog_figure7bc() -> str:
    """Backlog page (2026-11-10): the former Figure 8B-C, kept in reserve for reviewers."""
    return r"""\textbf{\emph{C.\@ briggsae} counterparts of Figures~3A and 6B (backlog).}
Kept in reserve: the gaps in data resolution between the two species (weaker \emph{C.\@ briggsae} tracking,
especially in z; RNA rather than protein cell state) make these comparisons hard to interpret.
\textbf{(B)} Lineage similarity along the \emph{C.\@ briggsae} front of Figure~7 against travel distance, as in
Figure~3A: the fraction of the 196 natural terminal edges that each assignment keeps. Squares mark the travel and
cell-state optima and the circle the maximum-similarity assignment M (similarity 0.82; 0.80 at the travel optimum and
0.15 at the cell-state optimum).
\textbf{(C)} The \emph{C.\@ briggsae} lineage by layer, as in Figure~6B, for the partial forest of the matched
cells: the 187 matched terminal cells and their ancestors, with layers numbered as in the \emph{C.\@ elegans} full
tree (layer 8 holds the leaves). Each layer's daughters are reassigned to their mothers' slots with the other layers
fixed, using AF16 3D travel and \emph{C.\@ briggsae} RNA cell state. Points sit at the median number of cells alive
when the matched \emph{C.\@ elegans} cells are born (Large et al.\ 2025). Layer 3 holds 2 cells and has no
resolved front, so C starts at layer 4. The distance axis is shared with Figure~6B. C has not been recomputed since Figure~7 moved to
\emph{C.\@ briggsae} alone (196 edges, positions in \(\mu\)m, z-scored RNA, panel ranked on its own leaves): it still
uses the 187 matched cells, a z slice as one pixel and the notebook RNA panel on stored RNA values."""


# Figure 5's panel D (2026-11-30): the largest saving below the natural lineage with any parent slot and within fate
# classes, beside C (whose printed penalties were dropped). The author wants it but it awaits the supervisor, so it
# is the set's reserve page (backlog/fig5_cell_types_alternative); True makes it the main Figure 5 and the
# three-panel version the reserve page.
FIGURE5_PANEL_D = False


def figure5(panel_d: bool | None = None) -> str:
    """Released caption of the cell-type figure (released Figure 6); (A) rewritten on 2026-11-30 for the line panel,
    (B) and (C) rewritten the same day to say what the panels show (the Overleaf wording, author-edited). With
    ``panel_d`` (default ``FIGURE5_PANEL_D``), D follows C. C's sentence on its printed penalties went with them
    (2026-11-30)."""
    panel_d = FIGURE5_PANEL_D if panel_d is None else panel_d
    m = _symbols()
    head = rf"""\textbf{{Terminal fates differ in retained lineage structure and in
the cost of type restriction under pooled travel.}} \textbf{{(A)}} Lineage
similarity of each fate class in B along the pooled unrestricted front, against
canonical position {m['canonical_position']} (Figure~4). The black curve is Figure~3A's lineage similarity over
all 275 terminal cells: the cell-weighted mean of the classes, including 10
cells in classes of at most 4 cells. Squares mark {m['travel_optimum']} and {m['cell_state_optimum']} and the
circle the maximum-similarity assignment M; the red cross marks the natural
lineage (similarity 1) at the position of its closest front point {m['closest_point']}.
\textbf{{(B)}} The front of each fate class on its own: only that class's terminal
cells are reassigned, among the parent slots they hold in the natural lineage.
Each panel uses its class's own coordinates, with the class's travel optimum at
\((0,1)\) and its cell-state optimum at \((1,0)\) (as in Figure~1D), so the panels
compare the shapes of the fronts and where the natural lineage (red cross) lies
relative to them, not their costs. Titles give the number of terminal cells. The
four classes of at most 4 cells are not shown; they are included in A and C.
\textbf{{(C)}} The cost of keeping each terminal cell within its fate class.
Black: the unrestricted front of Figure~2A, on which a terminal cell may take the
parent slot of any other. Purple: the front when terminal cells may exchange
parent slots only with cells of the same fate class, as in B; at each weight
\(\alpha\) it adds up the optimal assignments of the six classes in B and of the
four classes of at most 4 cells. Both fronts are drawn in the unrestricted
front's coordinates (Figure~1D), with squares at each front's two optima.
Because every restricted assignment is also an assignment allowed in the
unrestricted setting, the purple front never lies below the black one."""
    if not panel_d:
        return head
    return head + r"""
\textbf{(D)} The largest saving below the natural lineage's cost, in standard
deviations of the first-cousin shuffle: with any parent slot (black; the optima
of the black front in C) and within fate classes (purple; the optima of the
purple front), drawn as a share of the black. Within fate classes, travel can be
lowered by only 0.27 of the 2.23 possible (12\%), but cell state by 24.8 of 39.5
(63\%): almost all of the travel saving along the unrestricted front requires
terminal cells to take parent slots of other fate classes."""


def figure5_alternative() -> str:
    """Reserve page of the set: Figure 5 in the version ``FIGURE5_PANEL_D`` does not choose."""
    return figure5(not FIGURE5_PANEL_D)


def figure_s1() -> str:
    """Released caption of the tracking-robustness figure (released S3), unchanged."""
    return r"""\textbf{Geometry dependence of terminal assignments and the pooled
travel compromise.} The same 275 terminal edges and top-20 protein cosine
costs are used throughout. Colors identify assignment sets optimized using
each of three embryos separately or pooled travel. Travel is measured in
embryo~1 (A), embryo~2 (B), embryo~3 (C), or the pooled geometry (D), with
assignments held fixed during transfer. Pooled travel is the equal mean of
embryo-specific travel costs divided by their respective natural-lineage
totals. Solid curves are optimized for the displayed geometry; dashed curves
show the other three sources. Each curve connects 301 weighted-sweep
solutions; connecting segments guide the eye and need not represent
attainable assignments. Each panel uses its native front's endpoint anchors
for all four curves and the natural lineage (X). Main axes show the full
sampled fronts; insets enlarge the marked near-natural regions in the same
coordinates. The pooled assignments provide a compromise between the
distinct native fronts of the three measured embryos. Variation in biology
and tracking is not separated here, and these embryos do not establish
performance in unmeasured embryos; the earlier leave-one-geometry-out check
improved held-out travel in only 2 of 12 settings."""


def figure_s3() -> str:
    """Draft caption of the simulated embryos (lineage-time model; runs ``time_sweep_20261218``,
    ``example_embryo_20261218`` and ``pseudotypes_20261226``), as drafted for Overleaf beside Supplementary Note 1
    (2026-12-26: an alternative explanation, with panel D on what the model lacks). The build checks its numbers
    against the runs (``__main__.figure_s3_claims``)."""
    d, u = nt.symbol("natural_front_distance"), nt.symbol("canonical_position")
    return rf"""\textbf{{Simulated embryos also lie close to their Pareto fronts, but lack spatially organized cell types.}}
In the simulated embryos (Supplementary Note~1), cells divide, move locally and pass part of their state to their
daughters. Median travel and cell-state distance per terminal edge, and the similarity of terminal sisters, are
fitted to the real embryo.
\textbf{{(A)}} A simulated embryo (the median distance to the front of 50), drawn as in Figure~2A: its lineage
(green dot) lies on its Pareto front, and its cousin shuffles lie farther away.
\textbf{{(B)}} Distance ${d}$ from the lineage to its front relative to the distance of the full-random shuffle
(0 on the front, 1 as far as random wirings; mean of 50 embryos), against the median cell-state distance between a
terminal cell and its mother. Each line is one travel level; the band is the 5--95\% range of the 50 embryos at the
fitted travel. Values below $10^{{-5}}$ are drawn at the floor.
\textbf{{(C)}} Position ${u}$ of the lineage's nearest front point (median of 50 embryos; 0 at the travel
optimum, 1 at the cell-state optimum). In B and C, the \emph{{C.\@ elegans}} lineage (red X) and the simulations
fitted to it (green dot) have the same median travel and cell-state distance (0.39) and are compared vertically
(dotted line): the \emph{{C.\@ elegans}} lineage lies farther from its front (0.005; all 50 simulated lineages are
closer) and nearer the travel optimum (${u} = 0.24$). Simulated embryos reach the real distance at a cell-state
distance of 0.63 per division, or at 1.7 times the real travel.
\textbf{{(D)}} Depth of terminal cells (percentile of distance from the embryo's center). Left: the six major fate
classes of \emph{{C.\@ elegans}}; small dots, cells of one tracked embryo; X and bar, mean and range of the class
means in three embryos. Right: the simulated cells grouped by clustering their states into six groups of the same
relative sizes; small dots, cells of the embryo in A; large dot and bar, median and 5--95\% range of the group means
in 50 embryos. Rows match by size only. Fate class explains 48--53\% of the variance in depth in the real embryos
(chance-corrected);
the simulated groups explain 3\% (median; at most 12\%)."""


AGREED = {"6": figure6}
DRAFT = {"1": figure1, "2": figure2, "3": figure3, "4": figure4, "7": figure7, "S2": figure_s2, "S3": figure_s3}
RELEASED = {"5": figure5, "S1": figure_s1}
BACKLOG = {"7B-C": backlog_figure7bc, "5": figure5_alternative}
