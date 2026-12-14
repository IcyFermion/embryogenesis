"""Fate classes of terminal cells: the one cell classification used across the project.

The classes are the labels the protein-selection classifier is trained on
(``expression_embedding/elegans_protein_feature_ranking.py``, merge schema D of
``elegans_protein_linear_baseline.ipynb``): WormBase cell types (``wormweb.type`` in
``data/2023-06-29_entropy_cell_key_V2.csv``) merged into fate classes. Terminal cells
without a type are programmed deaths, and so are the two tail-spike cells (type ``tail``:
ABplppppppa and ABprppppppa). The 494 profiled cells that do not divide again fall in
ten classes, and so do the 275 terminal cells of the cohort.

Every analysis or figure that groups terminal cells by fate takes its labels from here, so
the selection of the 20 proteins and everything downstream of it share one standard. The
assignment itself stays in the ranking script, which is a hashed source of the Figure 6 and
Figure S2 runs; this module loads that script instead of copying its table.
``terminal_pareto.subtree_analysis.build_type_map`` is hash-pinned and keeps ``tail`` as a
class of its own; only that module's caches and the backlog cross-species run use it.
"""

from __future__ import annotations

import hashlib
import importlib.util
from collections import Counter
from functools import lru_cache
from pathlib import Path
from typing import Iterable

ROOT = Path(__file__).resolve().parent
RANKING_SCRIPT = "expression_embedding/elegans_protein_feature_ranking.py"
DEATH = "programmed_death"


@lru_cache(maxsize=1)
def _ranking():
    spec = importlib.util.spec_from_file_location("elegans_protein_feature_ranking", ROOT / RANKING_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def merge_map() -> dict[str, str]:
    """WormBase cell type -> fate class."""
    return dict(_ranking().MERGE_MAP_D)


def terminal_fate_classes(terminals: Iterable[str]) -> dict[str, str]:
    """Fate class of each terminal cell, by lineage name as ``data_loader.map_names`` gives it."""
    terminals = list(terminals)
    labels = _ranking().terminal_cell_types(terminals)
    return {cell: labels[cell] for cell in terminals}


def class_counts(terminals: Iterable[str]) -> dict[str, int]:
    """Cells per fate class."""
    return dict(Counter(terminal_fate_classes(terminals).values()))


def source_id() -> str:
    """Identity of the classification, for cache manifests: the ranking script and its hash."""
    return f"{RANKING_SCRIPT}:{hashlib.sha256((ROOT / RANKING_SCRIPT).read_bytes()).hexdigest()}"
