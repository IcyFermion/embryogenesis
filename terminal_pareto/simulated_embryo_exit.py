"""Simulated-embryo control with early exit and a fate switch.

Question (author, 2026-12-09, after the whole-cohort and cell-age checks): the real departures from
the inheritance models sit in epithelial and dying cells. These cells (epithelial with excretory, as
the types module's coarse class):

* are the oldest at measurement: 1.15 and 0.56 cell cycles, against 0.24 for the rest;
* have divided once fewer: median depth 9, against 10 for neurons;
* change state most from their mothers: median edge cost 0.76 and 0.53, against 0.30;
* are rarely closest to their own mother by state: 7% and 0%, against 22%;
* carry the whole travel/state-cost coupling along edges: +0.14 overall, -0.08 without them,
  +0.03 with age and the mother's cycle held fixed.

Within epithelial cells the cost rises with age (+0.43); within deaths it does not (-0.02). Does a
model in which these cells stop dividing early and change state reproduce the departures, and where
does its lineage then sit relative to its front?

Model, built on ``simulated_embryo_types`` (typed setting: progenitor rho_p 0.95, types matched; no
positional field):

* Growth: ``simulated_embryo.grow`` with two early exits (author's request, 2026-12-09).
  - Epithelial clones stop one division early: a cell of an epithelial founder clone born at depth
    ``EXIT_DEPTH`` (8; a standard embryo ends at depth 9) does not divide. This is not fitted: real
    epithelial cells have divided once fewer than neurons.
  - Deaths: at each division of a non-epithelial cell at depth ``EXIT_DEPTH - 1``, with probability
    ``p_death``, one daughter (at random) becomes a programmed death and does not divide; her sister
    goes on. Real deaths have also divided once fewer, and 25 of the 32 have no sister in the cohort
    (simulated: about 80%). Deaths born a division later would match the real age of deaths (0.56
    cycles; here about 1.4) but not these two facts.
  - End: at a fixed time, the mean time a standard embryo reaches 500 cells (real embryos are cut
    at a time point). Stopping at 500 cells would push the end later and age the exited cells
    further. Exits leave fewer cells, about 390.
  - Founder types are drawn before growth from the types module's stream, so ``assign_types`` finds
    the same founder types afterwards. Exit draws use their own stream (child 8 of the embryo's
    seed). With no exits and no fixed end the growth equals ``simulated_embryo.grow`` exactly.
* Types: ``assign_types`` (5 founders, 32% of terminal sister pairs split, as in the field run), with
  the real proportions of the cohort without deaths, the epithelial one weighted because epithelial
  clones divide less; deaths are then labelled other, as real ones are.
* State: the types module's lineage AR(1) and type signatures, with two changes.
  - Fate switch: a death's division uses ``rho_d`` in place of ``rho_t`` (one sharp change at birth).
  - Keep changing: an epithelial terminal cell's lineage part drifts after birth,
    c * lineage + sqrt(1 - c^2) * fresh noise with c = exp(-age / tau), age in cell cycles since
    birth (noise from child 9).
  - Then type signatures with weight w; z-scored over all cells; cosine costs.
* Calibration, on 20 calibration embryos, each knob from one real measurement:
  - ``p_death`` to the real share of deaths among terminal cells and the epithelial founder weight
    to the real share of epithelial cells, alternating;
  - D to the real median travel per edge (refitted: older cells travel further);
  - then, alternating: ``tau`` to the real epithelial median edge cost, ``rho_d`` to the real death
    median edge cost, ``rho_t`` to the overall median edge cost and ``w`` to the type R^2.
* Settings, paired on the same 50 seeds:
  - "types": standard growth at the field run's D with the field run's typed/none state; it must
    reproduce the cohort check's rows;
  - "exit": exit growth with no switch (rho_d = rho_t, no drift; rho_t and w refitted);
  - "exit+switch": the full model.
* Checks, not fitted: own mother closest by state, overall and by fate; the travel/state-cost
  coupling, with age and the mother's cycle held fixed, and without epithelial and dying cells; ages
  by fate; whole-cohort statistics; type composition; the Pareto readouts.

Run from the repository root in the dev environment::

    python -m terminal_pareto.simulated_embryo_exit --run-id NAME
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import json
import os
from pathlib import Path
import time

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import rankdata, spearmanr

import fate_classes as fc
from terminal_pareto import data_loader as dl
from terminal_pareto import feature_sensitivity as fs
from terminal_pareto import lineage_metrics as lm
from terminal_pareto import simulated_embryo as se
from terminal_pareto import simulated_embryo_cohort as sc
from terminal_pareto import simulated_embryo_field as sf
from terminal_pareto import simulated_embryo_types as st

VERSION = "simulated-embryo-exit-v1"
ROOT = se.ROOT
RUN_ROOT = se.RUN_ROOT
FIELD_RUN = sc.FIELD_RUN
COHORT_RUN = RUN_ROOT / "cohort_check_20261208" / "analysis"
EXIT_DEPTH = 8
EPITHELIAL, OTHER = st.CLASSES.index("epithelial"), st.CLASSES.index("other")
D_GRID = (0.0, 0.05, 0.1, 0.15, 0.2)
ROUNDS = 5
GROUPS = ("epithelial", "death", "rest")
SOURCES = sc.SOURCES + ("terminal_pareto/simulated_embryo_exit.py",)


def exit_streams(seed):
    """Exit draws and the drift noise: children 8 and 9 of the embryo's seed (0-3 growth and state,
    4-6 types, 7 the positional field)."""
    return [np.random.default_rng(s) for s in np.random.SeedSequence([se.SEED_BASE, seed]).spawn(10)[8:]]


def founder_types(seed, n_founders, proportions):
    """The founder types ``simulated_embryo_types.assign_types`` will draw (same stream, same draws)."""
    rng = st.type_streams(seed)[0]
    for _ in range(10_000):
        drawn = rng.choice(len(proportions), size=n_founders, p=np.asarray(proportions))
        if len(np.unique(drawn)) == len(proportions):
            return drawn
    raise ValueError(f"Could not draw all types on {n_founders} founders")


@dataclass
class Exits:
    clone: np.ndarray  # founder clone type, -1 before the founders
    death: np.ndarray  # programmed deaths
    exited: np.ndarray  # stopped dividing early (epithelial clones at EXIT_DEPTH, deaths)


def grow_exit(D, seed, *, n_founders=5, proportions=None, epithelial_exit=True, p_death=0.0,
              death_depth=EXIT_DEPTH, t_stop=None, random_place=False, observe=None, settings=se.Settings()):
    """``simulated_embryo.grow`` with early exits; returns (embryo, exits). Without ``proportions``
    no founder types are known and epithelial clones do not exit. ``random_place`` puts each daughter
    at a uniform random point in the shell (a control); ``observe(t, alive, positions)`` is called
    once per step, after the divisions."""
    timing, axes, brownian, _ = se.streams(seed)
    exit_rng = exit_streams(seed)[0]
    founders = None if proportions is None else founder_types(seed, n_founders, proportions)
    sigma = np.sqrt(np.log1p(settings.cycle_cv ** 2))

    def cycle():
        return settings.cycle_mean * np.exp(sigma * timing.standard_normal() - sigma ** 2 / 2)

    cap = 2 * settings.n_cells if t_stop is None else 8 * settings.n_cells
    pos, last = np.zeros((cap, 3)), np.full((cap, 3), np.nan)
    rad, birth, due = np.zeros(cap), np.zeros(cap), np.full(cap, np.inf)
    parent, names = np.full(cap, -1), ["S"]
    depth, clone = np.zeros(cap, int), np.full(cap, -1)
    death, exited = np.zeros(cap, bool), np.zeros(cap, bool)
    rad[0], due[0] = settings.shell_radius * settings.packing ** (1 / 3), cycle()
    alive, n, t = [0], 1, 0.0
    noise = np.sqrt(2 * D * settings.dt)
    shrink = 2 ** (-1 / 3)
    while True:
        if t_stop is not None and t >= t_stop:
            break
        current = np.asarray(alive)
        ready = current[due[current] <= t]
        ready = ready[np.argsort(due[ready], kind="stable")]
        if t_stop is None and len(ready) and len(alive) >= settings.n_cells:
            break  # stop just before the division that would exceed the target
        for mother in ready:
            if t_stop is None and len(alive) >= settings.n_cells:
                break
            last[mother] = pos[mother]
            if not random_place:
                axis = axes.standard_normal(3)
                axis /= np.linalg.norm(axis)
            dying = -1
            if p_death > 0 and depth[mother] == death_depth - 1 and clone[mother] != EPITHELIAL:
                draw, side = exit_rng.random(), int(exit_rng.integers(2))
                dying = side if draw < p_death else -1
            for side, (sign, suffix) in enumerate(((1, "0"), (-1, "1"))):
                if random_place:
                    direction = axes.standard_normal(3)
                    direction /= np.linalg.norm(direction)
                    pos[n] = direction * (settings.shell_radius - rad[mother] * shrink) * axes.random() ** (1 / 3)
                else:
                    pos[n] = pos[mother] + sign * rad[mother] * shrink * axis
                rad[n], parent[n], birth[n], due[n] = rad[mother] * shrink, mother, t, t + cycle()
                depth[n], clone[n] = depth[mother] + 1, clone[mother]
                if side == dying:
                    death[n] = exited[n] = True
                elif epithelial_exit and clone[n] == EPITHELIAL and depth[n] >= EXIT_DEPTH:
                    exited[n] = True
                if exited[n]:
                    due[n] = np.inf
                names.append(names[mother] + suffix)
                alive.append(n)
                n += 1
            alive.remove(mother)
            if founders is not None and n == 2 * (n_founders - 1) + 1:
                divided = set(parent[1:n].tolist())
                clone[[k for k in range(n) if k not in divided]] = founders
        if observe is not None:
            observe(t, np.asarray(alive), pos[alive])
        current = np.asarray(alive)
        p, r = pos[current], rad[current]
        force = np.zeros_like(p)
        if len(current) > 1:
            pairs = cKDTree(p).query_pairs(2 * r.max(), output_type="ndarray")
            if len(pairs):
                i, j = pairs.T
                delta = p[j] - p[i]
                dist = np.maximum(np.linalg.norm(delta, axis=1), 1e-12)  # guard: random placement
                overlap = r[i] + r[j] - dist
                keep = overlap > 0
                push = (overlap[keep] / dist[keep])[:, None] * delta[keep]
                np.add.at(force, j[keep], push)
                np.add.at(force, i[keep], -push)
        centre = np.maximum(np.linalg.norm(p, axis=1), 1e-12)
        outside = centre + r - settings.shell_radius
        wall = outside > 0
        force[wall] -= (outside[wall] / centre[wall])[:, None] * p[wall]
        pos[current] = p + settings.dt * settings.relax_rate * force + noise * brownian.standard_normal(p.shape)
        t += settings.dt
    current = np.asarray(alive)
    last[current] = pos[current]
    terminal = np.asarray(sorted(current, key=lambda k: names[k]))
    embryo = se.Embryo(seed, float(D), names, parent[:n].copy(), last[:n].copy(), rad[:n].copy(),
                       birth[:n].copy(), terminal, float(t))
    return embryo, Exits(clone[:n].copy(), death[:n].copy(), exited[:n].copy())


def exit_types(embryo, exits, n_founders, split, proportions):
    """Types module labels on the exit tree; deaths are labelled other."""
    types = st.assign_types(embryo, n_founders, split, proportions)
    founders = st.founders(embryo, n_founders)
    if exits.clone.max() >= 0 and not np.array_equal(types[founders], exits.clone[founders]):
        raise ValueError("Founder types drawn during growth differ from assign_types")
    types[exits.death] = OTHER
    return types


# ── States ──

def exit_states(embryo, noise, drift_noise, signatures, types, levels, rho_p, rho_t, w, *, death, rho_d,
                drifting, age, tau):
    """Types-module states with a death switch (``rho_d`` at a death's division) and a drift after
    birth for the ``drifting`` cells (c = exp(-age / tau); ``tau=None``: none). With ``rho_d == rho_t``
    and ``tau=None`` this equals ``simulated_embryo_types.type_states``."""
    terminal = np.zeros(len(embryo.names), bool)
    terminal[embryo.terminal] = True
    states = np.empty_like(noise)
    states[0] = noise[0]
    for cells in levels:
        rho = np.where(terminal[cells], rho_t, rho_p)
        rho = np.where(death[cells], rho_d, rho)[:, None]
        states[cells] = rho * states[embryo.parent[cells]] + np.sqrt(1 - rho ** 2) * noise[cells]
    if tau is not None and len(drifting):
        c = np.exp(-age[drifting] / tau)[:, None]
        states[drifting] = c * states[drifting] + np.sqrt(1 - c ** 2) * drift_noise[drifting]
    if w > 0:
        typed = types >= 0
        states[typed] = np.sqrt(1 - w) * states[typed] + np.sqrt(w) * signatures[types[typed]]
    return (states - states.mean(axis=0)) / states.std(axis=0)


class ExitPrepared:
    """Per-embryo inputs of the exit model, reused across calibration steps and settings."""

    def __init__(self, embryo, exits, types, settings=se.Settings()):
        self.embryo, self.exits, self.types = embryo, exits, types
        self.noise = se.state_noise(embryo, settings)
        self.drift_noise = exit_streams(embryo.seed)[1].standard_normal(self.noise.shape)
        self.signatures = st.type_streams(embryo.seed)[1].standard_normal((len(st.CLASSES), settings.n_features))
        self.levels = st.depth_order(embryo)
        self.mothers = embryo.parent[embryo.terminal]
        self.age = (embryo.t_end - embryo.birth) / settings.cycle_mean
        groups = terminal_groups(types[embryo.terminal], exits.death[embryo.terminal])
        self.columns = {name: np.flatnonzero(groups == name) for name in GROUPS}
        self.drifting = embryo.terminal[self.columns["epithelial"]]

    def states(self, rho_p, rho_t, w, rho_d=None, tau=None):
        return exit_states(self.embryo, self.noise, self.drift_noise, self.signatures, self.types, self.levels,
                           rho_p, rho_t, w, death=self.exits.death, rho_d=rho_t if rho_d is None else rho_d,
                           drifting=self.drifting, age=self.age, tau=tau)

    def stats(self, *args, **kwargs):
        """Median edge cost overall, type R^2, median edge cost of epithelial cells and of deaths."""
        states = self.states(*args, **kwargs)
        x, y = states[self.mothers], states[self.embryo.terminal]
        cost = 1 - (x * y).sum(axis=1) / np.linalg.norm(x, axis=1) / np.linalg.norm(y, axis=1)
        group = {name: float(np.median(cost[cols])) if len(cols) else np.nan for name, cols in self.columns.items()}
        return np.asarray([np.median(cost), st.type_r2(y, self.types[self.embryo.terminal]),
                           group["epithelial"], group["death"]])


def terminal_groups(types, death):
    """Epithelial (not dying), death, rest, for terminal cells."""
    return np.where(death, "death", np.where(types == EPITHELIAL, "epithelial", "rest"))


# ── Readouts shared by the real cohort and the simulations ──

def partial_spearman(x, y, controls):
    """Spearman partial correlation: ranks, ranked controls regressed out, residuals correlated."""
    rx, ry = rankdata(x), rankdata(y)
    design = np.column_stack([np.ones(len(rx))] + [rankdata(c) for c in controls])
    residual = lambda v: v - design @ np.linalg.lstsq(design, v, rcond=None)[0]  # noqa: E731
    a, b = residual(rx), residual(ry)
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def closer_counts(state, parents):
    """Per terminal cell, the number of distinct mothers closer by state than its own (as in
    ``simulated_embryo_cohort.mother_recognition``)."""
    parents = np.asarray(parents)
    _, first = np.unique(parents, return_index=True)
    slots = np.sort(first)
    mothers, cost = parents[slots], state[slots]
    own = np.asarray([int(np.flatnonzero(mothers == p)[0]) for p in parents])
    return (cost < cost[own, np.arange(len(parents))][None, :]).sum(axis=0)


def fate_readouts(travel, cost, age, mother_cycle, groups, counts):
    """By-fate recognition and edge costs, ages, and the travel/state-cost coupling checks
    (per terminal cell: travel and cost to the own mother, age and the mother's cycle in cycles)."""
    out = {}
    for name in GROUPS:
        chosen = groups == name
        out[f"share_{name}"] = float(np.mean(chosen))
        out[f"own_closest_{name}"] = float(np.mean(counts[chosen] == 0)) if chosen.any() else np.nan
        out[f"closer_median_{name}"] = float(np.median(counts[chosen])) if chosen.any() else np.nan
        out[f"edge_cost_{name}"] = float(np.median(cost[chosen])) if chosen.any() else np.nan
        out[f"age_{name}"] = float(np.median(age[chosen])) if chosen.any() else np.nan
    rest = groups == "rest"
    out.update(coupling=float(spearmanr(travel, cost)[0]),
               coupling_age_fixed=partial_spearman(travel, cost, [age, mother_cycle]),
               coupling_without=float(spearmanr(travel[rest], cost[rest])[0]),
               age_travel=float(spearmanr(age, travel)[0]), age_cost=float(spearmanr(age, cost)[0]),
               age_cost_rest=float(spearmanr(age[rest], cost[rest])[0]),
               age_travel_rest=float(spearmanr(age[rest], travel[rest])[0]))
    epithelial = groups == "epithelial"
    if epithelial.sum() > 2:
        out["age_cost_epithelial"] = float(spearmanr(age[epithelial], cost[epithelial])[0])
    return out


def real_exit_reference():
    """The real cohort's targets and checks: ages in cycles (time points over the median cycle of
    the mothers), by-fate recognition and costs, the coupling checks; ages averaged over embryos."""
    index = lm.build_lineage_tree_index(dl.load_json(str(ROOT / "data/cell_lineage.json")))
    primary, state = fs.load_primary(index)
    children, parents = [c for c, _ in primary.terms], list(primary.parents)
    fine = fc.terminal_fate_classes(children)
    coarse = np.asarray([st.CLASSES.index(st.COARSE.get(fine[c], "other")) for c in children])
    death = np.asarray([fine[c] == "programmed_death" for c in children])
    ages, cycles = [], []
    for _, path, cutoff in dl.CE_REPLICATES:
        tracks = pd.read_csv(path, sep="\t")
        tracks = tracks[tracks.t <= cutoff]
        first, last = tracks.groupby("name").t.min(), tracks.groupby("name").t.max()
        ages.append([cutoff - first[c] for c in children])
        cycles.append([last[p] - first[p] + 1 for p in parents])
    mother_cycle = np.mean(cycles, axis=0)
    unit = float(np.median(mother_cycle))
    age = np.mean(ages, axis=0) / unit
    groups = terminal_groups(coarse, death)
    out = fate_readouts(np.diag(primary.travel["raw3d"]), np.diag(state), age, mother_cycle / unit, groups,
                        closer_counts(state, parents))
    out.update(cycle_time_points=unit, n=len(children), edge_cost=float(np.median(np.diag(state))),
               own_closest=float(np.mean(closer_counts(state, parents) == 0)),
               composition={name: float(np.mean(coarse == k)) for k, name in enumerate(st.CLASSES)},
               proportions_without_deaths=[float(np.mean(coarse[~death] == k)) for k in range(len(st.CLASSES))])
    return out


# ── Calibration ──

def _grow_task(task):
    D, seed, kwargs, settings = task
    return grow_exit(D, seed, settings=settings, **kwargs)


def grow_many(D, seeds, kwargs, workers, settings):
    with ProcessPoolExecutor(min(workers, len(seeds))) as pool:
        return list(pool.map(_grow_task, [(D, seed, kwargs, settings) for seed in seeds]))


def death_share(grown):
    return float(np.mean([exits.death[embryo.terminal].mean() for embryo, exits in grown]))


def weighted(proportions, weight):
    """Founder-type proportions with the epithelial share multiplied by ``weight``."""
    p = np.asarray(proportions, float).copy()
    p[EPITHELIAL] *= weight
    return (p / p.sum()).tolist()


def tree_shares(seeds, kwargs, record, workers, settings):
    """Mean terminal shares of deaths and of epithelial cells (not dying); the tree does not depend on D."""
    grown = grow_many(0.0, seeds, kwargs, workers, settings)
    death, epithelial = [], []
    for embryo, exits in grown:
        labels = exit_types(embryo, exits, record["n_founders"], record["split"], kwargs["proportions"])
        groups = terminal_groups(labels[embryo.terminal], exits.death[embryo.terminal])
        death.append(np.mean(groups == "death"))
        epithelial.append(np.mean(groups == "epithelial"))
    return float(np.mean(death)), float(np.mean(epithelial))


def travel_median(grown):
    return float(np.mean([np.median(np.linalg.norm(e.position[e.terminal] - e.position[e.parent[e.terminal]],
                                                   axis=1)) for e, _ in grown]))


def calibrate_growth(record, real, n_embryos, workers, settings, rounds=3, steps=10):
    """End time: the mean time a standard embryo reaches 500 cells. Then, alternating, p_death to the
    real share of deaths and the epithelial founder weight to the real share of epithelial cells.
    Then D to the real median travel per edge (grid, interpolated, checked)."""
    seeds = [se.CALIBRATION_OFFSET + k for k in range(n_embryos)]
    with ProcessPoolExecutor(min(workers, len(seeds))) as pool:
        t_stop = float(np.mean([e.t_end for e in pool.map(se.grow, [record["D_star"]] * len(seeds), seeds,
                                                          [settings] * len(seeds))]))
    base = dict(n_founders=record["n_founders"], t_stop=t_stop)
    proportions = real["proportions_without_deaths"]
    p_death, weight, scan = 0.5, 1.0, []

    def shares(p, w):
        value = tree_shares(seeds, dict(base, p_death=p, proportions=weighted(proportions, w)), record, workers,
                            settings)
        scan.append(dict(p_death=p, epithelial_weight=w, death_share=value[0], epithelial_share=value[1]))
        return value

    for _ in range(rounds):
        p_death = st.bisect(lambda v: shares(v, weight)[0], 0.0, 1.0, True, real["share_death"], steps=steps)
        weight = float(np.exp(st.bisect(lambda v: shares(p_death, float(np.exp(v)))[1], np.log(0.25), np.log(8.0),
                                        True, real["share_epithelial"], steps=steps)))
    kwargs = dict(base, p_death=p_death, proportions=weighted(proportions, weight))
    curve = {D: travel_median(grow_many(D, seeds, kwargs, workers, settings)) for D in D_GRID}
    values = np.asarray(list(curve.values()))
    goal = record["targets"]["travel_edge_median"]
    if not (np.all(np.diff(values) > 0) and values[0] < goal < values[-1]):
        raise ValueError(f"Travel target {goal:.3f} not bracketed: {curve}")
    D = float(np.interp(goal, values, np.asarray(D_GRID)))
    grown = grow_many(D, seeds, kwargs, workers, settings)
    death, epithelial = tree_shares(seeds, kwargs, record, workers, settings)
    check = dict(death_share=death, epithelial_share=epithelial, travel_median=travel_median(grown),
                 n_terminal=float(np.mean([len(e.terminal) for e, _ in grown])))
    return dict(t_stop=t_stop, p_death=p_death, epithelial_weight=weight, proportions=kwargs["proportions"], D=D,
                travel_curve={str(k): v for k, v in curve.items()}, check=check), grown, pd.DataFrame(scan)


def mean_exit_stats(prepared, **params):
    return np.nanmean([p.stats(**params) for p in prepared], axis=0)


def solve_exit_state(prepared, targets, rho_p, switch, rounds=ROUNDS):
    """Alternating bisection: tau (epithelial cost) and rho_d (death cost) when ``switch``, then rho_t
    (overall median cost) and w (type R^2)."""
    params = dict(rho_p=rho_p, rho_t=0.7, w=0.15, rho_d=None, tau=None)
    if switch:
        params.update(rho_d=0.5, tau=1.0)
    stat = lambda k, **change: mean_exit_stats(prepared, **dict(params, **change))[k]  # noqa: E731
    for _ in range(rounds):
        if switch:
            log_tau = st.bisect(lambda v: stat(2, tau=float(np.exp(v))), np.log(0.01), np.log(100.0), False,
                                targets["epithelial"], steps=30)
            params["tau"] = float(np.exp(log_tau))
            params["rho_d"] = st.bisect(lambda v: stat(3, rho_d=v), 0.0, 0.999, False, targets["death"], steps=30)
        params["rho_t"] = st.bisect(lambda v: stat(0, rho_t=v), 0.0, 0.999, False, targets["overall"], steps=30)
        params["w"] = st.bisect(lambda v: stat(1, w=v), 0.0, 0.95, True, targets["type_r2"], steps=30)
    check = mean_exit_stats(prepared, **params)
    return dict(params, check_overall=float(check[0]), check_type_r2=float(check[1]),
                check_epithelial=float(check[2]), check_death=float(check[3]))


# ── Simulated embryos ──

def readout_row(source, seed, embryo, types, death, states, settings, n_real):
    travel, state = se.cost_matrices(embryo, states)
    children = [embryo.names[k] for k in embryo.terminal]
    mothers = embryo.parent[embryo.terminal]
    parents = [embryo.names[k] for k in mothers]
    index = lm.build_lineage_tree_index(se.lineage_json(embryo))
    readouts = se.readouts(travel, state, children, parents, index, identity=f"{VERSION}:{seed}:{source}")
    unit = states / np.linalg.norm(states, axis=1, keepdims=True)
    cohort = embryo.terminal[st.type_streams(seed)[2].choice(len(embryo.terminal), n_real, replace=False)]
    paths = sc.path_lengths([sc.name_chain(embryo.names[k]) for k in cohort])
    pairs = {}
    for k in embryo.terminal:
        pairs.setdefault(embryo.parent[k], []).append(k)
    sisters = np.asarray([v for v in pairs.values() if len(v) == 2])
    terminal_types = types[embryo.terminal]
    groups = terminal_groups(terminal_types, death[embryo.terminal])
    age = (embryo.t_end - embryo.birth[embryo.terminal]) / settings.cycle_mean
    mother_cycle = (embryo.birth[embryo.terminal] - embryo.birth[mothers]) / settings.cycle_mean
    row = dict(source=source, seed=seed, D=embryo.D, t_end=embryo.t_end / settings.cycle_mean,
               **sc.cohort_stats(states[cohort], embryo.position[cohort], types[cohort], paths),
               **sc.mother_recognition(state, parents, sc.name_chain),
               **sc.relative_ancestry(unit, embryo.terminal, embryo.parent),
               sister_cost=float(np.median(1 - (unit[sisters[:, 0]] * unit[sisters[:, 1]]).sum(axis=1))),
               edge_cost=float(np.median(np.diag(state))),
               edge_coupling=sf.edge_coupling(np.diag(travel), np.diag(state)),
               neighbour_state_ratio=sf.neighbour_state_ratio(states[cohort], embryo.position[cohort]),
               type_r2_all=st.type_r2(states[embryo.terminal], terminal_types),
               **{f"composition_{name}": float(np.mean(terminal_types == k)) for k, name in enumerate(st.CLASSES)},
               **fate_readouts(np.diag(travel), np.diag(state), age, mother_cycle, groups,
                               closer_counts(state, parents)))
    row.update({name: readouts[name] for name in (
        "d_LP", "d_CP", "d_full_random", "u_L", "similarity_travel", "similarity_state", "max_similarity",
        "natural_travel_z", "natural_state_z", "travel_edge_median", "edge_corr_first_cousin_median",
        "edge_corr_first_cousin_frac_le_lineage")})
    row.update(front_fraction=row["d_LP"] / row["d_full_random"], cp_fraction=row["d_CP"] / row["d_full_random"])
    return row


def _simulate_embryo(task):
    seed, record, calibration, settings = task
    n_real = record["real_types"]["n"]
    embryo = se.grow(record["D_star"], seed, settings)
    types = st.assign_types(embryo, record["n_founders"], record["split"], record["real_types"]["proportions"])
    typed = record["states"]["typed/none"]
    baseline = st.type_states(embryo, se.state_noise(embryo, settings),
                              st.type_streams(seed)[1].standard_normal((len(st.CLASSES), settings.n_features)),
                              types, st.depth_order(embryo), 0.95, typed["rho_t"], typed["w"])
    rows = [readout_row("types", seed, embryo, types, np.zeros(len(embryo.names), bool), baseline, settings, n_real)]
    grown, exits = grow_exit(calibration["D"], seed, n_founders=record["n_founders"],
                             proportions=calibration["proportions"], p_death=calibration["p_death"],
                             t_stop=calibration["t_stop"], settings=settings)
    exit_labels = exit_types(grown, exits, record["n_founders"], record["split"], calibration["proportions"])
    prepared = ExitPrepared(grown, exits, exit_labels, settings)
    for source, params in calibration["states"].items():
        states = prepared.states(**{k: params[k] for k in ("rho_p", "rho_t", "w", "rho_d", "tau")})
        rows.append(readout_row(source, seed, grown, exit_labels, exits.death, states, settings, n_real))
    return rows


def gate_cohort_run(sims):
    """The "types" rows must reproduce the cohort check's typed/none rows (same growth and states)."""
    theirs = pd.read_csv(COHORT_RUN / "simulated_cohort.csv")
    theirs = theirs[theirs.source == "typed/none"]
    ours = sims[sims.source == "types"]
    merged = ours.merge(theirs, on="seed", suffixes=("", "_cohort"))
    if len(merged) != len(ours):
        raise ValueError("Cohort-run rows missing")
    columns = ("own_closest", "closer_share", "edge_cost", "sister_cost", "grandmother_cost", "edge_coupling",
               "neighbour_state_ratio", "participation", "path_3_4")
    worst = max(float(np.max(np.abs(merged[c] - merged[f"{c}_cohort"]))) for c in columns)
    if worst > se.TOL:
        raise ValueError(f"Baseline differs from the cohort run: {worst}")
    return worst


def run(run_id, *, n_embryos=50, calibration_embryos=20, workers=None, settings=se.Settings()):
    if not run_id or Path(run_id).name != run_id:
        raise ValueError("Run identity must be a single directory name")
    out = RUN_ROOT / run_id / "analysis"
    if (out / "provenance.json").exists():
        raise FileExistsError(f"Run {run_id} exists; use a new --run-id")
    out.mkdir(parents=True, exist_ok=True)
    workers = workers or max(1, (os.cpu_count() or 2) - 2)
    started = time.time()
    record = json.loads((FIELD_RUN / "provenance.json").read_text())
    real = real_exit_reference()
    real_types = record["real_types"]
    if real["n"] != real_types["n"] or abs(real["edge_cost"] - record["targets"]["state_edge_median"]) > se.TOL:
        raise ValueError("Real cohort differs from the field run's")
    pd.DataFrame([{k: v for k, v in real.items() if not isinstance(v, (dict, list))}]).to_csv(
        out / "real_exit_reference.csv", index=False)
    growth, grown, scan = calibrate_growth(record, real, calibration_embryos, workers, settings)
    scan.to_csv(out / "calibration_shares.csv", index=False)
    print("growth", {k: growth[k] for k in ("t_stop", "p_death", "epithelial_weight", "D", "check")}, flush=True)
    proportions = growth["proportions"]
    prepared = []
    for embryo, exits in grown:
        labels = exit_types(embryo, exits, record["n_founders"], record["split"], proportions)
        prepared.append(ExitPrepared(embryo, exits, labels, settings))
    targets = dict(overall=record["targets"]["state_edge_median"], type_r2=real_types["r2"],
                   epithelial=real["edge_cost_epithelial"], death=real["edge_cost_death"])
    states = {"exit": solve_exit_state(prepared, targets, 0.95, switch=False),
              "exit+switch": solve_exit_state(prepared, targets, 0.95, switch=True)}
    print("states", states, flush=True)
    calibration = dict(growth, states=states, targets=targets)
    tasks = [(seed, record, calibration, settings) for seed in range(n_embryos)]
    with ProcessPoolExecutor(workers) as pool:
        sims = pd.DataFrame([row for rows in pool.map(_simulate_embryo, tasks) for row in rows])
    gate = gate_cohort_run(sims)
    sims.to_csv(out / "simulated_readouts.csv", index=False)
    sc.summarize(sims).to_csv(out / "summary.csv", index=False)
    provenance = dict(version=VERSION, run_id=run_id, field_run=str(FIELD_RUN.relative_to(ROOT)),
                      cohort_run=str(COHORT_RUN.relative_to(ROOT)), cohort_run_gate=gate, exit_depth=EXIT_DEPTH,
                      real={k: v for k, v in real.items()}, calibration=calibration, n_embryos=n_embryos,
                      calibration_embryos=calibration_embryos, d_grid=D_GRID, seconds=round(time.time() - started, 1),
                      sources={name: se.file_hash(ROOT / name) for name in SOURCES},
                      files={p.name: se.file_hash(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2, default=float) + "\n")
    return out, provenance


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--n-embryos", type=int, default=50)
    parser.add_argument("--calibration-embryos", type=int, default=20)
    parser.add_argument("--workers", type=int)
    args = parser.parse_args(argv)
    out, provenance = run(args.run_id, n_embryos=args.n_embryos, calibration_embryos=args.calibration_embryos,
                          workers=args.workers)
    print(out, f"{provenance['seconds']} s, gate {provenance['cohort_run_gate']:.1e}")


if __name__ == "__main__":
    main()
