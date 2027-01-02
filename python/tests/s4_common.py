"""Helpers of the tests of work package M1-S4 (multistart search and design); no tests here.

The reference numbers are in tests/reference/s4, written by refS4 in
dce_dev_reference.m: results of MATLAB's dce_design and dd_search for
specifications, seeds and options, the designs of dd_initial and dd_kick on
the substreams of the search, and probes of the generator 'mrg32k3a'.
"""
from __future__ import annotations

import contextlib
import copy
import json
import os
from functools import lru_cache

import numpy as np

import reference as ref
from dcedesign.search import multistart, rowexchange

REF4 = os.path.join(ref.REF, "s4")
#: The specifications with one multinomial logit and fixed priors that are searched (fixedIds in refS4).
FIXED = ["balance_none_maxprob", "base2", "base3", "bayes_stat_fixed", "coding_mix", "constants_false", "constraint_operators",
         "criterion_a", "decimal_levels", "dominance_list_sq", "dominance_off", "dominance_text_on", "dominance_zero_prior",
         "example_pilot", "exclude_known", "exclude_nuisance", "frequency_rules", "inline_priors", "labelled_dominance_list",
         "labels_notes_search", "scenario", "single_level", "three_factors", "units", "water_main_fixed",
         "task_t01_basic_sq", "task_t02_dummy_base", "task_t03_prior_scale", "task_t04_wtp_priors", "task_t06_constraints",
         "task_t07_sq_own_level", "task_t08_labelled", "task_t12_evaluate_old", "task_t13_sample_size",
         "task_t14_scenario_interaction", "task_t15_effects_coding", "task_t19_maxprob", "task_t20_choose_rows",
         "task_t21_no_priors", "task_t23_large", "task_t24_constant_out", "task_t25_wrong_sign", "task_t26_unidentified"]
#: Two objectives (or first-order values) closer than this, relative, are a tie: rounding decides which is smaller.
TIE = 1e-12


def have(name: str) -> bool:
    return os.path.isfile(os.path.join(REF4, name + ".json"))


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    with open(os.path.join(REF4, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def runs(name: str) -> list:
    return load(name)["runs"] if have(name) else []


def spec_of(rec: dict) -> dict:
    """The specification of a record: its own, or that of the case file with its id."""
    if "spec" in rec:
        return copy.deepcopy(rec["spec"])
    return copy.deepcopy(ref.case(rec["id"])["spec"])


def options_of(rec: dict) -> dict:
    """The options of a record as keywords of ``design`` (a starting design as a matrix of level values)."""
    out = {}
    for k, v in (rec.get("options") or {}).items():
        out[k] = ref.arr(v) if ref.is_arr(v) else v
    return out


def label(rec: dict) -> str:
    o = rec.get("options") or {}
    return rec["id"] + "".join("-%s=%s" % (k, "matrix" if isinstance(v, dict) else v) for k, v in o.items())


def values_of(result: dict) -> np.ndarray:
    """The design of a result as level values [S, K]."""
    T = result["design"]
    return np.column_stack([np.asarray(T[k], dtype=float) for k in list(T)[2:]])


def sorted_rows(V) -> np.ndarray:
    V = np.asarray(V, dtype=float)
    return V[np.lexsort(V.T[::-1])]


def same_design(result: dict, w: dict) -> bool:
    """The result has the tasks of MATLAB's design (the order of the tasks depends on the blocks, which differ)."""
    a = sorted_rows(values_of(result))
    b = sorted_rows(ref.arr(w["values"]))
    return a.shape == b.shape and bool(np.array_equal(a, b))


def matlab_hash(C) -> np.ndarray:
    """C.hashW of MATLAB 0.6.0 where a task fits into one number (dd_rowkeys): the weight of a column is the
    product of the numbers of levels of the columns before it, so that two tasks have the same key only if they
    are the same task. (Until 0.5.0: a hash, randi(2^20, K, 1) of an mt19937ar stream with seed 12345.)"""
    L = [int(v) for v in C.L]
    assert float(np.prod(np.asarray(L, dtype=float))) <= 2.0 ** 51, "the keys of this specification need two numbers"
    return np.concatenate([[1], np.cumprod(L[:-1])]).astype(np.int64)


@contextlib.contextmanager
def matlab_row_hash():
    """Searches inside compare rows as MATLAB does.

    Nothing to do since MATLAB 0.6.0, whose row keys are exact like the codes of this package. (Until 0.5.0
    MATLAB compared rows through a hash that could take two different tasks for one, and the searches inside
    were given its weights.) Kept so that the tests say where the comparison of rows matters.
    """
    yield


@contextlib.contextmanager
def count_ties():
    """Count the decisions of the searches inside that rounding makes.

    Yields a dict of counts: ``objective`` (a look at a column, or at a row in
    row exchange, in which the best move has a twin with the same objective to
    the last digits) and ``order`` (two moves that were evaluated have the same
    first-order value, which orders the evaluation). Where such a tie occurs,
    MATLAB and Python can take different moves, because their arithmetic
    differs in the last digit; a search without one follows MATLAB's path.
    """
    n = {"objective": 0, "order": 0, "searches": 0}
    orig_ls = multistart.local_search
    orig_best = rowexchange._best

    def traced(C, D, DR, o, rng, cache=None, quick=False):
        tr: list = []
        out = orig_ls(C, D, DR, o, rng, cache, quick, trace=tr)
        n["searches"] += 1
        for q in tr:
            f = np.sort(np.asarray(q["f"], dtype=float))
            if q["best"] is not None and f.size > 1 and f[1] - f[0] <= TIE * abs(f[0]):
                n["objective"] += 1
            lb = q["lb"]
            if lb is not None and len(lb) > 1 and f.size > 0:
                if np.any(np.diff(lb[:f.size + 1]) <= TIE * abs(q["obj"])):
                    n["order"] += 1
        return out

    def best(f, ii, s):
        g = np.sort(np.where(np.isnan(f), np.inf, f))
        if g.size > 1 and np.isfinite(g[0]) and g[1] - g[0] <= TIE * abs(g[0]):
            n["objective"] += 1
        return orig_best(f, ii, s)

    multistart.local_search = traced
    rowexchange._best = best
    try:
        yield n
    finally:
        multistart.local_search = orig_ls
        rowexchange._best = orig_best


def untimed(schedule):
    """The record of a schedule (``info`` of the search, ``search.schedule`` of a result) without ``seconds``.

    MATLAB 0.6.0 records the time of the search there; a time is not compared.
    """
    if not isinstance(schedule, dict):
        return schedule
    return {k: v for k, v in schedule.items() if k != "seconds"}


def tied_starts(result: dict) -> bool:
    """Two starts ended with the same objective to the last digits: which design is listed first depends on rounding."""
    f = np.sort(np.asarray(result["search"]["startObjectives"], dtype=float))
    f = f[np.isfinite(f)]
    return bool(f.size > 1 and np.any(np.diff(f) <= TIE * np.abs(f[:-1])))


def scalar(x):
    """A number that MATLAB wrote alone or as a {size, data} array of one element."""
    if ref.is_arr(x):
        a = ref.arr(x)
        return a.ravel()[0].item() if a.size == 1 else a
    return x


def vector(x) -> np.ndarray:
    """A row that MATLAB's jsonencode wrote as a number (one element), a list, or {size, data}."""
    if ref.is_arr(x):
        return ref.arr(x).ravel(order="F").astype(float)
    if x is None:
        return np.zeros(0)
    return np.atleast_1d(np.asarray(x, dtype=float)).ravel()
