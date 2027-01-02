"""Helpers of the tests of work package M4-O1 (orthogonal designs): the reference files and the comparisons.

Reference numbers: tests/reference/orth/orthogonal.json (what dce_orthogonal returned for the calls of
calls.json in that folder, or its error) and oa.json (the arrays of dd_oa), written by refOrth of
dce_dev_reference.m.
"""
from __future__ import annotations

import importlib
import json
import math
import os
import sys
from functools import lru_cache

import numpy as np

import advice_reference as ar
import m7b_common
import m7c_helpers as m7c
import reference as ref
from dcedesign import _matlab
from dcedesign.orthogonal import orthogonal

orth_module = importlib.import_module("dcedesign.orthogonal")       # dcedesign.orthogonal itself is the function

FOLDER = os.path.join(ref.REF, "orth")
RESULTS = os.path.join(FOLDER, "orthogonal.json")
ARRAYS = os.path.join(FOLDER, "oa.json")


def have() -> bool:
    return ref.have_reference() and os.path.isfile(RESULTS) and os.path.isfile(ARRAYS)


@lru_cache(maxsize=None)
def calls() -> dict:
    if not os.path.isfile(RESULTS):
        return {}
    with open(RESULTS, encoding="utf-8") as f:
        return {c["id"]: c for c in json.load(f)["calls"]}


@lru_cache(maxsize=None)
def sequences() -> dict:
    if not os.path.isfile(ARRAYS):
        return {}
    with open(ARRAYS, encoding="utf-8") as f:
        return {q["id"]: q for q in json.load(f)["sequences"]}


def dispatch(spec: dict, opts: dict) -> dict:
    """What dce_design does with spec.type (dce_design.m:72-91): the options of the caller follow 'Type' and so win."""
    kind = str(spec.get("type", "")).lower()
    assert kind in ("orthogonal", "orthogonal-simultaneous", "orthogonal-sequential"), kind
    return orthogonal(spec, **{"Type": "sequential" if kind == "orthogonal-sequential" else "simultaneous", **opts})


def run(c: dict, **more) -> dict:
    """The call as the dumper made it, through ``design`` where the dumper went through dce_design."""
    opts = {"Verbose": 0}
    opts.update(c["options"])
    opts.update(more)
    if c["via"] == "design":
        from dcedesign.design import design

        try:
            return design(c["spec"], **opts)
        except NotImplementedError:             # design is not ported yet (work package M1-S4)
            return dispatch(c["spec"], opts)
    return orthogonal(c["spec"], **opts)


@lru_cache(maxsize=None)
def python_result(cid: str):
    """What the package returns for a call of the reference, and the scores of the row orders of a sequential design.

    Run once for all tests that read it (none of them changes it): ``(result,
    scores [orders, 3])``; the scores are those that ``_best_order`` compares
    (not identified, tasks that break the constraints or repeat, D-error).
    """
    trace: list = []
    real = orth_module._best_order
    orth_module._best_order = lambda *a, **k: real(*a, trace=trace, **k)
    try:
        r = run(calls()[cid])
    finally:
        orth_module._best_order = real
    return r, np.array(trace, dtype=float).reshape(-1, 3)


def design_values(r: dict) -> np.ndarray:
    return np.column_stack(list(r["design"].values())[2:])


def blocks_before_sorting(V: np.ndarray, Vs: np.ndarray, ys: np.ndarray):
    """Blocks for the rows of V such that sorting them by block, rows of a block in their order, gives (Vs, ys); or None.

    V: a design before its rows were sorted by block; Vs, ys: the sorted
    design and its blocks. Rows that occur once have one answer. A task that
    occurs several times can stand for any of its copies: all assignments are
    tried until one fits.
    """
    V = [tuple(v) for v in np.asarray(V, dtype=float).tolist()]
    Vs = [tuple(v) for v in np.asarray(Vs, dtype=float).tolist()]
    ys = [int(b) for b in np.asarray(ys).ravel()]
    if len(V) != len(Vs) or sorted(V) != sorted(Vs):
        return None
    where: dict = {}
    for i, v in enumerate(V):
        where.setdefault(v, []).append(i)
    y = [0] * len(V)
    used = [False] * len(V)
    limit = sys.getrecursionlimit()
    sys.setrecursionlimit(max(limit, 4 * len(V) + 200))

    def place(i: int, last: int) -> bool:
        if i == len(Vs):
            return True
        if i > 0 and ys[i] != ys[i - 1]:
            last = -1
        for j in where[Vs[i]]:
            if not used[j] and j > last:
                used[j] = True
                y[j] = ys[i]
                if place(i + 1, j):
                    return True
                used[j] = False
        return False

    try:
        return np.array(y) if place(0, -1) else None
    finally:
        sys.setrecursionlimit(limit)


def matlabs_blocks(monkeypatch, w: dict) -> list:
    """Stands in for the search of dcedesign.block: returns the blocks that dce_block found in MATLAB.

    The design that ``orthogonal`` passes must be MATLAB's design before the
    sort by block. The evaluation of given blocks stays that of the package.
    Returns the list that receives the arguments of every search.
    """
    real = orth_module.block
    seen: list = []

    def block(V, B, **opts):
        if any(k.lower() == "evaluate" for k in opts):
            return real(V, B, **opts)
        seen.append((np.array(V, dtype=float), B, opts))
        y = blocks_before_sorting(V, ref.arr(w["values"]), ref.vec(w["blocks"]))
        assert y is not None, "the design before blocking is not the one MATLAB had"
        return y, None

    monkeypatch.setattr(orth_module, "block", block)
    return seen


def _num(v):
    return ref.arr(v) if ref.is_arr(v) else v


def same_search(s: dict, w: dict) -> None:
    assert list(s.keys()) == list(w.keys())
    for k in s:
        if k == "maxCorrelation":
            assert abs(s[k] - w[k]) <= 1e-12, (s[k], w[k])
        else:
            assert s[k] == w[k] and type(s[k] is True) is type(w[k] is True), (k, s[k], w[k])


def same_blocking(b, wb) -> None:
    if not wb:
        assert b is None and wb == []
        return
    assert list(b.keys()) == list(wb.keys())
    assert ref.close(b["Psi"], wb["Psi"]) and ref.close(b["PsiBound"], wb["PsiBound"])
    assert b["absentLevels"] == wb["absentLevels"] and b["absentAvoidable"] == wb["absentAvoidable"]
    assert np.array_equal(b["blockSizes"], ref.vec(wb["blockSizes"]))
    assert b["extremeColumns"] == wb["extremeColumns"] and b["extremesOK"] is wb["extremesOK"]
    assert b["informationShare"] is None and wb["informationShare"] == []
    assert b["leaveOneBlockOut"] is None and wb["leaveOneBlockOut"] == []


def same_evaluation(r: dict, w: dict) -> None:
    """Everything of a result that follows from the design and its blocks (models, probabilities, counts, checks)."""
    assert ref.close(r["weights"], ref.vec(w["weights"]), rtol=0)
    assert ref.close(r["objective"], w["objective"]), (r["objective"], w["objective"])
    for f in ("probabilities", "meanShare", "maxProbability", "utilityBalance"):
        assert ref.close(r[f], _num(w[f]), rtol=1e-12), f
    assert ref.close(r["levelCounts"], ref.arr(w["levelCounts"]), rtol=0)
    assert ref.close(r["correlations"], ref.arr(w["correlations"]), rtol=1e-10, atol=1e-14), ref.explain(r["correlations"], ref.arr(w["correlations"]))
    ch, wc = r["checks"], w["checks"]
    for f in ("constraintsOK", "frequenciesOK", "identified", "violationRules"):
        assert ch[f] == wc[f], f
    assert np.array_equal(ch["violations"], ref.arr(wc["violations"]).reshape(-1, 2))
    assert np.array_equal(ch["duplicateTasks"], ref.vec(wc["duplicateTasks"]))

    assert len(r["models"]) == len(w["models"])
    for mm, q in zip(r["models"], w["models"]):
        for f in ("name", "type", "method", "stat", "identified", "parameters"):
            assert mm[f] == q[f], f
        assert np.array_equal(mm["inCriterion"], ref.vec(q["inCriterion"]).astype(bool))
        assert ref.close(mm["prior"], ref.vec(q["prior"]), rtol=0)
        info = ref.arr(q["information"])
        assert ref.close(mm["information"], info, rtol=1e-12), ref.explain(mm["information"], info)
        for f in ("DerrorFixed", "AerrorFixed", "Derror", "Aerror", "criterion"):
            assert ref.close(mm[f], q[f], rtol=1e-10), (f, mm[f], q[f])
        # the covariance is an inverse: rounding errors grow with the condition number of the information matrix
        wcov = ref.arr(q["avc"])
        fin = np.isfinite(wcov)
        tol = 1e-10
        if mm["identified"]:
            est = np.isfinite(np.diag(wcov))
            sc = np.sqrt(np.diag(info)[est])
            tol = max(1e-10, 50 * np.finfo(float).eps * np.linalg.cond(info[np.ix_(est, est)] / np.outer(sc, sc)))
        assert np.array_equal(np.isfinite(mm["avc"]), fin)
        if fin.any():
            sd = np.sqrt(np.abs(np.diag(wcov)))
            sd[~np.isfinite(sd)] = 1
            assert ref.close(mm["avc"] / np.outer(sd, sd), wcov / np.outer(sd, sd), rtol=tol), ref.explain(mm["avc"], wcov)
        for f in ("se", "tRatio", "Sestimate"):
            assert ref.close(mm[f], ref.vec(q[f]), rtol=2 * tol), (f, ref.explain(mm[f], ref.vec(q[f])))
        if q["bayes"]:
            assert list(mm["bayes"].keys()) == list(q["bayes"].keys())
            assert m7b_common.same_bayes(mm["bayes"], q["bayes"]), (mm["bayes"], q["bayes"])
        else:
            assert mm["bayes"] is None and q["bayes"] == []
        same_panel_integration(mm["panelIntegration"], q["panelIntegration"])

    assert len(r["sampleSize"]) == len(w["sampleSize"])
    for a, b in zip(r["sampleSize"], w["sampleSize"]):
        assert a["model"] == b["model"]
        if a["weakest"] != b["weakest"]:
            assert weakest_tie(w, a["weakest"], b["weakest"])
        assert ref.close(a["tasksPerRespondent"], b["tasksPerRespondent"], rtol=1e-14)
        assert ref.close(a["replications"], b["replications"], rtol=1e-8)
        if math.isfinite(b["replications"]) and abs(b["replications"] * r["blocks"].max() % 1 - 0.5) < 0.49:
            assert a["respondents"] == b["respondents"]


def same_panel_integration(pdg, want) -> None:
    """How the expectation over the coefficients of a panel model was taken (None for other models)."""
    if not want:
        assert pdg is None and want == []
        return
    assert pdg.integration == want["integration"] and pdg.tasks == want["tasks"] and bool(pdg.pooled) == bool(want.get("pooled", False))
    for f in ("ess", "noise"):
        v = want.get(f)
        assert ref.close(getattr(pdg, f), np.nan if v is None else v, rtol=1e-8), f
    m7c.same_noise(pdg, want)


def weakest_tie(w: dict, a: str, b: str) -> bool:
    """Two parameters need the same sample (a symmetric design): rounding decides which one is named as the weakest."""
    for q in w["models"]:
        se = dict(zip(q["parameters"], ref.vec(q["Sestimate"])))
        if a in se and b in se:
            return abs(se[a] - se[b]) <= 1e-12 * se[b]
    return False


def same_result(r: dict, w: dict) -> None:
    """Every field of a result of dcedesign.orthogonal against what dce_orthogonal returned.

    Not compared: ``created`` (a time). In the advice the figures that come
    from the measured speed of the computer are left out (advice_reference.mask_speed).
    """
    assert r["name"] == w["name"] and r["toolbox"] == w["toolbox"]
    assert r["specHash"] == w["specHash"]
    assert _matlab.jsonencode(r["spec"]) == _matlab.jsonencode(w["spec"])
    assert r["seed"] == w["seed"] and r["rows"] == w["rows"] and r["criterion"] == w["criterion"]
    assert r["columns"] == w["columns"] and r["alternatives"] == w["alternatives"]
    assert np.array_equal(r["levels"], ref.arr(w["levels"]).astype(int) - 1)       # the tasks, row for row
    assert list(r["design"].keys()) == w["tableNames"]
    assert np.array_equal(r["design"]["Task"], ref.vec(w["task"])) and np.array_equal(r["design"]["Block"], ref.vec(w["blocks"]))
    assert np.array_equal(design_values(r), ref.arr(w["values"]))
    assert np.array_equal(r["blocks"], ref.vec(w["blocks"]))
    same_evaluation(r, w)
    assert r["notes"] == w["notes"]
    same_search(r["search"], w["search"])
    same_blocking(r["blocking"], w["blocking"])
    assert ar.masked(r["advice"]) == ar.masked(w["advice"])


def same_report(got: str, want: str, w: dict) -> None:
    """The text of the report, line by line.

    Left out: the figures of the advice that come from the measured speed of
    the computer. The weakest parameter may be another one where two are
    equally weak in MATLAB's result.
    """
    got, want = ar.mask_speed(got).split("\n"), ar.mask_speed(want).split("\n")
    for a, b in zip(got, want):
        if a != b and m7b_common.weakest_names(a, b):
            assert weakest_tie(w, *m7b_common.weakest_names(a, b)), (a, b)
            continue
        assert a == b
    assert len(got) == len(want)


def pair_counts(A: np.ndarray, a: int, b: int) -> np.ndarray:
    """How often every pair of levels of two columns occurs (counted without the functions of the package)."""
    la, lb = int(A[:, a].max()) + 1, int(A[:, b].max()) + 1
    tab = np.zeros((la, lb), dtype=int)
    for x, y in zip(A[:, a].tolist(), A[:, b].tolist()):
        tab[x, y] += 1
    return tab


def is_orthogonal(A: np.ndarray, Lv) -> bool:
    """Strength 2 by its definition: every pair of levels of every two columns equally often."""
    S, K = A.shape
    for a in range(K):
        if not np.array_equal(np.bincount(A[:, a], minlength=int(Lv[a])), np.full(int(Lv[a]), S // int(Lv[a]))):
            return False
        for b in range(a + 1, K):
            tab = pair_counts(A, a, b)
            if tab.shape != (int(Lv[a]), int(Lv[b])) or np.any(tab * (int(Lv[a]) * int(Lv[b])) != S):
                return False
    return True
