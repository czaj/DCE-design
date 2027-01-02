"""Helpers of the blocking tests (work package M1-B1): the hotel design, MATLAB's reference files, comparisons.

tests/reference/b1 is written by dce_dev_reference.m (refB1Blocking): the
diagnostics of dce_block for given blocks and every option, its errors, the
random designs of test_dce_block.m and searches on the blocked designs of
the case files. Indices in those files are MATLAB's (1-based); the functions
here convert them to the conventions of ``dcedesign.block``.
"""
from __future__ import annotations

import json
import os
import warnings
from functools import lru_cache
from itertools import combinations

import numpy as np

import reference as ref
from dcedesign.block import BlockWarning, block

B1 = os.path.join(ref.REF, "b1")

# ---- the hotel design of Bliemer, Hess, Collins & Amaris (2026), Table 2, as in test_dce_block.m ----
# Columns: task, blocking N (naive), O (Ngene near-orthogonal), B1 (balanced, within), B2 (balanced, across),
# Purpose, Hotel 1 Price Stars Meals Pool, Hotel 2 Price Stars Meals Pool.
T2 = np.array([
    [1, 1, 3, 3, 3, 1, 0, 1, 2, 0, 1, 2, 1, 1],
    [2, 1, 1, 1, 2, 0, 1, 1, 2, 0, 0, 2, 1, 1],
    [3, 1, 2, 2, 2, 1, 1, 1, 2, 1, 2, 0, 0, 0],
    [4, 1, 2, 1, 1, 1, 0, 2, 0, 1, 1, 0, 2, 0],
    [5, 1, 2, 1, 3, 1, 0, 0, 1, 1, 1, 1, 0, 0],
    [6, 1, 1, 2, 1, 1, 0, 1, 1, 1, 2, 0, 0, 0],
    [7, 2, 1, 2, 1, 0, 2, 0, 0, 1, 1, 1, 1, 0],
    [8, 2, 3, 3, 2, 0, 2, 0, 0, 1, 2, 2, 1, 0],
    [9, 2, 3, 3, 3, 0, 1, 2, 0, 0, 0, 1, 2, 1],
    [10, 2, 2, 3, 1, 1, 2, 1, 1, 1, 1, 2, 2, 0],
    [11, 2, 1, 2, 2, 1, 2, 0, 0, 0, 0, 2, 2, 1],
    [12, 2, 1, 1, 1, 0, 2, 1, 0, 0, 0, 2, 2, 1],
    [13, 3, 3, 2, 1, 0, 1, 2, 1, 0, 0, 0, 2, 1],
    [14, 3, 2, 1, 3, 0, 1, 2, 2, 1, 2, 0, 1, 0],
    [15, 3, 2, 2, 2, 1, 0, 2, 2, 0, 1, 1, 1, 1],
    [16, 3, 1, 3, 3, 0, 0, 2, 2, 0, 2, 0, 0, 1],
    [17, 3, 3, 3, 2, 0, 1, 0, 1, 1, 0, 1, 0, 0],
    [18, 3, 3, 1, 3, 1, 2, 0, 1, 0, 2, 1, 0, 1]], dtype=float)
BLK = T2[:, 1:5].astype(int)
X = T2[:, 5:14]
NAMES = ["Purpose", "Price1", "Stars1", "Meals1", "Pool1", "Price2", "Stars2", "Meals2", "Pool2"]
ACROSS = [1, 2, 3, 4, 5, 2, 3, 4, 5]            # group ids that pool the two hotels


def hotel_info() -> dict:
    """Regressors and priors of test 4 of test_dce_block.m: price, stars (2), meals (2), pool, price x business."""
    price = np.array([240.0, 180.0, 120.0])
    Xi = np.zeros((18, 2, 7))
    for j in range(2):
        off = 4 * j
        pr = price[X[:, off + 1].astype(int)]
        st, me, po = X[:, off + 2], X[:, off + 3], X[:, off + 4]
        Xi[:, j, :] = np.column_stack([pr, st == 1, st == 2, me == 1, me == 2, po == 1, pr * (X[:, 0] == 1)])
    return {"X": Xi, "beta": np.array([-0.02, 0.4, 0.7, 0.3, 0.8, 0.3, 0.0])}


# ---- independent implementations (the local functions of test_dce_block.m) ----
def all_partitions(S: int, B: int) -> np.ndarray:
    """All partitions of tasks 0..S-1 into B unlabelled blocks of equal size; one row per partition, blocks 1..B."""
    m = S // B
    out = []

    def rec(y, rest, b):
        if not rest:
            out.append(y.copy())
            return
        first, others = rest[0], rest[1:]
        for comb in combinations(others, m - 1):
            members = (first,) + comb
            yy = y.copy()
            yy[list(members)] = b
            rec(yy, [s for s in rest if s not in members], b + 1)

    rec(np.zeros(S, dtype=np.int64), list(range(S)), 1)
    return np.array(out)


def ref_objective(Xc: np.ndarray, y: np.ndarray, B: int, Sb) -> tuple:
    """h^2 and the number of absent cells, from the definition (refObjective): columns hold levels 1..L."""
    h2 = 0.0
    miss = 0
    for k in range(Xc.shape[1]):
        L = int(Xc[:, k].max())
        for b in range(B):
            n = np.bincount(Xc[y == b + 1, k].astype(int) - 1, minlength=L)
            Rr = L * n / Sb[b]
            h2 += np.mean((Rr - 1) ** 2)
            if Sb[b] >= L:
                miss += int(np.count_nonzero(n == 0))
    return h2, miss


def ref_objective_all(Xc: np.ndarray, P: np.ndarray, B: int, Sb) -> tuple:
    """ref_objective for every partition in P [n, S] at once; returns h2 [n], miss [n]."""
    n_part = P.shape[0]
    h2 = np.zeros(n_part)
    miss = np.zeros(n_part, dtype=np.int64)
    for k in range(Xc.shape[1]):
        L = int(Xc[:, k].max())
        onehot = (Xc[:, k][:, None] == np.arange(1, L + 1)[None, :]).astype(float)          # [S, L]
        for b in range(B):
            n = (P == b + 1).astype(float) @ onehot                                       # [n, L]
            h2 += np.mean((L * n / Sb[b] - 1) ** 2, axis=1)
            if Sb[b] >= L:
                miss += np.count_nonzero(n == 0, axis=1)
    return h2, miss


def ref_missing(Xc: np.ndarray, y: np.ndarray, B: int, gid, ext) -> int:
    """Required cells without a task (refMissing): every level of a group where the block has room for all,
    and the lowest and highest level of every column in ext (0-based)."""
    gid = np.asarray(gid)
    m = 0
    for b in range(1, B + 1):
        for g in np.unique(gid):
            lev = np.unique(Xc[:, gid == g])
            inside = Xc[y == b][:, gid == g]
            if inside.size >= lev.size:
                m += int(np.count_nonzero(~np.isin(lev, inside)))
        for k in ext:
            m += int(np.count_nonzero(~np.isin([Xc[:, k].min(), Xc[:, k].max()], Xc[y == b, k])))
    return m


# ---- MATLAB's reference files ----
def have(name: str) -> bool:
    return os.path.isfile(os.path.join(B1, name + ".json"))


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    with open(os.path.join(B1, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def design_of(x):
    """The first argument of dce_block: an array, or a table as a dict of columns."""
    if ref.is_arr(x):
        a = ref.arr(x)
        return a.astype(float)
    cols = {}
    for name, col in zip(x["names"], x["columns"]):
        cols[name] = ref.arr(col).ravel(order="F") if ref.is_arr(col) else list(col)
    return cols


def scalar(x):
    return ref.arr(x).ravel()[0].item()


def options_of(q: dict) -> dict:
    """Options of a MATLAB call as keyword arguments of ``block``: column indices become 0-based."""
    o = {}
    for name, v in q.items():
        if name == "Groups":
            o[name] = [ref.idx(c) for c in v["cells"]] if "cells" in v else ref.vec(v["vector"])
        elif name == "Extremes":
            o[name] = ref.idx(v)
        elif name == "Info":
            info = {"X": ref.arr(v["X"]).astype(float)}
            if "beta" in v:
                info["beta"] = ref.vec(v["beta"])
            if "avail" in v:
                info["avail"] = ref.arr(v["avail"]).astype(bool)
            o[name] = info
        elif name in ("Names", "Select"):
            o[name] = v
        elif name in ("Evaluate", "BlockSizes"):
            o[name] = ref.vec(v)
        else:
            o[name] = scalar(v)
    return o


def compare(out: dict, w: dict, given_y: bool = True) -> list:
    """Differences between the diagnostics of ``block`` and what MATLAB wrote (b1Out), as a list of texts.

    given_y: the blocks were given, so y and everything that follows from it must agree; otherwise only what
    does not depend on the blocks is compared. Numbers: 1e-10 relative to the largest element (``reference.close``),
    also those that come from a solve or a determinant; counts, names, ranks, flags and texts: equal.
    """
    bad = []

    def num(name, a, b, rtol=1e-10, atol=0.0):
        if not ref.close(a, b, rtol=rtol, atol=atol):
            bad.append("%s: %s (python %r, MATLAB %r)" % (name, ref.explain(np.asarray(a, dtype=float).ravel(), np.asarray(b, dtype=float).ravel())
                                                          if np.size(a) == np.size(b) else "sizes differ", a, b))

    def same(name, a, b):
        a, b = np.asarray(a), np.asarray(b)
        if a.shape != b.shape or not np.array_equal(a, b):
            bad.append("%s: python %r, MATLAB %r" % (name, a.tolist(), b.tolist()))

    same("blockSizes", out["blockSizes"], ref.vec(w["blockSizes"]).astype(int))
    num("hmax", out["hmax"], w["hmax"])
    num("PsiBound", out["PsiBound"], w["PsiBound"])
    num("PsiWithinBound", out["PsiWithinBound"], w["PsiWithinBound"])
    same("designBalanced", out["designBalanced"], w["designBalanced"])
    if [g.tolist() for g in out["grouping"]["groups"]] != [ref.idx(g).tolist() for g in w["grouping"]["groups"]]:
        bad.append("grouping.groups")
    if [g.tolist() for g in out["grouping"]["levels"]] != [ref.vec(g).tolist() for g in w["grouping"]["levels"]]:
        bad.append("grouping.levels")
    same("grouping.dropped", out["grouping"]["dropped"], ref.idx(w["grouping"]["dropped"]))
    if out["names"] != list(w["names"]):
        bad.append("names: %r, %r" % (out["names"], w["names"]))
    if [v.tolist() for v in out["levels"]] != [ref.vec(v).tolist() for v in w["levels"]]:
        bad.append("levels")
    if out["search"]["groupWarnings"] != list(w["search"]["groupWarnings"]):
        bad.append("groupWarnings: %r, %r" % (out["search"]["groupWarnings"], w["search"]["groupWarnings"]))
    for f in ("evaluateOnly", "restarts", "iterations", "polish", "acceptEqual", "select", "tolerance", "seed"):
        if out["search"][f] != w["search"][f]:
            bad.append("search.%s: python %r, MATLAB %r" % (f, out["search"][f], w["search"][f]))
    if not given_y:
        return bad

    same("y", out["y"], ref.vec(w["y"]).astype(int))
    num("Psi", out["Psi"], w["Psi"])
    num("h", out["h"], w["h"])
    num("PsiWithin", out["PsiWithin"], w["PsiWithin"])
    same("absentRequired", out["absentRequired"], w["absentRequired"])
    num("CramerV", out["CramerV"], ref.vec(w["CramerV"]))
    num("corrNgene", out["corrNgene"], w["corrNgene"])
    if "counts" in w:
        data = ref.arr(w["counts"]["data"])
        if list(out["counts"].keys()) != list(w["counts"]["names"]):
            bad.append("counts: names %r, %r" % (list(out["counts"].keys()), w["counts"]["names"]))
        else:
            mine = np.column_stack([np.asarray(v, dtype=float) for v in out["counts"].values()])
            mine[:, 1] += 1                 # Level is an index: 0-based in Python
            if mine.shape != data.shape or not np.array_equal(mine, data, equal_nan=True):
                bad.append("counts")
    a, wa = out["absent"], w["absent"]
    same("absent.Block", a["Block"], ref.vec(wa["Block"]).astype(int))
    if list(a["Column"]) != list(wa["Column"]):
        bad.append("absent.Column")
    same("absent.Level", a["Level"], ref.vec(wa["Level"]))
    same("absent.Avoidable", a["Avoidable"], ref.vec(wa["Avoidable"]).astype(bool))
    e, we = out["extremes"], w["extremes"]
    same("extremes.Block", e["Block"], ref.vec(we["Block"]).astype(int))
    if list(e["Column"]) != list(we["Column"]):
        bad.append("extremes.Column")
    same("extremes.HasLowest", e["HasLowest"], ref.vec(we["HasLowest"]).astype(bool))
    same("extremes.HasHighest", e["HasHighest"], ref.vec(we["HasHighest"]).astype(bool))
    wi = w["info"]
    if not isinstance(wi, dict):
        if out["info"] is not None:
            bad.append("info: MATLAB has none")
    elif out["info"] is None:
        bad.append("info: python has none")
    else:
        i = out["info"]
        num("info.I", i["I"], ref.arr(wi["I"]))
        num("info.Derror", i["Derror"], wi["Derror"])
        num("info.share", i["share"], ref.vec(wi["share"]))
        num("info.DerrorLOBO", i["DerrorLOBO"], ref.vec(wi["DerrorLOBO"]))
        same("info.blockRank", i["blockRank"], ref.vec(wi["blockRank"]).astype(int))
        num("info.DerrorBlock", i["DerrorBlock"], ref.vec(wi["DerrorBlock"]))
        num("info.LOBOratio", i["LOBOratio"], ref.vec(wi["LOBOratio"]))
    return bad


def candidates_of(w: dict) -> dict:
    """The candidates table of a MATLAB search as arrays."""
    return {k: ref.vec(v) for k, v in w["candidates"].items()}


# ---- the blocked designs of the case files (search.json) ----
SEARCH = load("search")["designs"] if have("search") else []
SEARCH_IDS = [q["cases"][0].replace("/", "-") for q in SEARCH]


def search_options(q: dict, info: bool = True) -> dict:
    """The options of blockDesign in dce_design.m for a design of search.json (without Info: as dce_orthogonal)."""
    S = ref.arr(q["V"]).shape[0]
    o = {"Names": q["names"], "Verbose": False, "Seed": 1, "Restarts": 30, "Iterations": max(1000, 20 * S)}
    ext = ref.idx(q["extremes"])
    if ext.size:
        o["Extremes"] = ext
    if info:
        o["Info"] = {"X": ref.arr(q["info"]["X"]), "beta": ref.vec(q["info"]["beta"])}
    return o


def quiet(design, B, **options):
    """``block`` without the warning about a design that does not identify model 1 (MATLAB warns as well)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BlockWarning)
        return block(design, B, **options)
