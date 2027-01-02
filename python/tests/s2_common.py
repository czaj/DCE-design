"""Helpers of the tests of work package M1-S2 (local search, gradient of the criterion)."""
from __future__ import annotations

import copy
import json
import os
from functools import lru_cache

import numpy as np

import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.crit import crit
from dcedesign.draws import Draws
from dcedesign.feasible import rowok
from dcedesign.info import rowinfo
from dcedesign.options import make_options
from dcedesign.regressors import X

S2 = os.path.join(ref.REF, "s2")


def have() -> bool:
    return ref.have_reference() and os.path.isfile(os.path.join(S2, "localsearch.json"))


@lru_cache(maxsize=None)
def records(name: str) -> list:
    """The records of tests/reference/s2/<name>.json (written by refS2 in dce_dev_reference.m)."""
    if not have():
        return []
    with open(os.path.join(S2, name + ".json"), encoding="utf-8") as f:
        return json.load(f)["records"]


def levels(x) -> np.ndarray:
    """A design of the reference files (level indices from 1) as 0-based integers."""
    return ref.arr(x).astype(np.int64) - 1


@lru_cache(maxsize=None)
def compiled(cid: str):
    return compile_spec(ref.case(cid)["compiledFrom"])


def setup(rec):
    """The compiled case as the search sees it, the draws MATLAB used and the options of a record."""
    C0 = compiled(rec["id"])
    assert C0.hash == rec["hash"], "the case file and the reference of s2 were written from different specifications"
    C = copy.copy(C0)
    C.model = [copy.copy(Mm) for Mm in C0.model]
    DR = []
    for m, Mm in enumerate(C.model):
        Mm.stat = rec["stat"][m]                   # dd_searchmodel: 'median' is searched as 'midmean'
        B = ref.arr(rec["B"][m])
        DR.append(Draws(R=B.shape[1], B=np.ascontiguousarray(B.T)))
    C.w = ref.vec(rec["w"])
    C.criterion = rec["criterion"]
    op = rec["options"]
    o = make_options(None, ScreenTop=op["ScreenTop"], ScreenDraws=op["ScreenDraws"], FullCheck=bool(op["FullCheck"]),
                     MaxPasses=op["MaxPasses"], Tol=op["Tol"], KickSize=op["KickSize"])
    return C, DR, o


def matlab_hash(C):
    """How MATLAB compares rows in the search, as the argument of ``SearchCache``.

    Since 0.6.0 MATLAB's row keys are exact (dd_rowkeys: the task read as a
    number in a mixed radix), as the codes of this package are: None, the
    package's own codes. Until 0.5.0 it was a hash, ``randi(2^20, K, 1)`` of
    an mt19937ar stream with seed 12345, under which two different tasks
    could count as one; the tests then gave the search these weights.
    """
    return None


class Replay:
    """Stands in for the random generator: returns the column orders that MATLAB drew, pass by pass."""

    def __init__(self, perms: np.ndarray, seed: int = 0) -> None:
        self.perms = [np.asarray(p, dtype=int) for p in perms]
        self.used = 0
        self.rng = np.random.default_rng(seed)

    def permutation(self, K: int) -> np.ndarray:
        self.used += 1
        if self.used <= len(self.perms):
            return self.perms[self.used - 1]
        return self.rng.permutation(K)             # more passes than MATLAB ran


def objective(C, D: np.ndarray, DR) -> float:
    """The objective of a design from nothing but the reference port of dd_crit: sum of w * criterion."""
    f = 0.0
    for m, Mm in enumerate(C.model):
        if C.w[m] > 0:
            It = rowinfo(Mm, X(Mm, D), DR[m]).sum(axis=0)
            f += C.w[m] * crit(It[None], Mm, C.criterion)[0][0]
    return float(f)


def mirror_images(C, row) -> list:
    out = []
    if C.unique and C.mirror:
        for mp in C.mirrorPairs:
            r = list(row)
            for a, b in zip(np.asarray(mp.ka).ravel(), np.asarray(mp.kb).ravel()):
                r[a], r[b] = row[b], row[a]
            out.append(tuple(int(v) for v in r))
    return out


def moves_of(C, D: np.ndarray):
    """Every move that dd_localsearch may try at design D, found by plain loops over rows (no codes, no tables).

    Yields (k, s1, s2, level): exchange the levels of rows s1 < s2 in column k
    (level is None), or give row s1 the level ``level`` (s2 is None). The rules
    are MATLAB's: the new tasks are allowed, they are not rows of the present
    design nor mirror images of such rows (the rows that change count as
    present), the two new tasks of a swap are not mirror images of each other,
    and a level change keeps the level counts inside the bounds.
    """
    S, K = D.shape
    present = {tuple(int(v) for v in r) for r in D}
    for k in range(K):
        Lk = int(C.L[k])
        if Lk < 2:
            continue
        cnt = np.bincount(D[:, k], minlength=Lk)
        Ds = np.repeat(D, Lk, axis=0)                   # row s with level l at s * Lk + l
        Ds[:, k] = np.tile(np.arange(Lk), S)
        allowed = rowok(C, Ds)
        new = {}
        for s in range(S):
            for l in range(Lk):
                t = tuple(int(v) for v in Ds[s * Lk + l])
                good = bool(allowed[s * Lk + l])
                mir = mirror_images(C, t)
                if good and C.unique:
                    good = t not in present and not any(q in present for q in mir)
                new[s, l] = (good, t, mir)
        for b in range(S):
            for a in range(b):
                if D[a, k] == D[b, k]:
                    continue
                ga, ta, ma = new[a, int(D[b, k])]
                gb, tb, mb = new[b, int(D[a, k])]
                if ga and gb and tb not in ma and ta not in mb:
                    yield k, a, b, None
        for l in range(Lk):
            for s in range(S):
                cur = int(D[s, k])
                if l != cur and cnt[cur] - 1 >= C.lo[k][cur] and cnt[l] + 1 <= C.hi[k][l] and new[s, l][0]:
                    yield k, s, None, l


def apply_move(D: np.ndarray, move) -> np.ndarray:
    k, s1, s2, level = move
    D2 = D.copy()
    if s2 is None:
        D2[s1, k] = level
    else:
        D2[s1, k], D2[s2, k] = D[s2, k], D[s1, k]
    return D2


def out_of_bounds(C, D: np.ndarray) -> int:
    """By how many tasks the level counts of D lie outside the frequency bounds."""
    n = 0
    for k in range(C.K):
        cnt = np.bincount(D[:, k], minlength=int(C.L[k]))
        n += int(np.maximum(cnt - C.hi[k], 0).sum() + np.maximum(C.lo[k] - cnt, 0).sum())
    return n
