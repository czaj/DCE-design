"""Helpers of the tests of work package M3-L1 (Laplace surrogate of panel mixed logit models).

The reference files are in tests/reference/l1, written by refL1 of dce_dev_reference.m:
cases.json (search models, draws, dd_lapinfo, dd_lapdesign, dd_crit, dd_critgrad),
searches.json (dd_localsearch and dd_rowexchange with the surrogate), ranking.json and speed.json.
"""
from __future__ import annotations

import dataclasses
import json
import os
from functools import lru_cache

import numpy as np

import reference as ref
from dcedesign import rng
from dcedesign.compile import compile_spec
from dcedesign.crit import crit
from dcedesign.draws import Draws, draws_from_matlab
from dcedesign.info import rowinfo
from dcedesign.laplace import Lap
from dcedesign.options import make_options
from dcedesign.regressors import X
from dcedesign.search.model import search_model

L1 = os.path.join(ref.REF, "l1")


def have(name: str = "cases.json") -> bool:
    return os.path.isfile(os.path.join(L1, name))


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    with open(os.path.join(L1, name), encoding="utf-8") as f:
        return json.load(f)


def cases() -> list:
    return load("cases.json")["cases"] if have("cases.json") else []


def searches(kind: str) -> list:
    """The records of searches.json: kind 'localsearch', 'kicks' or 'rowexchange'."""
    return load("searches.json")[kind] if have("searches.json") else []


def levels(x) -> np.ndarray:
    """A design that MATLAB wrote (level indices from 1) as 0-based integers."""
    return ref.arr(x).astype(np.int64) - 1


def options_of(rec: dict) -> dict:
    return dict(rec["options"]) if isinstance(rec.get("options"), dict) else {}


@lru_cache(maxsize=None)
def _compiled(text: str):
    return compile_spec(json.loads(text))


def compiled(rec: dict):
    """The compiled specification of a record (shared between tests: do not change it)."""
    C = _compiled(json.dumps(rec["spec"]))           # the order of the keys is part of a specification
    assert C.hash == rec.get("hash", C.hash), "Python and MATLAB compiled different specifications"
    return C


def lap_of(w, Pr: int):
    """``laplace.Lap`` from what l1Lap wrote; None where the model has no surrogate (MATLAB: [])."""
    if not isinstance(w, dict):
        return None
    t = ref.arr(w["t"])
    if Pr == 0:
        t = np.zeros((int(w["nOut"]), 0))       # no random coefficient: nothing to hold
    else:
        t = None if t.size == 0 else t.reshape(Pr, -1, order="F").T     # [] before dd_draws
    return Lap(units=int(w["units"]), c=ref.vec(w["c"]), t=t, nOut=int(w["nOut"]), nIn=int(w["nIn"]), nOutMax=int(w["nOutMax"]))


def coefficients(x, P: int) -> np.ndarray:
    """MATLAB's B (P-by-R) as [R, P]."""
    return np.ascontiguousarray(ref.arr(x).reshape(P, -1, order="F").T)


def with_matlab_draws(Cs, B: list, laps: list, Sg=None, eta=None):
    """The search specification with MATLAB's draws put in: (Cs, DR).

    B[m]: the coefficients of model m as MATLAB wrote them; laps[m]: its
    Laplace surrogate after dd_draws (t and nOut), or [] for a model without;
    Sg[m], eta[m]: spreads and standardised draws of a mixed logit model
    (the surrogate 'rp').
    """
    Cs = dataclasses.replace(Cs) if dataclasses.is_dataclass(Cs) else Cs
    Cs.model = list(Cs.model)
    DR = []
    for m, Mm in enumerate(Cs.model):
        Bm = coefficients(B[m], Mm.P)
        lap = lap_of(laps[m], Mm.Pr)
        assert (lap is None) == (Mm.lap is None)
        if lap is not None:
            assert lap.units == Mm.lap.units and lap.nIn == Mm.lap.nIn and lap.nOutMax == Mm.lap.nOutMax
            assert np.array_equal(lap.c, Mm.lap.c) or ref.close(lap.c, Mm.lap.c, rtol=1e-15)
            Cs.model[m] = dataclasses.replace(Mm, lap=lap)
            DR.append(Draws(R=Bm.shape[0], B=Bm, Sg=None))
        elif Mm.type != "mnl":
            DR.append(draws_from_matlab({"R": Bm.shape[0], "B": ref.arr(B[m]), "Sg": ref.arr(Sg[m]), "eta": ref.arr(eta[m])}, Mm))
        else:
            DR.append(Draws(R=Bm.shape[0], B=Bm, Sg=np.zeros((Bm.shape[0], 0))))
    return Cs, DR


def search_setup(rec: dict, **more):
    """(C, Cs, DR, o) of a record of searches.json or ranking.json: Python's search model with MATLAB's draws."""
    C = compiled(rec)
    opts = options_of(rec)
    opts.update(more)
    o = make_options(C.spec, Verbose=0, **opts)
    Cs = search_model(C, o)
    assert [Mm.type for Mm in Cs.model] == list(rec.get("type", ["mnl"] * Cs.M)) and [Mm.stat for Mm in Cs.model] == list(rec["stat"])
    Cs, DR = with_matlab_draws(Cs, rec["B"], rec["lap"], rec.get("Sg"), rec.get("eta"))
    assert [d.R for d in DR] == [int(v) for v in ref.vec(rec["R"])]
    assert Cs.criterion == rec["criterion"] and ref.close(Cs.w, ref.vec(rec["w"]), rtol=0)
    return C, Cs, DR, o


def matlab_points(dr: dict):
    """The source of uniform points for ``draws.draws`` that hands out the points MATLAB used (l1Draws)."""

    def points(n: int, d: int, purpose: int, m: int) -> np.ndarray:
        q = dr["models"][m]
        if purpose == rng.PRIOR:
            u = ref.arr(q["uPrior"])
        elif purpose == rng.COEF:
            u = ref.arr(q["uCoef"])
        else:
            raise AssertionError("stream %d is not used by the search draws" % purpose)
        if n == 0 or d == 0:
            return np.zeros((n, d))
        assert u.shape == (n, d), (u.shape, n, d, purpose, m)
        return u

    return points


def objective(Cs, D: np.ndarray, DR) -> float:
    """The search objective of a design from regressors.X, info.rowinfo and crit.crit: sum of w * criterion."""
    f = 0.0
    for m, Mm in enumerate(Cs.model):
        if Cs.w[m] > 0:
            It = rowinfo(Mm, X(Mm, D), DR[m]).sum(axis=0)
            f += Cs.w[m] * crit(It[None], Mm, Cs.criterion)[0][0]
    return float(f)


def groups_of(y) -> list:
    yv = np.asarray(y).ravel()
    return [np.flatnonzero(yv == b) for b in np.unique(yv)]
