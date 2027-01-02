"""Helpers of the tests of work package M3-L2 (the panel stages of ``design`` and ``panelpolish``); no tests here.

The reference numbers are in tests/reference/l2, written by refL2 in
dce_dev_reference.m:

stages.json  runs of MATLAB's dce_design for specifications with a panel mixed
             logit, at small effort, with the states between its stages (the
             designs of the surrogate search, every blocking, the candidates
             and their criteria, the Laplace stage, the chosen design, the
             panel stage, the final design) and the result of dce_design.
more.json    more such runs: a Bayesian multinomial logit next to the panel
             model.
polish.json  dd_panelpolish called directly from a blocked random start.

Two kinds of runs. With ``DrawType = 'halton'`` and ``PanelIntegration =
'prior'`` every draw is one that Python makes itself, number for number, so
such a run can be followed from the seed. The other runs use scrambled Sobol
points and pools of normal numbers (the defaults), which Python does not
reproduce: they are followed from the states and the draws in the file.
Blocks always come from the file: ``block`` has random numbers of its own.
"""
from __future__ import annotations

import contextlib
import copy
import importlib
import json
import os
from functools import lru_cache

import numpy as np

import l1_common as l1
import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.draws import Draws, draws_from_matlab
from dcedesign.options import make_options
from dcedesign.search.model import search_model

dd = importlib.import_module("dcedesign.design")             # the module (dcedesign.design is the function)
pp = importlib.import_module("dcedesign.panelpolish")

REF2 = os.path.join(ref.REF, "l2")


def have(name: str) -> bool:
    return os.path.isfile(os.path.join(REF2, name + ".json"))


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    with open(os.path.join(REF2, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def runs(name: str) -> list:
    return load(name)["runs"] if have(name) else []


def run_id(rec: dict) -> str:
    return rec["id"]


def options_of(rec: dict) -> dict:
    return dict(rec["options"]) if isinstance(rec.get("options"), dict) else {}


def reproducible(rec: dict) -> bool:
    """Every draw of the run is one that Python makes itself (Halton points, no pools of normal numbers)."""
    o = options_of(rec)
    return o.get("DrawType") == "halton" and o.get("PanelIntegration") == "prior"


def levels(x) -> np.ndarray:
    """A design that MATLAB wrote (level indices from 1) as 0-based integers [S, K]."""
    return ref.arr(x).astype(np.int64) - 1


def labels(x) -> np.ndarray:
    return ref.arr(x).ravel(order="F").astype(np.int64)


def matrix(x, rows: int) -> np.ndarray:
    """A matrix with one row per candidate; None where MATLAB wrote an empty array."""
    a = ref.arr(x)
    return None if a.size == 0 else np.asarray(a, dtype=float).reshape(rows, -1, order="F")


def listed(x) -> list:
    """A cell array that jsonencode wrote (a list, or the one element itself)."""
    return x if isinstance(x, list) else [x]


def setup(rec: dict):
    """(C, o, oV) as ``design`` has them after the search of a record: effort filled in, the validation options."""
    C = compile_spec(copy.deepcopy(rec["spec"]))
    assert C.hash == rec["hash"], "Python and MATLAB compiled different specifications"
    o = make_options(C.spec, Verbose=0, **options_of(rec))
    Cs, DR = dd.prepare_search(C, o)[:2]
    if "effort" in rec:
        e = rec["effort"]
        assert (o.Restarts, o.Kicks, o.PanelPolish, o.method) == (e["Restarts"], e["Kicks"], e["PanelPolish"], e["method"])
    oV = copy.copy(o)
    oV.Seed = o.Seed + dd.VALIDATION_SEED
    oV.EvalPanelRespondents = min(o.EvalPanelRespondents, 2000)
    if any(C.w[m] > 0 and Cs.model[m].type == "mnl" and Cs.model[m].lap is None and DR[m].R > 1 for m in range(C.M)):
        oV.EvalBayesDraws = max(o.EvalBayesDraws, 8192)     # a Bayesian multinomial logit next to the panel model
    return C, o, oV


def laplace_pair(C, o, written: list):
    """The Laplace model of the comparison with MATLAB's draws put in: (CL, DRL) of ``design.laplace_model``."""
    oL = copy.copy(o)
    oL.LaplaceDraws = dd.LAPLACE_DRAWS_FACTOR * o.LaplaceDraws
    oL.Seed = o.Seed + dd.VALIDATION_SEED
    CL = search_model(C, oL)
    assert [Mm.stat for Mm in CL.model] == [w["stat"] for w in written]
    return l1.with_matlab_draws(CL, [w["B"] for w in written], [w["lap"] for w in written])


def polish_draws(C, written) -> list:
    """The draws of ``panelpolish`` on the panel criterion from what l2PolishDraws wrote (one entry per model)."""
    out = []
    for Mm, q in zip(C.model, listed(written)):
        q = {k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in q.items()}
        if Mm.type == "mnl":
            B = np.asarray(q["B"], dtype=float).reshape(Mm.P, int(q["R"]), order="F").T
            out.append(Draws(R=int(q["R"]), B=B, Sg=np.zeros((int(q["R"]), 0))))
        else:
            d = draws_from_matlab(q, Mm)
            d.fill = False
            out.append(d)
    return out


def stand_in(criteria) -> dict:
    """What the stages read of an evaluation: the criterion of every model."""
    return {"models": [{"criterion": float(v)} for v in np.asarray(criteria, dtype=float).ravel()]}


class OffPath(AssertionError):
    """The search asked for the blocks of a design that MATLAB's run did not block: it has left MATLAB's path."""


@contextlib.contextmanager
def matlab_blocks(rec: dict):
    """``design`` inside blocks its designs as MATLAB's run did (the blockings of the record); yields the count of uses.

    A design that the record does not hold raises ``OffPath``. Blocks that are
    given (the evaluation after exchanges) go to the real function.
    """
    orig = dd.block_design
    known = [(levels(b["in"]), levels(b["D"]), labels(b["y"])) for b in listed(rec["blocked"])]
    used = {"n": 0}

    def block_design(C, D, o, y0=None):
        if y0 is not None or C.B < 2 or not o.Block:
            return orig(C, D, o, y0)
        for Din, Dout, y in known:
            if np.array_equal(Din, D):
                used["n"] += 1
                return orig(C, Dout, o, y)        # MATLAB's blocks, evaluated: the rows are sorted already
        raise OffPath("the search produced a design that MATLAB's run did not block")

    dd.block_design = block_design
    try:
        yield used
    finally:
        dd.block_design = orig


@contextlib.contextmanager
def recorded_polish():
    """Keeps the record of every call of ``panelpolish`` that ``design`` makes: yields the list of (D, st)."""
    orig = dd.panelpolish
    seen: list = []

    def panelpolish(*args, **kw):
        D, st = orig(*args, **kw)
        seen.append((D, st))
        return D, st

    dd.panelpolish = panelpolish
    try:
        yield seen
    finally:
        dd.panelpolish = orig


def check_polish(D: np.ndarray, st: dict, w: dict, M: int) -> None:
    """The design and the record of ``panelpolish`` against what l2Polish wrote."""
    assert (st["moves"], st["passes"], st["evaluations"]) == (w["moves"], w["passes"], w["evaluations"]), \
        ((st["moves"], st["passes"], st["evaluations"]), (w["moves"], w["passes"], w["evaluations"]))
    assert st["timedOut"] == bool(w["timedOut"]) and st["confirmed"] == bool(w["confirmed"])
    assert np.array_equal(D, levels(w["D"]))
    assert ref.close(st["before"], ref.vec(w["before"])), ref.explain(st["before"], ref.vec(w["before"]))
    assert ref.close(st["after"], ref.vec(w["after"])), ref.explain(st["after"], ref.vec(w["after"]))
    assert st["before"].shape == (M,) and st["after"].shape == (M,)
