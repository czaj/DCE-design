"""Helpers for the tests of the mixed logit check (result['mxlCheck']); no tests here.

``tests/reference/mxl`` is written by ``refMxl`` in dce_dev_reference.m. Other reference files hold results whose
report, advice and exported files have the check in them, but not the field itself: ``of_matlab_result`` completes
such a result, from MATLAB's .json file where there is one and otherwise by an evaluation of MATLAB's design with
MATLAB's blocks.
"""
from __future__ import annotations

import json
import math
import os
from functools import lru_cache

import numpy as np

import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.mxlcheck import mxlcheck
from dcedesign.options import make_options

MXL = os.path.join(ref.REF, "mxl")
#: The fields of mxlCheck in MATLAB's order.
FIELDS = ["model", "spreadRule", "coefficients", "priorMeansOnly", "identified", "notIdentified", "reason", "Derror", "respondentsMeans",
          "weakestMean", "respondentsSpreads", "weakestSpread", "respondentsMnl", "ratioToMnl", "tasksPerRespondent", "evaluation", "guard", "seconds"]
TEXTS = ("model", "priorMeansOnly", "identified", "notIdentified", "reason", "weakestMean", "weakestSpread")
NUMBERS = ("respondentsMeans", "respondentsSpreads", "respondentsMnl", "tasksPerRespondent")     # whole, or a ratio of whole numbers


def have(name: str) -> bool:
    return os.path.isfile(os.path.join(MXL, name + ".json"))


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    with open(os.path.join(MXL, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def runs(name: str, key: str = "runs") -> list:
    return load(name)[key] if have(name) else []


def typed(v):
    """A check written by o1Typed, as the Python package holds it (None without one)."""
    import o1_reference as o1

    q = o1.typed(v)
    if q is None:
        return None
    q["spreadRule"] = np.asarray(q["spreadRule"], dtype=float)
    c = q["coefficients"]
    for k in c:
        c[k] = list(c[k]) if k in ("Parameter", "Rule") else np.atleast_1d(np.asarray(c[k], dtype=float))
    q["notIdentified"] = list(q["notIdentified"])
    if q["guard"] is not None:
        q["guard"]["notIdentifiedByBest"] = list(q["guard"]["notIdentifiedByBest"])
    return q


def from_json(j: dict) -> dict:
    """The field of a .json file that dce_export wrote; null is NaN, and Inf for a D-error."""
    def num(x):
        return math.nan if x is None else x

    q = dict(j)
    rows = j["coefficients"] if isinstance(j["coefficients"], list) else [j["coefficients"]]
    q["coefficients"] = {k: ([r[k] for r in rows] if k in ("Parameter", "Rule") else np.array([num(r[k]) for r in rows], dtype=float)) for k in rows[0]}
    q["spreadRule"] = np.asarray(j["spreadRule"], dtype=float)
    q["Derror"] = math.inf if j["Derror"] is None else j["Derror"]
    for k in ("respondentsMeans", "respondentsSpreads", "respondentsMnl", "ratioToMnl"):
        q[k] = num(j[k])
    q["guard"] = j["guard"] or None
    return q


def evaluated(spec: dict, levels: np.ndarray, blocks: np.ndarray, rows: int, **options):
    """The check of a design (level indices) with its blocks, as dce_evaluate makes it."""
    blocks = np.asarray(blocks).astype(np.int64).ravel()
    s = json.loads(json.dumps(spec))
    s["rows"] = rows
    s.pop("blocks", None)
    if blocks.max() > 1:
        s["blocks"] = int(blocks.max())
    C = compile_spec(s, True, np.bincount(blocks)[1:])
    return mxlcheck(C, np.asarray(levels).reshape(rows, -1), blocks, make_options(C.spec, **options))


def advice_for_matlabs_blocks(result: dict, w: dict) -> list:
    """The advice on a result of ``design`` with the check of MATLAB's design and blocks in place of its own.

    result: a run that returned MATLAB's choice tasks, in blocks of its own; w: MATLAB's result (s4Result). The remark
    on the mixed logit depends on the blocks, so it can be compared with MATLAB's only for MATLAB's blocks.
    """
    from dcedesign.advice import advice

    if result["mxlCheck"] is None:
        return result["advice"]
    check = evaluated(result["spec"], ref.arr(w["levels"]).astype(np.int64) - 1, ref.vec(w["blocks"]), int(result["rows"]))
    return advice(compile_spec(json.loads(json.dumps(result["spec"]))), {**result, "mxlCheck": check})


def of_matlab_result(R: dict, exported=None):
    """The check that belongs to a result of MATLAB (``from_matlab`` of o1_reference.py); exported: the text of its .json file, or None."""
    if exported is not None:
        j = json.loads(exported).get("mxlCheck")
        return None if j is None else from_json(j)
    if R["spec"].get("type") and str(R["spec"]["type"]).lower() != "efficient":
        return None
    return evaluated(R["spec"], R["levels"], R["blocks"], int(R["rows"]))


def same_whole(a, b) -> bool:
    """Whole numbers of respondents: equal; from a billion on (with the smallest spreads), where the last digits are those of rounding, to 1e-10."""
    a, b = np.atleast_1d(np.asarray(a, dtype=float)), np.atleast_1d(np.asarray(b, dtype=float))
    small = ~(np.abs(b) >= 1e9)
    return a.shape == b.shape and np.array_equal(a[small], b[small], equal_nan=True) and np.allclose(a[~small], b[~small], rtol=1e-10, atol=0)


def same_check(got, want, rtol: float = 1e-10) -> None:
    """Every field of a check but the time; numbers of respondents are whole and must be equal (``same_whole``)."""
    assert (got is None) == (want is None)
    if want is None:
        return
    assert list(got) == list(want) == FIELDS
    for k in TEXTS:
        assert got[k] == want[k], (k, got[k], want[k])
    for k in NUMBERS:
        assert same_whole(got[k], want[k]), (k, got[k], want[k])
    assert ref.close(got["ratioToMnl"], want["ratioToMnl"], rtol=1e-14 if not want["respondentsSpreads"] >= 1e9 else 1e-10)
    assert ref.close(got["Derror"], want["Derror"], rtol=rtol), (got["Derror"], want["Derror"])
    assert np.array_equal(got["spreadRule"], want["spreadRule"]) and got["evaluation"] == want["evaluation"]
    a, b = got["coefficients"], want["coefficients"]
    assert list(a) == list(b) and a["Parameter"] == b["Parameter"] and a["Rule"] == b["Rule"]
    for k in ("PriorMean", "Range", "Spread"):
        assert ref.close(a[k], b[k], rtol=1e-14), k
    for k in ("RespondentsMean", "RespondentsSpread"):
        assert same_whole(a[k], b[k]), (k, a[k], b[k])
    g, h = got["guard"], want["guard"]
    assert (g is None) == (h is None)
    if h is not None:
        assert list(g) == list(h)
        assert {k: g[k] for k in g if k != "loss"} == {k: h[k] for k in h if k != "loss"}
        assert abs(g["loss"] - h["loss"]) <= 1e-10
