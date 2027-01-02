"""Helpers for the comparison of the advice with MATLAB (work package M6-A1).

The advice quotes one figure that comes from a measured speed: the number of
designs that the computer evaluates per second (dd_advice.m, evaluationRate),
and the time of an exhaustive search that follows from it. Two ways to
compare such a text:

    mask_speed(text)    replaces exactly these figures by '#'; everything else
                        in the text must be equal.
    matlab_rates(...)   the rate that MATLAB measured, read back from its text,
                        so that Python can be given the same rate and the whole
                        text, figures included, must be equal.
"""
from __future__ import annotations

import copy
import dataclasses
import json
import os
import re
from functools import lru_cache

import numpy as np

import reference as ref
from dcedesign.draws import draws_from_matlab
from dcedesign.info import PanelDiag
from dcedesign.mxlcheck import mxlcheck
from dcedesign.options import make_options

A1 = os.path.join(ref.REF, "a1", "advice.json")

_RATE = re.compile(r"(Evaluating every design at about )(.+?)( per second would take )(.+?)(, so the search)")
_LISTED = re.compile(r"(That is few enough to evaluate every one \(about )(.+?)(\):)")


def mask_speed(text: str) -> str:
    """The text without the figures that depend on the speed of the computer (rate and predicted time)."""
    text = _RATE.sub(r"\1#\3#\5", text)
    return _LISTED.sub(r"\1#\3", text)


def masked(adv: list) -> list:
    return [(a["topic"], a["level"], mask_speed(a["text"])) for a in adv]


def plain(adv: list) -> list:
    return [(a["topic"], a["level"], a["text"]) for a in adv]


def _unbig(s: str) -> float:
    """The number behind a text of big() in dd_advice.m."""
    if s.startswith("10^"):
        return 10.0 ** float(s[3:])
    for word, f in ((" thousand", 1e3), (" million", 1e6), (" billion", 1e9)):
        if s.endswith(word):
            return float(s[:-len(word)]) * f
    return float(s)


def matlab_rates(adv: list, C) -> list:
    """Rates (designs per second, powers of ten) that MATLAB can have measured when it wrote this advice.

    One value when the text quotes the rate. The remark that every design can
    be evaluated quotes only the time: then every power of ten is a candidate,
    and the caller accepts the text if one of them gives it. Texts without
    such a figure: any rate.
    """
    for a in adv:
        m = _RATE.search(a["text"])
        if a["topic"] == "size" and m:
            v = _unbig(m.group(2))
            M1 = C.model[0]
            if M1.isBayes and M1.stat != "fixed":
                v = v * make_options(C.spec).BayesDraws         # the rate is quoted per prior draw
            return [10.0 ** round(np.log10(v))]
        if a["topic"] == "size" and _LISTED.search(a["text"]):
            return [10.0 ** k for k in range(0, 10)]
    return [1e6]


def fixed_rate(rate: float):
    """Stand-in for advice._evaluation_rate: the given rate where MATLAB measures one."""
    return lambda C: 2e4 if C.model[0].type != "mnl" else rate


def identified_as(msgs: list):
    """Stand-in for identify.identify (work package M6-A2): the messages MATLAB's dd_identify gave."""
    return lambda C, D=None: (list(msgs), [])


# ---------------------------------------------------------------------------- results that MATLAB wrote
def _none_if_empty(v):
    return None if isinstance(v, list) and len(v) == 0 else v


def panel_diag(pg):
    """MATLAB's panelIntegration as the object Python's measures return, or as a dict when fields are missing."""
    if pg is None:
        return None
    pg = {k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in pg.items()}
    if {"integration", "tasks", "ess", "noise", "pooled"} <= set(pg):
        # the fields of dd_designinfo and of dd_evalnoise; the 'se' of a patch written for 0.5.0 (the delta-method
        # figure, without seMethod and repetitions) is read by nothing any more
        known = {f.name for f in dataclasses.fields(PanelDiag)}
        return PanelDiag(**{k: v for k, v in pg.items() if k in known})
    return pg


def result_from_matlab(w: dict, C=None) -> dict:
    """The fields of a MATLAB result that the advice reads, in the layout of a Python result.

    w: a result as dce_dev_reference.m writes it (resultOut or adviceResult). The mixed logit check is not in it: with the
    compiled specification C it is evaluated for MATLAB's design and blocks (``test_mxlcheck.py`` compares its numbers).
    """
    r = {"design": {}, "rows": w["rows"], "alternatives": list(w["alternatives"]),
         "levels": ref.arr(w["levels"]).astype(np.int64) - 1,
         "blocks": ref.vec(w["blocks"]).astype(np.int64),
         "probabilities": ref.arr(w["probabilities"]),
         "meanShare": ref.vec(w["meanShare"]),
         "maxProbability": ref.vec(w["maxProbability"]),
         "models": [], "mxlCheck": None, "blocking": None, "search": None, "advice": []}
    if C is not None:
        r["mxlCheck"] = mxlcheck(C, r["levels"].reshape(int(w["rows"]), -1), r["blocks"], make_options(None))
    for q in w["models"]:
        r["models"].append({
            "name": q["name"], "type": q["type"], "identified": q["identified"], "parameters": list(q["parameters"]),
            "DerrorFixed": q["DerrorFixed"], "inCriterion": ref.vec(q["inCriterion"]).astype(bool),
            "Sestimate": ref.vec(q["Sestimate"]), "bayes": copy.deepcopy(_none_if_empty(q["bayes"])),
            "panelIntegration": panel_diag(_none_if_empty(q["panelIntegration"]))})
    return r


def block_sizes(w: dict, given: bool):
    """The block sizes dce_evaluate passes to the compiler: only when blocks were given."""
    return np.bincount(ref.vec(w["blocks"]).astype(np.int64))[1:] if given else None


@lru_cache(maxsize=None)
def _design_file(cid: str) -> str:
    with open(os.path.join(ref.REF, "designs", cid + ".json"), encoding="utf-8") as f:
        return f.read()


def searched(cid: str) -> tuple:
    """search and blocking of the result dce_design returned for a case (tests/reference/designs), as Python has them."""
    g = json.loads(_design_file(cid))
    return _none_if_empty(g.get("search")), _none_if_empty(g.get("blocking"))


def _value(v):
    if isinstance(v, list):
        if v and all(isinstance(x, bool) for x in v):
            return np.array(v, dtype=bool)
        return np.array([np.nan if x is None else x for x in v], dtype=float)
    return copy.deepcopy(v)


def apply_set(result: dict, st: dict) -> None:
    """One assignment of a patch (tests/reference/a1/make_specs.py): path in MATLAB syntax, 1-based indices."""
    tokens = re.findall(r"([A-Za-z_]\w*)(?:\((\d+)\))?", st["path"])
    obj = result
    for name, index in tokens[:-1]:
        if obj.get(name) is None:
            obj[name] = {}
        obj = obj[name][int(index) - 1] if index else obj[name]
    name, index = tokens[-1]
    if "remove" in st:
        obj[name] = {k: v for k, v in obj[name].items() if k != st["remove"]}
        return
    v = _value(st["value"])
    if name == "blocks":
        v = v.astype(np.int64)
    if name == "panelIntegration":
        v = panel_diag(v)
    if index:
        obj[name][int(index) - 1] = v
    else:
        obj[name] = v


# ---------------------------------------------------------------------------- the draws MATLAB used
def _unpack(x):
    return {k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in x.items()}


def imported_draws(c: dict, d: dict, C):
    """The draws of a case design as two lists (at the prior means, over the prior distribution), or None."""
    src = d
    if "drawsOf" in d:
        src = next(q for q in c["designs"] if q["tag"] == d["drawsOf"])
    if "draws" not in src:
        return None
    out = []
    for key in ("fixed", "bayes"):
        lst = []
        for m, Mm in enumerate(C.model):
            q = src["draws"][key][m]
            lst.append(draws_from_matlab(_unpack(q), Mm) if isinstance(q, dict) else None)
        out.append(lst)
    for m in range(C.M):                    # a model summarised at the prior means has no second set
        if out[1][m] is None:
            out[1][m] = out[0][m]
    return tuple(out)


@lru_cache(maxsize=None)
def a1() -> dict:
    """tests/reference/a1/advice.json."""
    with open(A1, encoding="utf-8") as f:
        return json.load(f)


def have_a1() -> bool:
    return os.path.isfile(A1)
