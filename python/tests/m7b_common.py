"""Helpers of the tests of work package M7-B (C-error, S-error, willingness to pay); no tests here.

The results that the other sections of dce_dev_reference.m wrote (resultOut)
do not hold the S-error, the C-error and the willingness to pay, but what
MATLAB printed and exported from these results does. ``add_criteria`` completes
such a result, so that the report, the workbook and the exported .json file
made from it can be compared with MATLAB's in full:

* where the result was exported, the fields are read from MATLAB's .json file;
* otherwise they are worked out from MATLAB's covariance matrix, S-estimates
  and the summary of the prior draws in ``bayes``, which is MATLAB's too.
"""
from __future__ import annotations

import json
import math
import os
import re
from functools import lru_cache
from types import SimpleNamespace

import numpy as np

import mxl_common
import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.measures import _wtp_table

REF7 = os.path.join(ref.REF, "m7b")
#: The fields of a model of a result that this package added, in MATLAB's order.
FIELDS = ("SerrorFixed", "Sweakest", "costCoefficient", "CerrorFixed", "wtp", "Serror", "Cerror", "SerrorStat", "CerrorStat", "criterionName")
ORDER = ("name", "type", "parameters", "prior", "inCriterion", "panelIntegration", "information", "method", "DerrorFixed", "AerrorFixed", "avc",
         "se", "tRatio", "Sestimate", "identified", "SerrorFixed", "Sweakest", "costCoefficient", "CerrorFixed", "wtp", "stat", "Derror", "Aerror",
         "Serror", "Cerror", "SerrorStat", "CerrorStat", "bayes", "criterionName", "criterion")


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    with open(os.path.join(REF7, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def have(name: str) -> bool:
    return os.path.isfile(os.path.join(REF7, name + ".json"))


def as_list(v) -> list:
    """A struct array as jsonencode writes it: one element is the object itself."""
    return [v] if isinstance(v, dict) else list(v or [])


def number(v) -> float:
    return math.nan if v is None else v


def _from_json(m: dict, q: dict) -> None:
    for f in FIELDS:
        v = q[f]
        if f == "wtp":
            rows = as_list(v)
            v = {k: [r[k] for r in rows] for k in rows[0]} if rows else {}
            v = {k: (x if isinstance(x[0], str) else np.array([number(y) for y in x], dtype=float)) for k, x in v.items()}
        elif f in ("SerrorFixed", "Serror", "CerrorFixed", "Cerror"):
            if isinstance(v, list):
                v = None                            # [] in MATLAB: no cost coefficient
            elif v is None:                         # Inf and NaN are both null: a criterion is infinite where nothing is identified
                v = math.nan if m["identified"] else math.inf
        m[f] = v


def _from_numbers(m: dict, Mm) -> None:
    est = np.isfinite(np.diag(m["avc"])) if m["identified"] else np.ones(Mm.Pt, dtype=bool)
    Om = m["avc"][np.ix_(est, est)] if m["identified"] else None
    sest = np.where(m["inCriterion"], m["Sestimate"], np.nan)
    has = bool(np.any(np.asarray(Mm.eff) & (m["prior"] != 0)))
    m["SerrorFixed"] = (math.inf if not m["identified"] else float(np.nanmax(sest))) if has else math.nan
    m["Sweakest"] = m["parameters"][int(np.nanargmax(sest))] if np.isfinite(sest).any() else ""
    m["costCoefficient"] = Mm.wtp.costName
    m["wtp"], m["CerrorFixed"] = {}, None
    if Mm.wtp.known:
        d = SimpleNamespace(Bm=np.asarray(Mm.b0, dtype=float)[None], Sm=np.asarray(Mm.s0, dtype=float)[Mm.ridx][None], cv=None)
        m["wtp"] = _wtp_table(Mm, Mm, d, Om, est, m["SerrorFixed"])
        m["CerrorFixed"] = float((m["wtp"]["Weight"] * m["wtp"]["SE"] ** 2).sum()) if m["identified"] else math.inf
    m["criterionName"] = Mm.crit
    for name in ("Serror", "Cerror"):
        m[name], m[name + "Stat"] = m[name + "Fixed"], "fixed"
        if m["bayes"] is not None:
            b = m["bayes"][name]
            stat = Mm.stat if Mm.crit == name[0].lower() else "median"
            m[name], m[name + "Stat"] = (number(b[stat]) if isinstance(b, dict) else None), stat


def add_criteria(R: dict, exported=None) -> dict:
    """The result R (``from_matlab`` in o1_reference.py) with the fields of this package, in MATLAB's order, and the mixed logit check.

    exported: the text of the .json file that MATLAB wrote for the result, or None."""
    js = as_list(json.loads(exported)["models"]) if exported is not None else None
    Mms = compile_spec(json.loads(json.dumps(R["spec"])), True).model if js is None else None
    for i, m in enumerate(R["models"]):
        if js is not None:
            _from_json(m, js[i])
        else:
            _from_numbers(m, Mms[i])
        R["models"][i] = {k: m[k] for k in ORDER}
    R["mxlCheck"] = mxl_common.of_matlab_result(R, exported)
    return R


def listed(v) -> list:
    """A cell array of texts that jsonencode wrote."""
    return [v] if isinstance(v, str) else list(v)


def same_bayes(got: dict, want: dict, rtol: float = 1e-10) -> bool:
    """models(m).bayes of MATLAB: every number, those of the S-error and the C-error over the prior draws included."""
    for f, v in want.items():
        if f in ("Serror", "Cerror"):
            if (got[f] is None) != (not isinstance(v, dict)):       # [] in MATLAB: no cost coefficient is known
                return False
            if isinstance(v, dict) and not (list(got[f]) == list(v) and all(ref.close(got[f][k], x, rtol=rtol) for k, x in v.items())):
                return False
        elif not ref.close(got[f], v, rtol=rtol):
            return False
    return list(got) == list(want)


#: The lines of a report that name the weakest parameter: everything before the name, the name, the rest.
WEAKEST = re.compile(r"^(  Respondents for t = 1\.96 .*\(weakest: |  S-error .*\(weakest at the prior means: )(.+?)(\)\. Holds only .*|\).*)$")


def weakest_names(got: str, want: str):
    """The two parameters that two lines name as the weakest when they differ in nothing else, or None."""
    a, b = WEAKEST.match(got), WEAKEST.match(want)
    return (a.group(2), b.group(2)) if a and b and a.group(1, 3) == b.group(1, 3) else None
