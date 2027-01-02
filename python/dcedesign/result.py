"""The result of a design. Port of private/dd_result.m.

A result is a plain dict with the field names of the MATLAB result struct, in
the same order. Arrays are numpy arrays. ``design`` is a table as a dict of
columns: ``Task``, ``Block`` and one column of level values per design column
(``alt_attr``). ``levels`` holds level indices and is 0-based; everything that
is a label for people (``Task``, ``Block``, ``blocks``, task numbers in
``checks``) is 1-based, as in MATLAB and in the files.
"""
from __future__ import annotations

import datetime
import math
from typing import Optional

import numpy as np

from ._version import __version__
from .certain import certain
from .regressors import table_names, values


#: the options of the integration that a result records (result.evaluationOptions)
EVALUATION_OPTIONS = ("DrawType", "EvalRandomDraws", "EvalPanelDraws", "EvalPanelRespondents", "PanelIntegration", "PanelExactMax")


def make_result(C, D: np.ndarray, y: Optional[np.ndarray], o, meas: dict) -> dict:
    """Assemble the result of a design (dd_result). meas: the output of ``measures`` for (D, y)."""
    D = np.asarray(D)
    S = D.shape[0]
    y = np.ones(S, dtype=np.int64) if y is None or len(y) == 0 else np.asarray(y, dtype=np.int64)
    V = values(C, D)
    T = {"Task": np.arange(1, S + 1), "Block": y.copy()}
    for k, name in enumerate(table_names(C)):
        T[name] = V[:, k].copy()

    R: dict = {}
    R["name"] = C.name
    R["toolbox"] = "DCE-design " + C.version
    R["created"] = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    R["specHash"] = C.hash
    R["seed"] = o.Seed
    # The settings of the integration behind the reported values, also where they were options of the call and are
    # not in the specification: with the seed they are what simulate needs to predict the same standard errors.
    R["evaluationOptions"] = {name: getattr(o, name) for name in EVALUATION_OPTIONS}
    R["design"] = T
    R["columns"] = list(C.colName)
    R["levels"] = D.copy()
    R["blocks"] = y
    R["rows"] = S
    R["alternatives"] = list(C.altNames)
    R["criterion"] = "+".join(dict.fromkeys(Mm.crit for Mm in C.model))     # one letter, or several when the models have criteria of their own
    R["weights"] = np.asarray(C.w, dtype=float).copy()
    R["objective"] = meas["objective"]
    R["models"] = meas["models"]
    R["probabilities"] = meas["probabilities"]
    R["meanShare"] = meas["meanShare"]
    R["utilityBalance"] = meas["utilityBalance"]
    R["maxProbability"] = meas["maxProbability"]
    R["levelCounts"] = meas["levelCounts"]
    R["correlations"] = meas["correlations"]
    R["checks"] = meas["checks"]
    # respondents for a t-ratio of 1.96 on every parameter of the criterion that has a non-zero prior
    nb = int(y.max()) if S else 1
    R["sampleSize"] = []
    for r in meas["models"]:
        se = np.array(r["Sestimate"], dtype=float, copy=True)
        se[~np.asarray(r["inCriterion"], dtype=bool)] = np.nan
        if not np.any(np.isfinite(se)):
            continue
        iw = int(np.nanargmax(se))
        w = float(se[iw])
        k = nb
        if r["type"] == "rppanel" and C.panelUnit == "design":
            k = 1                       # one replication is one respondent who answers every row
        R["sampleSize"].append({"model": r["name"], "replications": w,
                                "respondents": math.ceil(w * k - 1e-9) if math.isfinite(w) else w,
                                "tasksPerRespondent": S / k, "weakest": r["parameters"][iw]})
    R["mxlCheck"] = None                # the panel mixed logit that goes with a multinomial logit (mxlcheck): filled in by the callers
    R["blocking"] = None
    R["search"] = None
    R["advice"] = []
    R["notes"] = list(C.notes)
    for m, r in enumerate(meas["models"]):
        if r["type"] == "rppanel" and C.model[m].Pr == 0:
            R["notes"].append("Model %s is a panel mixed logit without random coefficients: there is nothing to integrate over, so its "
                              "information is that of a multinomial logit and the option PanelIntegration has no effect "
                              "(panelIntegration.integration reads 'prior' whatever was asked for)." % r["name"])
        if not r["identified"]:
            # a prior in the wrong unit makes choices certain, and then nothing is identified: say so, with the size and the task
            why = certain(C.model[m], D)[0]
            if why:
                R["notes"].append("Model %s is not identified by this design at the prior means. %s" % (r["name"], why))
    R["spec"] = C.spec
    return R
