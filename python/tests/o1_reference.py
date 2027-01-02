"""MATLAB results, report texts and exported files for the tests of report and export (work package M1-O1).

``tests/reference/o1`` is written by ``o1Reference`` in dce_dev_reference.m:

    <case id>.json   for every case of tests/reference/cases: the text of dce_report for each
                     evaluated design, with the time stamp and the advice of that evaluation
                     (the advice quotes a measured speed: it differs from run to run), and for
                     one design the files of dce_export. The result itself is in the case
                     file; it is repeated here only where it differs (task_t11: the Ngene
                     script gets the name of a temporary file)
    extra_*.json     evaluations with shapes that the cases do not have, with the result
    gen_*.json       results of dce_design, dce_full and dce_orthogonal (search, blocking)
    INDEX.json       the files, probes of sprintf, mat2str and writetable

``matlab_result`` turns MATLAB's result struct into the dict that the Python
package uses (levels 0-based, arrays in numpy, struct arrays as lists), so
that report and export are tested on results that Python cannot compute yet
(mixed logit, searches).
"""
from __future__ import annotations

import json
import os
from functools import lru_cache

import numpy as np

import m7b_common
import reference as ref

O1 = os.path.join(ref.REF, "o1")


def have() -> bool:
    return os.path.isfile(os.path.join(O1, "INDEX.json"))


@lru_cache(maxsize=None)
def index() -> dict:
    with open(os.path.join(O1, "INDEX.json"), encoding="utf-8") as f:
        return json.load(f)


def ids() -> list:
    """The identifiers of the files: case ids, then extra_* and gen_*."""
    if not have():
        return []
    names = [os.path.splitext(n)[0] for n in index()["files"]]
    cases = [c for c in ref.case_ids() if c in names]
    return cases + sorted(n for n in names if n not in cases)


@lru_cache(maxsize=None)
def load(fid: str) -> dict:
    """A file of tests/reference/o1."""
    with open(os.path.join(O1, fid + ".json"), encoding="utf-8") as f:
        return json.load(f)


def items(exported: bool = False) -> list:
    """All (file id, number of the design) pairs; with ``exported`` only those whose files were kept."""
    out = []
    for fid in ids():
        for i, z in enumerate(load(fid)["designs"]):
            if not exported or "exported" in z:
                out.append((fid, i))
    return out


def label(item) -> str:
    fid, i = item
    return "%s-%s" % (fid, load(fid)["designs"][i]["tag"])


def case_design(fid: str, i: int):
    """The design of the case file that belongs to design i of an o1 file (None for extra_* and gen_*)."""
    z = load(fid)["designs"][i]
    if "result" in z:
        return None
    return next(q for q in ref.case(fid)["designs"] if q["tag"] == z["tag"])


# ---------------------------------------------------------------------------- MATLAB values with their type
def typed(v):
    """A value written by o1Typed: text, a list (cell array), {size, data} (array), {structArray}, {table}, or a struct."""
    if isinstance(v, list):
        return [typed(x) for x in v]
    if isinstance(v, dict):
        if ref.is_arr(v):
            a = ref.arr(v)
            if a.size == 0:
                return None if a.shape == (0, 0) else a.reshape(tuple(n for n in a.shape if n != 1) or (0,))
            if a.size == 1:
                return a.ravel()[0].item()
            if a.ndim == 2 and 1 in a.shape:
                return a.ravel(order="F")
            return a
        if set(v) == {"structArray"}:
            return [typed(x) for x in v["structArray"]]
        if set(v) == {"table"}:
            cols = {}
            for name, col in zip(v["table"]["names"], v["table"]["columns"]):
                if ref.is_arr(col):
                    a = ref.arr(col)
                    cols[name] = a[:, 0] if a.shape[1] == 1 else a
                else:
                    cols[name] = typed(col)
            return cols
        return {k: typed(x) for k, x in v.items()}
    return v


def _model(q: dict) -> dict:
    m: dict = {}
    m["name"] = q["name"]
    m["type"] = q["type"]
    m["parameters"] = list(q["parameters"])
    m["prior"] = ref.vec(q["prior"])
    m["inCriterion"] = ref.vec(q["inCriterion"]).astype(bool)
    pi = q["panelIntegration"]
    m["panelIntegration"] = {k: (typed(x) if isinstance(x, dict) else x) for k, x in pi.items()} if isinstance(pi, dict) else None
    m["information"] = ref.arr(q["information"]).astype(float)
    m["method"] = q["method"]
    m["DerrorFixed"] = q["DerrorFixed"]
    m["AerrorFixed"] = q["AerrorFixed"]
    m["avc"] = ref.arr(q["avc"]).astype(float)
    for f in ("se", "tRatio", "Sestimate"):
        m[f] = ref.vec(q[f])
    m["identified"] = bool(q["identified"])
    m["stat"] = q["stat"]
    m["Derror"] = q["Derror"]
    m["Aerror"] = q["Aerror"]
    m["bayes"] = dict(q["bayes"]) if isinstance(q["bayes"], dict) else None
    m["criterion"] = q["criterion"]
    return m


def from_matlab(w: dict, V, created: str, blocking=None, search=None) -> dict:
    """The result dict of the Python package for a MATLAB result written by resultOut (dce_dev_reference.m).

    w: the result; V: the level values of the design [S, K]; created: the time
    stamp of the result; blocking, search: these fields (None for an evaluation).
    """
    S = int(w["rows"])
    V = np.asarray(V, dtype=float).reshape(S, -1)
    blocks = ref.vec(w["blocks"]).astype(np.int64)
    design = {"Task": np.arange(1, S + 1), "Block": blocks.copy()}
    for k, name in enumerate(w["tableNames"][2:]):
        design[name] = V[:, k].copy()
    ch = w["checks"]
    R: dict = {}
    R["name"] = w["name"]
    R["toolbox"] = w["toolbox"]
    R["created"] = created
    R["specHash"] = w["specHash"]
    R["seed"] = w["seed"]
    R["design"] = design
    R["columns"] = list(w["columns"])
    R["levels"] = ref.arr(w["levels"]).astype(np.int64).reshape(S, -1) - 1
    R["blocks"] = blocks
    R["rows"] = S
    R["alternatives"] = list(w["alternatives"])
    R["criterion"] = w["criterion"]
    R["weights"] = ref.vec(w["weights"])
    R["objective"] = w["objective"]
    R["models"] = [_model(q) for q in w["models"]]
    R["probabilities"] = ref.arr(w["probabilities"]).astype(float)
    R["meanShare"] = ref.vec(w["meanShare"])
    R["utilityBalance"] = w["utilityBalance"]
    R["maxProbability"] = ref.vec(w["maxProbability"])
    R["levelCounts"] = ref.arr(w["levelCounts"]).astype(float)
    R["correlations"] = ref.arr(w["correlations"]).astype(float)
    R["checks"] = {"constraintsOK": bool(ch["constraintsOK"]),
                   "violations": ref.arr(ch["violations"]).reshape(-1, 2).astype(np.int64),
                   "violationRules": list(ch["violationRules"]),
                   "duplicateTasks": ref.vec(ch["duplicateTasks"]).astype(np.int64),
                   "frequenciesOK": bool(ch["frequenciesOK"]), "identified": bool(ch["identified"])}
    R["sampleSize"] = [dict(q) for q in w["sampleSize"]]
    R["mxlCheck"] = None                # completed by m7b_common.add_criteria (resultOut does not write it)
    R["blocking"] = blocking
    R["search"] = search
    R["advice"] = [dict(a) for a in w["advice"]]
    R["notes"] = list(w["notes"])
    R["spec"] = w["spec"]
    return R


def matlab_result(fid: str, i: int) -> dict:
    """MATLAB's result for design i of an o1 file, as the Python package holds a result."""
    z = load(fid)["designs"][i]
    exported = z["exported"].get("json") if isinstance(z.get("exported"), dict) else None
    if "result" in z:
        return m7b_common.add_criteria(from_matlab(z["result"], ref.arr(z["values"]), z["created"], typed(z["blocking"]), typed(z["search"])), exported)
    d = case_design(fid, i)
    r = from_matlab(d["result"], ref.arr(d["values"]), z["created"])
    if "exported" in z and "json" in z["exported"]:
        # the exported result is another evaluation of the same design: the time that its repetitions took is its own
        ms = json.loads(z["exported"]["json"])["models"]
        for q, e in zip(r["models"], ms if isinstance(ms, list) else [ms]):
            if q["panelIntegration"] and q["panelIntegration"]["repetitions"]:
                rep = q["panelIntegration"]["repetitions"]
                q["panelIntegration"]["repetitions"] = {**rep, "seconds": e["panelIntegration"]["repetitions"]["seconds"]}
    r["advice"] = [dict(a) for a in z["advice"]]
    return m7b_common.add_criteria(r, exported)


# ---------------------------------------------------------------------------- the same designs evaluated in Python
def _unpack(x: dict) -> dict:
    return {k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in x.items()}


def _imported_draws(c: dict, d: dict, C):
    """The prior draws that MATLAB used for the designs of a case (as in test_evaluate.py), or None."""
    from dcedesign.draws import draws_from_matlab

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
    for m in range(C.M):
        if out[1][m] is None:
            out[1][m] = out[0][m]
    return tuple(out)


def computable(fid: str, i: int) -> bool:
    """Can the Python package evaluate this design today? Multinomial logit models whose result is in the case file."""
    d = case_design(fid, i)
    return d is not None and all(q["type"] == "mnl" for q in d["result"]["models"])


def python_result(fid: str, i: int) -> dict:
    """The design evaluated by ``dcedesign.evaluate`` (with MATLAB's prior draws for a Bayesian model).

    Two fields are taken from MATLAB: ``created`` (a time stamp) and
    ``advice`` (work package M6-A1; empty in Python until then).
    """
    from dcedesign.compile import compile_spec
    from dcedesign.evaluate import _evaluate

    c = ref.case(fid)
    d = case_design(fid, i)
    V = ref.arr(d["values"])
    y = ref.vec(d["blocks"])
    opts = dict(c.get("evaluate") or {})
    opts["Verbose"] = 0
    if y.size:
        opts["Blocks"] = y
    Ce = compile_spec(json.loads(json.dumps(d["result"]["spec"])), True)
    r = _evaluate(json.loads(json.dumps(c["spec"])), V, opts, _imported_draws(c, d, Ce))
    z = load(fid)["designs"][i]
    r["created"] = z["created"]
    r["advice"] = [dict(a) for a in z["advice"]]
    return r
