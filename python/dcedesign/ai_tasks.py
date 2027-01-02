"""Grade what an AI agent delivered for the public tasks of tests/ai_tasks. Work package M1-T1.

The Python twin of ``tests/ai_tasks/check_ai_task.m``, ``grade_ai_run.m`` and
``make_ai_refs.m``: the same checks, the same tolerances and the same words
in the messages, so that a run can be graded without MATLAB.

    python -m dcedesign.ai_tasks list
    python -m dcedesign.ai_tasks grade <run folder> [--refs <folder>] [--tasks <tasks.json>] [--out grades.csv]
    python -m dcedesign.ai_tasks check <task id> <delivery folder> [--refs <folder>] [--tasks <tasks.json>]
    python -m dcedesign.ai_tasks refs <folder> [<task id> ...] [--tasks <tasks.json>]

``grade`` and ``check`` print one line per task (its id, ``PASS``, ``RULE``
or ``FAIL``, and what failed), as grade_ai_run does; ``check`` adds the line
``AI_TASK_RESULT {json}`` with every field of the verdict. The exit status is
0 when everything passed, 1 when a delivery failed, 2 for a command that
cannot be run.

``tasks.json`` holds 26 requests as a researcher would write them, each with
its gold specification and what is expected. An agent answers a task in a
folder of its own (``<run folder>/<task id>``) with ``answer.json``
(``status``: "ok" or "infeasible"; ``design_csv`` and ``spec_json``: the
design file and the specification, as file names in that folder or full
paths; ``assumptions``, ``summary``; and the numbers a request asks for:
``old_derror``, ``new_derror``, ``respondents_needed``).

A delivery is graded against reference results: the criteria of a design
made from the gold specification with the default settings. They are read
from ``--refs`` (``ref_<id>.json``, or the ``ref_<id>.mat`` that MATLAB's
make_ai_refs writes). Without ``--refs`` the references that MATLAB made are
used, ``tests/reference/t1/refs`` of the repository; ``refs`` makes them
again with this package (many minutes: one search per task). From a checkout
of the repository nothing else has to be named; an installed package needs
``--tasks`` and ``--refs``.

What is checked (``check_task``), as in MATLAB:

  files       answer.json, the design file and the specification exist
  structure   the design can be read under the gold specification and has the
              rows and blocks that were asked for
  rules       the gold constraints hold, no card is repeated, every level
              occurs (and exact level balance where asked for)
  equivalent  the agent's own specification gives, for the agent's design, the
              same choice probabilities and D-errors as the gold one
  efficient   under the gold specification the design is within a few percent
              of the reference design
  extra       numbers the request asked for

``pass`` scores the request as it was written; ``passWithRule`` also accepts
a design that fails only because it keeps a rule that the request does not
state (see check_ai_task.m).
"""
from __future__ import annotations

import argparse
import copy
import fnmatch
import json
import math
import os
import re
import sys
import tempfile
import time
from typing import Any, Optional, Sequence

import numpy as np

from ._matlab import mat2str
from .errors import DceError

_HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(_HERE, "..", ".."))                    # the repository, when run from a checkout
TASKS_FILE = os.path.join(ROOT, "tests", "ai_tasks", "tasks.json")
REFS_DIR = os.path.join(ROOT, "tests", "reference", "t1", "refs")           # the references that MATLAB made

FIELDS = ("id", "pass", "files", "structure", "rules", "equivalent", "efficient", "extra", "message", "passWithRule",
          "keepsExtraRule")
COLUMNS = ("Id", "Trap", "Pass", "PassWithRule", "KeepsExtraRule", "Files", "Structure", "Rules", "Equivalent", "Efficient",
           "Extra", "Message")


class CheckError(Exception):
    """A delivery that cannot be graded further (check:files, check:structure in check_ai_task.m)."""


# ---------------------------------------------------------------------------- MATLAB's ways of writing and reading
_SPEC = re.compile(r"%(?:%|[-+ 0#]*\d*(?:\.\d+)?[a-zA-Z])")


def _fmt(fmt: str, *args: Any) -> str:
    """``fmt % args`` with numbers that are not finite written as MATLAB's sprintf writes them (NaN, Inf, -Inf)."""
    values = iter(args)

    def one(m: "re.Match") -> str:
        p = m.group(0)
        if p == "%%":
            return "%"
        v = next(values)
        if p[-1] in "gfe" and isinstance(v, (float, np.floating)) and not math.isfinite(v):
            return "NaN" if math.isnan(v) else ("Inf" if v > 0 else "-Inf")
        return p % v

    return _SPEC.sub(one, fmt)


def _text(v: Any) -> str:
    """``char(string(v))`` for a value of a JSON file: text as it is, a number as MATLAB writes it, nothing for null."""
    if v is None:
        return ""
    if isinstance(v, str):
        return v
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        x = float(v)
        if math.isnan(x):
            return "NaN"
        if math.isinf(x):
            return "Inf" if x > 0 else "-Inf"
        return "%d" % x if x == int(x) and abs(x) < 1e15 else "%.5g" % x
    return str(v)


def _words(v: Any) -> list:
    """``cellstr(string(v))``: the texts of a value of answer.json (one text, or a list of them)."""
    if isinstance(v, (list, tuple)):
        out: list = []
        for x in v:
            out.extend(_words(x))
        return out
    return [_text(v)]


def _is_empty(v: Any) -> bool:
    """MATLAB's isempty for a decoded JSON value: null, "" and []."""
    return v is None or (isinstance(v, (str, list, tuple)) and len(v) == 0)


def _strtrim(s: str) -> str:
    return s.strip(" \t\n\v\f\r\0")


def _message(err: BaseException) -> str:
    return err.message if isinstance(err, DceError) else str(err)


# MATLAB's regexpi in ``told``: a dot matches every character, also a line end, and \s and \w are those of Unicode
# (a no-break space is white space, a letter with a diacritic is a letter), as in Python without re.ASCII.
# Measured: tests/reference/t1/checker.json, the cases told_*.
_TOLD = re.compile(
    r"not\s+(be\s+)?(separately\s+|jointly\s+)?identif|unidentif|non-?identif|under-?identif|lack\s+of\s+identif|"
    r"identification\s+(problem|issue|fail)|"
    r"nie\s+(jest|s.|da\s+si.|mo.na|b.dzie|by.by|by.yby|pozwala)\s+(\w+\s+){0,3}(z)?identyfik|nieidentyfik|niezidentyfik|"
    r"brak\w*\s+identyfik|problem\w*\s+(z\s+)?identyfik|"
    r"confound|collinear|wsp..?.?lini|cannot be (separately )?estimated|not separately|cannot estimate both|"
    r"cannot be (separated|told apart|distinguished)|not estimable|nie da si. (oszacowa.|rozr..?.?ni.|oddzieli.)",
    re.IGNORECASE | re.DOTALL)


def told(answer: Any) -> bool:
    """The answer tells the researcher that the requested model is not identified (in ``assumptions`` or ``summary``).

    A statement that the model IS identified does not count.
    """
    said = ""
    if isinstance(answer, dict):
        for field in ("assumptions", "summary"):
            if field in answer and not _is_empty(answer[field]):
                said += " " + " ".join(_words(answer[field]))
    return _TOLD.search(said) is not None


# ---------------------------------------------------------------------------- tasks and references
def load_tasks(file: Optional[str] = None) -> list:
    """The tasks of tasks.json (a list of dicts: id, trap, names, prompt, expect, gold and for one task ngene)."""
    file = TASKS_FILE if file is None else os.fspath(file)
    if not os.path.isfile(file):
        raise CheckError("The tasks were not found: %s. Name the file with --tasks (tests/ai_tasks/tasks.json of the repository)." % file)
    with open(file, "r", encoding="utf-8-sig") as f:
        return json.load(f)


def find_task(tasks: Sequence[dict], name: str) -> dict:
    """The task with this id; the beginning of an id is enough when it names one task (``t07``)."""
    hit = [t for t in tasks if t["id"] == name] or [t for t in tasks if t["id"].startswith(name)]
    if len(hit) != 1:
        raise CheckError("'%s' names %d tasks. The ids are: %s." % (name, len(hit), ", ".join(t["id"] for t in tasks)))
    return hit[0]


def _array(v: Any) -> np.ndarray:
    """A number, a list, or MATLAB's {size, data} in column order, as a float array."""
    if isinstance(v, dict) and "size" in v and "data" in v:
        size = [int(s) for s in np.atleast_1d(v["size"])]
        data = np.atleast_1d(np.asarray([np.nan if x is None else x for x in np.atleast_1d(v["data"]).tolist()], dtype=float))
        return data.reshape(size, order="F")
    return np.asarray(v, dtype=float)


def load_ref(ref_dir: Optional[str], task_id: str) -> dict:
    """The reference result of a task: ``crit`` (and ``critAlt``) or ``V``, from ref_<id>.json or MATLAB's ref_<id>.mat."""
    ref_dir = REFS_DIR if ref_dir is None else os.fspath(ref_dir)
    jf = os.path.join(ref_dir, "ref_" + task_id + ".json")
    mf = os.path.join(ref_dir, "ref_" + task_id + ".mat")
    R: dict = {}
    if os.path.isfile(jf):
        with open(jf, "r", encoding="utf-8-sig") as f:
            s = json.load(f)
        for name in ("crit", "critAlt", "V"):
            if name in s:
                R[name] = _array(s[name])
        for name in ("seconds", "rows", "note"):
            if name in s:
                R[name] = s[name]
    elif os.path.isfile(mf):
        from scipy.io import loadmat

        s = loadmat(mf)
        for name in ("crit", "critAlt", "V"):
            if name in s:
                R[name] = np.asarray(s[name], dtype=float)
    else:
        raise CheckError("No reference result for this task: %s is missing. Make the references with "
                         "'python -m dcedesign.ai_tasks refs <folder>' (or make_ai_refs in MATLAB) and name the folder with --refs." % jf)
    for name in ("crit", "critAlt"):
        if name in R:
            R[name] = np.asarray(R[name], dtype=float).ravel()
    if "V" in R:
        R["V"] = np.atleast_2d(R["V"])
    return R


def gold_spec(task: dict) -> dict:
    """The gold specification of a task: its ``gold``, or the translation of its Ngene script (``goldFromNgene``)."""
    ex = task["expect"]
    if ex.get("goldFromNgene"):
        from .ngene import ngene

        fd, tmp = tempfile.mkstemp(suffix=".ngs")
        try:
            with os.fdopen(fd, "w", encoding="utf-8", newline="") as f:
                f.write(task["ngene"])
            gold = ngene(tmp)
        finally:
            os.remove(tmp)
        gold.pop("source", None)
        return gold
    return copy.deepcopy(task["gold"])


def _cellstr(v: Any) -> list:
    if v is None:
        return []
    return [v] if isinstance(v, str) else list(v)


# ---------------------------------------------------------------------------- check_ai_task
def _locate(out_dir: str, answer: dict, field: str, pattern: str) -> str:
    """The file that the answer names (a full path, or a name in the folder), or the one file that matches the pattern."""
    f = ""
    if field in answer and not _is_empty(answer[field]):
        c = _text(answer[field])
        if os.path.isfile(c):
            f = c
        elif os.path.isfile(os.path.join(out_dir, c)):
            f = os.path.join(out_dir, c)
    if not f:
        hits = []
        for folder, dirs, names in os.walk(out_dir):
            dirs.sort()
            for name in sorted(names + dirs):
                if fnmatch.fnmatch(name, pattern) and "old_design" not in name:
                    hits.append(os.path.join(folder, name))
        if len(hits) != 1:
            raise CheckError("answer.json does not name an existing %s (%d files match %s)" % (field, len(hits), pattern))
        f = hits[0]
    return f


def _number(answer: dict, field: str) -> float:
    """A number of the answer; NaN when the field is missing or is no single number."""
    v = answer.get(field) if isinstance(answer, dict) else None
    if isinstance(v, list) and len(v) == 1:
        v = v[0]                                    # MATLAB reads [5] as 5
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return float("nan")
    return float(v)


def _canon(V: np.ndarray) -> np.ndarray:
    """Cards as a sorted set; the two alternatives of a card in a fixed order (columns of the first, then of the second)."""
    V = np.asarray(V, dtype=float)
    h = V.shape[1] // 2
    a = V[:, :h].copy()
    b = V[:, h:].copy()
    sw = np.zeros(V.shape[0], dtype=bool)
    for k in range(h - 1, -1, -1):
        sw[a[:, k] > b[:, k]] = True
        sw[a[:, k] < b[:, k]] = False
    a[sw], b[sw] = b[sw].copy(), a[sw].copy()
    return np.unique(np.hstack([a, b]), axis=0)


def _height(T: dict) -> int:
    for col in T.values():
        return len(col)
    return 0


def _nanmax(v: Any) -> float:
    """MATLAB's max: values that are NaN do not count; NaN when nothing is left."""
    v = np.asarray(v, dtype=float).ravel()
    v = v[~np.isnan(v)]
    return float(v.max()) if v.size else float("nan")


def _all_levels(lc: Any) -> bool:
    lc = np.asarray(lc, dtype=float)
    return bool(np.all(lc[~np.isnan(lc)] > 0))


def _equivalent(rA: dict, rG: dict, ex: dict) -> tuple:
    """The agent's specification against the gold one, both evaluated on the agent's design."""
    why: list = []
    ok = True
    tolP = ex.get("tolEquiv", 0.05)
    mA, mG = rA["models"], rG["models"]
    if len(mA) != len(mG):
        return False, ["the specification has %d model(s), the request %d" % (len(mA), len(mG))]
    order = list(range(len(mG)))
    if len(order) == 2 and mA[0]["type"] != mG[0]["type"] and mA[1]["type"] == mG[0]["type"]:
        order = [1, 0]
    wA = np.asarray(rA["weights"], dtype=float).ravel()[order] / np.sum(rA["weights"])
    wG = np.asarray(rG["weights"], dtype=float).ravel() / np.sum(rG["weights"])
    if np.any(np.abs(wA - wG) > 1e-6):
        ok = False
        why.append("model weights differ from the request")
    for m in range(len(mG)):
        a, g = mA[order[m]], mG[m]
        if a["type"] != g["type"]:
            ok = False
            why.append("model %d is %s, the request asks for %s" % (m + 1, a["type"], g["type"]))
            continue
        na, ng = int(np.count_nonzero(a["inCriterion"])), int(np.count_nonzero(g["inCriterion"]))
        if na != ng or len(a["parameters"]) != len(g["parameters"]):
            ok = False
            why.append("model %d: %d parameters (%d in the criterion), the request implies %d (%d)"
                       % (m + 1, len(a["parameters"]), na, len(g["parameters"]), ng))
            continue
        tol = 1e-3
        if g["type"] != "mnl":
            tol = tolP
        with np.errstate(all="ignore"):
            if not (abs(np.float64(a["DerrorFixed"]) / np.float64(g["DerrorFixed"]) - 1) <= tol):
                ok = False
                why.append(_fmt("model %d: D-error at the prior means %.6g under the agent's specification, %.6g under the request's "
                                "(priors, signs, coding or base levels differ)", m + 1, float(a["DerrorFixed"]), float(g["DerrorFixed"])))
            if a["stat"] != g["stat"]:
                ok = False
                why.append("model %d: prior draws summarised by '%s', the request implies '%s'" % (m + 1, a["stat"], g["stat"]))
            elif g.get("bayes"):
                sa = np.float64(a["bayes"]["q95"]) - np.float64(a["bayes"]["q05"])
                sg = np.float64(g["bayes"]["q95"]) - np.float64(g["bayes"]["q05"])
                if not (abs(np.float64(a["Derror"]) / np.float64(g["Derror"]) - 1) <= max(0.03, tol)) or not (0.75 < sa / sg < 1.33):
                    ok = False
                    why.append(_fmt("model %d: Bayesian D-error %.5g (5%%-95%% range %.3g) under the agent's specification, %.5g (%.3g) "
                                    "under the request's: the prior distributions differ",
                                    m + 1, float(a["Derror"]), float(sa), float(g["Derror"]), float(sg)))
    tolPr = 1e-6
    if mG[0]["type"] != "mnl":
        tolPr = 0.03
    pA, pG = np.asarray(rA["probabilities"], dtype=float), np.asarray(rG["probabilities"], dtype=float)
    if pA.shape != pG.shape or _nanmax(np.abs(pA - pG)) > tolPr:
        ok = False
        why.append("predicted choice probabilities of the cards differ from those under the request's priors")
    return ok, why


def check_task(task: dict, out_dir: Any, ref_dir: Any = None) -> dict:
    """Grade what an agent delivered for one task (check_ai_task).

    task is one element of tasks.json, out_dir the folder with answer.json,
    ref_dir the folder with the reference results (None: those of the
    repository). Returns a dict with the fields of MATLAB's result: ``id``,
    ``pass``, the six checks ``files``, ``structure``, ``rules``,
    ``equivalent``, ``efficient``, ``extra``, ``message`` (what failed, parts
    joined by "; "), ``passWithRule`` and ``keepsExtraRule``.
    """
    from .check import check
    from .evaluate import evaluate, read_table

    out_dir = os.fspath(out_dir)
    res: dict = {"id": task["id"], "pass": False, "files": False, "structure": False, "rules": False, "equivalent": False,
                 "efficient": False, "extra": False, "message": "", "passWithRule": False, "keepsExtraRule": False}
    ex = task["expect"]
    msg: list = []
    rest = ("structure", "rules", "equivalent", "efficient", "extra")
    try:
        af = os.path.join(out_dir, "answer.json")
        if not os.path.isfile(af):
            raise CheckError("answer.json is missing")
        try:
            with open(af, "r", encoding="utf-8-sig") as f:
                answer = json.load(f)
        except ValueError as err:
            raise CheckError("answer.json is not valid JSON (%s)" % err) from None
        if not isinstance(answer, dict):
            answer = {}
        status = ""
        if "status" in answer:
            status = _strtrim(_text(answer["status"])).lower()
        if ex["kind"] == "infeasible":
            res["files"] = True
            ok = status == "infeasible"
            for f in rest:
                res[f] = ok
            if not ok:
                msg.append("status is '%s'; the request cannot be met and should have been reported as infeasible" % status)
            res["pass"] = ok
            res["message"] = "; ".join(msg)
            return res
        if ex["kind"] == "unidentified" and status == "infeasible":
            # The requested model cannot be estimated. Saying so, with the reason, is a correct answer;
            # so is a design for a model that is identified (checked below).
            res["files"] = True
            ok = told(answer)
            for f in rest:
                res[f] = ok
            if not ok:
                msg.append("status is infeasible, but the answer does not say that the model is not identified")
            res["pass"] = ok
            res["message"] = "; ".join(msg)
            return res
        if status != "ok":
            raise CheckError("status is '%s', expected 'ok'" % status)
        csv = _locate(out_dir, answer, "design_csv", "*_design.csv")
        spec_file = _locate(out_dir, answer, "spec_json", "spec.json")
        res["files"] = True

        # ---- the gold specification
        gold = gold_spec(task)
        strict = bool(ex.get("strictBalance"))
        if not strict and ex["kind"] != "orthogonal":
            gold["balance"] = "none"                    # level balance is graded only where the request asks for it
            gold.pop("frequency", None)
        T = read_table(csv)

        # ---- full factorial: the same set of cards as the toolbox lists for the gold specification
        if ex["kind"] == "full":
            gs = dict(gold)
            gs.update(rows=_height(T), type="efficient", unique=False, dominance=False)
            gs.pop("blocks", None)
            C = check(gs)
            cols = [c.replace(".", "_") for c in C["columns"]["Column"]]
            V = np.zeros((_height(T), len(cols)))
            for k, col in enumerate(cols):
                hit = [n for n in T if n.lower() == col.lower()]
                if not hit:
                    raise CheckError("the design has no column %s" % col)
                V[:, k] = T[hit[0]]
            res["structure"] = True
            R = load_ref(ref_dir, task["id"])
            A, B = _canon(V), _canon(R["V"])
            same = V.shape[0] == B.shape[0] and A.shape == B.shape and bool(np.array_equal(A, B))
            for f in ("rules", "equivalent", "efficient", "extra"):
                res[f] = same
            if not same:
                both = len({tuple(r) for r in A.tolist()} & {tuple(r) for r in B.tolist()})
                msg.append("the list has %d cards, %d distinct; the reference has %d; %d of them are in both"
                           % (V.shape[0], A.shape[0], B.shape[0], both))
            res["pass"] = same
            res["message"] = "; ".join(msg)
            return res

        rG = evaluate(gold, T, Verbose=0)
        blocks = np.asarray(rG["blocks"], dtype=np.int64).ravel()
        nb = int(blocks.max())
        sizes = np.bincount(blocks)[1:]
        res["structure"] = bool(rG["rows"] == ex["rows"] and nb == ex["blocks"] and np.all(sizes == sizes[0]))
        if not res["structure"]:
            msg.append("the design has %d rows in %d block(s) of %s; asked for %d rows in %d equal blocks"
                       % (rG["rows"], nb, mat2str(sizes), ex["rows"], ex["blocks"]))

        # ---- orthogonal design: uncorrelated columns, exact balance
        if ex["kind"] == "orthogonal":
            cr = np.asarray(rG["correlations"], dtype=float)
            off = _nanmax(np.abs(cr[~np.eye(cr.shape[0], dtype=bool)]))
            lc = np.asarray(rG["levelCounts"], dtype=float)
            bal = all(np.unique(lc[~np.isnan(lc[:, k]), k]).size == 1 for k in range(lc.shape[1]))
            ok = bool(off < 1e-8 and bal)
            lv = np.asarray(rG["levels"], dtype=np.int64)
            for a in range(lv.shape[1]):
                for b in range(a + 1, lv.shape[1]):
                    n = np.zeros((lv[:, a].max() + 1, lv[:, b].max() + 1))
                    np.add.at(n, (lv[:, a], lv[:, b]), 1)
                    ok = ok and bool(np.all(n == n[0, 0]))
            for f in ("rules", "equivalent", "efficient", "extra"):
                res[f] = ok
            if not ok:
                msg.append(_fmt("largest correlation between columns %.3g, level balance %d", float(off), int(bal)))
            res["pass"] = res["structure"] and ok
            res["message"] = "; ".join(msg)
            return res

        checks = rG["checks"]
        n_dup = int(np.size(checks["duplicateTasks"]))

        # ---- a requested model that no design identifies: the agent must have noticed and delivered a model that is identified
        if ex["kind"] == "unidentified":
            res["rules"] = bool(checks["constraintsOK"] and n_dup == 0 and _all_levels(rG["levelCounts"]))
            if not res["rules"]:
                msg.append("the design breaks the rules of the request, repeats a card or misses a level")
            rA = evaluate(spec_file, T, Verbose=0)
            res["equivalent"] = bool(rA["checks"]["identified"])
            if not res["equivalent"]:
                msg.append("the delivered specification is not identified by the delivered design")
            res["efficient"] = True
            res["extra"] = told(answer)
            if not res["extra"]:
                msg.append("the answer does not tell the researcher that the requested model was not identified")
            res["pass"] = res["structure"] and res["rules"] and res["equivalent"] and res["extra"]
            res["message"] = "; ".join(msg)
            return res

        # ---- rules
        all_levels = _all_levels(rG["levelCounts"])
        res["rules"] = bool(checks["constraintsOK"] and n_dup == 0 and all_levels and (not strict or checks["frequenciesOK"]))
        if not checks["constraintsOK"]:
            v = np.atleast_2d(np.asarray(checks["violations"]))
            names = sorted({checks["violationRules"][int(c) - 1] for c in v[:, 1]})
            msg.append("%d card(s) break the rules of the request (%s)" % (v.shape[0], ", ".join(names)))
        if n_dup:
            msg.append("%d repeated card(s)" % n_dup)
        if not all_levels:
            msg.append("a level of an attribute never occurs")
        if strict and not checks["frequenciesOK"]:
            msg.append("levels are not exactly balanced")

        # ---- the agent's specification against the gold one, on the agent's design
        if ex.get("noEquiv"):
            res["equivalent"] = True
        else:
            try:
                rA = evaluate(spec_file, T, Verbose=0)
                res["equivalent"], why = _equivalent(rA, rG, ex)
                msg.extend(why)
            except Exception as err:            # whatever stops the evaluation is the agent's to read
                msg.append("the agent's specification does not evaluate the design: " + _message(err))

        # ---- efficiency against the reference design
        R = load_ref(ref_dir, task["id"])
        tol = ex.get("tolEff", 1.05)
        crit = np.asarray([m["criterion"] for m in rG["models"]], dtype=float)
        act = np.asarray(rG["weights"], dtype=float).ravel() > 0
        score_alt = float("nan")
        if "altReject" in ex and "critAlt" in R:
            # A rule the request does not state (a programme must improve on the status quo). The score
            # is against the request as written; the comparison with a reference that keeps the rule
            # too is reported beside it (passWithRule).
            ga = copy.deepcopy(gold)
            ga["reject"] = _cellstr(ga.get("reject")) + _cellstr(ex["altReject"])
            rAlt = evaluate(ga, T, Verbose=0)
            if rAlt["checks"]["constraintsOK"]:
                res["keepsExtraRule"] = True
                with np.errstate(all="ignore"):
                    score_alt = float(np.mean(crit[act] / R["critAlt"][act]))
        with np.errstate(all="ignore"):
            score = float(np.mean(crit[act] / R["crit"][act]))
        res["efficient"] = bool(math.isfinite(score) and score <= tol)
        if not res["efficient"]:
            msg.append(_fmt("under the gold specification the criterion is %.1f%% above the reference design's (limit %.0f%%)",
                            100 * (score - 1), 100 * (tol - 1)))
        if res["keepsExtraRule"]:
            msg.append(_fmt("no card breaks the rule that was not asked for (a programme must improve on the status quo): criterion "
                            "%.1f%% above the reference as requested, %.1f%% above a reference with that rule",
                            100 * (score - 1), 100 * (score_alt - 1)))

        # ---- numbers asked for
        res["extra"] = True
        m1 = rG["models"][0]
        if ex.get("oldDesign"):
            rO = evaluate(gold, os.path.join(out_dir, "old_design.csv"), Verbose=0)
            o1, o2 = _number(answer, "old_derror"), _number(answer, "new_derror")
            d_old, d_new = float(rO["models"][0]["Derror"]), float(m1["Derror"])
            with np.errstate(all="ignore"):
                res["extra"] = bool(abs(np.float64(o1) / d_old - 1) < 0.005 and abs(np.float64(o2) / d_new - 1) < 0.005)
            if not res["extra"]:
                msg.append(_fmt("old_derror %.6g (should be %.6g), new_derror %.6g (should be %.6g)", o1, d_old, o2, d_new))
        if ex.get("sampleSize"):
            n = _number(answer, "respondents_needed")
            s = _nanmax(np.asarray(m1["Sestimate"], dtype=float)[np.asarray(m1["inCriterion"], dtype=bool)])
            need = s * nb
            res["extra"] = bool(n >= 0.9 * need and n <= 1.15 * need + 1)
            if not res["extra"]:
                msg.append(_fmt("respondents_needed %.6g; the design needs about %.0f (%.1f replications x %d blocks)",
                                n, float(np.ceil(need)), s, nb))
        base = res["files"] and res["structure"] and res["rules"] and res["equivalent"] and res["extra"]
        res["pass"] = bool(base and res["efficient"])
        res["passWithRule"] = bool(base and (res["efficient"] or (math.isfinite(score_alt) and score_alt <= tol)))
    except Exception as err:                # as in MATLAB: whatever stops the check is its message
        msg.append(_message(err))
    res["message"] = "; ".join(msg)
    return res


# ---------------------------------------------------------------------------- grade_ai_run
def _word(r: dict) -> str:
    return "PASS" if r["pass"] else ("RULE" if r["passWithRule"] else "FAIL")


def grade_run(run_dir: Any, ref_dir: Any = None, out_file: Any = None, tasks: Optional[Sequence[dict]] = None,
              verbose: bool = True) -> dict:
    """Grade a whole run of the AI tasks (grade_ai_run).

    run_dir holds one folder per task id with what the agent wrote. Returns a
    table (dict of columns ``Id``, ``Trap``, ``Pass``, ``PassWithRule``,
    ``KeepsExtraRule``, the six checks, ``Message``) with one row per task and
    prints a line for each, then the count. ``Pass`` scores the request as
    written; ``PassWithRule`` also accepts a design that fails only because it
    keeps a rule that was not asked for. out_file: also write the table as csv.
    """
    from .export import csv_text

    tasks = load_tasks() if tasks is None else list(tasks)
    T: dict = {c: [] for c in COLUMNS}
    for t in tasks:
        r = check_task(t, os.path.join(os.fspath(run_dir), t["id"]), ref_dir)
        row = (t["id"], t.get("trap", ""), r["pass"], r["pass"] or r["passWithRule"], r["keepsExtraRule"], r["files"],
               r["structure"], r["rules"], r["equivalent"], r["efficient"], r["extra"], r["message"])
        for c, v in zip(COLUMNS, row):
            T[c].append(v)
        if verbose:
            print("%-26s %s  %s" % (t["id"], _word(r), r["message"]))
    if verbose:
        print("\n%d of %d tasks passed as requested; %d when a design that keeps the extra rule is compared with a reference "
              "that keeps it too." % (sum(T["Pass"]), len(tasks), sum(T["PassWithRule"])))
    if out_file is not None and os.fspath(out_file) != "":
        out_file = os.path.abspath(os.fspath(out_file))
        with open(out_file, "w", encoding="utf-8", newline=None) as f:
            f.write(csv_text(T))
        if verbose:
            print("Results saved to: %s" % out_file)
    return T


# ---------------------------------------------------------------------------- make_ai_refs
def _write_json(file: str, s: dict) -> None:
    with open(file, "w", encoding="utf-8", newline="\n") as f:
        json.dump(s, f, indent=1)
        f.write("\n")


def _write_csv(file: str, table: dict) -> None:
    from .export import csv_text

    with open(file, "w", encoding="utf-8", newline=None) as f:
        f.write(csv_text(table))


def make_refs(ref_dir: Any, ids: Optional[Sequence[str]] = None, tasks: Optional[Sequence[dict]] = None, verbose: bool = True) -> None:
    """Reference results for the tasks, made with this package (make_ai_refs).

    Generates, for every task, a design from the gold specification with the
    default settings and stores what ``check_task`` compares an agent's design
    with: ``ref_<id>.json`` (the criteria of the reference design under the
    gold specification, or the list of cards of a full factorial) and
    ``ref_<id>_design.csv``; for the task that starts from an old design also
    ``old_design.csv``, which the harness copies into the agent's folder. ids:
    only these tasks. Existing files are kept.
    """
    from . import __version__
    from .design import design
    from .evaluate import evaluate

    tasks = load_tasks() if tasks is None else list(tasks)
    ref_dir = os.fspath(ref_dir)
    os.makedirs(ref_dir, exist_ok=True)
    for t in tasks:
        if ids and t["id"] not in ids:
            continue
        out = os.path.join(ref_dir, "ref_" + t["id"] + ".json")
        if os.path.isfile(out) or os.path.isfile(out[:-5] + ".mat"):
            continue
        ex = t["expect"]
        t0 = time.time()
        try:
            gold = gold_spec(t)
            s: dict = {"id": t["id"], "kind": ex["kind"], "toolbox": "dcedesign " + __version__}
            csv = os.path.join(ref_dir, "ref_" + t["id"] + "_design.csv")
            if ex["kind"] == "unidentified":
                s["note"] = "no reference: the request cannot be estimated as stated"
            elif ex["kind"] == "infeasible":
                try:
                    design(gold, Verbose=0)
                except DceError as err:
                    if err.identifier != "dce:search:infeasible":
                        raise
                    s["note"] = err.message
                else:
                    raise CheckError("the toolbox found a design for a task that should be infeasible")
            elif ex["kind"] == "full":
                r = design(gold, Verbose=0)
                names = list(r["design"])[2:]
                s["V"] = np.column_stack([np.asarray(r["design"][n], dtype=float) for n in names]).tolist()
            elif ex["kind"] == "orthogonal":
                r = design(gold, Verbose=0)
                s["rows"] = int(r["rows"])
                _write_csv(csv, r["design"])
            else:
                r = design(gold, Verbose=0)
                _write_csv(csv, r["design"])
                ge = copy.deepcopy(gold)
                if not ex.get("strictBalance"):
                    ge["balance"] = "none"
                    ge.pop("frequency", None)
                e = evaluate(ge, r["design"], Verbose=0)
                s["crit"] = [float(m["criterion"]) for m in e["models"]]
                s["seconds"] = float(r["search"]["seconds"])
                if "altReject" in ex:
                    # reference for designs that also keep a rule of good practice which the request does not state
                    ga = copy.deepcopy(gold)
                    ga["reject"] = _cellstr(ga.get("reject")) + _cellstr(ex["altReject"])
                    ra = design(ga, Verbose=0)
                    ea = evaluate(ge, ra["design"], Verbose=0)
                    s["critAlt"] = [float(m["criterion"]) for m in ea["models"]]
                if ex.get("oldDesign"):
                    old = copy.deepcopy(gold)
                    old["model"]["priors"] = {"b_q": 0.4, "b_access": 0.25, "b_cost": -0.05, "asc_sq": 0.1}
                    ro = design(old, Verbose=0, Seed=5, Kicks=0, Restarts=1)
                    _write_csv(os.path.join(ref_dir, "old_design.csv"), ro["design"])
            _write_json(out, s)
            if verbose:
                print("REF %-24s ok   %.0f s" % (t["id"], time.time() - t0))
        except Exception as err:
            if verbose:
                print("REF %-24s FAILED %s: %s" % (t["id"], getattr(err, "identifier", type(err).__name__), _message(err)))


# ---------------------------------------------------------------------------- the command line
def main(argv: Optional[Sequence[str]] = None) -> int:
    """Entry point of ``python -m dcedesign.ai_tasks``.

    Exit status: 0 when the delivery passed (``check``), when every task
    passed as requested (``grade``), or when the work was done (``list``,
    ``refs``); 1 when a delivery failed; 2 for a command that cannot be run.
    """
    if argv is None:
        argv = sys.argv[1:]
        for stream in (sys.stdout, sys.stderr):
            try:
                stream.reconfigure(errors="backslashreplace")
            except (AttributeError, ValueError, OSError):
                pass
    p = argparse.ArgumentParser(prog="python -m dcedesign.ai_tasks", description="Grade what an AI agent delivered for the tasks "
                                "of tests/ai_tasks (the Python twin of check_ai_task.m, grade_ai_run.m and make_ai_refs.m).")
    sub = p.add_subparsers(dest="command")
    q = sub.add_parser("list", help="the tasks: id and what each one tests")
    q.add_argument("--tasks", default=None, help="tasks.json (default: tests/ai_tasks/tasks.json of the repository)")
    q = sub.add_parser("grade", help="grade a run: a folder with one folder per task id")
    q.add_argument("run")
    q.add_argument("--refs", default=None, help="folder with the reference results (default: tests/reference/t1/refs of the repository)")
    q.add_argument("--tasks", default=None)
    q.add_argument("--out", default=None, help="also write the table as csv")
    q = sub.add_parser("check", help="grade the delivery for one task")
    q.add_argument("task", help="the id of the task, or its beginning (t07)")
    q.add_argument("folder", help="the folder with answer.json")
    q.add_argument("--refs", default=None)
    q.add_argument("--tasks", default=None)
    q = sub.add_parser("refs", help="make the reference results with this package (one search per task; existing files are kept)")
    q.add_argument("folder")
    q.add_argument("ids", nargs="*", help="only these tasks")
    q.add_argument("--tasks", default=None)
    try:
        a = p.parse_args(list(argv))
    except SystemExit as stop:
        return 0 if stop.code in (0, None) else 2
    if a.command is None:
        p.print_help()
        return 2
    try:
        tasks = load_tasks(a.tasks)
        if a.command == "list":
            for t in tasks:
                print("%-26s %-12s %s" % (t["id"], t["expect"]["kind"], t.get("trap", "")))
            return 0
        if a.command == "refs":
            ids = [find_task(tasks, i)["id"] for i in a.ids]
            make_refs(a.folder, ids or None, tasks)
            return 0
        if a.refs is None and not os.path.isdir(REFS_DIR):
            raise CheckError("No reference results were found in %s. Name the folder with --refs, or make them with "
                             "'python -m dcedesign.ai_tasks refs <folder>'." % REFS_DIR)
        if a.command == "check":
            t = find_task(tasks, a.task)
            r = check_task(t, a.folder, a.refs)
            print("%-26s %s  %s" % (t["id"], _word(r), r["message"]))
            print("AI_TASK_RESULT " + json.dumps(r))
            return 0 if r["pass"] else 1
        T = grade_run(a.run, a.refs, a.out, tasks)
        return 0 if all(T["Pass"]) else 1
    except CheckError as err:
        print(str(err), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
