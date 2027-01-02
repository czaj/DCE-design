"""Check the installation. The counterpart of dce_selftest.m. Work package M1-T1.

    python -m dcedesign selftest            # all checks, about a minute
    python -m dcedesign selftest quick      # without the slower ones

    import dcedesign
    checks = dcedesign.selftest()

Every check prints one line, ``PASS`` or ``FAIL``, its topic, what was
checked and the number behind it; the last line counts them. All must pass.
Run it after installing the package and before relying on it on a new
computer.

The checks need neither the repository nor MATLAB. What they compare with:

* published designs with published D-errors (as dce_selftest.m, section 1);
* numbers that the MATLAB toolbox computed for the same specifications and
  designs (``_selftest_data.py``, written from tests/reference/t1 and m7b):
  evaluations of the multinomial logit, of Bayesian priors and of the
  cross-sectional and the panel mixed logit (with Halton draws, which both
  languages make alike), how a specification is read, designs of small
  searches, the S-error, the C-error and the willingness to pay, the mixed
  logit check, blockings, a
  full factorial, the translation of Ngene scripts, a
  synthetic .ngd file, errors;
* properties that a result must have whatever the numbers are (constraints,
  level counts, no repeated task, files that can be read back).

A search follows the last digit of sums, so on another processor or numerical
library it can end in another design of the same quality than MATLAB's. Such
a check passes and its detail says so; it fails for a design more than 1%
worse (8% for a panel model, whose blocks and criterion are simulated).

The tests against all reference numbers of MATLAB are in python/tests
(``pytest``, from a checkout of the repository).
"""
from __future__ import annotations

import contextlib
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any, Callable, Optional, Sequence

import numpy as np

from .errors import DceError

WORSE = 1.01            # a search may end this much above MATLAB's criterion for the same seed
WORSE_PANEL = 1.08      # panel models: the blocks differ and the criterion is simulated


# ---------------------------------------------------------------------------- the list of checks
class _Checks:
    """The checks as MATLAB's table (group, check, pass, detail), printed line by line as dce_selftest prints them."""

    def __init__(self, verbose: bool) -> None:
        self.rows: list = []
        self.verbose = verbose

    def add(self, group: str, check: str, ok: Any, detail: str = "") -> None:
        ok = bool(ok)
        self.rows.append({"group": group, "check": check, "pass": ok, "detail": detail})
        if self.verbose:
            print("%s  %-12s %s%s" % ("PASS" if ok else "FAIL", group, check, "  [" + detail + "]" if detail else ""), flush=True)

    def section(self, group: str, name: str, work: Callable[[], None]) -> None:
        """Run the checks of one section; whatever stops it is one failed check, and the other sections go on."""
        try:
            work()
        except Exception as err:            # a defect of the package must show as a failed check, not end the self-test
            ident = getattr(err, "identifier", type(err).__name__)
            self.add(group, "%s: the checks could not be finished" % name, False, "%s: %s" % (ident, str(err)[:200]))


def _arr(v: Any) -> np.ndarray:
    """A number, a list, or MATLAB's {size, data} in column order, as a float array of MATLAB's shape."""
    if isinstance(v, dict) and "size" in v and "data" in v:
        size = [int(s) for s in np.atleast_1d(v["size"])]
        data = np.atleast_1d(np.asarray([np.nan if x is None else x for x in np.atleast_1d(v["data"]).tolist()], dtype=float))
        return data.reshape(size, order="F")
    return np.asarray(v, dtype=float)


def _rel(a: Any, b: Any) -> float:
    """Largest difference of two arrays relative to their largest element; Inf when shapes or NaN patterns differ."""
    a = np.asarray(a, dtype=float).ravel()
    b = np.asarray(b, dtype=float).ravel()
    if a.size != b.size or not np.array_equal(np.isnan(a), np.isnan(b)):
        return math.inf
    inf = np.isinf(a) | np.isinf(b)
    if not np.array_equal(a[inf], b[inf]):
        return math.inf
    fin = ~(np.isnan(a) | inf)
    if not fin.any():
        return 0.0
    scale = max(float(np.max(np.abs(a[fin]))), float(np.max(np.abs(b[fin]))))
    return float(np.max(np.abs(a[fin] - b[fin])) / scale) if scale > 0 else 0.0


def _throws(work: Callable[[], Any]) -> tuple:
    """Identifier and message of the error that ``work`` raises; ('', '') when it raises none."""
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            work()
    except DceError as err:
        return err.identifier, err.message
    except Exception as err:
        return "python:" + type(err).__name__, str(err)
    return "", ""


def _sorted_rows(V: Any) -> np.ndarray:
    V = np.asarray(V, dtype=float)
    return V[np.lexsort(V.T[::-1])]


def _same_tasks(V: Any, W: Any) -> bool:
    V, W = np.asarray(V, dtype=float), np.asarray(W, dtype=float)
    return V.shape == W.shape and bool(np.array_equal(_sorted_rows(V), _sorted_rows(W)))


def _values(r: dict) -> np.ndarray:
    """The level values of a result as a matrix (the columns of its table after Task and Block)."""
    names = list(r["design"])[2:]
    return np.column_stack([np.asarray(r["design"][n], dtype=float) for n in names])


def _blocks_arg(rec: dict) -> dict:
    y = _arr(rec["blocks"]).ravel()
    return {"Blocks": y} if y.size else {}


def _as_good(got: float, pinned: float, same: bool, limit: float = WORSE) -> tuple:
    """Verdict and detail of a search against MATLAB's design for the same seed."""
    ratio = got / pinned
    if same:
        return True, "MATLAB's design, %.6g" % got
    ok = ratio <= limit
    txt = "another design, %.6g against %.6g (%+.2f%%)" % (got, pinned, 100 * (ratio - 1))
    if ok:
        txt += ": as good; this can happen on another processor or numerical library"
    return ok, txt


# ---------------------------------------------------------------------------- 1. published benchmarks
def _benchmarks(T: _Checks) -> None:
    from .evaluate import evaluate

    # Bliemer, Rose & Chorus (2017), Tables 3-4: time and cost linear, beta = (-0.2, -1.2), 8 tasks, two
    # alternatives; pairs are (time, cost).
    sp: dict = {"alternatives": ["a", "b"], "rows": 8, "attributes": {"time": [10, 15, 20, 25], "cost": [1, 2, 3, 4]},
                "model": {"utility": {"a": "b_t*time + b_c*cost", "b": "b_t*time + b_c*cost"}, "priors": {"b_t": -0.2, "b_c": -1.2}}}
    brc = [("O1", [[15, 3, 15, 2], [25, 1, 25, 4], [20, 4, 20, 1], [10, 2, 15, 3],
                   [10, 3, 10, 2], [20, 1, 25, 1], [15, 2, 20, 4], [25, 4, 10, 3]], 0.304, 8),
           ("O2", [[20, 2, 10, 4], [10, 4, 25, 1], [25, 1, 15, 3], [10, 1, 20, 2],
                   [20, 3, 15, 2], [15, 2, 10, 1], [25, 4, 20, 3], [15, 3, 25, 4]], 0.076, 5),
           ("E1", [[10, 4, 25, 1], [25, 1, 10, 4], [10, 3, 25, 2], [25, 2, 10, 3],
                   [20, 1, 15, 4], [15, 4, 20, 1], [20, 3, 15, 2], [15, 2, 20, 3]], 0.057, 2),
           ("E2", [[10, 4, 20, 1], [25, 2, 10, 4], [15, 4, 20, 2], [20, 1, 15, 3],
                   [15, 3, 25, 2], [25, 2, 10, 3], [10, 3, 25, 1], [20, 1, 15, 4]], 0.064, 0)]
    for name, D, derr, ndom in brc:
        r = evaluate(sp, D, Verbose=0)
        d = float(r["models"][0]["Derror"])
        T.add("benchmark", "Bliemer-Rose-Chorus %s: D-error %.3f" % (name, derr), abs(d - derr) < 6e-4, "%.5f" % d)
        nv = int(np.atleast_2d(r["checks"]["violations"]).shape[0]) if np.size(r["checks"]["violations"]) else 0
        T.add("benchmark", "Bliemer-Rose-Chorus %s: %d of 8 tasks with a dominated alternative" % (name, ndom), nv == ndom, "%d" % nv)

    # Hole, dcreate slides: wait {0,1,2,5}, flex {0,1}, thoro {0,1}; 8 sets of 2; published D-efficiency = 1 / D-error.
    # Rows are (wait, flex, thoro) twice.
    sp = {"alternatives": ["a", "b"], "rows": 8, "attributes": {"wait": [0, 1, 2, 5], "flex": [0, 1], "thoro": [0, 1]},
          "dominance": False, "unique": False}
    u = "b_w*wait + b_f*flex + b_t*thoro"
    sp["model"] = {"utility": {"a": u, "b": u}, "priors": {"b_w": -0.13, "b_f": 0.2, "b_t": 1}}
    da = [[2, 0, 0, 5, 0, 0], [2, 0, 1, 0, 1, 0], [5, 0, 0, 5, 0, 1], [1, 1, 0, 0, 0, 0],
          [5, 1, 0, 1, 0, 0], [1, 0, 1, 2, 0, 1], [2, 1, 1, 1, 1, 1], [0, 1, 0, 1, 0, 1]]
    db = [[5, 0, 1, 0, 1, 0], [0, 0, 0, 5, 1, 1], [0, 0, 1, 5, 1, 0], [0, 1, 0, 5, 0, 1],
          [5, 0, 0, 0, 1, 1], [5, 1, 1, 0, 0, 0], [5, 0, 1, 0, 1, 0], [5, 1, 0, 0, 0, 1]]
    dc = [[1, 1, 0, 0, 0, 1], [0, 1, 0, 5, 0, 1], [1, 0, 1, 5, 1, 1], [0, 1, 0, 2, 0, 1],
          [0, 0, 1, 2, 1, 0], [5, 1, 1, 1, 0, 0], [2, 0, 0, 1, 1, 1], [5, 0, 0, 2, 1, 1]]
    for name, D, eff in (("a", da, 1.3214859932), ("b", db, 4.2422926121)):
        e = 1 / float(evaluate(sp, D, Verbose=0)["models"][0]["Derror"])
        T.add("benchmark", "Hole dcreate, design %s: D-efficiency %.10f" % (name, eff), abs(e - eff) < 1e-8, "%.10f" % e)
    u = "b_w.dummy*wait + b_f*flex + b_t*thoro"
    sp["model"] = {"utility": {"a": u, "b": u}, "priors": {"b_w": [-0.13, -0.26, -0.65], "b_f": 0.2, "b_t": 1}}
    e = 1 / float(evaluate(sp, dc, Verbose=0)["models"][0]["Derror"])
    T.add("benchmark", "Hole dcreate, design c (dummy coded): D-efficiency 0.8952664336", abs(e - 0.8952664336) < 1e-8, "%.10f" % e)

    # Zwerina, Huber & Kuhfeld: 3^3, 9 sets of 3, effects coding, beta = 0; D-error = 27^(-1/2).
    u = "b1.effects*x1 + b2.effects*x2 + b3.effects*x3"
    sp = {"alternatives": ["a", "b", "c"], "rows": 9, "attributes": {"x1": [1, 2, 3], "x2": [1, 2, 3], "x3": [1, 2, 3]}, "dominance": False,
          "model": {"utility": {"a": u, "b": u, "c": u}}}
    z = [[111, 222, 333], [122, 233, 311], [133, 211, 322], [213, 321, 132], [221, 332, 113],
         [232, 313, 121], [312, 123, 231], [323, 131, 212], [331, 112, 223]]
    dz = [[int(ch) for code in row for ch in str(code)] for row in z]
    d = float(evaluate(sp, dz, Verbose=0)["models"][0]["Derror"])
    T.add("benchmark", "Zwerina-Huber-Kuhfeld, effects coding, zero priors: D-error 27^(-1/2)", abs(d - 27 ** -0.5) < 1e-10, "%.8f" % d)


# ---------------------------------------------------------------------------- 2. evaluations against MATLAB
_EVAL_TITLE = {
    "mnl": "Multinomial logit, fixed priors",
    "codings": "Dummy and effects coding, a status quo",
    "two_models": "Two models with weights",
    "violations": "A design that breaks rules: every task with its rule, repeated tasks",
    "scenario": "A scenario variable and its interaction with an attribute",
    "a_error": "The A-error as the criterion",
    "known": "A coefficient that is taken as known",
    "constants_out": "Constants outside the criterion",
    "labelled": "Labelled alternatives with levels and constants of their own",
    "bayes_mean": "Bayesian priors, mean over 2048 Halton draws",
    "bayes_median": "Bayesian priors, uniform, median over the draws",
    "rp": "Cross-sectional mixed logit, four distributions, Halton draws",
    "panel_exact": "Panel mixed logit, all choice sequences, Halton draws",
    "panel_simulated": "Panel mixed logit, simulated choice sequences, Halton draws",
    "mnl_plus_panel": "Multinomial logit and panel mixed logit together",
}


def _compare_result(r: dict, w: dict) -> tuple:
    """A result of this package against MATLAB's: (largest relative difference of the numbers, what else differs)."""
    worst = _rel(r["objective"], w["objective"])
    diff = []
    for mm, q in zip(r["models"], w["models"]):
        for f in ("Derror", "Aerror", "DerrorFixed", "AerrorFixed", "criterion"):
            worst = max(worst, _rel(mm[f], q[f]))
        # standard errors come from an inverse: their last digits follow the condition of the information matrix
        worst = max(worst, 1e-3 * _rel(mm["se"], _arr(q["se"])), 1e-3 * _rel(mm["Sestimate"], _arr(q["Sestimate"])))
        if isinstance(q.get("bayes"), dict):
            for f in ("draws", "mean", "median", "sd", "min", "max", "q05", "q95", "shareNotIdentified"):
                worst = max(worst, _rel(mm["bayes"][f], q["bayes"][f]))
        for f in ("type", "stat", "method"):
            if mm[f] != q[f]:
                diff.append("%s %s, MATLAB %s" % (f, mm[f], q[f]))
        if list(mm["parameters"]) != list(q["parameters"]):
            diff.append("parameters")
        if bool(mm["identified"]) != bool(q["identified"]):
            diff.append("identified")
    if len(r["models"]) != len(w["models"]):
        diff.append("number of models")
    worst = max(worst, _rel(r["probabilities"], _arr(w["probabilities"])), _rel(r["levelCounts"], _arr(w["levelCounts"])))
    ch, cw = r["checks"], w["checks"]
    for f in ("constraintsOK", "frequenciesOK", "identified"):
        if bool(ch[f]) != bool(cw[f]):
            diff.append(f)
    if not np.array_equal(np.asarray(ch["violations"], dtype=float).reshape(-1, 2), _arr(cw["violations"]).reshape(-1, 2)):
        diff.append("violations")
    if not np.array_equal(np.asarray(ch["duplicateTasks"], dtype=float).ravel(), _arr(cw["duplicateTasks"]).ravel()):
        diff.append("repeated tasks")
    sw = w.get("sampleSize") or []
    if len(r["sampleSize"]) != len(sw):
        diff.append("sample size")
    else:
        for a, b in zip(r["sampleSize"], sw):
            worst = max(worst, 1e-3 * _rel(a["replications"], b["replications"]))
            if not (a["respondents"] == b["respondents"] or (math.isnan(a["respondents"]) and b["respondents"] is None)):
                diff.append("respondents")
    return worst, diff


def _evaluations(T: _Checks, P: dict) -> None:
    from .evaluate import evaluate

    for rec in P["evaluate"]:
        title = _EVAL_TITLE.get(rec["name"], rec["name"])

        def one(rec: dict = rec, title: str = title) -> None:
            r = evaluate(rec["spec"], _arr(rec["values"]), Verbose=0, **_blocks_arg(rec), **rec["options"])
            worst, diff = _compare_result(r, rec["result"])
            T.add("evaluation", "%s: D-error, A-error, standard errors, probabilities, checks as in MATLAB" % title,
                  worst <= 1e-10 and not diff, "%.1e%s" % (worst, "; differs: " + ", ".join(diff) if diff else ""))

        T.section("evaluation", title, one)

    def files() -> None:
        rec = P["evaluate"][0]
        V, y = _arr(rec["values"]), _arr(rec["blocks"]).ravel()
        r = evaluate(rec["spec"], V, Verbose=0, Blocks=y)
        tmp = tempfile.mkdtemp(prefix="dcedesign_selftest_")
        try:
            file = os.path.join(tmp, "cards.csv")
            names = list(r["design"])
            with open(file, "w", encoding="utf-8", newline="") as f:
                f.write(",".join(names) + "\n")
                for i in range(V.shape[0]):
                    f.write(",".join("%.15g" % r["design"][n][i] for n in names) + "\n")
            q = evaluate(rec["spec"], file, Verbose=0)
            T.add("evaluation", "A design read from a csv file with a Block column gives the same result",
                  q["objective"] == r["objective"] and np.array_equal(q["blocks"], r["blocks"]), "")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        ynan = y.copy()
        ynan[0] = np.nan
        ident, _ = _throws(lambda: evaluate(rec["spec"], V, Verbose=0, Blocks=ynan))
        T.add("evaluation", "Missing block labels are rejected", ident == "dce:design:blocks", ident)
        # the information matrix against the second derivatives of the expected log-likelihood, taken numerically
        from .compile import compile_spec
        from .regressors import X as regressors

        C = compile_spec(r["spec"], True)
        Mm = C.model[0]
        Xr = regressors(Mm, np.asarray(r["levels"]))
        b0 = np.asarray(Mm.b0, dtype=float)

        def prob(b: np.ndarray) -> np.ndarray:
            v = Xr @ b
            p = np.exp(v - v.max(axis=1, keepdims=True))
            return p / p.sum(axis=1, keepdims=True)

        p0 = prob(b0)

        def ell(b: np.ndarray) -> float:
            return float(np.sum(p0 * np.log(prob(b))))

        n = b0.size
        H = np.zeros((n, n))
        h = 1e-4 * np.maximum(np.abs(b0), 0.1)
        for a in range(n):
            for b in range(a, n):
                ea, eb = np.zeros(n), np.zeros(n)
                ea[a], eb[b] = h[a], h[b]
                H[a, b] = H[b, a] = (ell(b0 + ea + eb) - ell(b0 + ea - eb) - ell(b0 - ea + eb) + ell(b0 - ea - eb)) / (4 * h[a] * h[b])
        I = np.asarray(r["models"][0]["information"], dtype=float)
        e = float(np.linalg.norm(I + H) / np.linalg.norm(I))
        T.add("evaluation", "Information matrix of the multinomial logit = numerical second derivative of the expected log-likelihood",
              e < 1e-6, "%.1e" % e)

    T.section("evaluation", "files and information", files)


# ---------------------------------------------------------------------------- the C-error, the S-error, the willingness to pay
def _criteria(T: _Checks, P: dict) -> None:
    from .check import check
    from .compile import compile_spec
    from .design import design
    from .evaluate import evaluate
    from .ngene import ngene
    from .spec import spec_hash

    Q = P["criteria"]
    for rec in Q["evaluate"]:

        def one(rec: dict = rec) -> None:
            r = evaluate(rec["spec"], _arr(rec["values"]), Verbose=0, **_blocks_arg(rec), **rec["options"])
            worst, diff = _rel(r["objective"], rec["objective"]), []
            for mm, q in zip(r["models"], rec["models"]):
                # these values come from an inverse, as the standard errors do (see _compare_result)
                for f in ("SerrorFixed", "CerrorFixed", "Serror", "Cerror"):
                    worst = max(worst, 1e-3 * _rel(mm[f], _arr(q[f]).ravel()))
                for f in ("Value", "SE", "Replications", "Weight"):
                    worst = max(worst, 1e-3 * _rel(mm["wtp"][f], _arr(q["wtp"][f])))
                worst = max(worst, _rel(mm["Derror"], q["Derror"]))
                diff += [f for f in ("Sweakest", "costCoefficient", "SerrorStat", "CerrorStat", "criterionName") if mm[f] != q[f]]
                if list(mm["wtp"]["Parameter"]) != list(q["wtp"]["Parameter"]):
                    diff.append("ratios")
            T.add("criteria", "S-error, C-error and willingness to pay as in MATLAB: %s" % rec["about"], worst <= 1e-10 and not diff,
                  "%.1e%s" % (worst, "; differs: " + ", ".join(diff) if diff else ""))

        T.section("criteria", rec["name"], one)

    def searches() -> None:
        title = {"base3_c": "Criterion 'c'", "base3_s": "Criterion 's'", "base3_dc": "A weighted sum of the D-error and the C-error",
                 "tiny_exhaustive_s": "Criterion 's', every design evaluated"}
        best = {}
        for rec in Q["design"]:
            r = design(rec["spec"], Verbose=0, **rec["options"])
            best[rec["name"]] = r["models"][0]
            ok, txt = _as_good(float(r["objective"]), rec["result"]["objective"], _same_tasks(_values(r), _arr(rec["result"]["values"])))
            T.add("criteria", "%s: MATLAB's design for the seed, or one as good" % title[rec["name"]], ok and r["checks"]["constraintsOK"], txt)
        c, s, d = best["base3_c"], best["base3_s"], best["base3_dc"]
        T.add("criteria", "Each design is best at its own criterion, and the sum has a lower D-error than either",
              c["Cerror"] < s["Cerror"] and s["Serror"] < c["Serror"] and d["Derror"] < min(c["Derror"], s["Derror"]),
              "C %.5g, %.5g; S %.5g, %.5g; D %.5g, %.5g, %.5g" % (c["Cerror"], s["Cerror"], c["Serror"], s["Serror"], c["Derror"], s["Derror"], d["Derror"]))

    T.section("criteria", "searches", searches)

    def reading() -> None:
        w = check(Q["check"]["spec"])["models"][0]["wtp"]
        T.add("criteria", "check() says what willingness to pay the priors imply, with the relative weights", w == Q["check"]["wtp"], w[0] if w else "")
        bad = [q["name"] for q in Q["errors"] if _throws(lambda: check(q["spec"])) != (q["identifier"], q["message"])]
        T.add("criteria", "Errors in criterion and wtp: MATLAB's identifiers and messages", not bad, ", ".join(bad))
        sp = ngene(Q["ngene"]["script"])
        got = [m.crit for m in compile_spec(sp).model]
        T.add("criteria", "An Ngene script that asks for a D-error and a wtp measure", got == list(Q["ngene"]["criteria"]) and spec_hash(sp) == Q["ngene"]["hash"],
              "+".join(got))

    T.section("criteria", "reading", reading)

    def together() -> None:
        for name, rec in P["together"].items():
            r = evaluate(rec["spec"], _arr(rec["values"]), Verbose=0, **_blocks_arg(rec), **rec["options"])
            mm = r["models"][0]
            g = mm["panelIntegration"]
            err = _rel(mm["criterion"], rec["criterion"])
            what, detail = "Correlated prior with criterion '%s': the criterion over the draws as in MATLAB" % rec["criterionName"], "%.6g" % mm["criterion"]
            if rec["se"] is not None:
                what = "Panel model with criterion '%s': the noise figure is that of this criterion, as in MATLAB" % rec["criterionName"]
                err = max(err, _rel(g.repetitions["criterion"], rec["repetitions"]), abs(g.se - rec["se"]))
                detail = "%.2f%%, D-error %.2f%%" % (100 * g.se, 100 * g.repetitions["relSD"]["Derror"])
            T.add("criteria", what, err <= 1e-10 and mm["criterionName"] == rec["criterionName"], detail)

    T.section("criteria", "with correlated priors and the noise figure", together)


# ---------------------------------------------------------------------------- 3. how a specification is read
def _checks_of_specifications(T: _Checks, P: dict) -> None:
    from .advice import advise
    from .check import check

    for rec in P["check"]:
        def one(rec: dict = rec) -> None:
            w = rec["check"]
            info = check(rec["spec"])
            names = [[c["Coefficient"] for c in m["coefficients"]] for m in w["models"]]
            got = [list(m["coefficients"]["Coefficient"]) for m in info["models"]]
            same = (info["specHash"] == w["specHash"] and list(info["columns"]["Column"]) == [c["Column"] for c in w["columns"]]
                    and got == names and info["rows"] == w["rows"] and info["blocks"] == w["blocks"])
            share = abs(info["feasibleShare"] - w["feasibleShare"])
            T.add("check", "Specification '%s': columns, coefficients, identification and the share of feasible tasks as in MATLAB" % rec["name"],
                  same and share < 1e-12, "share %.4f, spec %s" % (info["feasibleShare"], info["specHash"]))
            read = [s for m in info["models"] for s in m["reading"]]
            want = [s for m in w["models"] for s in m["reading"]]
            T.add("check", "Specification '%s': the reading of every coefficient, word for word" % rec["name"], read == want,
                  "%d sentences" % len(read))
            warn = sorted(a["topic"] for a in info["advice"] if a["level"] == "warning")
            wwarn = sorted(a["topic"] for a in w["advice"] if a["level"] == "warning")
            T.add("check", "Specification '%s': the same warnings (%d)" % (rec["name"], len(wwarn)), warn == wwarn, ", ".join(warn))

        T.section("check", rec["name"], one)

    def advice() -> None:
        rec = next(q for q in P["check"] if q["name"] == "not_identified")
        txt = " ".join(a["text"] for a in advise(rec["spec"], Verbose=False) if a["level"] == "warning")
        T.add("check", "Coefficients that no design can tell apart are named in a warning", "asc_sq" in txt and "b_q" in txt, txt[:80])
        rec = next(q for q in P["check"] if q["name"] == "positive_cost")
        txt = " ".join(a["text"] for a in advise(rec["spec"], Verbose=False) if a["level"] == "warning")
        T.add("check", "A positive cost coefficient is named in a warning", "b_cost" in txt, txt[:80])

    T.section("check", "advice", advice)


# ---------------------------------------------------------------------------- 4. the search
def _enumerate_small(spec: dict) -> float:
    """The smallest D-error over all designs of the small problem: 6 arrangements of two levels in each of 6 columns."""
    import itertools

    pr = spec["model"]["priors"]
    b = np.array([pr["b1"], pr["b2"], pr["b3"]], dtype=float)
    cols = np.array(sorted(set(itertools.permutations([0, 0, 1, 1]))), dtype=float)          # [6, 4]
    idx = np.array(list(itertools.product(range(len(cols)), repeat=6)))                       # [46656, 6]
    D = cols[idx]                                                                            # [n, 6 columns, 4 tasks]
    dx = np.transpose(D[:, :3, :] - D[:, 3:, :], (0, 2, 1))                                  # [n, 4 tasks, 3]: a minus b
    p = 1 / (1 + np.exp(-(dx @ b)))
    info = np.einsum("nt,ntp,ntq->npq", p * (1 - p), dx, dx)
    det = np.linalg.det(info)
    with np.errstate(all="ignore"):
        d = np.where(det > 1e-12, det, np.nan) ** (-1 / 3)
    return float(np.nanmin(d))


def _searches(T: _Checks, P: dict, quick: bool) -> None:
    from .design import design
    from .evaluate import evaluate

    Z = {rec["name"]: rec for rec in P["design"]}

    def run(name: str, **more: Any) -> tuple:
        rec = Z[name]
        r = design(rec["spec"], Verbose=0, **{**rec["options"], **more})
        return r, rec["result"]

    def pilot() -> None:
        r, w = run("pilot")
        V = _values(r)
        ok, txt = _as_good(float(r["objective"]), w["objective"], _same_tasks(V, _arr(w["values"])))
        T.add("search", "Seed 1 returns the design that MATLAB finds for it, or one as good", ok, txt)
        r2, _ = run("pilot")
        T.add("search", "Same seed and specification give the same design",
              np.array_equal(V, _values(r2)) and np.array_equal(r["blocks"], r2["blocks"]) and r["objective"] == r2["objective"], "")
        r7, w7 = run("pilot_seed7")
        ok, txt = _as_good(float(r7["objective"]), w7["objective"], _same_tasks(_values(r7), _arr(w7["values"])))
        T.add("search", "Another seed returns MATLAB's design for that seed, or one as good", ok, txt)
        lc = np.asarray(r["levelCounts"], dtype=float)
        bal = all(np.unique(lc[~np.isnan(lc[:, k]), k]).size == 1 for k in range(lc.shape[1]))
        T.add("search", "Level balance is exact, no task is repeated, no alternative dominates",
              bal and r["checks"]["frequenciesOK"] and np.size(r["checks"]["duplicateTasks"]) == 0 and r["checks"]["constraintsOK"], "")
        sizes = np.bincount(np.asarray(r["blocks"], dtype=np.int64))[1:]
        T.add("search", "Blocks of equal size", np.array_equal(sizes, [4, 4, 4]), " ".join("%d" % s for s in sizes))
        e = evaluate(Z["pilot"]["spec"], r["design"], Verbose=0)
        T.add("search", "Evaluating the generated design returns the same D-error",
              abs(e["models"][0]["Derror"] - r["models"][0]["Derror"]) < 1e-12, "%.6f" % r["models"][0]["Derror"])
        # a design made for priors of other sizes (the same signs, so the same rules) as the start of a search
        other = json.loads(json.dumps(Z["pilot"]["spec"]))
        other["model"]["priors"] = {"b_q": 0.05, "b_access": 1.5, "b_cost": -0.005, "asc_sq": 2.0}
        start = _values(design(other, Verbose=0, Restarts=1, Kicks=0, Seed=3))
        e0 = evaluate(Z["pilot"]["spec"], start, Verbose=0)
        rs = design(Z["pilot"]["spec"], Verbose=0, Restarts=1, Kicks=0, Start=start)
        T.add("search", "A search that starts from a given design (made for other priors) returns a better one",
              e0["checks"]["constraintsOK"] and rs["objective"] < e0["objective"] and rs["checks"]["constraintsOK"],
              "%.6f from %.6f" % (rs["objective"], e0["objective"]))

    T.section("search", "pilot", pilot)

    def rules() -> None:
        r, w = run("constraints")
        V = _values(r)
        names = list(r["design"])[2:]
        col = {n: V[:, k] for k, n in enumerate(names)}
        broken = ((col["plan1_data"] == 60) & (col["plan1_price"] == 30)) | ((col["plan2_data"] == 60) & (col["plan2_price"] == 30)) \
            | ((col["plan1_g5"] == 0) & (col["plan1_price"] == 60)) | ((col["plan2_g5"] == 0) & (col["plan2_price"] == 60)) \
            | (np.abs(col["plan1_price"] - col["plan2_price"]) > 20)
        T.add("search", "Reject expressions hold in every task", not broken.any() and r["checks"]["constraintsOK"], "%d broken" % int(broken.sum()))
        ok, txt = _as_good(float(r["objective"]), w["objective"], _same_tasks(V, _arr(w["values"])))
        T.add("search", "Five reject rules: MATLAB's design for the seed, or one as good", ok, txt)
        r, w = run("maxprob")
        pmax = float(np.max(r["probabilities"]))
        ok, txt = _as_good(float(r["objective"]), w["objective"], _same_tasks(_values(r), _arr(w["values"])))
        T.add("search", "A limit on the choice probability holds in every task", pmax <= 0.8 + 1e-12 and r["checks"]["constraintsOK"] and ok,
              "largest %.3f; %s" % (pmax, txt))
        r, w = run("frequency")
        lc = np.asarray(r["levelCounts"], dtype=float)
        names = list(r["design"])[2:]
        k = {n: i for i, n in enumerate(names)}
        fine = (np.array_equal(lc[:4, k["alt1_time"]], [2, 4, 4, 4]) and np.array_equal(lc[:4, k["alt2_time"]], [2, 4, 4, 4])
                and np.all(lc[:4, k["alt1_cost"]] >= 2) and np.all(lc[:4, k["alt1_cost"]] <= [5, 5, 4, 4])
                and np.all(lc[:3, k["alt1_transfers"]] >= 3) and np.all(lc[:3, k["alt2_transfers"]] >= 3))
        ok, txt = _as_good(float(r["objective"]), w["objective"], _same_tasks(_values(r), _arr(w["values"])))
        T.add("search", "Level counts that are set exactly, bounded or given for one alternative are respected",
              bool(fine) and r["checks"]["frequenciesOK"] and ok, txt)

    T.section("search", "rules", rules)

    def small() -> None:
        sp = P["small"]["spec"]
        best = _enumerate_small(sp)
        T.add("search", "Global optimum of a small problem (46656 designs enumerated) is MATLAB's exhaustive optimum",
              abs(best - P["small"]["exhaustiveDerror"]) < 1e-10, "%.6f vs %.6f" % (best, P["small"]["exhaustiveDerror"]))
        r = design(sp, Verbose=0, Restarts=20, Kicks=2)
        T.add("search", "The search finds the global optimum of the small problem", abs(r["models"][0]["Derror"] - best) < 1e-10,
              "%.6f vs %.6f" % (r["models"][0]["Derror"], best))
        r = design(sp, Verbose=0, Method="exhaustive")
        T.add("search", "Method 'exhaustive' returns the global optimum", abs(r["models"][0]["Derror"] - best) < 1e-10,
              "%.6f" % r["models"][0]["Derror"])

    T.section("search", "small problem", small)

    def bayes() -> None:
        r, w = run("bayes")
        ok, txt = _as_good(float(r["objective"]), w["objective"], _same_tasks(_values(r), _arr(w["values"])))
        T.add("search", "Bayesian priors on Halton draws: MATLAB's design for the seed, or one as good", ok and r["checks"]["constraintsOK"], txt)

    T.section("search", "Bayesian priors", bayes)

    def panel() -> None:
        r, w = run("panel")
        sizes = np.bincount(np.asarray(r["blocks"], dtype=np.int64))[1:]
        ratio = float(r["objective"]) / w["objective"]
        T.add("search", "Panel mixed logit: a design as good as MATLAB's (blocks and draws of its own), rules kept",
              ratio <= WORSE_PANEL and r["checks"]["constraintsOK"] and np.size(r["checks"]["duplicateTasks"]) == 0 and np.all(sizes == sizes[0]),
              "%.5f against %.5f (%+.2f%%)" % (r["objective"], w["objective"], 100 * (ratio - 1)))

    def default_effort() -> None:
        for rec in P["default"]:
            r = design(rec["spec"], Verbose=0)
            ratio = float(r["objective"]) / rec["crit"][0]
            T.add("search", "Default effort, task %s: as good as the design that MATLAB makes by default" % rec["name"],
                  ratio <= WORSE and r["checks"]["constraintsOK"] and r["checks"]["frequenciesOK"] and np.size(r["checks"]["duplicateTasks"]) == 0,
                  "%.6g against %.6g (%+.2f%%), Kicks %s" % (r["objective"], rec["crit"][0], 100 * (ratio - 1), r["search"]["options"].get("Kicks")))

    if not quick:
        T.section("search", "panel mixed logit", panel)
        T.section("search", "default effort", default_effort)


# ---------------------------------------------------------------------------- 5. blocking, full factorial, orthogonal
def _other_designs(T: _Checks, P: dict) -> None:
    from .block import block
    from .design import design

    def blocking() -> None:
        B = P["block"]
        V = _arr(B["values"])
        worst = 0.0
        for key in ("ofDesign", "inRowOrder"):
            w = B[key]
            _, out = block(V, 3, Evaluate=_arr(w["y"]).ravel(), Verbose=False)
            worst = max(worst, max(_rel(out[f], w[f]) for f in ("Psi", "h", "hmax", "PsiWithin", "PsiBound")))
        T.add("blocking", "Balance of two given blockings (Psi, h, its bound) as in MATLAB", worst <= 1e-10, "%.1e" % worst)
        y, out = block(V, 3, Verbose=False)
        sizes = np.bincount(np.asarray(y, dtype=np.int64))[1:]
        T.add("blocking", "The search for blocks: equal sizes, balance no worse than MATLAB's search and within the bound",
              np.array_equal(sizes, [4, 4, 4]) and out["Psi"] >= B["search"]["Psi"] - 1e-9 and out["Psi"] <= out["PsiBound"] + 1e-9,
              "Psi %.2f%% (MATLAB %.2f%%, bound %.2f%%)" % (out["Psi"], B["search"]["Psi"], out["PsiBound"]))
        y2, _ = block(V, 3, Verbose=False)
        T.add("blocking", "The same seed gives the same blocks", np.array_equal(y, y2), "")

    T.section("blocking", "blocking", blocking)

    def full() -> None:
        from .full import full as full_factorial

        F = P["full"]
        r = full_factorial(F["spec"], Verbose=0)
        V = _values(r)
        T.add("designs", "Full factorial without dominated, identical and mirrored tasks: MATLAB's %d tasks in MATLAB's order" % F["rows"],
              np.array_equal(V, _arr(F["values"])) and _rel(r["models"][0]["Derror"], F["Derror"]) <= 1e-10, "%d tasks" % V.shape[0])
        r2 = design(F["spec"], Verbose=0)
        T.add("designs", "design() with type 'full' returns the same list", np.array_equal(_values(r2), V) and r2["objective"] == r["objective"], "")

    T.section("designs", "full factorial", full)

    def orthogonal() -> None:
        from .orthogonal import orthogonal as orth

        O = P["orthogonal"]
        r = orth(O["spec"], Verbose=0)
        cr = np.asarray(r["correlations"], dtype=float)
        off = float(np.max(np.abs(cr[~np.eye(cr.shape[0], dtype=bool)])))
        lv = np.asarray(r["levels"], dtype=np.int64)
        pairs = True
        for a in range(lv.shape[1]):
            for b in range(a + 1, lv.shape[1]):
                n = np.zeros((lv[:, a].max() + 1, lv[:, b].max() + 1))
                np.add.at(n, (lv[:, a], lv[:, b]), 1)
                pairs = pairs and bool(np.all(n == n[0, 0]))
        sizes = np.bincount(np.asarray(r["blocks"], dtype=np.int64))[1:]
        T.add("designs", "Orthogonal design: the smallest array (%d rows, as MATLAB), columns uncorrelated, every pair of levels equally often"
              % O["rows"],
              r["rows"] == O["rows"] and off < 1e-8 and pairs, "%d rows, largest correlation %.1e" % (r["rows"], off))
        T.add("designs", "Orthogonal design: blocks of equal size", sizes.size == O["blocks"] and np.all(sizes == sizes[0]),
              " ".join("%d" % s for s in sizes))

    T.section("designs", "orthogonal design", orthogonal)


# ---------------------------------------------------------------------------- 6. Ngene
def _same_spec(a: Any, b: Any) -> bool:
    """Two specifications with the same content (a list with one element is that element, as in MATLAB's JSON)."""
    if isinstance(a, (list, tuple)) and len(a) == 1:
        a = a[0]
    if isinstance(b, (list, tuple)) and len(b) == 1:
        b = b[0]
    if isinstance(a, dict) and isinstance(b, dict):
        return list(a) == list(b) and all(_same_spec(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(_same_spec(x, y) for x, y in zip(a, b))
    if isinstance(a, bool) or isinstance(b, bool) or isinstance(a, str) or isinstance(b, str):
        return type(a) is type(b) and a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return a == b or abs(a - b) <= 1e-12 * max(abs(a), abs(b))
    return a == b


def _ngene(T: _Checks, P: dict, tmp: str) -> None:
    from .evaluate import evaluate
    from .ngd import read_ngd
    from .ngene import ngene

    def scripts() -> None:
        for rec in P["ngene"]:
            file = os.path.join(tmp, rec["name"] + ".ngs")
            with open(file, "w", encoding="utf-8", newline="") as f:
                f.write(rec["script"])
            if rec["identifier"]:
                ident, message = _throws(lambda: ngene(file))
                T.add("ngene", "Ngene script '%s': %s, with MATLAB's message" % (rec["name"], rec["identifier"]),
                      ident == rec["identifier"] and message == rec["message"], message[:70])
            else:
                g = ngene(file)
                g.pop("source", None)
                T.add("ngene", "Ngene script '%s': the specification that MATLAB's translator writes" % rec["name"], _same_spec(g, rec["spec"]),
                      "%d notes" % len(g.get("notes") or []))

    T.section("ngene", "scripts", scripts)

    def ngd() -> None:
        G = P["ngd"]
        file = os.path.join(tmp, "synthetic.ngd")
        with open(file, "w", encoding="utf-8", newline="") as f:
            f.write(G["text"])
        d1, script = read_ngd(file)
        d2, _ = read_ngd(file, 2)
        m1 = np.column_stack([d1[n] for n in d1])
        m2 = np.column_stack([d2[n] for n in d2])
        T.add("ngene", "A synthetic .ngd file with two designs: names, both designs and the script as MATLAB reads them",
              list(d1) == list(G["names"]) and np.array_equal(m1, _arr(G["first"])) and np.array_equal(m2, _arr(G["second"]))
              and script == G["script"], "%d columns, %d rows" % (m1.shape[1], m1.shape[0]))
        r1 = evaluate(file, d1, Verbose=0)
        r2 = evaluate(ngene(file), d2, Verbose=0)
        got = [float(r1["models"][0]["Derror"]), float(r2["models"][0]["Derror"])]
        nv = [int(np.asarray(r["checks"]["violations"]).reshape(-1, 2).shape[0]) for r in (r1, r2)]
        T.add("ngene", "Ngene's designs evaluated under the script of the file: D-errors and dominated tasks as in MATLAB",
              _rel(got, _arr(G["Derror"])) <= 1e-10 and nv == [int(v) for v in _arr(G["violations"]).ravel()], "%.6f, %.6f" % tuple(got))

    T.section("ngene", ".ngd file", ngd)


# ---------------------------------------------------------------------------- 7. simulation, report, export
def _outputs(T: _Checks, P: dict, tmp: str) -> None:
    from .evaluate import evaluate, read_table
    from .export import export
    from .report import report
    from .simulate import simulate

    rec = P["evaluate"][0]
    r = evaluate(rec["spec"], _arr(rec["values"]), Verbose=0, **_blocks_arg(rec))

    def simulation() -> None:
        S = P["simulate"]
        out = simulate(r, Respondents=S["respondents"], Replications=S["replications"], Cost="b_cost", Verbose=0)
        par = out["parameters"]
        want = S["parameters"]
        names = [q["Parameter"] for q in want]
        truth = _rel(par["Truth"], [q["Truth"] for q in want])
        se = _rel(par["PredictedSE"], [q["PredictedSE"] for q in want])
        T.add("simulation", "True values and predicted standard errors for %d respondents as in MATLAB" % S["respondents"],
              list(par["Parameter"]) == names and truth <= 1e-10 and se <= 1e-10, "%.1e" % max(truth, se))
        R = S["replications"]
        pse = np.asarray(par["PredictedSE"], dtype=float)
        bias = np.abs(np.asarray(par["MeanEstimate"], dtype=float) - np.asarray(par["Truth"], dtype=float)) / (pse / math.sqrt(R))
        sd = np.asarray(par["EmpiricalSD"], dtype=float) / pse
        T.add("simulation",
              "Simulated surveys recover the coefficients: bias within 4 standard errors of the mean, spread within 30% of the predicted",
              out["converged"] == 1 and np.all(bias < 4) and np.all(np.abs(sd - 1) < 0.3),
              "bias %.1f se, spread %.2f to %.2f of the predicted" % (float(bias.max()), float(sd.min()), float(sd.max())))
        pw = np.abs(np.asarray(par["Power"], dtype=float) - np.asarray([q["Power"] for q in want], dtype=float))
        T.add("simulation", "Power of every coefficient within 0.2 of MATLAB's simulation", np.all(pw <= 0.2),
              "largest difference %.2f" % float(pw.max()))
        wt = _rel(out["wtp"]["Truth"], [q["Truth"] for q in S["wtp"]])
        T.add("simulation", "Willingness to pay at the true values as in MATLAB", wt <= 1e-10, "%.1e" % wt)
        again = simulate(r, Respondents=S["respondents"], Replications=20, Cost="b_cost", Verbose=0)
        again2 = simulate(r, Respondents=S["respondents"], Replications=20, Cost="b_cost", Verbose=0)
        T.add("simulation", "The same seed gives the same simulation",
              np.array_equal(again["parameters"]["MeanEstimate"], again2["parameters"]["MeanEstimate"]), "")

    T.section("simulation", "simulation", simulation)

    def files() -> None:
        txt = report(r)
        first = txt.split("\n")[0]
        T.add("output", "The report names the design, the seed and the specification, and shows the D-error",
              first.startswith('Design "pilot"') and r["specHash"] in first and ("%.6g" % r["models"][0]["Derror"])[:6] in txt, first)
        out = os.path.join(tmp, "export")
        files = export(r, out, Verbose=False)
        want = {"design", "long", "report", "json"}
        T.add("output", "Export writes the design, the long format, the report and the result as JSON (and the workbook with openpyxl)",
              want <= set(files) and all(os.path.isfile(files[k]) and os.path.isabs(files[k]) for k in files), ", ".join(files))
        q = evaluate(rec["spec"], files["design"], Verbose=0)
        same = q["objective"] == r["objective"] and np.array_equal(q["levels"], r["levels"]) and np.array_equal(q["blocks"], r["blocks"])
        tl = read_table(files["long"])
        T.add("output", "The exported design, read back, is the design (same levels, blocks and D-error); the long format has a row per alternative",
              same and len(tl["Task"]) == r["rows"] * len(r["alternatives"]), "%d and %d rows" % (r["rows"], len(tl["Task"])))
        with open(files["json"], "r", encoding="utf-8") as f:
            js = json.load(f)
        with open(files["report"], "r", encoding="utf-8") as f:
            rep = f.read()
        T.add("output", "The exported JSON holds the objective, the seed and the specification; the report file is the report",
              abs(js["objective"] - r["objective"]) <= 1e-12 * r["objective"] and js["specHash"] == r["specHash"] and "spec" in js
              and rep.replace("\r\n", "\n").strip() == txt.strip(), "")
        ident, _ = _throws(lambda: export(r, out, Verbose=False))
        T.add("output", "Export does not replace files", ident == "dce:export:exists", ident)

    T.section("output", "report and export", files)


# ---------------------------------------------------------------------------- the noise of a panel criterion, the mixed logit estimated
def _noise_and_mixed(T: _Checks, P: dict) -> None:
    from .evaluate import evaluate
    from .report import report
    from .simulate import _MatlabStream, _simulate

    def noise() -> None:
        w, bad = P["noise"]
        r = evaluate(w["spec"], _arr(w["values"]), Verbose=0, **_blocks_arg(w), **w["options"])
        g = r["models"][0]["panelIntegration"]
        err = max(_rel(g.repetitions[k], w[k]) for k in ("Derror", "Aerror"))
        T.add("noise", "Panel model: the evaluation repeated with two other seeds (Halton draws) gives the values of MATLAB, the noise figure and its interval",
              err <= 1e-10 and abs(g.se - w["se"]) <= 1e-9 and np.max(np.abs(g.seInterval - _arr(w["seInterval"]))) <= 1e-8
              and np.array_equal(g.repetitions["seeds"], _arr(w["seeds"])) and "Simulation noise: one evaluation of the D-error" in report(r),
              "%.3f%% (%.3f%% to %.3f%%)" % (100 * g.se, 100 * g.seInterval[0], 100 * g.seInterval[1]))
        q = evaluate(w["spec"], _arr(w["values"]), Verbose=0, **_blocks_arg(w), **{**w["options"], "EvalNoiseReps": 0})
        h = q["models"][0]["panelIntegration"]
        T.add("noise", "EvalNoiseReps = 0 switches the repetitions off and leaves the reported values as they are",
              q["objective"] == r["objective"] and h.repetitions is None and h.seMethod == "none" and "Simulation noise" not in report(q), "")
        b = evaluate(bad["spec"], _arr(bad["values"]), Verbose=0, **_blocks_arg(bad), **bad["options"])
        g = b["models"][0]["panelIntegration"]
        v = g.repetitions["Derror"]
        T.add("noise", "A repetition that is not finite: no figure, and the advice says so",
              _rel(v, bad["Derror"]) <= 1e-10 and not np.all(np.isfinite(v)) and math.isnan(g.se)
              and any("are not finite" in a["text"] for a in b["advice"]), "D-errors " + ", ".join("%.4g" % x for x in v))

    def mixed() -> None:
        w = P["mixed"]
        r = evaluate(w["spec"], _arr(w["values"]), Verbose=0, EvalNoiseReps=0, **_blocks_arg(w), **w["evaluate"])
        out = _simulate(r, None, {**w["options"], "Verbose": 0}, _MatlabStream(w["out"]["seed"]))
        par, want = out["parameters"], w["out"]["parameters"]
        err = _rel(par["PredictedSE"], want["PredictedSE"])
        T.add("simulation", "Mixed logit: predicted standard errors of the means and of the spreads as in MATLAB",
              list(par["Parameter"]) == want["Parameter"] and err <= 1e-10, "%.1e" % err)
        se = np.asarray(want["MeanSE"], dtype=float)
        gap = float(np.max(np.abs(np.asarray(par["MeanEstimate"]) - want["MeanEstimate"]) / se))
        gs = float(np.max(np.abs(np.asarray(par["MeanSE"]) / se - 1)))
        T.add("simulation", "Mixed logit estimated on MATLAB's simulated choices (maximum simulated likelihood, observed Hessian): its estimates, standard errors and WTP",
              out["estimated"] == "mxl" and out["converged"] == 1 and gap <= 1e-6 and gs <= 1e-6
              and _rel(out["wtp"]["Median"], w["out"]["wtp"]["Median"]) <= 1e-6,
              "%.1e standard errors apart, %.0f evaluations of the likelihood (MATLAB %.0f)"
              % (gap, out["estimation"]["evaluations"], w["out"]["evaluations"]))

    T.section("noise", "noise of a panel criterion", noise)
    T.section("simulation", "mixed logit", mixed)


# ---------------------------------------------------------------------------- 8. errors
def _priors_and_update(T: _Checks, P: dict, tmp: str) -> None:
    from ._matlab import jsonencode
    from .cli import main as cli_main
    from .compile import compile_spec
    from .draws import draws
    from .evaluate import evaluate
    from .update import update

    def correlated() -> None:
        w = P["correlated"]
        spec = json.loads(w["specText"])
        C = compile_spec(spec)
        err = _rel(draws(C, 64, 8, 3, "halton")[0][0].B[:4].T, w["draws"])
        r = evaluate(spec, _arr(w["values"]), Verbose=0, **_blocks_arg(w), **w["options"])["models"][0]
        gap = max(_rel(r["Derror"], w["Derror"]), max(_rel(r["bayes"][k], v) for k, v in w["bayes"].items()))
        T.add("priors", "Correlated prior (priorCovariance): the draws and the Bayesian D-error of MATLAB", err <= 1e-10 and gap <= 1e-10,
              "D-error %.6f, %.1e" % (r["Derror"], max(err, gap)))
        pc = C.model[0].pcov
        Z = draws(C, 8192, 1, 3, "sobol")[0][0].B[:, pc.par]
        off = float(np.max(np.abs(np.cov(Z.T) - pc.V) / np.outer(pc.sd, pc.sd)))
        T.add("priors", "Correlated prior: 8192 Sobol draws have the covariance matrix", off < 0.01, "largest error %.1e of the product of the standard deviations" % off)

    def run(w: dict) -> tuple:
        folder = os.path.join(tmp, "update_" + w["id"])
        os.makedirs(folder)
        files = {"spec.json": w["specText"], "estimates.json": w["estimates"], "old.csv": w["old"]}
        for name, text in files.items():
            with open(os.path.join(folder, name), "w", encoding="utf-8") as f:
                f.write(text)
        spec = json.loads(w["specText"])
        return folder, update(spec, os.path.join(folder, "estimates.json"), os.path.join(folder, "old.csv"), Verbose=0, **w["options"])

    def updates() -> None:
        full, kept, part = P["update"]
        folder, u = run(full)
        want = full["out"]
        text = jsonencode(u["spec"]).replace("from estimates.json", "from est.json")
        T.add("update", "Estimates of a pilot with a map and a covariance matrix: the updated specification is MATLAB's text", text == want["specText"], "")
        gap = _rel(u["old"]["models"][0]["Derror"], want["oldDerror"])
        good, txt = _as_good(u["new"]["objective"], want["new"]["objective"], _same_tasks(_values(u["new"]), want["new"]["values"]))
        T.add("update", "The old design under the new priors has MATLAB's D-error, and the new design is MATLAB's or one as good",
              gap <= 1e-10 and good and u["new"]["objective"] <= u["old"]["objective"], txt)
        c = u["comparison"][0]
        T.add("update", "The comparison over the draws uses the draws of the reported values",
              _rel(c["draws"]["DerrorMeanOld"], c["DerrorOld"]) <= 1e-12 and _rel(c["draws"]["DerrorMeanNew"], c["DerrorNew"]) <= 1e-12
              and 0 <= c["draws"]["shareNewBetter"] <= 1, "new design better in %.0f%% of %d draws" % (100 * c["draws"]["shareNewBetter"], c["draws"]["n"]))
        _, k = run(kept)
        T.add("update", "Old cards that nothing improves on are kept", k["kept"] and k["startUsed"] and k["new"] is k["old"] and k["notes"] == kept["out"]["notes"], "")
        _, q = run(part)
        text = jsonencode(q["spec"]).replace("from estimates.json", "from est.json")
        T.add("update", "A partial update keeps the correlated prior of the other coefficients, as in MATLAB",
              text == part["out"]["specText"] and q["notes"] == part["out"]["notes"], "")
        words = [os.path.join(folder, "spec.json"), os.path.join(folder, "out"), "Update", os.path.join(folder, "estimates.json"), "Start", os.path.join(folder, "old.csv")]
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(io.StringIO()):
            status = cli_main(words + [str(x) for kv in full["options"].items() for x in kv])
        s = json.loads(buf.getvalue().strip().split("\n")[-1][11:])
        ok = status == 0 and s["ok"] and all(os.path.isfile(s["files"][n]) for n in ("spec", "update", "design"))
        T.add("update", "The command line with Update and Start: the same D-errors, the updated specification and the summary as files",
              ok and s["update"]["oldDesignKept"] is False and _rel(s["update"]["comparison"]["DerrorNew"], c["DerrorNew"]) <= 1e-12, "")

    T.section("priors", "correlated priors", correlated)
    T.section("update", "update after a pilot", updates)


def _mixed_logit_check(T: _Checks, P: dict, tmp: str) -> None:
    """The counterpart of section 15 of dce_selftest.m."""
    from .cli import main as cli_main
    from .compile import compile_spec
    from .design import design
    from .mxlcheck import mxlcheck, mxltext
    from .options import make_options
    from .regressors import values

    runs = {w["id"]: w for w in P["mxl"]["check"]}

    def one(w: dict, **options: Any) -> Optional[dict]:
        C = compile_spec(json.loads(json.dumps(w["spec"])))
        return mxlcheck(C, _arr(w["D"]).astype(int) - 1, _arr(w["blocks"]).astype(int).ravel(), make_options(C.spec, **options))

    def numbers() -> None:
        gap, same, spread = 0.0, True, 0.0
        whole = ("respondentsMeans", "respondentsSpreads", "respondentsMnl")
        for w in runs.values():
            r, c = one(w), w["check"]
            spread = max(spread, _rel(r["coefficients"]["Spread"], c["Spread"]))
            gap = max(gap, _rel(r["Derror"], c["Derror"]))
            same = (same and all(r[k] == c[k] for k in ("identified", "notIdentified", "reason", "weakestMean", "weakestSpread", "priorMeansOnly"))
                    and all(_rel(r[k], c[k]) == 0 for k in whole) and mxltext(r) == w["text"])
        want = [0.25, 0.4, 0.125, 0.3, 0.25, 0.015, 0.00625, 0]
        T.add("mxlcheck", "Spreads of the companion model: half the prior, or a quarter of a unit of utility over the range; the constant is fixed",
              spread <= 1e-14 and sorted(one(runs["coded"])["coefficients"]["Spread"].round(12)) == sorted(want), "")
        T.add("mxlcheck", "Mixed logit check of %d designs (sequences listed and simulated, Bayesian priors, not identified for two reasons): MATLAB's numbers and lines"
              % len(runs), same and gap <= 1e-10, "D-errors within %.1e" % gap)
        w = runs["coded-one_block"]
        a, b = one(w), one(w, Seed=77, DrawType="halton")
        T.add("mxlcheck", "The check needs no random numbers: the same for every seed; MxlCheck = 'off' leaves it out",
              a["Derror"] == b["Derror"] and a["respondentsSpreads"] == b["respondentsSpreads"] and one(w, MxlCheck="off") is None, "")

    def guard() -> None:
        w = P["mxl"]["guard"]
        plain = design(json.loads(json.dumps(w["spec"])), Verbose=0, **w["options"])
        r = design(json.loads(json.dumps(w["spec"])), Verbose=0, MxlCheck="guard", **w["options"])
        g, c = r["mxlCheck"]["guard"], r["checks"]
        T.add("mxlcheck", "The guard returns a design that identifies the mixed logit, a valid one, and the best design where that does",
              r["mxlCheck"]["identified"] and g["passed"] and g["changedDesign"] == (not plain["mxlCheck"]["identified"]) and c["constraintsOK"] and c["frequenciesOK"]
              and abs(r["objective"] / plain["objective"] - 1 - g["loss"]) < 1e-9 and (g["changedDesign"] or np.array_equal(r["levels"], plain["levels"])),
              "%d design(s) checked, D-error %.2g%% higher" % (g["designsChecked"], 100 * g["loss"]))

    def command_line() -> None:
        w = runs["coded"]
        folder = os.path.join(tmp, "mxlcheck")
        os.makedirs(folder)
        C = compile_spec(json.loads(json.dumps(w["spec"])))
        V = values(C, _arr(w["D"]).astype(int) - 1)
        with open(os.path.join(folder, "spec.json"), "w", encoding="utf-8") as f:
            json.dump(w["spec"], f)
        with open(os.path.join(folder, "cards.csv"), "w", encoding="utf-8") as f:
            f.write("Block," + ",".join(n.replace(".", "_") for n in C.colName) + "\n")
            f.writelines(",".join("%.15g" % x for x in [b, *row]) + "\n" for b, row in zip(_arr(w["blocks"]).ravel(), V))
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(io.StringIO()):
            status = cli_main([os.path.join(folder, "spec.json"), os.path.join(folder, "out"), "Evaluate", os.path.join(folder, "cards.csv"), "MxlSpread", "0.5 0.25"])
        s = json.loads(buf.getvalue().strip().split("\n")[-1][11:])
        x, c = s.get("mxlCheck", {}), w["check"]
        with open(s["files"]["json"], encoding="utf-8") as f:
            j = json.load(f)["mxlCheck"]
        with open(s["files"]["report"], encoding="utf-8") as f:
            text = f.read()
        T.add("mxlcheck", "The command line prints the short form; the report and the .json file hold the same numbers",
              status == 0 and x.get("respondentsSpreads") == j["respondentsSpreads"] == c["respondentsSpreads"] and x["weakestSpread"] == c["weakestSpread"]
              and len(j["coefficients"]) == 8 and all(line in text for line in w["text"]), "%s respondents for the spreads" % x.get("respondentsSpreads"))

    T.section("mxlcheck", "mixed logit check", numbers)
    T.section("mxlcheck", "guard", guard)
    T.section("mxlcheck", "command line", command_line)


def _errors(T: _Checks, P: dict, tmp: str) -> None:
    from .block import block
    from .check import check
    from .design import design
    from .evaluate import evaluate
    from .export import export
    from .ngd import read_ngd
    from .simulate import simulate

    rec = P["evaluate"][0]
    pilot = rec["spec"]
    V, y = _arr(rec["values"]), _arr(rec["blocks"]).ravel()
    E = P["errorSpecs"]

    def edit(**change: Any) -> dict:
        s = json.loads(json.dumps(pilot))
        for k, v in change.items():
            node = s
            keys = k.split("__")
            for key in keys[:-1]:
                node = node.setdefault(key, {})
            if v is None:
                node.pop(keys[-1], None)
            else:
                node[keys[-1]] = v
        return s

    bad = V.copy()
    bad[0, 0] = 999
    ynan = y.copy()
    ynan[-1] = np.nan
    calls = {
        "unknown_field": lambda: check(edit(rowz=12)),
        "rows_missing": lambda: check(edit(rows=None)),
        "utility": lambda: check(edit(model__utility__a="b_q*quality + + b_cost*cost")),
        "priors": lambda: check(edit(model__priors__b_q=[0.4, 0.2])),
        "constraint": lambda: check(edit(reject=["a.nosuch == 1"])),
        "frequency": lambda: check(edit(frequency__cost__exact=[5, 5, 5])),
        "spec_file": lambda: check("no_such_specification.json"),
        "unknown_option": lambda: design(pilot, Verbose=0, Restartz=2),
        "option_value": lambda: design(pilot, Verbose=0, Restarts=-1),
        "design_levels": lambda: evaluate(pilot, bad, Verbose=0),
        "design_columns": lambda: evaluate(pilot, V[:, :-1], Verbose=0),
        "design_file": lambda: evaluate(pilot, "no_such_design.csv", Verbose=0),
        "design_blocks": lambda: evaluate(pilot, V, Blocks=ynan, Verbose=0),
        "infeasible": lambda: design(E["infeasible"], Verbose=0),
        "not_identified": lambda: design(E["not_identified"], Verbose=0),
        "full_rows": lambda: design(E["full_rows"], Verbose=0),
        "block_B": lambda: block(V, 100, Verbose=False),
        "simulate_cost": lambda: simulate(evaluate(pilot, V, Blocks=y, Verbose=0), Cost="b_nosuch", Verbose=0),
        "ngd_file": lambda: read_ngd("no_such_design.ngd"),
        "export_format": lambda: export(evaluate(pilot, V, Blocks=y, Verbose=0), os.path.join(tmp, "formats"), Formats=["doc"], Verbose=False),
    }
    for w in P["errors"]:
        work = calls.get(w["name"])
        if work is None:
            continue
        ident, message = _throws(work)
        T.add("errors", "%s: %s, with MATLAB's message" % (w["name"].replace("_", " "), w["identifier"]),
              ident == w["identifier"] and message == w["message"], message[:70] if ident == w["identifier"] else ident)


# ---------------------------------------------------------------------------- 9. the command line
def _command_line(T: _Checks, P: dict, tmp: str, quick: bool) -> None:
    from .cli import main as cli_main

    Z = {rec["name"]: rec for rec in P["design"]}
    rec = Z["pilot"]
    spec_file = os.path.join(tmp, "pilot.json")
    with open(spec_file, "w", encoding="utf-8") as f:
        json.dump(rec["spec"], f)
    out = os.path.join(tmp, "cli", "design_v1")

    def call(*words: str) -> tuple:
        buf, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(err):
            status = cli_main(list(words))
        lines = buf.getvalue().strip().split("\n")
        last = lines[-1] if lines else ""
        return status, (json.loads(last[11:]) if last.startswith("DCE_RESULT ") else None), lines

    def work() -> None:
        words = [w for k, v in rec["options"].items() for w in (k, str(v))]
        status, s, lines = call(spec_file, out, *words)
        ok = status == 0 and s is not None and s.get("ok") is True
        files = s.get("files", {}) if s else {}
        saved = [ln for ln in lines if " saved to: " in ln]
        T.add("cli", "python -m dcedesign spec.json folder: status 0, DCE_RESULT on the last line, every file of 'files' written and announced",
              ok and len(files) >= 4 and all(os.path.isfile(p) for p in files.values()) and len(saved) == len(files), ", ".join(files))
        kept = s["objective"] if ok else float("nan")
        good, txt = _as_good(kept, rec["result"]["objective"], ok and abs(kept - rec["result"]["objective"]) <= 1e-10 * kept)
        T.add("cli", "The command line returns the objective of MATLAB's design for the seed, or one as good",
              ok and good and s["constraintsOK"] and s["duplicateTasks"] == 0 and s["specHash"] == rec["result"]["specHash"], txt)
        status, s2, _ = call(spec_file, out, *words)
        T.add("cli", "A second run into the same folder stops before the search: status 1, dce:export:exists",
              status == 1 and s2 is not None and s2.get("ok") is False and s2.get("error") == "dce:export:exists", "%s" % (s2 or {}).get("error"))
        if ok:
            status, s3, _ = call(spec_file, os.path.join(tmp, "cli", "old_check"), "Evaluate", files["design"])
            T.add("cli", "Evaluate: the design file of the first run has its objective", status == 0 and s3 is not None
                  and abs(s3["objective"] - kept) <= 1e-12 * kept, "%.6g" % (s3 or {}).get("objective", float("nan")))
        w = next(q for q in P["check"] if q["name"] == "pilot")["check"]
        status, s4, _ = call(spec_file, "Check", "true")
        T.add("cli", "Check true: nothing is written, the specification is read as MATLAB reads it",
              status == 0 and s4 is not None and s4.get("mode") == "check" and s4["specHash"] == w["specHash"]
              and abs(s4["feasibleShare"] - w["feasibleShare"]) < 1e-12, "share %.4f" % (s4 or {}).get("feasibleShare", float("nan")))
        if quick:
            return
        env = dict(os.environ)
        here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        env["PYTHONPATH"] = here + os.pathsep + env.get("PYTHONPATH", "") if env.get("PYTHONPATH") else here
        p = subprocess.run([sys.executable, "-m", "dcedesign", spec_file, "Check", "true"], capture_output=True, text=True, env=env, timeout=300)
        last = p.stdout.strip().split("\n")[-1] if p.stdout.strip() else ""
        s5 = json.loads(last[11:]) if last.startswith("DCE_RESULT ") else {}
        T.add("cli", "A process of its own (python -m dcedesign): status 0 and the same answer", p.returncode == 0 and s4 is not None
              and s5.get("specHash") == s4["specHash"] and s5.get("feasibleShare") == s4["feasibleShare"], "status %d" % p.returncode)

    T.section("cli", "command line", work)


# ---------------------------------------------------------------------------- the self-test
def selftest(*args: Any, **options: Any) -> list:
    """Check that the package computes what it should (dce_selftest).

    Runs the checks and prints one PASS/FAIL line for each; returns them as a
    list of dicts with the fields of MATLAB's table: ``group``, ``check``,
    ``pass`` and ``detail``. ``selftest('quick')`` or ``selftest(Quick=True)``
    skips the slower checks (the search for a panel model, two searches at
    the default effort, a process of its own); ``Verbose=False`` prints
    nothing.

    Unlike dce_selftest, a failed check does not raise an error: look at
    ``pass`` (``python -m dcedesign selftest`` ends with status 1).
    """
    quick = any(isinstance(a, str) and a.lower() == "quick" for a in args)
    verbose = True
    for name, value in options.items():
        key = str(name).lower()
        if key == "quick":
            quick = bool(value)
        elif key == "verbose":
            verbose = bool(value)
        else:
            raise DceError("options:unknown", "Unknown option '%s'. Options: Quick, Verbose.", name)
    for a in args:
        if not (isinstance(a, str) and a.lower() == "quick"):
            raise DceError("options:unknown", "Unknown option '%s'. Options: Quick, Verbose.", a)
    from ._selftest_data import PINS as P

    T = _Checks(verbose)
    t0 = time.time()
    tmp = tempfile.mkdtemp(prefix="dcedesign_selftest_")
    try:
        with np.errstate(all="ignore"):
            T.section("benchmark", "published designs", lambda: _benchmarks(T))
            _evaluations(T, P)
            _criteria(T, P)
            _checks_of_specifications(T, P)
            _searches(T, P, quick)
            _other_designs(T, P)
            _ngene(T, P, tmp)
            _outputs(T, P, tmp)
            _noise_and_mixed(T, P)
            _priors_and_update(T, P, tmp)
            _mixed_logit_check(T, P, tmp)
            T.section("errors", "errors", lambda: _errors(T, P, tmp))
            _command_line(T, P, tmp, quick)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    n_fail = sum(1 for r in T.rows if not r["pass"])
    if verbose:
        print("\n%d checks, %d failed, %.0f s" % (len(T.rows), n_fail, time.time() - t0))
    return T.rows


def main(argv: Optional[Sequence[str]] = None) -> int:
    """``python -m dcedesign selftest [quick]``: run the self-test; status 1 when a check fails, 2 for an unknown word."""
    argv = list(sys.argv[1:] if argv is None else argv)
    try:
        rows = selftest(*argv)
    except DceError as err:
        print(err.message, file=sys.stderr)
        return 2
    return 1 if any(not r["pass"] for r in rows) else 0
