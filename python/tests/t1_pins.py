"""Write python/dcedesign/_selftest_data.py: the numbers of MATLAB that dcedesign.selftest compares with.

    python python/tests/t1_pins.py          # writes the module
    python python/tests/t1_pins.py --check  # status 1 when the module is not what this script would write

The source is tests/reference/t1/selftest.json, written by MATLAB
(``dce_dev_reference('Only', 't1:selftest', 'Search', false)``), and for the
group ``criteria`` the files of tests/reference/m7b ('Only', '^m7b'). This script
only selects and reshapes: arrays {size, data} become nested lists in
MATLAB's shape, and of every record the fields that the self-test reads are
kept. No number is computed here, and nothing of the Python package is run.
The checks of the noise figure and of the mixed logit in the simulation take
their numbers from tests/reference/m7c (``dce_dev_reference('Only', '^m7c')``),
those of correlated priors and of the update after a pilot from
tests/reference/m7d (``dce_dev_reference('Only', '^m7d')``), those of the
features together from tests/reference/int (``dce_dev_reference('Only', '^int')``),
and those of the mixed logit check from tests/reference/mxl
(``dce_dev_reference('Only', '^mxl')``).
"""
from __future__ import annotations

import json
import os
import pprint
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
SOURCE = os.path.join(ROOT, "tests", "reference", "t1", "selftest.json")
TARGET = os.path.join(ROOT, "python", "dcedesign", "_selftest_data.py")

M7C = os.path.join(ROOT, "tests", "reference", "m7c")
M7D = os.path.join(ROOT, "tests", "reference", "m7d")

TASKS = os.path.join(ROOT, "tests", "ai_tasks", "tasks.json")
REFS = os.path.join(ROOT, "tests", "reference", "t1", "refs")
INT = os.path.join(ROOT, "tests", "reference", "int")
M7B = os.path.join(ROOT, "tests", "reference", "m7b")
MXL = os.path.join(ROOT, "tests", "reference", "mxl")

# The mixed logit check: sequences listed, Bayesian priors, sequences simulated, and the two ways not to be identified
CHECKS = ("coded", "bayes", "coded-one_block", "labelled_known", "single", "too_few")

# Tasks whose gold specification the self-test searches with the default effort: compared with the criterion of the
# reference design that make_ai_refs made in MATLAB (tests/reference/t1/refs).
DEFAULT = ("t01_basic_sq", "t06_constraints")


# The C-error, the S-error and the willingness to pay: entries of tests/reference/m7b
CRITERIA = {"evaluate": ("c_weights", "s_nuisance", "sum_dc", "bayes_c", "rp_c", "panel_bayes_s"),
            "design": ("base3_c", "base3_s", "base3_dc", "tiny_exhaustive_s"), "check": "c_relative",
            "errors": ("err_dummy_cost", "err_declared_positive", "err_c_no_cost", "err_s_zero"), "ngene": "sum_dw"}


def plain(v):
    """MATLAB's {size, data} (column order) as nested lists of its shape; everything else as it is."""
    if isinstance(v, dict):
        if set(v) == {"size", "data"}:
            size = [int(s) for s in (v["size"] if isinstance(v["size"], list) else [v["size"]])]
            data = v["data"] if isinstance(v["data"], list) else [v["data"]]
            data = [float("nan") if x is None else x for x in data]
            if len(size) != 2:
                raise ValueError("an array with %d dimensions" % len(size))
            r, c = size
            if r == 0 or c == 0:
                return []
            if r == 1:
                return list(data)
            if c == 1:
                return list(data)
            return [[data[i + r * j] for j in range(c)] for i in range(r)]
        return {k: plain(x) for k, x in v.items()}
    if isinstance(v, list):
        return [plain(x) for x in v]
    return v


def pick(d: dict, names) -> dict:
    return {n: d[n] for n in names if n in d}


def result(w: dict, full: bool) -> dict:
    out = pick(w, ("specHash", "rows", "objective"))
    if not full:
        out["values"] = w["values"]
        return out
    out.update(pick(w, ("probabilities", "levelCounts")))
    out["checks"] = pick(w["checks"], ("constraintsOK", "frequenciesOK", "identified", "violations", "duplicateTasks"))
    out["models"] = [pick(m, ("name", "type", "method", "stat", "identified", "DerrorFixed", "AerrorFixed", "Derror", "Aerror", "criterion",
                              "parameters", "se", "Sestimate", "bayes")) for m in w["models"]]
    out["sampleSize"] = [pick(q, ("replications", "respondents")) for q in (w.get("sampleSize") or [])]
    return out


def default_effort() -> list:
    with open(TASKS, "r", encoding="utf-8") as f:
        tasks = {t["id"]: t for t in json.load(f)}
    out = []
    for tid in DEFAULT:
        with open(os.path.join(REFS, "ref_%s.json" % tid), "r", encoding="utf-8") as f:
            ref = plain(json.load(f))
        crit = ref["crit"] if isinstance(ref["crit"], list) else [ref["crit"]]
        out.append({"name": tid, "spec": tasks[tid]["gold"], "crit": crit, "toolbox": ref["toolbox"]})
    return out


def m7c() -> dict:
    """The noise figure of a panel criterion (two evaluations) and a simulation with the mixed logit estimated."""
    def run(name: str, rid: str) -> dict:
        with open(os.path.join(M7C, name + ".json"), "r", encoding="utf-8") as f:
            w = next(w for w in json.load(f)["runs"] if w["id"] == rid)
        return plain({k: v for k, v in w.items() if k not in ("cnt", "raw")})       # the choices: an array of three dimensions

    noise = []
    for rid in ("default", "not_finite_1"):
        w = run("noise", rid)
        pg = w["result"]["models"][0]["panelIntegration"]
        noise.append(dict(pick(w, ("id", "spec", "values", "blocks", "options")), se=pg["se"], seInterval=pg["seInterval"],
                          **pick(pg["repetitions"], ("seeds", "Derror", "Aerror"))))
    w = run("simulate", "panel")
    out = {"parameters": w["out"]["parameters"]["columns"], "wtp": w["out"]["wtp"]["columns"], "seed": w["out"]["seed"],
           "evaluations": w["out"]["estimation"]["evaluations"]}
    return {"noise": noise, "mixed": dict(pick(w, ("spec", "values", "blocks", "evaluate", "options")), out=out)}


def m7d() -> dict:
    """An evaluation with a correlated prior, and three updates of a design (a search, old cards that are kept, a partial one)."""
    def run(name: str, rid: str) -> dict:
        with open(os.path.join(M7D, name + ".json"), "r", encoding="utf-8") as f:
            return next(w for w in json.load(f)["runs"] if w["id"] == rid)

    w = plain(run("priors", "scrambled"))
    cov = dict(pick(w, ("specText", "values", "blocks", "options")), Derror=w["result"]["Derror"], bayes=pick(w["result"]["bayes"], ("mean", "q05", "q95")),
               draws=[row[:4] for row in w["draws"]["B"]])
    ups = []
    for rid in ("dummy_map_1", "small_kept", "partial_correlated"):
        w = run("update", rid)
        f = w["files"][0] if isinstance(w["files"], list) else w["files"]
        out = plain(w["out"])
        ups.append(dict(pick(w, ("id", "specText", "old")), estimates=f["text"], options=dict(zip(w["options"][::2], w["options"][1::2])),
                        out=dict(pick(out, ("specText", "kept", "startUsed", "notes", "text")),
                                 new=pick(out["new"], ("values", "objective")) if out["new"] else None,
                                 oldDerror=out["old"]["Derror"])))
    return {"correlated": cov, "update": ups}


def criteria() -> dict:
    def load(name):
        with open(os.path.join(M7B, name + ".json"), "r", encoding="utf-8") as f:
            return json.load(f)

    specs = load("specs")
    spec = {(k, q["id"]): q for k in ("evaluate", "design", "check") for q in reversed(specs[k])}
    out: dict = {"evaluate": [], "design": [], "errors": []}
    for rec in load("evaluate")["runs"]:
        if rec["id"] in CRITERIA["evaluate"]:
            z = plain(rec["designs"][1])
            e = spec["evaluate", rec["id"]]
            models = []
            for m, q in zip(z["result"]["models"], z["models"]):
                models.append(dict(pick(q, ("SerrorFixed", "Sweakest", "costCoefficient", "CerrorFixed", "Serror", "Cerror", "SerrorStat", "CerrorStat",
                                            "criterionName")), wtp=pick(q["wtp"], ("Parameter", "Value", "SE", "Replications", "Weight")), Derror=m["Derror"]))
            out["evaluate"].append({"name": rec["id"], "about": e["about"], "options": e["options"], "spec": e["spec"], "values": z["values"],
                                    "blocks": z["result"]["blocks"], "objective": z["result"]["objective"], "models": models})
        if rec["id"] == CRITERIA["check"]:
            out["check"] = {"spec": spec["evaluate", rec["id"]]["spec"], "wtp": rec["check"]["models"][0]["wtp"]}
    for rec in load("design")["runs"]:
        if rec["id"] in CRITERIA["design"] and rec["options"]["Seed"] == 1:
            e = spec["design", rec["id"]]
            out["design"].append({"name": rec["id"], "options": rec["options"], "spec": e["spec"],
                                  "result": plain(pick(rec["result"], ("objective", "values")))})
    for rec in load("check")["runs"]:
        if rec["id"] in CRITERIA["errors"]:
            out["errors"].append(dict(name=rec["id"], spec=spec["check", rec["id"]]["spec"], **rec["check"]["error"]))
    rec = next(q for q in load("ngene") if q["id"] == CRITERIA["ngene"])
    out["ngene"] = {"script": rec["script"], "criteria": rec["runs"][0]["crit"], "hash": rec["runs"][0]["hash"]}
    return out


def together() -> dict:
    """The criteria with the noise figure of a panel model and with a correlated prior (tests/reference/int)."""
    out = {}
    for name, rid in (("noise", "s_simulated"), ("cov", "c")):
        with open(os.path.join(INT, name + ".json"), "r", encoding="utf-8") as f:
            w = next(w for w in json.load(f)["runs"] if w["id"] == rid)
        q = w["result"]["models"][0]
        pg = q["panelIntegration"] if isinstance(q["panelIntegration"], dict) else None
        out[name] = dict(plain(pick(w, ("spec", "values", "blocks", "options"))), criterion=q["criterion"], criterionName=w["models"][0]["criterionName"],
                         se=pg["se"] if pg else None, repetitions=plain(pg["repetitions"]["criterion"]) if pg else None)
    return out


def mxl() -> dict:
    """The mixed logit check of six designs, and a search in which the guard binds."""
    def load(name):
        with open(os.path.join(MXL, name + ".json"), "r", encoding="utf-8") as f:
            return json.load(f)

    fields = ("identified", "notIdentified", "reason", "Derror", "respondentsMeans", "weakestMean", "respondentsSpreads", "weakestSpread",
              "respondentsMnl", "ratioToMnl", "priorMeansOnly")
    out: dict = {"check": []}
    for w in load("check")["runs"]:
        if w["id"] in CHECKS:
            # a number is an array with one element in this file
            c = {k: (v[0] if isinstance(v, list) and len(v) == 1 and k != "notIdentified" else v) for k, v in plain(pick(w["check"], fields)).items()}
            c["Spread"] = plain(w["check"]["coefficients"]["table"]["columns"][3])
            out["check"].append(dict(plain(pick(w, ("id", "spec", "D", "blocks", "text"))), check=c))
    bound = [w for w in load("guard")["runs"] if w["id"].startswith("binds") and plain(w["guard"]["check"]["guard"]["changedDesign"]) == [True]]
    out["guard"] = pick(bound[0], ("id", "spec", "options"))
    return out


def build(S: dict) -> dict:
    S = plain(S)
    for key in ("evaluate", "check", "design"):
        bad = [q["name"] for q in S[key] if "dumpFailed" in q]
        if bad:
            raise ValueError("MATLAB did not write %s: %s" % (key, ", ".join(bad)))
    for key in ("small", "block", "full", "orthogonal", "ngd", "simulate"):
        if "dumpFailed" in S[key]:
            raise ValueError("MATLAB did not write %s: %s" % (key, S[key]["dumpFailed"]))
    P: dict = {"toolbox": S["toolbox"], "matlab": S["matlab"], "written": S["written"]}
    P["evaluate"] = [dict(pick(q, ("name", "options", "spec", "values", "blocks")), result=result(q["result"], True)) for q in S["evaluate"]]
    P["check"] = []
    for q in S["check"]:
        c = q["check"]
        P["check"].append({"name": q["name"], "spec": q["spec"], "check": {
            "specHash": c["specHash"], "rows": c["rows"], "blocks": c["blocks"], "feasibleShare": c["feasibleShare"],
            "columns": [pick(x, ("Column",)) for x in c["columns"]],
            "models": [{"coefficients": [pick(x, ("Coefficient",)) for x in m["coefficients"]], "reading": m["reading"]} for m in c["models"]],
            "advice": [pick(a, ("topic", "level")) for a in c["advice"]]}})
    P["design"] = [dict(pick(q, ("name", "case", "options", "spec")), result=result(q["result"], False)) for q in S["design"]]
    P["default"] = default_effort()
    P["criteria"] = criteria()
    P["together"] = together()
    P["mxl"] = mxl()
    P["small"] = S["small"]
    P["errors"] = S["errors"]
    P["errorSpecs"] = S["errorSpecs"]
    P["block"] = S["block"]
    P["full"] = S["full"]
    P["orthogonal"] = S["orthogonal"]
    P["ngene"] = S["ngene"]
    P["ngd"] = S["ngd"]
    P["simulate"] = {"respondents": S["simulate"]["respondents"], "replications": S["simulate"]["replications"],
                     "parameters": [pick(q, ("Parameter", "Truth", "PredictedSE", "Power")) for q in S["simulate"]["parameters"]],
                     "wtp": [pick(q, ("Parameter", "Truth")) for q in S["simulate"]["wtp"]]}
    P.update(m7c())
    P.update(m7d())
    return P


def text(P: dict) -> str:
    head = ('"""Numbers of the MATLAB toolbox for dcedesign.selftest.\n\n'
            "Written by python/tests/t1_pins.py from tests/reference/t1/selftest.json and tests/reference/m7b, m7c, m7d, int and mxl,\n"
            "which MATLAB wrote (dce_dev_reference, parts t1:selftest, m7b, m7c, m7d, int and mxl; toolbox %s, MATLAB %s). Do not edit: change the\n"
            'dump and run the script again.\n"""\n'
            'nan = float("nan")\ninf = float("inf")\n\nPINS = ' % (P["toolbox"], P["matlab"]))
    return head + pprint.pformat(P, width=150, compact=True, sort_dicts=False) + "\n"


def main(argv) -> int:
    with open(SOURCE, "r", encoding="utf-8") as f:
        S = json.load(f)
    new = text(build(S))
    if "--check" in argv:
        old = open(TARGET, "r", encoding="utf-8").read() if os.path.isfile(TARGET) else ""
        same = old.replace("\r\n", "\n") == new
        print("the module is %s" % ("current" if same else "not what this script writes"))
        return 0 if same else 1
    with open(TARGET, "w", encoding="utf-8", newline="\n") as f:
        f.write(new)
    print("%s written: %d bytes" % (TARGET, len(new.encode("utf-8"))))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
