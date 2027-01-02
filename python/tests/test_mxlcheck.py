"""The mixed logit check (result['mxlCheck'], options MxlCheck and MxlSpread) against MATLAB (tests/reference/mxl).

The check uses fixed points and no random numbers, so for the same design and blocks every number is MATLAB's:
the D-error within 1e-10, the respondents (whole numbers) exactly. Where a run makes its own blocks (the blocking
search has its own random numbers), the guard is given MATLAB's designs and blocks, so that it can be followed step
by step; the same runs are also made with the package's own blocks.
"""
import copy
import importlib
import json
import math
import re

import numpy as np
import pytest

import m7b_common as m7
import mxl_common as mx
import o1_reference as o1
import o2_reference as o2
import reference as ref
import test_m7b_criteria as crit_tests
import test_o1_export as export_tests
from advice_reference import masked
from dcedesign import DceError, design, evaluate, update
from dcedesign.compile import compile_spec
from dcedesign.export import export, have_openpyxl
from dcedesign.mxlcheck import _information, companion, mxlcheck, mxltext, people
from dcedesign.options import make_options
from dcedesign.regressors import X as _X, regrange
from dcedesign.report import report_text
from test_o2_cli import summaries
from test_s4_design import slow

pytestmark = pytest.mark.skipif(not mx.have("check"), reason="tests/reference/mxl is missing: run dce_dev_reference('Only', '^mxl') in MATLAB")
design_module = importlib.import_module("dcedesign.design")


@pytest.fixture(autouse=True)
def _slow_ok(request):
    if request.node.get_closest_marker("slow") and not slow(request):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")


def params(recs: list, quick) -> list:
    """The records as parameters; those for which ``quick`` is false are left out of the default run."""
    return [pytest.param(w, id=w["id"], marks=() if quick(w) else pytest.mark.slow) for w in recs]


def ident(rec) -> str:
    return rec["id"]


def pairs(options: list) -> dict:
    return dict(zip(options[::2], options[1::2]))


# ----------------------------------------------------------------------------- the companion model
MODELS = mx.runs("model", "models")
SPECS = {q["id"]: q["spec"] for q in MODELS if "spec" in q}


@pytest.mark.parametrize("w", MODELS, ids=lambda q: "%s-%g-%g" % (q["id"], *q["spread"]))
def test_companion(w):
    C = compile_spec(copy.deepcopy(SPECS[w["id"]]))
    Mm, rule, rng = companion(C, w["spread"])
    for f in ("type", "P", "Pr", "Pt", "Peff", "isBayes", "stat", "exMode", "crit"):
        assert getattr(Mm, f) == w[f], f
    for f in ("parNames", "parBase", "thNames", "thBase"):
        assert list(getattr(Mm, f)) == w[f], f
    for f in ("b0", "bdist", "rdist", "rsign", "s0", "sdist", "sa", "sb", "xs"):
        assert ref.close(getattr(Mm, f), ref.vec(w[f]), rtol=1e-15), f
    assert np.array_equal(Mm.ridx, ref.idx(w["ridx"])) and np.array_equal(Mm.eff, ref.vec(w["eff"]).astype(bool))
    assert Mm.lap is None and Mm.pcov is None and Mm.pcovNote == ""
    assert rule == w["rule"] and ref.close(rng, ref.vec(w["range"]), rtol=1e-15)
    lo, hi, _ = regrange(C, C.model[0], True)
    assert ref.close(lo, ref.vec(w["lo"]), rtol=1e-15) and ref.close(hi, ref.vec(w["hi"]), rtol=1e-15)


def test_companion_is_what_the_specification_gives():
    """dce_selftest, section 15: the same panel model written into the specification compiles to the same fields."""
    s = copy.deepcopy(SPECS["coded"])
    Mm, _, _ = companion(compile_spec(copy.deepcopy(s)), [0.5, 0.25])
    s["model"]["type"] = "rppanel"
    s["model"]["random"] = {"b_q": ["normal(0.25)", "normal(0.4)"], "b_e": ["normal(0.125)", "normal(0.3)"], "b_acc": "normal(0.25)",
                            "b_cost": "normal(0.015)", "b_ac": "normal(0.00625)"}
    Mp = compile_spec(s).model[0]
    for f in ("type", "Pr", "Pt", "Peff", "thNames", "thBase", "isBayes", "stat", "exMode", "crit"):
        assert getattr(Mm, f) == getattr(Mp, f), f
    for f in ("b0", "bdist", "rdist", "rsign", "s0", "sdist", "sb", "ridx", "eff", "xs"):
        assert ref.close(getattr(Mm, f), getattr(Mp, f), rtol=1e-15), f


def test_models_cover():
    rules = {r for q in MODELS for r in q["rule"]}
    assert rules == {"relative", "minimum", "constant", "known"}
    assert {"nuisance", "known"} == {q["exMode"] for q in MODELS} and len(SPECS) > 50


# ----------------------------------------------------------------------------- the check for a given design
CHECKS = mx.runs("check")


def compiled(w: dict):
    C = compile_spec(copy.deepcopy(w["spec"]))
    return C, ref.arr(w["D"]).astype(int) - 1, ref.vec(w["blocks"]).astype(int), make_options(C.spec, Verbose=0, **pairs(w["options"]))


#: in the default run: the small specifications and a few of the public ones
PUBLIC = [w["id"] for w in CHECKS if w["id"].endswith(("-random", "-search"))]


def quick_check(w: dict) -> bool:
    if w["id"] in PUBLIC:
        return PUBLIC.index(w["id"]) % 16 == 0
    return w["id"] not in ("one_level", "tasks_100", "tasks_101_blocks", "coded-no_blocks", "nuisance", "two")


@pytest.mark.parametrize("w", params(CHECKS, quick_check))
def test_check(w):
    C, D, y, o = compiled(w)
    got = mxlcheck(C, D, y if y.size else None, o)
    mx.same_check(got, mx.typed(w["check"]))
    assert mxltext(got) == w["text"]


WITH_MATRICES = [w for w in CHECKS if "I" in w]


@pytest.mark.parametrize("w", params(WITH_MATRICES, lambda w: w["id"] in ("coded", "design_unit", "labelled", "coded-unequal", "single")))
def test_information(w):
    """The matrices behind the check, with a repeated evaluation too: every element to 1e-11 of its row and column (the root
    of the diagonal elements), or to 1e-14 of the largest element where a parameter has no information but rounding."""
    C, D, y, o = compiled(w)
    Mm = companion(C, o.MxlSpread)[0]
    groups = [np.arange(len(D))] if C.panelUnit == "design" or not y.size else [np.flatnonzero(y == b) for b in np.unique(y)]
    B, level = len(groups), w["repeated"]
    mean = len(D) / B
    n = int(math.floor(min(8000, max(4000, 8000 * 200 / (mean * Mm.Pr))) + 0.5))
    I, Ip, _ = _information(Mm, _X(Mm, D), groups, max(2 * Mm.Pt, math.ceil(n / 2 ** level / B)), 20000 // B, 8 * 4 ** level)
    want, pooled = ref.arr(w["I"]), ref.arr(w["Ip"])
    d = np.sqrt(np.maximum(np.diag(pooled), 0))
    tol = 1e-11 * np.outer(d, d) + 1e-14 * d.max() ** 2
    assert np.all(np.abs(I - want) <= tol) and np.all(np.abs(Ip - pooled) <= tol)


def test_checks_cover():
    """Listed and simulated blocks, fewer simulated respondents, both reasons for 'not identified', repetitions, no check."""
    q = {w["id"]: (mx.typed(w["check"]), w["repeated"]) for w in CHECKS}
    c = [v for v, _ in q.values() if v is not None]
    ev = [v["evaluation"] for v in c]
    assert any(e["blocksListed"] and not e["respondents"] for e in ev) and any(e["respondents"] and not e["blocksListed"] for e in ev)
    assert any(e["blocksListed"] and e["respondents"] for e in ev)                     # blocks of unequal size
    assert any(0 < e["respondents"] < 7900 for e in ev)
    assert any(v["reason"] for v in c) and any(not v["identified"] and not v["reason"] and v["notIdentified"] for v in c)
    assert any(n > 0 and v["identified"] for v, n in q.values() if v) and any(n == 2 and not v["identified"] for v, n in q.values() if v)
    assert any(v["priorMeansOnly"] for v in c)
    for name in ("all_known", "coded-off", "tasks_101", "own_mixed_logit"):
        assert q[name][0] is None, name
    assert q["tasks_100"][0] is not None and q["tasks_101_blocks"][0] is not None


def test_no_random_numbers():
    """The check depends on the design and its blocks only, and leaves numpy's global random state alone."""
    w = next(w for w in CHECKS if w["id"] == "coded-one_block")
    C, D, y, _ = compiled(w)
    before = np.random.get_state()[1].copy()
    a = mxlcheck(C, D, y, make_options(None))
    b = mxlcheck(C, D, y, make_options(None, Seed=77, DrawType="halton"))
    assert np.array_equal(before, np.random.get_state()[1])
    mx.same_check(a, b, rtol=0)


def test_people():
    w = mx.load("check")["people"]
    assert [people(n) for n in ref.vec(w["n"])] == w["text"]


@pytest.mark.parametrize("w", mx.runs("check", "options"), ids=lambda q: "%s-%s" % (q["name"], json.dumps(q["value"])))
def test_options(w):
    if not w["identifier"]:
        got = getattr(make_options(None, **{w["name"]: w["value"]}), w["name"])
        assert got == w["result"]
        return
    with pytest.raises(DceError) as e:
        make_options(None, **{w["name"]: w["value"]})
    assert e.value.identifier == w["identifier"] and e.value.message == w["message"]


def test_options_in_python():
    assert make_options(None).MxlCheck == "report" and make_options(None).MxlSpread == [0.5, 0.25]
    assert make_options({"search": {"mxlspread": [0.3, 0.1], "mxlcheck": "OFF"}}).MxlCheck == "off"
    for bad in ({"MxlSpread": None}, {"MxlSpread": ["a", "b"]}, {"MxlSpread": [0.5, math.nan]}, {"MxlSpread": {"Rel": 1}}, {"MxlCheck": None}):
        with pytest.raises(DceError) as e:
            make_options(None, **bad)
        assert e.value.identifier == "dce:options:value"


# ----------------------------------------------------------------------------- the guard
GUARD = mx.runs("guard")
FOLLOWED = [w for w in GUARD if w["candidates"]]


def with_matlabs(monkeypatch, candidates: list) -> None:
    """The guard is given what MATLAB's guard was given.

    ``block_design`` gives every design of the search the blocks that MATLAB gave it. Where the search itself ended in
    other designs (two moves tie to the last digit, which zero priors make frequent), it returns MATLAB's designs: here
    the guard is compared, not the search.
    """
    original_blocks, original_search = design_module.block_design, design_module.multistart.multistart_search
    theirs = [{"D": ref.arr(q["D"]).astype(np.int64) - 1, "f": float(q["f"])} for q in candidates]
    table = {q["D"].tobytes(): (ref.arr(w["sorted"]).astype(np.int64) - 1, ref.vec(w["blocks"]).astype(np.int64)) for q, w in zip(theirs, candidates)}

    def block_design(C, D, o, y0=None):
        if y0 is not None:
            return original_blocks(C, D, o, y0)
        sorted_, y = table[np.ascontiguousarray(D, dtype=np.int64).tobytes()]
        return original_blocks(C, sorted_, o, y)

    def search(*args, **more):
        cand, *rest = original_search(*args, **more)
        same = len(cand) == len(theirs) and all(np.array_equal(a["D"], b["D"]) for a, b in zip(cand, theirs))
        return (cand if same else [dict(q) for q in theirs], *rest)

    monkeypatch.setattr(design_module, "block_design", block_design)
    monkeypatch.setattr(design_module.multistart, "multistart_search", search)


def same_run(r: dict, w: dict) -> None:
    """A whole result against MATLAB's (s4Result with the check)."""
    assert np.array_equal(r["levels"], ref.arr(w["levels"]).astype(int) - 1) and np.array_equal(r["blocks"], ref.vec(w["blocks"]).astype(int))
    assert ref.close(r["objective"], w["objective"])
    mx.same_check(r["mxlCheck"], mx.typed(w["check"]))
    assert mxltext(r["mxlCheck"]) == w["text"]
    assert r["notes"] == w["notes"]
    assert list(r) == w["fieldNames"]
    c, v = r["search"]["candidates"], w["search"]["candidates"]
    assert np.array_equal(c["Chosen"], ref.vec(v["Chosen"]).astype(bool)) and list(c["Method"]) == v["Method"]
    assert ref.close(c["Score"], ref.vec(v["Score"])) and ref.close(c["Criterion"], ref.arr(v["Criterion"]))
    assert ref.close(c["SearchObjective"], ref.vec(v["SearchObjective"]))
    assert ref.close(r["search"]["evaluatedScore"], w["search"]["evaluatedScore"])
    mine, theirs = masked(r["advice"]), masked(w["advice"])
    assert len(mine) == len(theirs)
    for a, b in zip(mine, theirs):
        assert a == b or ("weakest" in a[2] and a[2].split(":")[0] == b[2].split(":")[0] and "Mixed logit check" not in a[2]), (a, b)


@pytest.mark.parametrize("w", params(FOLLOWED, lambda w: w["id"] in ("binds_12", "kept", "too_few")))
def test_guard_with_matlabs_blocks(w, monkeypatch):
    """The whole run, without the guard and with it: the designs looked at, the one returned, the record, the lines, the advice."""
    with_matlabs(monkeypatch, w["candidates"])
    same_run(design(copy.deepcopy(w["spec"]), Verbose=0, **w["options"]), w["report"])
    same_run(design(copy.deepcopy(w["spec"]), Verbose=0, MxlCheck="guard", **w["options"]), w["guard"])


OWN: dict = {}              # whether the search returned MATLAB's design, by run


@pytest.mark.parametrize("w", params(GUARD, lambda w: w["id"] in ("binds_12", "kept", "too_few")))
def test_guard_with_own_blocks(w):
    """With blocks of its own: a design that passes where MATLAB's passes, and MATLAB's tasks where the search returns MATLAB's design
    and the guard keeps it in both (with zero priors two moves often tie, and the search can end in another design that is as good)."""
    r = design(copy.deepcopy(w["spec"]), Verbose=0, MxlCheck="guard", **w["options"])
    plain = design(copy.deepcopy(w["spec"]), Verbose=0, **w["options"])
    m = mx.typed(w["guard"]["check"])
    g, h = r["mxlCheck"]["guard"], m["guard"]
    assert r["mxlCheck"]["identified"] == m["identified"] == g["passed"] and r["mxlCheck"]["reason"] == m["reason"]
    assert r["checks"]["constraintsOK"] and r["checks"]["frequenciesOK"] and np.size(r["checks"]["duplicateTasks"]) == 0
    assert g["changedDesign"] == (g["passed"] and not plain["mxlCheck"]["identified"]) and g["designsChecked"] >= 1
    assert abs(r["search"]["evaluatedScore"] / plain["search"]["evaluatedScore"] - 1 - g["loss"]) < 1e-9 and g["loss"] > -1e-9
    assert np.count_nonzero(r["search"]["candidates"]["Chosen"]) == 1
    best = sorted(map(tuple, ref.arr(w["report"]["levels"]).astype(int) - 1))
    same_search = sorted(map(tuple, plain["levels"])) == best
    assert same_search or (not np.any(compile_spec(copy.deepcopy(w["spec"])).model[0].b0) and plain["objective"] <= 1.05 * w["report"]["objective"])
    OWN[w["id"]] = same_search
    if not g["changedDesign"]:
        assert np.array_equal(r["levels"], plain["levels"])                   # the best design, as without the guard
    if same_search and not g["changedDesign"] and not h["changedDesign"]:
        assert sorted(map(tuple, r["levels"])) == sorted(map(tuple, ref.arr(w["guard"]["levels"]).astype(int) - 1))
    again = evaluate(copy.deepcopy(w["spec"]), r, Verbose=0, **w["options"])
    assert again["mxlCheck"]["identified"] == r["mxlCheck"]["identified"]


def test_guard_with_one_candidate():
    """Candidates = 1: every other design comes from the reserve."""
    w = next(w for w in GUARD if w["id"] == "binds_12")
    r = design(copy.deepcopy(w["spec"]), Verbose=0, MxlCheck="guard", Candidates=1, **w["options"])
    g, c = r["mxlCheck"]["guard"], r["search"]["candidates"]
    assert g["passed"] and len(c["Method"]) == len(c["Score"]) == len(c["SearchObjective"]) == len(c["Criterion"]) == g["designsChecked"]


def test_guard_covers():
    """It binds, with a design among the candidates and with one that was held in reserve; it does not bind; nothing passes, for both reasons."""
    q = {w["id"]: mx.typed(w["guard"]["check"]) for w in GUARD}
    assert sum(c["guard"]["changedDesign"] for c in q.values()) >= 3
    # the candidates that the record lists: more than the evaluated ones where a design of the reserve was looked at
    more = [ref.vec(w["guard"]["search"]["candidates"]["Score"]).size > w["options"].get("Candidates", 3) for w in GUARD]
    assert {n for n, c in zip(more, q.values()) if c["guard"]["changedDesign"]} == {True, False}
    assert any(c["guard"]["passed"] and not c["guard"]["changedDesign"] for c in q.values())
    assert not q["nothing_passes"]["guard"]["passed"] and q["nothing_passes"]["guard"]["designsChecked"] > 1
    assert not q["too_few"]["guard"]["passed"] and q["too_few"]["guard"]["designsChecked"] == 1


@pytest.mark.parametrize("w", params(mx.runs("guard", "updates"), lambda w: w["id"].startswith("binds_12")))
def test_update(w, monkeypatch):
    """Old cards that do not identify the mixed logit are not kept in place of a new design that does (with the guard only)."""
    with_matlabs(monkeypatch, w["candidates"])
    V = ref.arr(w["values"])
    names = [c.replace(".", "_") for c in compile_spec(copy.deepcopy(w["spec"])).colName]
    old = {"Task": np.arange(1, len(V) + 1), "Block": ref.vec(w["blocks"]), **{nm: V[:, k] for k, nm in enumerate(names)}}
    u = update(copy.deepcopy(w["spec"]), copy.deepcopy(w["estimates"]), old, Priors="fixed", Verbose=0, **w["options"])
    out = w["out"]
    assert u["kept"] == out["kept"] and u["startUsed"] == out["startUsed"] and u["notes"] == out["notes"] and u["text"] == out["text"]
    for side in ("old", "new"):
        mx.same_check(u[side]["mxlCheck"], mx.typed(w[side + "Check"]))
        assert np.array_equal(u[side]["levels"], ref.arr(out[side]["levels"]).astype(int) - 1)


def test_updates_cover():
    notes = ["\n".join(w["out"]["notes"]) for w in mx.runs("guard", "updates")]
    assert any("(MxlCheck = 'guard'), and the new design does" in t for t in notes) and any("the old design is kept" in t for t in notes)


def test_nothing_else_changes():
    """Every other field of a result is the same with and without the check; 'off' leaves the field empty."""
    for spec, more in ((SPECS["coded"], {}), (SPECS["bayes"], {"BayesDraws": 16, "EvalBayesDraws": 64})):
        o = {"Verbose": 0, "Kicks": 4, "Restarts": 2, "BlockRestarts": 3, **more}
        a, b = design(copy.deepcopy(spec), **o), design(copy.deepcopy(spec), MxlCheck="off", **o)
        assert b["mxlCheck"] is None and a["mxlCheck"] is not None and list(a) == list(b)
        assert "Mixed logit check" not in report_text(b) and not any("Mixed logit check" in q["text"] for q in b["advice"])
        for r in (a, b):
            for k in ("mxlCheck", "created", "advice"):
                r.pop(k)
            for k in ("seconds", "options", "schedule"):
                r["search"].pop(k)
        assert json.dumps(a, default=lambda x: x.tolist()) == json.dumps(b, default=lambda x: x.tolist())        # every digit


# ----------------------------------------------------------------------------- the command line
CLI = mx.runs("cli")


@pytest.fixture
def matlab_stream(monkeypatch):
    sim = importlib.import_module("dcedesign.simulate")
    monkeypatch.setattr(sim, "_Stream", sim._MatlabStream)


@pytest.mark.parametrize("rec", [r for r in CLI if not r["error"]], ids=ident)
def test_cli(rec, tmp_path, matlab_stream):
    """DCE_RESULT, what is printed, and every file, with the numbers of the check."""
    done = o2.replay(rec, tmp_path)
    assert done.code == 0, done.err
    m, p = summaries(rec, done)
    assert list(p) == list(m)
    diff = o2.compare(m, p, shape=("seconds",), text=o2.mask_text)
    assert not diff, str(diff)
    saved = [x for x in o2.matlab_text(rec, rec["printed"]).split("\n") if not x.startswith("Result struct saved to: ")]
    mine = [x for x in o2.python_text(done, done.out).split("\n") if not x.startswith("Note: No .mat file")]
    assert [o2.mask_text(x) for x in mine if not x.startswith(o2.PREFIX)] == [o2.mask_text(x) for x in saved if not x.startswith(o2.PREFIX)]
    want = o2.matlab_texts(rec)
    for name, text in done.texts.items():
        a, b = o2.matlab_text(rec, want[name]), o2.python_text(done, text)
        if name.endswith(".json"):
            diff = o2.compare(json.loads(a), json.loads(b), shape=["created", r"search\.seconds", r"search\.schedule\.seconds", r"mxlCheck\.seconds"],
                              text=o2.mask_text)
            assert not diff, str(diff)
        else:
            assert o2.mask_text(a) == o2.mask_text(b), name


@pytest.mark.parametrize("rec", [r for r in CLI if r["error"]], ids=ident)
def test_cli_failure(rec, tmp_path):
    done = o2.replay(rec, tmp_path)
    m, p = summaries(rec, done)
    assert done.code == 1 and p == m and done.files == []


# ----------------------------------------------------------------------------- the report, the advice and the files
FILES = mx.runs("files")


@pytest.mark.parametrize("w", [w for w in FILES if not w["id"].startswith("guard_")], ids=ident)
def test_evaluation(w):
    r = evaluate(copy.deepcopy(w["spec"]), ref.arr(w["values"]), Verbose=0, Blocks=ref.vec(w["blocks"]), **pairs(w["options"]))
    mx.same_check(r["mxlCheck"], mx.typed(w["check"]))
    r["created"] = w["created"]
    crit_tests.same_advice(r["advice"], w["result"]["advice"])
    assert [a for a in masked(r["advice"]) if "Mixed logit check" in a[2]] == [a for a in masked(w["result"]["advice"]) if "Mixed logit check" in a[2]]
    crit_tests.same_evaluation(r, w)


@pytest.mark.parametrize("w", FILES, ids=ident)
def test_files(w, tmp_path):
    """MATLAB's own result: the report and the .json file to the last byte, and the sheets of the workbook."""
    crit_tests.same_files(w, tmp_path)
    if not have_openpyxl():
        pytest.skip("the workbook needs openpyxl")
    r = m7.add_criteria(o1.from_matlab(w["result"], ref.arr(w["values"]), w["created"], o1.typed(w["blocking"]), o1.typed(w["search"])), w["exported"]["json"])
    r["mxlCheck"] = mx.typed(w["check"])
    got = export_tests.read_sheets(export(r, tmp_path / "book", Formats=["xlsx"], Verbose=False)["xlsx"])
    assert [n for n, _ in got] == [s["name"] for s in w["exported"]["sheets"]]
    assert ("MixedLogitCheck" in dict(got)) == (r["mxlCheck"] is not None)
    for (name, cells), s in zip(got, w["exported"]["sheets"]):
        assert export_tests.same_cells(cells, s["cells"], rtol=1e-15) == "", name


def test_files_cover():
    text = "\n".join(w["report"] for w in FILES)
    for s in ("(the Bayesian priors are not integrated)", "(minimum)", "  Identified, D-error ", "NOT IDENTIFIED by any design of this size: it has ",
              "NOT IDENTIFIED by this design: no usable information on ", "Guard: the best design identifies this model, so it was kept",
              "Guard: the best design did not identify this model", "Guard: none of the ", " million on every spread"):
        assert s in text, s
    adv = [(a["level"], a["text"]) for w in FILES for a in w["result"]["advice"] if a["text"].startswith("Mixed logit check")]
    for level, s in (("suggestion", "this design does not identify"), ("suggestion", "no design of this size"), ("suggestion", "is identified, but a t-ratio"),
                     ("warning", "found no final design of a start that identifies"), ("warning", "no design of this size")):
        assert any(q == level and re.search(s, t) for q, t in adv), (level, s)
