"""dcedesign.advice against private/dd_advice.m and dce_advise.m: every remark, word for word (work package M6-A1).

Reference texts:

* ``check.advice`` and ``designs[].result.advice`` of the 65 case files;
* tests/reference/a1/advice.json (written by adviceReference in dce_dev_reference.m from
  tests/reference/a1/specs.json): further specifications, the results of dce_design with their
  search and blocking, panel models evaluated with importance sampling, and results with fields set
  by hand, for the remarks that the case files do not reach.

The texts are compared whole. The one figure that MATLAB measures (designs evaluated per second) is
read back from MATLAB's text and given to Python (advice_reference.matlab_rates), so that the
predicted times are compared as well; tests/test_check.py compares with Python's own rate and masks
these figures. Remarks that need a result Python cannot compute yet (mixed logit, a finished
search) are made from MATLAB's result, converted to the layout of a Python result.
"""
import math
import os
import re

import numpy as np
import pytest

import advice_reference as ar
import reference as ref
import dcedesign
import dcedesign.advice as advice_module
from dcedesign.advice import advice
from dcedesign.compile import compile_spec
from dcedesign.errors import DceError
from dcedesign.evaluate import _evaluate

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")
needs_a1 = pytest.mark.skipif(not ar.have_a1(), reason="tests/reference/a1/advice.json is missing: run "
                              "dce_dev_reference('Only', '^a1_') in MATLAB")

CHECKS = [c for c in ref.case_ids() if "error" not in ref.case(c)["check"]]
DESIGNS = [(c, i) for c in ref.case_ids() for i, d in enumerate(ref.case(c).get("designs", [])) if "result" in d]
A1 = ar.a1() if ar.have_a1() else {"specs": [], "searched": [], "evaluations": [], "patches": []}
SPECS = {q["id"]: q for q in A1["specs"]}
SPEC_DESIGNS = [(q["id"], k) for q in A1["specs"] for k in range(len(q.get("designs", [])))]
SEARCHED = {q["caseId"]: q for q in A1["searched"]}
EVALUATIONS = {q["id"]: q for q in A1["evaluations"]}
PATCHES = {q["id"]: q for q in A1["patches"]}

_WEAKEST = (re.compile(r"^(Model .+?: )(.+?)( is the weakest parameter\. .*)$", re.S),
            re.compile(r"^(.*\(weakest: )(.+?)(\)\. This holds only if the priors are right\.)$", re.S))


def at_matlab_rate(monkeypatch, want, C, make):
    """What ``make()`` returns when Python is given the rate of evaluations that MATLAB measured for ``want``."""
    got = None
    for rate in ar.matlab_rates(want, C):
        monkeypatch.setattr(advice_module, "_evaluation_rate", ar.fixed_rate(rate))
        got = make()
        if ar.plain(got if isinstance(got, list) else got["advice"]) == ar.plain(want):
            break
    return got


def same_advice(got, want, models=None):
    """Equal topics, levels and texts. With ``models`` (of MATLAB's result): where two parameters need
    the same sample to 1e-12, rounding decides which one is named the weakest (PLAN.md, section 8)."""
    got, want = ar.plain(got), ar.plain(want)
    if len(got) != len(want):
        return False
    for a, b in zip(got, want):
        if a == b:
            continue
        tie = False
        for rx in _WEAKEST:
            ma, mb = rx.match(a[2]), rx.match(b[2])
            if models and a[:2] == b[:2] and ma and mb and (ma.group(1), ma.group(3)) == (mb.group(1), mb.group(3)):
                for q in models:
                    if b[2].startswith("Model %s: " % q["name"]):
                        se = dict(zip(q["parameters"], ref.vec(q["Sestimate"])))
                        tie = abs(se[ma.group(2)] - se[mb.group(2)]) <= 1e-12 * abs(se[mb.group(2)])
        if not tie:
            return False
    return True


def explain(got, want):
    got, want = ar.plain(got), ar.plain(want)
    lines = ["%d remarks, MATLAB %d" % (len(got), len(want))]
    for i in range(max(len(got), len(want))):
        a = got[i] if i < len(got) else None
        b = want[i] if i < len(want) else None
        if a != b:
            lines += ["  python: %s" % (a,), "  matlab: %s" % (b,)]
    return "\n".join(lines)


def no_identify(monkeypatch, msgs=()):
    """The identification check is another work package (M6-A2): its messages are those MATLAB gave."""
    monkeypatch.setattr("dcedesign.identify.identify", ar.identified_as(list(msgs)))


# ============================================================================ the case files
@pytest.mark.parametrize("cid", CHECKS)
def test_check_advice(cid, monkeypatch):
    c = ref.case(cid)
    want = c["check"]["advice"]
    no_identify(monkeypatch, c["identify"].get("msg", []))
    if not want:                            # full factorial and orthogonal designs: no advice on the specification
        assert dcedesign.check(c["spec"])["advice"] == []
        return
    C = compile_spec(c["spec"])
    got = at_matlab_rate(monkeypatch, want, C, lambda: dcedesign.check(c["spec"])["advice"])
    assert ar.plain(got) == ar.plain(want), explain(got, want)
    assert advice(C) == got                 # check adds nothing to dd_advice
    assert all(list(a) == ["topic", "level", "text"] for a in got)


@pytest.mark.parametrize("cid, i", DESIGNS, ids=["%s-%s" % (c, ref.case(c)["designs"][i]["tag"]) for c, i in DESIGNS])
def test_result_advice(cid, i, monkeypatch):
    """The advice of ``evaluate`` (multinomial logit), or of MATLAB's result of a mixed logit design."""
    c = ref.case(cid)
    d = c["designs"][i]
    w = d["result"]
    y = ref.vec(d["blocks"])
    no_identify(monkeypatch, c["identify"].get("msg", []))
    C = compile_spec(w["spec"], True, ar.block_sizes(w, y.size > 0))
    if all(Mm.type == "mnl" for Mm in C.model):
        opts = dict(c.get("evaluate") or {})
        opts["Verbose"] = 0
        if y.size:
            opts["Blocks"] = y
        dr = ar.imported_draws(c, d, C)
        got = at_matlab_rate(monkeypatch, w["advice"], C, lambda: _evaluate(c["spec"], ref.arr(d["values"]), opts, dr)["advice"])
    else:
        got = at_matlab_rate(monkeypatch, w["advice"], C, lambda: advice(C, ar.result_from_matlab(w, C)))
    assert same_advice(got, w["advice"], w["models"]), explain(got, w["advice"])


def test_result_fields_from_matlab_or_python(monkeypatch):
    """The same advice from a result of ``evaluate`` and from the fields of MATLAB's result (the route of the mixed logit tests)."""
    for cid in ("base3", "water_main_fixed", "two_models", "constants_false"):
        c = ref.case(cid)
        for d in c["designs"]:
            w = d["result"]
            y = ref.vec(d["blocks"])
            C = compile_spec(w["spec"], True, ar.block_sizes(w, y.size > 0))
            got = at_matlab_rate(monkeypatch, w["advice"], C, lambda: advice(C, ar.result_from_matlab(w, C)))
            assert ar.plain(got) == ar.plain(w["advice"]), explain(got, w["advice"])
            opts = {"Verbose": 0, **({"Blocks": y} if y.size else {})}
            assert _evaluate(c["spec"], ref.arr(d["values"]), opts, None)["advice"] == got


# ============================================================================ the reference of this package
@needs_a1
def test_a1_reference_is_complete():
    for part in ("specs", "searched", "evaluations", "patches"):
        bad = [q.get("id", q.get("caseId")) for q in A1[part] if "error" in q]
        assert not bad, "MATLAB failed on %s: %s" % (part, bad)
    made = {f[:-5] for f in os.listdir(os.path.join(ref.REF, "designs"))}
    with_design = {c for c in made if any(d["tag"] == "search" and "result" in d for d in ref.case(c).get("designs", []))}
    assert with_design == set(SEARCHED), ("tests/reference/a1/advice.json does not hold the reference designs of today: "
                                          "run dce_dev_reference('Only', '^a1_') in MATLAB")


@needs_a1
def test_number_formats():
    """MATLAB's sprintf for the formats of the texts, with halves, NaN, Inf and a fraction under %d."""
    pr = A1["probes"]
    for name, digits in (("f0", 0), ("f1", 1)):
        assert [advice_module._f(v, digits) for v in ref.vec(pr["f"])] == pr[name]
    for name, digits in (("g2", 2), ("g4", 4), ("g5", 5), ("g6", 6)):
        assert [advice_module._g(v, digits) for v in ref.vec(pr["g"])] == pr[name]
    assert [advice_module._d(v) for v in ref.vec(pr["d"])] == pr["dText"]


@needs_a1
@pytest.mark.parametrize("sid", list(SPECS))
def test_spec_advice(sid, monkeypatch):
    rec = SPECS[sid]
    want = rec["check"]
    no_identify(monkeypatch, rec["identify"]["msg"])
    C = compile_spec(rec["spec"])
    got = at_matlab_rate(monkeypatch, want, C, lambda: dcedesign.check(rec["spec"])["advice"])
    assert ar.plain(got) == ar.plain(want), explain(got, want)
    for msg in rec["identify"]["msg"]:      # the messages of the identification check are warnings on the parameters
        assert {"topic": "parameters", "level": "warning", "text": msg} in got


@needs_a1
@pytest.mark.parametrize("sid, k", SPEC_DESIGNS, ids=["%s-%d" % q for q in SPEC_DESIGNS])
def test_spec_design_advice(sid, k, monkeypatch):
    rec = SPECS[sid]
    dz = rec["designs"][k]
    w = dz["result"]
    y = ref.vec(dz["blocks"])
    no_identify(monkeypatch, rec["identify"]["msg"])
    C = compile_spec(w["spec"], True, ar.block_sizes(w, y.size > 0))
    opts = {"Verbose": 0, **({"Blocks": y} if y.size else {})}
    r = at_matlab_rate(monkeypatch, w["advice"], C, lambda: _evaluate(rec["spec"], ref.arr(dz["values"]), opts, None))
    assert ref.close(r["objective"], w["objective"])
    assert same_advice(r["advice"], w["advice"], w["models"]), explain(r["advice"], w["advice"])
    assert same_advice(advice(C, ar.result_from_matlab(w, C)), w["advice"]), "from the fields of MATLAB's result"


@needs_a1
@pytest.mark.parametrize("cid", list(SEARCHED))
def test_searched_design_advice(cid, monkeypatch):
    """The advice for a result of dce_design: MATLAB's evaluation of its design with its ``search`` and ``blocking``."""
    rec = SEARCHED[cid]
    c = ref.case(cid)
    d = next(q for q in c["designs"] if q["tag"] == "search")
    assert np.array_equal(ref.arr(d["values"]), ref.arr(rec["values"])) and np.array_equal(ref.vec(d["blocks"]), ref.vec(rec["blocks"]))
    w = d["result"]
    no_identify(monkeypatch, c["identify"].get("msg", []))
    C = compile_spec(w["spec"], True, ar.block_sizes(w, ref.vec(d["blocks"]).size > 0))
    result = ar.result_from_matlab(w, C)
    result["search"], result["blocking"] = ar.searched(cid)
    got = at_matlab_rate(monkeypatch, rec["advice"], C, lambda: advice(C, result))
    assert ar.plain(got) == ar.plain(rec["advice"]), explain(got, rec["advice"])
    # what the search adds comes after everything else, and nothing else changes
    n = len(w["advice"])
    assert ar.masked(got[:n]) == ar.masked(w["advice"])
    assert all(a["topic"] in ("search", "blocks") for a in got[n:])


@needs_a1
@pytest.mark.parametrize("eid", list(EVALUATIONS))
def test_evaluation_advice(eid, monkeypatch):
    """Panel models evaluated with importance sampling (and with other blocks): the advice for MATLAB's result."""
    rec = EVALUATIONS[eid]
    w = rec["result"]
    c = ref.case(rec["caseId"])
    no_identify(monkeypatch, c["identify"].get("msg", []))
    C = compile_spec(w["spec"], True, ar.block_sizes(w, ref.vec(rec["blocks"]).size > 0))
    got = at_matlab_rate(monkeypatch, w["advice"], C, lambda: advice(C, ar.result_from_matlab(w, C)))
    assert ar.plain(got) == ar.plain(w["advice"]), explain(got, w["advice"])


@needs_a1
@pytest.mark.parametrize("pid", list(PATCHES))
def test_patched_result_advice(pid, monkeypatch):
    """Results with fields set by hand, in MATLAB and here, for the remarks that no evaluation of the reference reaches."""
    rec = PATCHES[pid]
    c = ref.case(rec["caseId"])
    d = next(q for q in c["designs"] if q["tag"] == rec["tag"])
    assert np.array_equal(ref.arr(d["values"]), ref.arr(rec["values"])) and np.array_equal(ref.vec(d["blocks"]), ref.vec(rec["blocks"]))
    w = d["result"]
    no_identify(monkeypatch, c["identify"].get("msg", []))
    C = compile_spec(w["spec"], True, ar.block_sizes(w, ref.vec(d["blocks"]).size > 0))
    result = ar.result_from_matlab(w, C)
    if rec["search"]:
        result["search"], result["blocking"] = ar.searched(rec["caseId"])
    for st in rec["set"]:
        ar.apply_set(result, st)
    got = at_matlab_rate(monkeypatch, rec["advice"], C, lambda: advice(C, result))
    assert ar.plain(got) == ar.plain(rec["advice"]), explain(got, rec["advice"])


# Every remark that dd_advice can make, and the variants of its wording: (topic, level, part of the text).
REMARKS = [
    ("size", "warning", r"of them feasible and distinct: fewer than the \d+ rows of the design\."),
    ("size", "suggestion", r"That is few enough to evaluate every one \(about \d+ s\)"),
    ("size", "suggestion", r"That is few enough to evaluate every one \(about \d+ min\)"),
    ("size", "suggestion", r"That is few enough to evaluate every one \(about [\d.]+ h\)"),
    ("size", "info", r"Method 'exhaustive' counts both mirror images of a task and would have to list about [\d.]+ (million|billion) sets"),
    ("size", "info", r"would have to list about 10\^\d+ sets of tasks, more than its limit \(option ExhaustiveMax, 10\^12\)"),
    ("size", "info",
     r"^\d+ possible choice tasks, \d+ of them feasible \(\d+%\); about "
     r"10\^\d+ possible designs\. Evaluating every design at about"),
    ("size", "info", r"^\d+ thousand possible choice tasks, \d+ thousand of them feasible"),
    ("size", "info", r"^[\d.]+ million possible choice tasks, [\d.]+ million of them feasible"),
    ("size", "info", r"^[\d.]+ billion possible choice tasks, [\d.]+ billion of them feasible"),
    ("size", "info", r"^10\^\d+ possible choice tasks, 10\^\d+ of them feasible"),
    ("size", "info", r"would take about \d+ s, so the search"),
    ("size", "info", r"would take about \d+ min, so the search"),
    ("size", "info", r"would take about \d+ hours, so the search"),
    ("size", "info", r"would take about \d+ days, so the search"),
    ("size", "info", r"would take about \d+ years, so the search"),
    ("size", "info", r"would take about 10\^\d+ years, so the search"),
    ("rows", "suggestion", r"independent choice observations for \d+ parameters \(ratio [\d.]+\)"),
    ("rows", "suggestion", r"rows cannot balance attributes with \d+ levels exactly .* \(nearest: \d+\)\."),
    ("rows", "suggestion", r"rows cannot balance attributes with \d+ and \d+ levels exactly .* \(nearest: \d+ or \d+\)\."),
    ("rows", "warning", r"appears fewer than twice in \d+ rows"),
    ("blocks", "suggestion", r"rows do not divide into \d+ equal blocks; respondents will answer \d+ or \d+ tasks\."),
    ("blocks", "warning",
     r"has more levels than that \(\d+\): no block can show all "
     r"of them in one alternative\. Fewer blocks \(\d+ or \d+\)"),
    ("blocks", "warning", r"has more levels than that \(\d+, \d+\): .* Fewer blocks \(\d+ or \d+ or \d+\)"),
    ("blocks", "warning", r"Fewer blocks \(none with this number of rows\) would allow it\."),
    ("blocks", "suggestion", r"equally often \(\d+ levels\)\. With \d+ block\(s\) every block could be perfectly balanced\."),
    ("blocks", "suggestion", r"With \d+ or \d+ or \d+ block\(s\) every block could be perfectly balanced\."),
    ("blocks", "suggestion",
     r"equally often \(\d+ and \d+ levels\)\. No number of blocks of this design allows perfect balance within blocks"),
    ("blocks", "suggestion",
     r"Each respondent answers \d+ choice tasks; more blocks "
     r"would shorten the task \(\d+ blocks: [\d.]+ tasks each\)\."),
    ("blocks", "suggestion", r"Each respondent answers only [\d.]+ choice tasks\."),
    ("priors", "warning", r"all priors are zero"),
    ("priors", "info", r"the Bayesian priors put more than 10% probability on the opposite sign for \S+ \(\d+%\), \S+ \(\d+%\)\."),
    ("priors", "warning",
     r"the prior of \S+ \(prior \S+ x range \S+ to \S+ = [\d.]+\)(, \S+ "
     r"\(prior \S+ x range \S+ to \S+ = [\d.]+\))* moves utility by more than 6"),
    ("priors", "suggestion", r"no prior moves utility by more than \S+ over the whole range of its attribute"),
    ("priors", "warning",
     r"the prior of \S+ \(\S+\)(, \S+ \(\S+\))* is positive, so "
     r"a higher cost would make an alternative more attractive"),
    ("parameters", "warning", r"is not identified by any design: "),
    ("parameters", "info", r"^The constants \(.+\) are estimated but do not count in the criterion"),
    ("constraints", "info", r"^The constraints exclude \d+% of all possible choice tasks\."),
    ("constraints", "warning", r"^Only about \d+ distinct feasible choice tasks exist for a design of \d+ rows"),
    ("parameters", "warning", r"is not identified by this design at the prior means\.$"),
    ("parameters", "warning", r"is not identified for [\d.]+% of the prior draws\.$"),
    ("parameters", "warning",
     r"the panel information was simulated with the same draws for all "
     r"choice sequences \(PanelIntegration = 'prior'\)\. With \d+ tasks"),
    ("parameters", "suggestion",
     r"the simulated panel information is noisy for this design \(simulation noise \d+% of the information\)\."),
    ("parameters", "suggestion", r"\(simulation noise 0% of the information; the noise-corrected estimate was not positive definite\)"),
    ("parameters", "info",
     r"is the weakest parameter\. A t-ratio of 1\.96 needs about \d+ replications of the "
     r"design \(\d+ respondents answering [\d.]+ tasks each\), against a median of \d+ for"),
    ("parameters", "info",
     r"is the weakest parameter\. A t-ratio of 1\.96 needs about "
     r"\d+ replications of the design \(\d+ respondents\), against"),
    ("parameters", "info", r"is the weakest parameter\. .* \(\d+ respondents answering all \d+ rows\), against"),
    ("parameters", "info",
     r"a t-ratio of 1\.96 for every parameter with a non-zero prior needs "
     r"about \d+ replications of the design, i\.e\. \d+ respondents \(weakest: "),
    ("parameters", "info", r"i\.e\. \d+ respondents answering [\d.]+ tasks each \(weakest: "),
    # Since MATLAB 0.6.0: a share that is not zero is never printed as 0% (dd_pct). The warning of 0.5.0 on the
    # delta-method noise figure is gone; the noise is measured from repetitions of the evaluation (a repetition that
    # is not finite: test_m7c_noise.py). Two more warnings of 0.6.0 are compared elsewhere: fewer observations than
    # coefficients (test_a2.py) and priors that make a choice certain (test_r1.py).
    ("parameters", "warning",
     r": the reported panel D-error is simulated, and one evaluation of it has a relative standard deviation of [\d.]+% "
     r"\(the spread of 3 evaluations of this design"),
    ("size", "info", r"possible choice tasks, \d+ of them feasible \((?:\d+\.\d+|under [\d.]+|over [\d.]+)%\)"),
    ("constraints", "suggestion",
     r"^In \d+ of the \d+ tasks a designed alternative and \S+ are "
     r"identical .* spec\.dominance = \{'\w+', '\w+', '\w+'\} excludes them"),
    ("constraints", "suggestion",
     r"a designed alternative and \S+ or \S+ are identical .* "
     r"The constant of \S+, \S+ is not part of the comparison\.$"),
    ("priors", "suggestion", r"^In \d+% of the tasks one alternative is chosen with probability above 0\.9 at the prior means\."),
    ("priors", "warning", r"is predicted to be chosen in \d+% of all tasks\."),
    ("efficiency", "info",
     r"no design of \d+ feasible tasks can have a D-error below \S+, "
     r"even without .* This design has \S+, i\.e\. at least [\d.]+% of"),
    ("search", "info", r"^Search method: exchanges within columns \("),
    ("search", "info", r"^Search method: row exchange \("),
    ("search", "info", r"^Search method: row exchange and exchanges within columns \("),
    ("search", "info", r"^Search method: all designs evaluated \("),
    ("search", "suggestion",
     r"^Of the \d+ best starts, which were developed further, only "
     r"one came within 1% of the best objective \(range \S+ to \S+\)\."),
    ("search", "suggestion", r"^Of the \d+ starts only one came within 1%"),
    ("search", "info",
     r"^\d+ of the \d+ best starts, which were developed further, "
     r"ended within 1% of the best objective \(range \S+ to \S+\),"),
    ("search", "info", r"^\d+ of the \d+ starts ended within 1%"),
    ("search", "warning", r"^The time limit stopped the search; the design is the best found until then\.$"),
    ("blocks", "warning", r"^\d+ attribute level\(s\) never appear in some block"),
]


@needs_a1
def test_reference_reaches_every_remark():
    """The reference as a whole holds every remark of dd_advice.m in every wording (so that the tests above compare all of them)."""
    lists = []
    for cid in ref.case_ids():
        c = ref.case(cid)
        lists.append(c["check"].get("advice", []))
        lists += [d["result"]["advice"] for d in c.get("designs", []) if "result" in d]
    for q in A1["specs"]:
        lists.append(q["check"])
        lists += [dz["result"]["advice"] for dz in q["designs"]]
    lists += [q["advice"] for q in A1["searched"] + A1["patches"]]
    lists += [q["result"]["advice"] for q in A1["evaluations"]]
    flat = {a for lst in lists for a in ar.plain(lst)}
    missing = [r for r in REMARKS if not any(t == r[0] and l == r[1] and re.search(r[2], x, re.S) for t, l, x in flat)]
    assert not missing, "no reference text for: %s" % missing


# ============================================================================ smaller things
def test_evaluation_rate_is_measured():
    """Python measures its own rate as MATLAB does: a power of ten for a multinomial logit, 20000 otherwise."""
    C = compile_spec(ref.case("base3")["spec"])
    rate = advice_module._evaluation_rate(C)
    assert rate >= 1 and abs(math.log10(rate) - round(math.log10(rate))) < 1e-9
    Cp = compile_spec(ref.case("panel_blocks_exact")["spec"])
    assert advice_module._evaluation_rate(Cp) == 2e4


def test_identification_messages_become_warnings(monkeypatch):
    """Whatever the identification check says is passed on, after the remarks on the priors and before the constants."""
    c = ref.case("constants_false")
    no_identify(monkeypatch, ["first message", "second message"])
    got = dcedesign.check(c["spec"])["advice"]
    i = [k for k, a in enumerate(got) if a["topic"] == "parameters"]
    assert [got[k]["text"] for k in i[:2]] == ["first message", "second message"] and got[i[0]]["level"] == "warning"
    assert got[i[2]]["text"].startswith("The constants (asc_sq) are estimated") and i[2] == i[1] + 1
    assert ar.masked([a for k, a in enumerate(got) if k not in i[:2]]) == ar.masked(c["check"]["advice"])


@needs_a1
def test_identification_check_itself():
    """With the identification check of work package M6-A2 in place, check gives MATLAB's advice without a stand-in."""
    for sid in ("a1_identify_constant", "a1_identify_scenario"):
        rec = SPECS[sid]
        try:
            from dcedesign.identify import identify

            identify(compile_spec(rec["spec"]))
        except NotImplementedError as err:
            pytest.skip(str(err))
        assert ar.masked(dcedesign.check(rec["spec"])["advice"]) == ar.masked(rec["check"])


def test_advise_prints_and_returns(capsys):
    c = ref.case("base3")
    a = dcedesign.advise(c["spec"])
    out = capsys.readouterr().out.splitlines()
    assert ar.masked(a) == ar.masked(c["check"]["advice"])
    assert out == ["%-12s %-11s %s" % (q["topic"], q["level"], q["text"]) for q in a]
    assert out[1].startswith("blocks       suggestion  Blocks of 6 tasks")
    assert ar.masked(dcedesign.advise(c["spec"], Verbose=False)) == ar.masked(a) and capsys.readouterr().out == ""
    assert ar.masked(dcedesign.advise(c["spec"], verbose=0)) == ar.masked(a) and capsys.readouterr().out == ""


def test_advise_takes_a_result(capsys):
    c = ref.case("base3")
    d = next(q for q in c["designs"] if "result" in q)
    r = _evaluate(c["spec"], ref.arr(d["values"]), {"Blocks": ref.vec(d["blocks"]), "Verbose": 0}, None)
    a = dcedesign.advise(r)
    assert a == r["advice"] and a is not r["advice"] and len(a) > len(c["check"]["advice"])
    assert len(capsys.readouterr().out.splitlines()) == len(a)
    assert dcedesign.advise({"design": {}, "advice": []}, Verbose=False) == []


def test_advise_design_types_and_errors(capsys):
    """dce_advise knows the design types that set their own number of rows (dce_selftest.m, section 7)."""
    spec = dict(ref.case("full_factorial")["spec"])
    assert dcedesign.advise(spec) == [] and capsys.readouterr().out == "No remarks.\n"
    with pytest.raises(DceError) as e:
        dcedesign.advise(dict(spec, type="ortogonal"))
    assert e.value.identifier == "dce:spec:type"
    with pytest.raises(DceError) as e:
        dcedesign.advise(spec, Show=True)
    assert e.value.identifier == "dce:options:unknown"
    with pytest.raises(DceError) as e:
        dcedesign.advise(spec, Verbose="off")
    assert e.value.identifier == "dce:options:value"


def test_advise_option_as_json_gives_it():
    """A value in a list of one element is that value (the JSON convention of the package)."""
    assert dcedesign.advise({"design": {}, "advice": [{"topic": "size", "level": "info", "text": "x"}]}, Verbose=[False]) == [
        {"topic": "size", "level": "info", "text": "x"}]


# ============================================================================ parts that no reference text reaches
def test_numbers_at_the_limits():
    """Divisions by zero and powers of ten that overflow give MATLAB's Inf and NaN, not Python's exceptions."""
    A = advice_module
    assert A._div(1, 0) == math.inf and A._div(-1, 0) == -math.inf and math.isnan(A._div(0, 0)) and A._div(1, 4) == 0.25
    assert A._log10(0) == -math.inf and math.isnan(A._log10(-1)) and A._log10(math.inf) == math.inf and A._log10(100) == 2
    assert A._pow10(400) == math.inf and A._pow10(-400) == 0 and A._pow10(2) == 100
    assert A._big(math.inf) == "10^Inf" and A._big(math.nan) == "10^NaN" and A._big10(400) == "10^400"
    assert A._long_duration(400) == "about 10^400 years" and A._long_duration(-math.inf) == "about 1 s"
    assert A._log10sets(5, 6) == -math.inf and abs(A._log10sets(6, 6)) < 1e-12
    assert abs(A._log10sets(576, 12) - math.log10(math.comb(576, 12))) < 1e-9
    assert A._ceil(math.inf) == math.inf and A._ceil(2.1) == 3


def test_tasks_in_ndgrid_order():
    assert np.array_equal(advice_module._all_tasks(np.array([2, 3, 2])), ref.all_tasks([2, 3, 2]))
    assert advice_module._all_tasks(np.array([], dtype=int)).shape == (1, 0)


def test_field_access():
    """Fields of a MATLAB result read from JSON (dict, numbers possibly as arrays of one element) and of Python's objects."""
    from dcedesign.info import PanelDiag

    A = advice_module
    assert A._field({"noise": np.array([0.02])}, "noise") == 0.02 and A._field(PanelDiag(noise=0.02), "noise") == 0.02
    assert A._has_field({"noise": 1}, "noise") and not A._has_field({}, "noise") and A._has_field(PanelDiag(), "noise")
    assert A._is_empty(None) and A._is_empty([]) and A._is_empty({}) and not A._is_empty(PanelDiag())


def test_efficiency_bound():
    """The bound is below the D-error of every reference design without violations, and NaN where no design identifies the model."""
    n = 0
    for cid in ("base2", "base3", "water_main_fixed", "coding_mix", "scenario"):
        c = ref.case(cid)
        C = compile_spec(c["spec"])
        Dall = advice_module._all_tasks(C.L)
        from dcedesign.feasible import rowok

        Dfeas = Dall[rowok(C, Dall)]
        bound = advice_module._d_bound(C.model[0], Dfeas, C.S)
        assert bound == advice_module._d_bound(C.model[0], Dfeas, C.S) and bound > 0
        assert abs(advice_module._d_bound(C.model[0], Dfeas, 2 * C.S) - bound / 2) <= 1e-15 * bound
        for d in c["designs"]:
            w = d["result"]
            if w["checks"]["constraintsOK"] and w["rows"] == C.S:
                assert bound <= w["models"][0]["DerrorFixed"] * (1 + 1e-9)
                n += 1
    assert n >= 8
    # two tasks whose informations have the same null space: no weights make the sum positive definite
    I2 = np.array([[1.0, 1.0, 1.0, 1.0], [4.0, 4.0, 4.0, 4.0]])
    assert math.isnan(advice_module._approximate_logdet(I2, 2))
    assert math.isnan(advice_module._approximate_logdet(np.full((3, 4), np.nan), 2))
    # one task: its own information is the optimum, and nothing is added for not having converged
    I1 = np.array([[2.0, 0.5, 0.5, 1.0]])
    assert abs(advice_module._approximate_logdet(I1, 2) - math.log(2.0 * 1.0 - 0.25)) < 1e-12


def test_bound_is_kept_between_calls(monkeypatch):
    """The iterations for the bound run once for a problem, whatever the design."""
    c = ref.case("base3")
    calls = []
    real = advice_module._approximate_logdet
    monkeypatch.setattr(advice_module, "_LOGDET", {})
    monkeypatch.setattr(advice_module, "_approximate_logdet", lambda I2, P: calls.append(I2.shape) or real(I2, P))
    for d in c["designs"]:
        y = ref.vec(d["blocks"])
        _evaluate(c["spec"], ref.arr(d["values"]), {"Blocks": y, "Verbose": 0}, None)
    assert len(calls) == 1 and len(c["designs"]) == 3
    monkeypatch.setattr(advice_module, "_LOGDET", {i: 0.0 for i in range(64)})      # a full table is emptied, not grown
    _evaluate(c["spec"], ref.arr(c["designs"][0]["values"]), {"Blocks": ref.vec(c["designs"][0]["blocks"]), "Verbose": 0}, None)
    assert len(calls) == 2 and len(advice_module._LOGDET) == 1


def test_dominance_given_as_json_false(monkeypatch):
    """spec.dominance = [false] is false: no count of programmes that are no better than the status quo."""
    c = ref.case("base3")
    d = c["designs"][0]
    opts = {"Blocks": ref.vec(d["blocks"]), "Verbose": 0}
    monkeypatch.setattr(advice_module, "_evaluation_rate", ar.fixed_rate(1e6))
    with_count = _evaluate(c["spec"], ref.arr(d["values"]), opts, None)["advice"]
    assert any("a designed alternative and sq are identical" in a["text"] for a in with_count)
    for value in (False, [False], 0):
        got = _evaluate(dict(c["spec"], dominance=value), ref.arr(d["values"]), opts, None)["advice"]
        assert not any("a designed alternative and" in a["text"] for a in got)


def test_status_quo_comparison_that_fails_is_left_out(monkeypatch):
    """As in MATLAB (try ... catch): if the specification does not compile with the status quo on the dominance list, there is no remark."""
    c = ref.case("base3")
    d = c["designs"][0]
    w = d["result"]
    C = compile_spec(w["spec"], True, ar.block_sizes(w, True))
    monkeypatch.setattr(advice_module, "_evaluation_rate", ar.fixed_rate(1e6))
    full = advice(C, ar.result_from_matlab(w, C))

    def refuse(*args, **kwargs):
        raise DceError("spec:dominance", "refused")

    monkeypatch.setattr("dcedesign.compile.compile_spec", refuse)
    assert advice(C, ar.result_from_matlab(w, C)) == [a for a in full if "a designed alternative and" not in a["text"]]
    assert len(full) == len(w["advice"])
