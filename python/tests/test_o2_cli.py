"""The command line against MATLAB's dce_cli, run for run (work package M1-O2).

Every run of ``tests/reference/o2/cli.json`` is repeated through
``python -m dcedesign`` (``cli.main`` in this process, with the same words)
and compared with what MATLAB printed and wrote: the exit status, the
``DCE_RESULT`` line key by key, the ``saved to:`` lines, what ``Verbose``
prints, the names of the files and the text of the csv, report and json files.

What cannot be equal is compared by presence, type and shape only:
``seconds`` (and the seconds in the report), the figure in the advice that
comes from a measured speed, ``created`` in the json file, the paths (brought
to tokens), the ``mat`` entry (Python writes no such file) and

* the blocks of the runs in TASKS (the same choice tasks as MATLAB, but the
  blocking search has its own random numbers): ``blockBalancePsi``,
  ``levelsAbsentFromABlock``, the order of the rows, and the mixed logit check
  (``mxlCheck``), which depends on the blocks; its numbers are compared for
  MATLAB's blocks in ``test_mixed_logit_check_with_matlabs_blocks``;
* every number of the runs in OWN_DRAWS (Sobol points and random
  coefficients are Python's own; the mixed logit check of MATLAB's design is
  compared there as well);
* the simulated values under ``simulation`` (the package's own streams);
  ``test_simulation_with_matlabs_stream`` compares them exactly.
"""
import importlib
import json
import math
import os
import re

import pytest

import dcedesign
import o2_reference as o2
import reference as ref
from dcedesign.export import json_text, json_view
from dcedesign.mxlcheck import mxladvice, mxltext

pytestmark = pytest.mark.skipif(not o2.have(), reason="no reference runs of dce_cli (tests/reference/o2)")

# the same choice tasks as MATLAB, other blocks (block.py draws its own random numbers). gen_task_t01_default joined
# them with MATLAB 0.6.0: its design at default effort is another one since the default is 960 rounds, and for that
# design the two block searches no longer end in the same blocks (for the design of 240 rounds they did).
TASKS = {"gen_water", "gen_coding_mix", "gen_bayes_halton", "gen_ngs", "gen_start", "gen_task_t01_default"}
# numbers from draws that Python cannot reproduce: compared by shape, the criterion within 8 %
OWN_DRAWS = {"gen_bayes_sobol", "gen_panel", "eval_panel", "eval_panel_importance"}
# two coefficients need exactly the same sample and rounding names one of them (PLAN.md, section 8)
TIED_WEAKEST = {"gen_full_factorial"}
# MATLAB looks for the .mat file as well; Python writes none
PYTHON_GOES_ON = {"fail_exists_mat"}
# left out of the default run to keep it short (each repeats what another run shows, or takes seconds)
SLOW = {"gen_task_t01_default", "gen_bayes_sobol", "gen_verbose2_two_models", "gen_coding_mix", "gen_check_false", "sim_false",
        "gen_units", "gen_exclude_known", "gen_pilot_seed7", "gen_dominance_list_sq", "gen_name", "gen_verbose1", "sim_pilot",
        "gen_constraint_operators", "gen_criterion_a"}

SHAPE_ALWAYS = ("seconds",)
SHAPE_BLOCKS = ("blockBalancePsi", "levelsAbsentFromABlock", "mxlCheck")
SHAPE_SIM = (r"simulation\.(converged|successfulFits|costNotNegative)", r"simulation\.notes",
             r"simulation\.parameters\[\d+\]\.(MeanEstimate|BiasPct|EmpiricalSD|MeanSE|Power|Coverage)",
             r"simulation\.wtp\[\d+\]\.(Median|Q05|Q95|HalfRangePct)")


# a run that failed in MATLAB 0.5.0, whose command line did not pass Truth to the simulation; it succeeds since 0.6.0
SUCCEEDS = {"fail_truth"}


def ids(prefix=""):
    """The runs of a kind; those of SUCCEEDS count as simulations."""
    runs = [r for r in o2.runs(prefix) if r not in SUCCEEDS] + [r for r in o2.runs() if r in SUCCEEDS and prefix == "sim_"]
    return [pytest.param(r, marks=pytest.mark.slow) if r in SLOW else r for r in runs]


@pytest.fixture(scope="module")
def replayed(request, tmp_path_factory):
    """Every run is made once and shared by the tests of this file."""
    base = tmp_path_factory.mktemp("o2")
    cache = {}
    slow = "slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"

    def get(rid):
        if rid in SLOW and not slow:
            pytest.skip("slow: run with -m slow or DCE_SLOW=1")
        if rid not in cache:
            rec = o2.run(rid)
            cache[rid] = (rec, o2.replay(rec, base))
        return cache[rid]

    return get


def norm_value(v, work, root):
    if isinstance(v, str):
        return o2.norm(v, work, root)
    if isinstance(v, list):
        return [norm_value(x, work, root) for x in v]
    if isinstance(v, dict):
        return {k: norm_value(x, work, root) for k, x in v.items()}
    return v


def summaries(rec, done):
    """The two DCE_RESULT values with the folders as tokens; MATLAB's without the .mat file."""
    m = norm_value(o2.matlab_summary(rec), rec["work"], rec["root"])
    p = norm_value(done.summary, done.work, ref.ROOT)
    if isinstance(m.get("files"), dict):
        m["files"].pop("mat", None)
    return m, p


def text_rule(rid):
    """How texts are brought together before they must be equal."""
    def rule(t):
        t = o2.mask_text(t)
        if rid in TIED_WEAKEST:
            t = re.sub(r"(weakest(?: at the prior means)?): b_[pq]\b", r"\1: #", t)
        if rid in OWN_DRAWS and t.startswith("Panel mixed logit"):
            # the numbers of exchanges in the note of the panel stages follow the draws, which are Python's own here
            t = re.sub(r"\((\d+)( in the chosen design)?\)", r"(#\2)", t)
        return t

    return rule


def shape_paths(rid, m):
    shape = list(SHAPE_ALWAYS)
    if rid in TASKS:
        shape += SHAPE_BLOCKS
    if rid in TIED_WEAKEST:
        shape += [r"sampleSize\.weakest", r"models\.weakest"]
    if "simulation" in m:
        shape += SHAPE_SIM
    if rid in OWN_DRAWS:
        shape = [r"(objective|models|sampleSize|advice|warnings|evaluat.*|seconds|blockBalancePsi|levelsAbsentFromABlock|mxlCheck)"]
    return shape


# ---------------------------------------------------------------------------- the DCE_RESULT line
@pytest.mark.parametrize("rid", ids("gen_") + ids("eval_") + ids("sim_"))
def test_result_line(rid, replayed):
    rec, done = replayed(rid)
    assert not rec["error"], "MATLAB failed in a run that should succeed"
    assert done.code == 0, done.err
    assert done.lines[-1].startswith(o2.PREFIX)                    # the last line of the standard output
    assert all(ord(ch) < 127 for ch in done.line)
    m, p = summaries(rec, done)
    if rid == "gen_empty_folder":                                   # MATLAB gives file names only (and a warning of mkdir)
        p["files"] = {k: os.path.basename(v) for k, v in p["files"].items()}
    assert list(p) == list(m)                                       # the same keys in the same order
    diff = o2.compare(m, p, shape=shape_paths(rid, m), text=text_rule(rid))
    assert not diff, str(diff)
    assert p["ok"] is True
    if rid in OWN_DRAWS:
        assert 1 / 1.08 < p["objective"] / m["objective"] < 1.08
    for key, path in done.summary["files"].items():                 # full paths of files that exist
        assert os.path.isabs(path) and os.path.isfile(path), key


@pytest.mark.parametrize("rid", ids("check_"))
def test_check_line(rid, replayed):
    rec, done = replayed(rid)
    assert done.code == 0 and not rec["error"]
    assert done.out.count("\n") == 1 and done.files == []           # one line, nothing written (also when a folder is named)
    m, p = summaries(rec, done)
    assert list(p) == list(m)
    diff = o2.compare(m, p, text=o2.mask_text)
    assert not diff, str(diff)
    # the text itself: keys, order, number format, [] and null, escapes
    assert o2.mask_text(o2.python_text(done, done.line)) == o2.mask_text(o2.matlab_text(rec, o2.matlab_line(rec)))


@pytest.mark.parametrize("rid", ids("fail_"))
def test_failure_line(rid, replayed):
    rec, done = replayed(rid)
    assert rec["error"], "MATLAB did not fail"
    if rid in PYTHON_GOES_ON:
        assert done.code == 0 and done.summary["ok"] is True and "mat" not in done.summary["files"]
        return
    assert done.code == 1
    m, p = summaries(rec, done)
    assert list(p) == ["ok", "error", "message"] == list(m) and p["ok"] is False
    assert p["error"] == m["error"] == rec["error"]["identifier"]
    if rid == "fail_bad_json":                                      # the message quotes the parser of each language
        assert p["message"].split(" (")[0] == m["message"].split(" (")[0]
    else:
        assert p["message"] == m["message"]
        assert o2.python_text(done, done.line) == o2.matlab_text(rec, rec["line"])
    assert done.lines[-1].startswith(o2.PREFIX)
    if not rec["typed"]:
        assert done.err.strip() == done.summary["message"]         # the message goes to the error stream
    # nothing is written, and what was there stays
    assert done.files == [f for f in rec["files"] if not f.endswith(".mat")] == [f["name"] for f in rec["pre"]]
    assert done.stray == rec["stray"] == []


# ---------------------------------------------------------------------------- what is printed
@pytest.mark.parametrize("rid", ids("gen_") + ids("eval_") + ids("sim_"))
def test_printed(rid, replayed):
    rec, done = replayed(rid)
    m = o2.matlab_text(rec, o2.matlab_printed(rec)).split("\n")
    p = o2.python_text(done, done.out).split("\n")
    ms, ps = o2.saved_lines("\n".join(m)), o2.saved_lines("\n".join(p))
    if rid == "gen_empty_folder":
        ps = [x.replace("<work>/", "") for x in ps]
    assert [x for x in ms if not x.startswith("Result struct saved to: ")] == ps
    assert len(ps) == 5 and ps[-1].startswith("Results saved to: ") and ps[-1].endswith(".xlsx")
    assert [x.split(" saved to: ")[1] for x in o2.saved_lines(done.out)] == list(done.summary["files"].values())
    if rid == "gen_empty_folder":
        return                                                      # MATLAB prints a warning of mkdir first
    # before the files: nothing, or with Verbose the progress of the search and the report
    head_m = m[:m.index(ms[0])]
    head_p = [x for x in p[:p.index(o2.saved_lines("\n".join(p))[0])] if not x.startswith("Note: No .mat file")]
    if rid in OWN_DRAWS or rid in TASKS:
        assert len(head_m) == len(head_p)
    else:
        rule = text_rule(rid)
        assert [rule(x) for x in head_p] == [rule(x) for x in head_m]
    verbose = [rec["args"][i + 1] for i in range(0, len(rec["args"]) - 1, 2) if str(rec["args"][i]).lower() == "verbose"]
    assert bool(head_p) == bool(verbose and verbose[-1] >= 1)
    # after the files: the result line and nothing else
    assert p[p.index(ps_last(p)) + 1].startswith(o2.PREFIX) and p[-1] == ""


def ps_last(lines):
    return [x for x in lines if x.startswith("Results saved to: ")][-1]


# ---------------------------------------------------------------------------- the files
REPORT_BLOCK_LINES = re.compile(r"^(Blocks: |  Lowest and highest level in every block|  D-error without one block|  - .*block|  Identified, D-error )")


@pytest.mark.parametrize("rid", ids("gen_") + ids("eval_") + ids("sim_"))
def test_files(rid, replayed):
    rec, done = replayed(rid)
    names = [f for f in (rec["stray"] if rid == "gen_empty_folder" else rec["files"]) if not f.endswith(".mat")]
    mt = o2.matlab_texts(rec)
    if rid == "gen_empty_folder":
        assert done.stray == names and done.files == []
        return                                                      # MATLAB's texts were read from <out> only
    assert done.files == names
    written = sorted(os.path.basename(v) for k, v in o2.matlab_summary(rec)["files"].items() if k != "mat")
    assert sorted(os.path.basename(v) for v in done.summary["files"].values()) == written
    rule = text_rule(rid)
    for name in names:
        if name in _pre(rec) and name not in (os.path.basename(v) for v in done.summary["files"].values()):
            assert done.texts.get(name, "stays") == "stays"         # a file of somebody else is left alone
            continue
        if not name.endswith((".csv", ".txt", ".json")):
            continue
        a, b = o2.matlab_text(rec, mt[name]), o2.python_text(done, done.texts[name])
        if name.endswith("_design.csv"):
            if rid in OWN_DRAWS:
                assert o2.table(a)[0] == o2.table(b)[0] and len(o2.table(a)[1]) == len(o2.table(b)[1])
            elif rid in TASKS:
                assert o2.table(a)[0] == o2.table(b)[0] and o2.tasks(a) == o2.tasks(b)
            else:
                assert a == b
        elif name.endswith("_long.csv"):
            if rid in OWN_DRAWS or rid in TASKS:
                assert a.split("\n")[0] == b.split("\n")[0] and a.count("\n") == b.count("\n")
            else:
                assert a == b
        elif name.endswith("_report.txt"):
            la, lb = rule(a).split("\n"), rule(b).split("\n")
            if rid in OWN_DRAWS:
                assert len(la) == len(lb) and la[0] == lb[0]
            elif rid in TASKS:
                assert len(la) == len(lb)
                assert [x for x in la if not REPORT_BLOCK_LINES.match(x)] == [x for x in lb if not REPORT_BLOCK_LINES.match(x)]
            else:
                assert la == lb
        else:
            shape = ["created", r"search\.seconds", r"search\.schedule\.seconds", r"mxlCheck\.seconds"]
            if rid in TASKS:
                shape += ["design", "blocks", "probabilities", "blocking", "mxlCheck"]
            if rid in TIED_WEAKEST:
                shape += [r"sampleSize\.weakest", r"models\.Sweakest"]
            if rid in OWN_DRAWS:
                shape = [r"(?!name|toolbox|specHash|seed|rows|alternatives|columns|criterion|weights|notes|spec).*"]
            ja, jb = json.loads(a), json.loads(b)
            if "search" in ja and isinstance(ja["search"].get("options"), dict):
                for j in (ja, jb):                                  # a starting design is named by its file
                    j["search"]["options"] = norm_value(j["search"]["options"], "<work>", "<root>")
            diff = o2.compare(ja, jb, shape=shape, text=rule)
            assert not diff, "%s\n%s" % (name, diff)
    if "gen_overwrite" == rid:
        assert done.texts["other.txt"] == "stays" and done.texts["pilot_design.csv"] != "old"


@pytest.mark.parametrize("rid", sorted(TASKS | {"gen_bayes_sobol"}))
def test_mixed_logit_check_with_matlabs_blocks(rid, tmp_path):
    check_with_matlabs_blocks(o2.run(rid), tmp_path)


def check_with_matlabs_blocks(rec, tmp_path):
    """MATLAB's design file, which has its blocks, evaluated here: the mixed logit check in the .json file, in DCE_RESULT
    (with its remark in the advice) and in the report is MATLAB's."""
    texts = o2.matlab_texts(rec)
    stem = next(n for n in texts if n.endswith("_design.csv"))[:-len("_design.csv")]
    (tmp_path / "cards.csv").write_text(texts[stem + "_design.csv"], encoding="utf-8")
    want = json.loads(texts[stem + ".json"])
    r = dcedesign.evaluate(want["spec"], str(tmp_path / "cards.csv"), Verbose=0)
    got = json.loads(json_text(json_view(r)))["mxlCheck"]
    diff = o2.compare(want["mxlCheck"], got, shape=["seconds"], rel=1e-10)
    assert not diff, str(diff)
    m = o2.matlab_summary(rec)
    short = m["mxlCheck"]
    assert short == {k: want["mxlCheck"][k] for k in short}
    assert all(line in texts[stem + "_report.txt"].split("\n") for line in mxltext(r["mxlCheck"]))
    remark = mxladvice(r)
    assert [a for a in m["advice"] if "Mixed logit check" in a] == ([] if remark is None else ["parameters (%s): %s" % remark])


def _pre(rec):
    return [f["name"] for f in rec["pre"]]


# ---------------------------------------------------------------------------- single points
def test_text_outside_ascii(replayed):
    """Names and notes outside ASCII: the line is plain ASCII with MATLAB's escapes, the files are UTF-8."""
    rec, done = replayed("gen_nonascii")
    name = re.compile(r'"name":"[^"]*"')
    notes = re.compile(r'"notes":\[[^\]]*\]')
    assert name.search(done.line).group(0) == name.search(rec["line"]).group(0)
    assert notes.search(done.line).group(0) == notes.search(rec["line"]).group(0)
    assert "\\u017b\\u00f3\\u0142w" in done.line and done.summary["name"] == "\u017b\u00f3\u0142w \u0142\u0105ka"
    assert done.files == ["___w___ka.json", "___w___ka.xlsx", "___w___ka_design.csv", "___w___ka_long.csv", "___w___ka_report.txt"]
    assert "\u017b\u00f3\u0142w \u0142\u0105ka" in done.texts["___w___ka_report.txt"]


def test_names_in_any_case_and_twice(replayed):
    """Option names without regard to case; of a name given twice the later value counts (seed 7, name 'second')."""
    rec, done = replayed("gen_names_any_case")
    assert done.summary["seed"] == 7 and done.summary["starts"] == 2
    assert all(os.path.basename(v).startswith("second") for v in done.summary["files"].values())
    m, _ = summaries(rec, done)
    assert m["seed"] == 7 and all(os.path.basename(v).startswith("second") for v in m["files"].values())


def test_simulation_with_matlabs_stream(tmp_path, monkeypatch, request):
    """With MATLAB's uniform numbers the block ``simulation`` of DCE_RESULT is MATLAB's, number for number."""
    sim = importlib.import_module("dcedesign.simulate")     # the module (dcedesign.simulate is the function)
    monkeypatch.setattr(sim, "_Stream", sim._MatlabStream)
    worst = [0.0]
    slow = "slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"
    for rid in o2.runs("sim_") + ["fail_truth"]:
        if not slow and rid not in ("sim_pilot_cost", "sim_eval_cost", "sim_default", "fail_truth"):
            continue
        rec = o2.run(rid)
        m = o2.matlab_summary(rec)
        if "simulation" not in m:
            continue
        done = o2.replay(rec, tmp_path)
        assert done.code == 0
        p = done.summary["simulation"]
        assert list(p) == list(m["simulation"])
        diff = o2.compare(m["simulation"], p, rel=1e-9, largest=worst)
        assert not diff, "%s\n%s" % (rid, diff)
    assert worst[0] < 1e-9


def test_simulated_values_are_plausible(replayed):
    """With the package's own streams the simulation agrees with MATLAB's as two samples of the same survey do."""
    for rid in [r for r in o2.runs("sim_") if r not in SLOW]:
        rec, done = replayed(rid)
        m = o2.matlab_summary(rec).get("simulation")
        if not m:
            assert "simulation" not in done.summary
            continue
        p = done.summary["simulation"]
        n = min(m["successfulFits"], p["successfulFits"])
        assert n > 0 and abs(m["converged"] - p["converged"]) < 0.2
        for a, b in zip(m["parameters"], p["parameters"]):
            se = math.hypot(a["EmpiricalSD"], b["EmpiricalSD"]) / math.sqrt(n)
            assert abs(a["MeanEstimate"] - b["MeanEstimate"]) < 5 * se, (rid, a["Parameter"])
            assert 0.5 < a["EmpiricalSD"] / b["EmpiricalSD"] < 2


def test_reference_covers_the_brief():
    """The runs that the work package asks for are in the reference file, and MATLAB ended them as expected."""
    have = {r: o2.run(r) for r in o2.runs()}
    assert len(have) >= 80 and not [r for r in o2.load()["runs"] if "dumpFailed" in r]
    ident = {r: (v["error"] or {}).get("identifier", "") for r, v in have.items()}
    for rid, want in (("fail_unknown_option", "dce:options:unknown"), ("fail_bad_value", "dce:options:value"),
                      ("fail_missing_spec", "dce:spec:file"), ("fail_exists", "dce:export:exists"),
                      ("fail_infeasible", "dce:search:infeasible"), ("fail_not_identified", "dce:search:notIdentified"),
                      ("fail_missing_design", "dce:design:file"), ("fail_sim_cost", "dce:simulate:cost")):
        assert ident[rid] == want, rid
    ok = [r for r in have if not r.startswith("fail_")]
    assert all(ident[r] == "" for r in ok) and all(json.loads(have[r]["line"])["ok"] is True for r in ok)
    for r in ("gen_bayes_halton", "gen_two_models", "gen_water", "eval_pilot", "gen_start", "sim_pilot", "sim_pilot_cost", "gen_verbose2"):
        assert r in have
