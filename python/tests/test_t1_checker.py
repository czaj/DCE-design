"""The Python twin of the checker of the public AI tasks against MATLAB's check_ai_task and grade_ai_run.

tests/reference/t1/checker.json (written by dce_dev_reference, part t1:checker, with MATLAB 0.6.0) holds
deliveries of an agent, every file as text, and what check_ai_task says about each: the gold solution of
every task, deliveries that are wrong in one way (a missing file, wrong rows or blocks, a broken rule, a
repeated card, another prior, base level, sign, coding or model, a worse design, wrong numbers, a wrong
status), texts for the question whether an answer says "not identified", and one whole run through
grade_ai_run. tests/reference/t1/refs holds the reference results that both languages grade against
(make_ai_refs of MATLAB, as json).

Compared for every delivery: the verdict, the six checks, passWithRule, keepsExtraRule, and the message
word for word. Exceptions, each for a reason that the test states:

* ``loose`` deliveries (tasks with Bayesian priors or a panel model, whose criteria are simulated with
  each language's own Sobol points, and two files that are no JSON, where each language quotes its own
  parser): the numbers of the message are masked, or only its beginning is compared;
* the folder of a delivery is written ``<work>`` and path separators are compared as forward slashes.

Deliveries for tasks with a panel model take seconds each: they run with ``-m slow`` (or DCE_SLOW=1).
"""
import io
import json
import os
import re
from contextlib import redirect_stdout

import pytest

from dcedesign import ai_tasks as A

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
T1 = os.path.join(ROOT, "tests", "reference", "t1")
REFS = os.path.join(T1, "refs")
FILE = os.path.join(T1, "checker.json")
HAVE = os.path.isfile(FILE) and os.path.isdir(REFS)

pytestmark = pytest.mark.skipif(not HAVE, reason="tests/reference/t1 is missing: run dce_dev_reference('Only', '^t1') in MATLAB")

PANEL = ("t09", "t10", "t18")                       # tasks with a panel mixed logit: every evaluation is simulated


def _load():
    if not HAVE:
        return {"cases": [], "run": {"deliveries": [], "printed": "", "csv": ""}}
    with open(FILE, "r", encoding="utf-8") as f:
        return json.load(f)


DATA = _load()
CASES = [c for c in DATA["cases"] if "dumpFailed" not in c]
TASKS = {t["id"]: t for t in A.load_tasks()} if HAVE else {}
BOOLS = ("pass", "files", "structure", "rules", "equivalent", "efficient", "extra", "passWithRule", "keepsExtraRule")
# messages in which each language quotes its own JSON parser: the beginning is MATLAB's, the rest is not compared
PARSER = {"files_answer_not_json": "", "equiv_spec_not_json": "the agent's specification does not evaluate the design: Cannot read "}


def is_slow(c) -> bool:
    return c["task"][:3] in PANEL


@pytest.fixture
def slow(request) -> bool:
    return "slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"


@pytest.fixture
def slow_ok(slow):
    if not slow:
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")


def params(cases):
    return [pytest.param(c, id=c["id"], marks=[pytest.mark.slow] if is_slow(c) else []) for c in cases]


def write(folder, files) -> None:
    os.makedirs(folder, exist_ok=True)
    wf = folder.replace("\\", "/")
    for f in files:
        file = os.path.join(folder, *f["name"].split("/"))
        os.makedirs(os.path.dirname(file), exist_ok=True)
        with open(file, "w", encoding="utf-8", newline="") as h:
            h.write(f["text"].replace("<work>", wf))


def norm(message: str, folder: str) -> str:
    """The folder of the delivery as <work>, path separators as forward slashes."""
    m = message.replace(folder.replace("\\", "/"), "<work>").replace(folder, "<work>")
    return re.sub(r"<work>[\\/]", "<work>/", m)


def mask(message: str) -> str:
    """Numbers as #: what is left is the wording and which parts the message has."""
    return re.sub(r"-?\d+(\.\d+)?([eE][-+]?\d+)?", "#", message)


def test_the_file_is_complete():
    """MATLAB graded every delivery it built: the gold solution of each of the 26 tasks and the wrong ones."""
    assert not [c["id"] for c in DATA["cases"] if "dumpFailed" in c]
    gold = [c for c in CASES if c["id"].startswith("gold_")]
    assert [c["task"] for c in gold] == list(TASKS) and len(gold) == 26
    assert all(c["result"]["pass"] for c in gold), [c["id"] for c in gold if not c["result"]["pass"]]
    assert len(CASES) > 100
    assert sum(1 for c in CASES if not c["result"]["pass"]) > 50


@pytest.mark.parametrize("c", params(CASES))
def test_verdict_and_message_are_matlabs(c, tmp_path, slow):
    if is_slow(c) and not slow:
        pytest.skip("a task with a panel model: run with -m slow or DCE_SLOW=1")
    folder = str(tmp_path / "work")
    write(folder, c["files"])
    r = A.check_task(TASKS[c["task"]], folder, REFS)
    w = c["result"]
    assert list(r) == list(A.FIELDS) and r["id"] == w["id"]
    got = {f: r[f] for f in BOOLS}
    want = {f: bool(w[f]) for f in BOOLS}
    message, theirs = norm(r["message"], folder), norm(w["message"], folder)
    assert got == want, (message, theirs)
    if c["id"] in PARSER:
        assert message.startswith(PARSER[c["id"]]) and theirs.startswith(PARSER[c["id"]])
    elif c["loose"]:
        assert mask(message) == mask(theirs)
    else:
        assert message == theirs


def test_told_as_matlabs_regular_expression():
    """The texts of the cases told_*: MATLAB's regexpi and Python's re give the same answer for every one of them."""
    n = 0
    for c in CASES:
        if not c["id"].startswith("told_"):
            continue
        answer = json.loads(c["files"][0]["text"])
        assert A.told(answer) == bool(c["result"]["pass"]), (c["id"], answer)
        n += 1
    assert n >= 45


def _run_folder(tmp_path, only=None):
    run = str(tmp_path / "run")
    by_id = {c["id"]: c for c in CASES}
    for d in DATA["run"]["deliveries"]:
        if d["case"] and (only is None or d["task"] in only):
            write(os.path.join(run, d["task"]), by_id[d["case"]]["files"])
    return run


def _lines(printed: str) -> dict:
    out = {}
    for ln in printed.replace("\r\n", "\n").split("\n"):
        m = re.match(r"(t\d\d_\w+)\s+(PASS|RULE|FAIL)  (.*)$", ln)
        if m:
            out[m.group(1)] = (m.group(2), m.group(3))
    return out


def test_a_part_of_the_run(tmp_path, capsys):
    """grade_run on eight tasks of MATLAB's run (one without a folder, one RULE, three that fail): the lines of grade_ai_run."""
    part = ("t01", "t02", "t03", "t06", "t13", "t17", "t22", "t26")
    some = [t for t in TASKS.values() if t["id"][:3] in part]
    run = _run_folder(tmp_path, {t["id"] for t in some})
    T = A.grade_run(run, REFS, tasks=some)
    printed = capsys.readouterr().out
    got = _lines(printed)
    want = _lines(DATA["run"]["printed"])
    assert list(got) == [t["id"] for t in some]
    for t in some:
        assert got[t["id"]] == want[t["id"]], t["id"]
    assert [v[0] for v in got.values()] == ["RULE", "PASS", "FAIL", "FAIL", "FAIL", "PASS", "FAIL", "PASS"]
    assert "\n3 of 8 tasks passed as requested; 4 when a design that keeps the extra rule is compared with a reference that keeps it too." in printed
    assert list(T) == list(A.COLUMNS) and len(T["Id"]) == len(some)
    assert T["Trap"] == [t["trap"] for t in some] and T["PassWithRule"] == [True, True, False, False, False, True, False, True]


@pytest.mark.slow
def test_the_whole_run_as_grade_ai_run(tmp_path, capsys, slow_ok):
    """The whole run: every printed line, the count and the csv file as MATLAB wrote them (simulated numbers masked)."""
    run = _run_folder(tmp_path)
    out = str(tmp_path / "grades.csv")
    T = A.grade_run(run, REFS, out)
    printed = capsys.readouterr().out
    got, want = _lines(printed), _lines(DATA["run"]["printed"])
    assert list(got) == list(want) == list(TASKS)
    for tid in TASKS:
        assert got[tid][0] == want[tid][0], tid
        if tid[:3] in PANEL + ("t05",):
            assert mask(got[tid][1]) == mask(want[tid][1]), tid
        else:
            assert got[tid][1] == want[tid][1], tid
    count = [ln for ln in printed.split("\n") if "tasks passed as requested" in ln]
    assert count and count[0] in DATA["run"]["printed"]
    assert ("Results saved to: %s" % out) in printed
    with open(out, "r", encoding="utf-8", newline="") as f:
        mine = f.read().replace("\r\n", "\n").strip().split("\n")
    theirs = DATA["run"]["csv"].replace("\r\n", "\n").strip().split("\n")
    assert mine[0] == theirs[0] and len(mine) == len(theirs) == 27
    for a, b, tid in zip(mine[1:], theirs[1:], TASKS):
        if tid[:3] in PANEL + ("t05",):
            assert mask(a) == mask(b), tid
        else:
            assert a == b, tid
    assert sum(T["Pass"]) == sum(1 for v in want.values() if v[0] == "PASS")


# ------------------------------------------------------------------------------------------------ the command line
def test_command_line(tmp_path, capsys):
    by_id = {c["id"]: c for c in CASES}
    assert A.main(["list"]) == 0
    listed = capsys.readouterr().out.strip().split("\n")
    assert len(listed) == 26 and listed[0].startswith("t01_basic_sq") and "infeasible" in listed[21]
    good = str(tmp_path / "good")
    write(good, by_id["gold_t06_constraints"]["files"])
    assert A.main(["check", "t06", good, "--refs", REFS]) == 0
    out = capsys.readouterr().out.strip().split("\n")
    assert out[0].split() == ["t06_constraints", "PASS"] and json.loads(out[1][len("AI_TASK_RESULT "):])["pass"] is True
    bad = str(tmp_path / "bad")
    write(bad, by_id["rules_reject_broken"]["files"])
    assert A.main(["check", "t06_constraints", bad]) == 1               # without --refs: the references of the repository
    out = capsys.readouterr().out.strip().split("\n")
    assert out[0].startswith("t06_constraints            FAIL  ") and by_id["rules_reject_broken"]["result"]["message"] in out[0]
    assert A.main(["check", "t99", bad]) == 2 and "names 0 tasks" in capsys.readouterr().err
    assert A.main(["check", "t0", bad]) == 2                            # the beginning of nine ids
    capsys.readouterr()
    assert A.main([]) == 2 and A.main(["nosuch"]) == 2
    capsys.readouterr()
    two = [TASKS["t06_constraints"], TASKS["t22_infeasible"]]
    tasks_file = str(tmp_path / "two.json")
    with open(tasks_file, "w", encoding="utf-8") as f:
        json.dump(two, f)
    run = str(tmp_path / "run")
    write(os.path.join(run, "t06_constraints"), by_id["gold_t06_constraints"]["files"])
    write(os.path.join(run, "t22_infeasible"), by_id["gold_t22_infeasible"]["files"])
    csv = str(tmp_path / "g.csv")
    assert A.main(["grade", run, "--tasks", tasks_file, "--out", csv]) == 0
    printed = capsys.readouterr().out
    assert "2 of 2 tasks passed as requested; 2 when" in printed and os.path.isfile(csv)
    write(os.path.join(run, "t22_infeasible"), by_id["infeasible_reported_ok"]["files"])
    assert A.main(["grade", run, "--tasks", tasks_file]) == 1
    assert "1 of 2 tasks passed as requested" in capsys.readouterr().out
    assert A.main(["grade", run, "--tasks", str(tmp_path / "nosuch.json")]) == 2
    assert "--tasks" in capsys.readouterr().err


# ------------------------------------------------------------------------------------------------ the references
def test_references_are_read_in_three_forms(tmp_path):
    """MATLAB's json ({size, data}), the plain json of make_refs, and a .mat file give the same numbers."""
    import numpy as np
    from scipy.io import savemat

    R = A.load_ref(REFS, "t10_mnl_plus_panel")
    assert R["crit"].shape == (2,) and R["critAlt"].shape == (2,)
    F = A.load_ref(None, "t17_full_factorial")
    assert F["V"].shape == (9, 4)
    d = str(tmp_path)
    with open(os.path.join(d, "ref_a.json"), "w") as f:
        json.dump({"id": "a", "crit": R["crit"].tolist(), "critAlt": R["critAlt"].tolist()}, f)
    savemat(os.path.join(d, "ref_b.mat"), {"crit": R["crit"].reshape(1, -1), "critAlt": R["critAlt"].reshape(1, -1), "seconds": 3.0})
    savemat(os.path.join(d, "ref_c.mat"), {"V": F["V"]})
    for name in ("a", "b"):
        Q = A.load_ref(d, name)
        assert np.array_equal(Q["crit"], R["crit"]) and np.array_equal(Q["critAlt"], R["critAlt"])
    assert np.array_equal(A.load_ref(d, "c")["V"], F["V"])
    with pytest.raises(A.CheckError, match="No reference result"):
        A.load_ref(d, "nosuch")


def test_reference_files_of_matlab_are_read():
    """Two .mat files as make_ai_refs saves them, written by MATLAB (tests/reference/t1/mat): the numbers that MATLAB put in."""
    import numpy as np

    mat = os.path.join(T1, "mat")
    if not os.path.isfile(os.path.join(mat, "ref_sample.mat")):
        pytest.skip("tests/reference/t1/mat is missing: run dce_dev_reference('Only', 't1:selftest', 'Search', false)")
    with open(os.path.join(T1, "selftest.json"), "r", encoding="utf-8") as f:
        want = json.load(f)["matSample"]
    R = A.load_ref(mat, "sample")
    assert np.array_equal(R["crit"], A._array(want["crit"]).ravel()) and R["crit"].shape == (2,)
    assert np.array_equal(R["critAlt"], A._array(want["critAlt"]).ravel())
    F = A.load_ref(mat, "sample_full")
    assert np.array_equal(F["V"], A._array(want["V"])) and F["V"].shape == (9, 4)


def test_make_refs_for_the_tasks_without_a_search(tmp_path, capsys):
    """make_refs for the kinds that need no search: the files, and the gold deliveries pass against them."""
    import numpy as np

    by_id = {c["id"]: c for c in CASES}
    ids = ["t16_orthogonal", "t17_full_factorial", "t22_infeasible", "t26_unidentified"]
    refs = str(tmp_path / "refs")
    A.make_refs(refs, ids)
    said = capsys.readouterr().out
    assert said.count(" ok ") == 4 and "FAILED" not in said
    assert sorted(os.listdir(refs)) == ["ref_t16_orthogonal.json", "ref_t16_orthogonal_design.csv", "ref_t17_full_factorial.json",
                                        "ref_t22_infeasible.json", "ref_t26_unidentified.json"]
    mine, theirs = A.load_ref(refs, "t17_full_factorial"), A.load_ref(REFS, "t17_full_factorial")
    assert np.array_equal(mine["V"], theirs["V"])                       # the full factorial is MATLAB's list, card for card
    with open(os.path.join(refs, "ref_t22_infeasible.json")) as f:
        note = json.load(f)["note"]
    with open(os.path.join(REFS, "ref_t22_infeasible.json")) as f:
        assert note == json.load(f)["note"]                             # the message of dce:search:infeasible, word for word
    A.make_refs(refs, ids)                                              # existing files are kept
    assert capsys.readouterr().out == ""
    for tid in ids:
        folder = str(tmp_path / tid)
        write(folder, by_id["gold_" + tid]["files"])
        r = A.check_task(TASKS[tid], folder, refs)
        assert r["pass"], (tid, r["message"])


@pytest.mark.slow
def test_make_refs_with_searches(tmp_path, capsys, slow_ok):
    """make_refs for two tasks with a search (one with the extra rule, one with the old design): as good as MATLAB's."""
    by_id = {c["id"]: c for c in CASES}
    ids = ["t01_basic_sq", "t12_evaluate_old"]
    refs = str(tmp_path / "refs")
    A.make_refs(refs, ids)
    assert capsys.readouterr().out.count(" ok ") == 2
    assert os.path.isfile(os.path.join(refs, "old_design.csv")) and os.path.isfile(os.path.join(refs, "ref_t01_basic_sq_design.csv"))
    for tid in ids:
        mine, theirs = A.load_ref(refs, tid), A.load_ref(REFS, tid)
        assert abs(mine["crit"][0] / theirs["crit"][0] - 1) < 0.01, tid
    mine, theirs = A.load_ref(refs, "t01_basic_sq"), A.load_ref(REFS, "t01_basic_sq")
    assert abs(mine["critAlt"][0] / theirs["critAlt"][0] - 1) < 0.01
    with open(os.path.join(refs, "old_design.csv")) as f, open(os.path.join(REFS, "old_design.csv")) as g:
        assert sorted(f.read().split()[1:]) == sorted(g.read().split()[1:])       # the old design is MATLAB's (one start, no rounds)
    folder = str(tmp_path / "gold")
    write(folder, by_id["gold_t01_basic_sq"]["files"])
    assert A.check_task(TASKS["t01_basic_sq"], folder, refs)["pass"]
