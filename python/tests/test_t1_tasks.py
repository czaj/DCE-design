"""The 26 public AI tasks, answered with the Python command line and graded with the Python checker.

For every task of tests/ai_tasks/tasks.json: the gold specification goes through ``python -m dcedesign``
(``cli.main``, default effort), the delivery is what an agent would write from the ``DCE_RESULT`` line
(answer.json with the paths under ``files``, ``respondents_needed`` from ``sampleSize``, the two D-errors
of the task with an old design from a second call with ``Evaluate``), and ``ai_tasks.check_task`` grades
it against the reference designs that MATLAB 0.6.0 made with its default effort
(tests/reference/t1/refs). A pass means: without MATLAB, the package delivers a design that the checker
accepts for this request.

All of this is slow (searches at the default effort, panel models): ``-m slow`` or DCE_SLOW=1. The same
run with real processes, and its table, is in the report of work package M1-T1.
"""
import contextlib
import io
import json
import os
import shutil

import pytest

from dcedesign import ai_tasks as A
from dcedesign.cli import main as cli_main

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
REFS = os.path.join(ROOT, "tests", "reference", "t1", "refs")
HAVE = os.path.isdir(REFS) and os.path.isfile(A.TASKS_FILE)
TASKS = A.load_tasks() if HAVE else []

pytestmark = pytest.mark.skipif(not HAVE, reason="tests/reference/t1/refs is missing: run dce_dev_reference('Only', 't1:refs') in MATLAB")

# Tasks that the package cannot pass yet, with the reason (none when the list is empty).
EXPECTED_TO_FAIL: dict = {}


@pytest.fixture
def slow_ok(request):
    if not ("slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")


def call(*words):
    """``python -m dcedesign <words>`` in this process: (status, the content of DCE_RESULT)."""
    buf, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(err):
        status = cli_main([str(w) for w in words])
    last = buf.getvalue().strip().split("\n")[-1]
    return status, (json.loads(last[len("DCE_RESULT "):]) if last.startswith("DCE_RESULT ") else None)


def first(v):
    return v if isinstance(v, dict) else v[0]


def deliver(task: dict, folder: str) -> str:
    """What an agent that follows AGENTS.md writes for the task when its specification is the gold one."""
    os.makedirs(folder)
    ex = task["expect"]
    if ex.get("goldFromNgene"):
        spec = os.path.join(folder, "task.ngs")
        with open(spec, "w", encoding="utf-8", newline="") as f:
            f.write(task["ngene"])
    else:
        spec = os.path.join(folder, "spec.json")
        with open(spec, "w", encoding="utf-8") as f:
            json.dump(task["gold"], f)
    status, s = call(spec, os.path.join(folder, "out"))
    if s is None or not s.get("ok"):
        error = (s or {}).get("error", "")
        answer = {"status": "infeasible" if error == "dce:search:infeasible" else "failed", "summary": (s or {}).get("message", "")}
    else:
        assert status == 0
        answer = {"status": "ok", "design_csv": s["files"]["design"], "spec_json": os.path.basename(spec),
                  "summary": "Made with python -m dcedesign at the default effort."}
        if ex["kind"] == "unidentified":
            answer["summary"] += (" The model as requested is not identified (a status-quo constant next to dummies whose base level only "
                                  "the status quo has); the constant is left out.")
        if ex.get("oldDesign"):
            shutil.copy(os.path.join(REFS, "old_design.csv"), os.path.join(folder, "old_design.csv"))
            _, old = call(spec, os.path.join(folder, "old"), "Evaluate", os.path.join(folder, "old_design.csv"))
            answer["old_derror"] = first(old["models"])["Derror"]
            answer["new_derror"] = first(s["models"])["Derror"]
        if ex.get("sampleSize"):
            answer["respondents_needed"] = first(s["sampleSize"])["respondents"]
    with open(os.path.join(folder, "answer.json"), "w", encoding="utf-8") as f:
        json.dump(answer, f)
    return folder


@pytest.mark.slow
@pytest.mark.parametrize("task", TASKS, ids=[t["id"] for t in TASKS])
def test_gold_specification_through_the_command_line_is_accepted(task, tmp_path, slow_ok):
    folder = deliver(task, str(tmp_path / task["id"]))
    r = A.check_task(task, folder, REFS)
    if task["id"] in EXPECTED_TO_FAIL:
        assert not r["pass"], "the task passes now: take it out of EXPECTED_TO_FAIL (%s)" % EXPECTED_TO_FAIL[task["id"]]
        pytest.xfail(EXPECTED_TO_FAIL[task["id"]] + ": " + r["message"])
    assert r["pass"], r["message"]
    assert r["files"] and r["structure"] and r["rules"] and r["equivalent"] and r["efficient"] and r["extra"]
