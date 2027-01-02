"""The command line of work package M7-C against dce_cli: the noise figure, and the options of the simulation.

Reference: tests/reference/m7c/cli.json, in the format of o2/cli.json (o2_reference.py replays a run). Designs are
evaluated, not searched, and the draws are Halton draws, so that with MATLAB's uniform random numbers
(``_MatlabStream``) everything that is printed and written is MATLAB's.
"""
import importlib
import json
import os

import pytest

import m7c_helpers as m7c
import o2_reference as o2
import reference as ref
from test_o2_cli import summaries

pytestmark = pytest.mark.skipif(not m7c.have("cli"), reason="tests/reference/m7c is missing: run dce_dev_reference('Only', '^m7c') in MATLAB")

RUNS = m7c.load("cli")["runs"] if m7c.have("cli") else []
GOOD = [r for r in RUNS if not r["error"]]
BAD = [r for r in RUNS if r["error"]]


@pytest.fixture
def matlab_stream(monkeypatch):
    sim = importlib.import_module("dcedesign.simulate")     # the module (dcedesign.simulate is the function)
    monkeypatch.setattr(sim, "_Stream", sim._MatlabStream)


@pytest.mark.parametrize("rec", GOOD, ids=[r["id"] for r in GOOD])
def test_run(rec, tmp_path, matlab_stream):
    """DCE_RESULT, the lines printed and the files of a run. The mixed logit is estimated by two optimisers: 1e-7."""
    done = o2.replay(rec, tmp_path)
    assert done.code == 0, done.err
    assert done.lines[-1].startswith(o2.PREFIX)
    m, p = summaries(rec, done)
    assert list(p) == list(m)
    assert list(p["files"]) == list(m["files"])
    diff = o2.compare(m, p, shape=("seconds",), text=o2.mask_text, rel=1e-7 if "mxl" in rec["id"] else 1e-9)
    assert not diff, str(diff)
    # the lines on the files, in MATLAB's order
    saved = [x for x in o2.saved_lines(o2.matlab_text(rec, rec["printed"])) if not x.startswith("Result struct saved to: ")]
    assert o2.saved_lines(o2.python_text(done, done.out)) == saved
    assert done.files == [f for f in rec["files"] if not f.endswith(".mat")]
    want = o2.matlab_texts(rec)
    for name in done.files:
        if name.endswith((".csv", "_report.txt")):          # the simulated choices, the design, the report
            a, b = o2.matlab_text(rec, want[name]), o2.python_text(done, done.texts[name])
            assert o2.mask_text(a) == o2.mask_text(b), name
    if "verbose" in [str(a).lower() for a in rec["args"]]:
        line = [x for x in done.lines if x.startswith("Noise of the simulated panel criterion: ")]
        same = [x for x in rec["printed"].splitlines() if x.startswith("Noise of the simulated panel criterion: ")]
        assert len(line) == len(same) == 1 and line[0].split(", ")[0] == same[0].split(", ")[0]


@pytest.mark.parametrize("rec", BAD, ids=[r["id"] for r in BAD])
def test_failure(rec, tmp_path):
    """Identifier, message and the failure line; nothing is written and what was there stays."""
    done = o2.replay(rec, tmp_path)
    assert done.code == 1
    m, p = summaries(rec, done)
    assert p == m and p["error"] == rec["error"]["identifier"]
    assert done.files == [f["name"] for f in rec["pre"]]


def test_simulated_choices_file(tmp_path):
    """Without MATLAB's stream: the file holds the choices of the first replication, one choice per respondent and task."""
    rec = next(r for r in RUNS if r["id"] == "truth_data_seed")
    done = o2.replay(rec, tmp_path)
    s = done.summary
    assert s["seed"] == s["simulation"]["seed"] == 7 and os.path.basename(s["files"]["simulated"]) == "survey_simulated.csv"
    head, rows = done.texts["survey_simulated.csv"].splitlines()[0], done.texts["survey_simulated.csv"].splitlines()[1:]
    assert head == "Respondent,Block,Task,Alternative,Chosen,quality,access,cost"
    assert len(rows) == 60 * 6 * 3 and sum(int(r.split(",")[4]) for r in rows) == 60 * 6
    assert [q["Truth"] for q in s["simulation"]["parameters"]] == [0.6, 0.5, -0.08, 0.3]
    assert json.loads(rec["line"])["simulation"]["parameters"][2]["Truth"] == -0.08 and ref.close(s["objective"], json.loads(rec["line"])["objective"])
