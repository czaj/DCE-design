"""The command line with correlated priors and the ``Update`` mode against dce_cli.

Reference: tests/reference/m7d/cli.json, in the format of o2/cli.json (o2_reference.py replays a run). Halton draws;
where a design is searched its tasks are MATLAB's, and the blocks are the package's own (test_o2_cli.py).
"""
import importlib
import json

import pytest

import m7d_helpers as m7d
import o2_reference as o2
import reference as ref
from dcedesign import cli
from test_o2_cli import SHAPE_BLOCKS, check_with_matlabs_blocks, summaries

pytestmark = pytest.mark.skipif(not m7d.have("cli"), reason="tests/reference/m7d is missing: run dce_dev_reference('Only', '^m7d') in MATLAB")

RUNS = m7d.runs("cli")
GOOD = [r for r in RUNS if not r["error"]]
BAD = [r for r in RUNS if r["error"]]


@pytest.fixture
def matlab_stream(monkeypatch):
    sim = importlib.import_module("dcedesign.simulate")
    monkeypatch.setattr(sim, "_Stream", sim._MatlabStream)


@pytest.mark.parametrize("rec", GOOD, ids=[r["id"] for r in GOOD])
def test_run(rec, tmp_path, matlab_stream):
    same_run(rec, tmp_path)


def same_run(rec: dict, tmp_path) -> None:
    """The recorded run made here: the DCE_RESULT line, what is printed about files, and the files."""
    done = o2.replay(rec, tmp_path)
    assert done.code == 0, done.err
    m, p = summaries(rec, done)
    assert list(p) == list(m)
    if "mxlCheck" in m and o2.matlab_texts(rec) and any(done.texts[n].replace("\r\n", "\n") != t.replace("\r\n", "\n")
                                                        for n, t in o2.matlab_texts(rec).items() if n.endswith("_design.csv")):
        # blocks of its own: the mixed logit check depends on them, and is compared for MATLAB's blocks
        check_with_matlabs_blocks(rec, tmp_path)
        for s in (m, p):
            s["advice"] = [a for a in s["advice"] if "Mixed logit check" not in a]
            del s["mxlCheck"]
    diff = o2.compare(m, p, shape=("seconds",) + tuple(k for k in SHAPE_BLOCKS if k != "mxlCheck"), text=o2.mask_text)
    # remarks on the blocks belong to the blocking, which is not MATLAB's
    diff = [d for d in diff if not (d[0].startswith("advice") and "blocks (" in str(d[1]) + str(d[2]))]
    assert not diff, str(diff)
    saved = [x for x in o2.saved_lines(o2.matlab_text(rec, rec["printed"])) if not x.startswith("Result struct saved to: ")]
    assert o2.saved_lines(o2.python_text(done, done.out)) == saved
    assert done.files == [f for f in rec["files"] if not f.endswith(".mat")]
    want = {**o2.matlab_texts(rec), **{t["name"]: t["text"] for t in rec["texts"] if t["name"].endswith("_spec.json")}}
    for name in done.files:
        if name.endswith(("_spec.json", "_update.txt")):        # character for character, line ends included
            assert done.texts[name] == want[name], name
        elif name.endswith("_design.csv"):
            assert o2.tasks(done.texts[name]) == o2.tasks(want[name])


@pytest.mark.parametrize("rec", BAD, ids=[r["id"] for r in BAD])
def test_failure(rec, tmp_path):
    """Identifier, message and the failure line; nothing is written and what was there stays."""
    done = o2.replay(rec, tmp_path)
    assert done.code == 1
    m, p = summaries(rec, done)
    assert p == m and p["error"] == rec["error"]["identifier"]
    assert done.files == [f["name"] for f in rec["pre"]]


def test_written_specification_is_the_one_used(tmp_path):
    """``files.spec`` read again is the specification of the result: the same hash, and the same D-error of the design."""
    import dcedesign

    rec = next(r for r in RUNS if r["id"] == "update")
    done = o2.replay(rec, tmp_path)
    s = json.loads(done.line)
    assert dcedesign.check(s["files"]["spec"])["specHash"] == s["specHash"]
    r = dcedesign.evaluate(s["files"]["spec"], s["files"]["design"], Verbose=0, DrawType="halton", EvalBayesDraws=256)
    assert ref.close(r["models"][0]["Derror"], s["update"]["comparison"]["DerrorNew"], rtol=1e-12)


def test_words():
    """Values of the options of the update as words of a command line."""
    words = ["s.json", "out", "Update", "1.json", "Model", "[1,2]", "Priors", "fixed", "Partial", "1", "Search", "false", "SEMultiplier", "2", "Map", "7"]
    pairs = cli.parse_argv(words)[2]
    assert dict(zip(pairs[::2], pairs[1::2])) == {"Update": "1.json", "Model": [1, 2], "Priors": "fixed", "Partial": True, "Search": False,
                                                 "SEMultiplier": 2, "Map": "7"}
    assert cli.convert("Model", "[MNL, MXL]") == ["MNL", "MXL"] and cli.convert("Model", "MNL") == "MNL" and cli.convert("Model", "2") == 2
