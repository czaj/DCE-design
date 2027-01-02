"""dcedesign.selftest: the checks a user runs after installing the package.

The self-test compares with numbers of MATLAB that live inside the package
(``dcedesign/_selftest_data.py``). Here: that this module is what
``t1_pins.py`` writes from MATLAB's file (tests/reference/t1/selftest.json),
that every check passes, how the lines look, that a wrong number makes a
check fail, and the entry ``python -m dcedesign selftest``.

The default run takes the quick self-test (without the search for a panel
model and without a process of its own); ``-m slow`` or DCE_SLOW=1 runs all.
"""
import copy
import os
import subprocess
import sys

import pytest

import importlib

import dcedesign
import t1_pins
from dcedesign import _selftest_data

st = importlib.import_module("dcedesign.selftest")       # the module: dcedesign.selftest itself is the function

HAVE = os.path.isfile(t1_pins.SOURCE)


@pytest.fixture
def slow_ok(request):
    if not ("slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")


@pytest.fixture(scope="module")
def quick_run():
    """One quick self-test for the tests of this file: (rows, what it printed)."""
    import contextlib
    import io

    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rows = dcedesign.selftest("quick")
    return rows, buf.getvalue()


@pytest.mark.skipif(not HAVE, reason="tests/reference/t1/selftest.json is missing")
def test_the_numbers_in_the_package_are_matlabs():
    """The module is what t1_pins.py writes from MATLAB's file: nothing was typed or computed in Python."""
    import json

    with open(t1_pins.SOURCE, "r", encoding="utf-8") as f:
        S = json.load(f)
    want = t1_pins.text(t1_pins.build(S))
    with open(t1_pins.TARGET, "r", encoding="utf-8") as f:
        assert f.read().replace("\r\n", "\n") == want
    assert S["toolbox"] == _selftest_data.PINS["toolbox"] == dcedesign.__version__


def test_quick_selftest_passes(quick_run):
    rows, printed = quick_run
    failed = [(r["group"], r["check"], r["detail"]) for r in rows if not r["pass"]]
    assert not failed, failed
    assert len(rows) >= 70
    assert all(list(r) == ["group", "check", "pass", "detail"] for r in rows)
    groups = [r["group"] for r in rows]
    for g in ("benchmark", "evaluation", "check", "search", "blocking", "designs", "ngene", "simulation", "output", "mxlcheck", "errors", "cli"):
        assert g in groups, g


def test_lines_as_dce_selftest_prints_them(quick_run):
    rows, printed = quick_run
    lines = printed.rstrip("\n").split("\n")
    assert len(lines) == len(rows) + 2 and lines[-2] == ""
    for ln, r in zip(lines, rows):
        assert ln.startswith("PASS  %-12s %s" % (r["group"], r["check"]))
        assert ln.endswith("  [%s]" % r["detail"]) if r["detail"] else ln.endswith(r["check"])
    import re

    assert re.fullmatch(r"%d checks, 0 failed, \d+ s" % len(rows), lines[-1])


def test_every_public_function_is_used():
    """The self-test calls every public function at least once (read from its source).

    A function that a later version adds to the package is not in this list: give it a check in the
    self-test and add its name here.
    """
    with open(st.__file__, "r", encoding="utf-8") as f:
        src = f.read()
    public = ("check", "design", "evaluate", "simulate", "export", "report", "block", "full", "orthogonal", "ngene", "read_ngd", "advise", "update")
    assert set(public) <= set(dcedesign.__all__)
    for name in public:
        call = {"orthogonal": "orth(", "full": "full_factorial("}.get(name, name + "(")
        assert call in src, name


def _wrong(P):
    """Numbers of the package that are 0.001% off, a share that is 1e-9 off, another identifier, a design 2% better than any."""
    P = copy.deepcopy(P)
    ev = {q["name"]: q for q in P["evaluate"]}
    assert P["evaluate"][0]["name"] == "mnl" and P["design"][0]["name"] == "pilot" and P["check"][0]["name"] == "pilot"
    ev["mnl"]["result"]["models"][0]["Derror"] *= 1 + 1e-5
    ev["bayes_mean"]["result"]["models"][0]["bayes"]["q95"] *= 1 + 1e-5
    ev["panel_simulated"]["result"]["probabilities"][0][0] += 1e-7
    P["design"][0]["result"]["objective"] /= 1.02
    P["design"][0]["result"]["values"][0][0] = 1 - P["design"][0]["result"]["values"][0][0]
    P["check"][0]["check"]["feasibleShare"] += 1e-9
    P["check"][1]["check"]["models"][0]["reading"][0] += " "
    P["errors"][0]["identifier"] = "dce:spec:rows"
    P["errors"][1]["message"] = P["errors"][1]["message"].replace("required", "needed")
    return P


def test_a_wrong_number_fails_its_check(tmp_path):
    """The sections without a search, with wrong numbers put in: exactly the checks that read them fail."""
    P = _wrong(_selftest_data.PINS)
    T = st._Checks(False)
    st._evaluations(T, P)
    st._checks_of_specifications(T, P)
    st._errors(T, P, str(tmp_path))
    failed = [r["check"] for r in T.rows if not r["pass"]]
    assert len(failed) == 7, failed
    for part in ("Multinomial logit, fixed priors", "mean over 2048 Halton draws", "simulated choice sequences", "Specification 'pilot': columns",
                 "Specification 'labelled': the reading", "unknown field: ", "rows missing: "):
        assert any(part in c for c in failed), part
    assert sum(1 for r in T.rows if r["pass"]) > 45


@pytest.mark.slow
def test_a_wrong_design_fails_its_checks(monkeypatch, capsys, slow_ok):
    """The whole quick self-test with the wrong numbers: also the search and the command line say so."""
    monkeypatch.setattr(_selftest_data, "PINS", _wrong(_selftest_data.PINS))
    rows = dcedesign.selftest(Quick=True, Verbose=False)
    assert capsys.readouterr().out == ""
    failed = [r["check"] for r in rows if not r["pass"]]
    assert len(failed) == 10, failed
    assert any("Seed 1 returns the design that MATLAB finds" in c for c in failed)
    assert any("The command line returns the objective" in c for c in failed)
    assert any(c.startswith("Check true") for c in failed)


def test_a_defect_of_the_package_is_a_failed_check(monkeypatch, tmp_path):
    """A function that raises ends its section with one failed check; the other sections run."""
    def broken(*a, **k):
        raise RuntimeError("no blocks today")

    monkeypatch.setattr(importlib.import_module("dcedesign.block"), "block", broken)
    T = st._Checks(False)
    st._other_designs(T, _selftest_data.PINS)
    st._errors(T, _selftest_data.PINS, str(tmp_path))
    failed = [r for r in T.rows if not r["pass"]]
    assert sorted(r["group"] for r in failed) == ["blocking", "errors"], failed
    assert "could not be finished" in failed[0]["check"] and "RuntimeError: no blocks today" in failed[0]["detail"]
    assert failed[1]["check"].startswith("block B") and failed[1]["detail"] == "python:RuntimeError"
    assert [r["group"] for r in T.rows if r["pass"]].count("designs") == 4


def test_options():
    with pytest.raises(dcedesign.DceError) as e:
        dcedesign.selftest(Fast=True)
    assert e.value.identifier == "dce:options:unknown"
    with pytest.raises(dcedesign.DceError):
        dcedesign.selftest("all")
    assert st.main(["nosuch"]) == 2


def test_entry_of_the_command_line(monkeypatch, capsys):
    """``python -m dcedesign selftest quick`` goes to selftest.main: status 0 when all pass, 1 when a check fails."""
    seen = []

    def fake(*args, **options):
        seen.append(args)
        return [{"group": "g", "check": "c", "pass": len(seen) == 1, "detail": ""}]

    monkeypatch.setattr(st, "selftest", fake)
    assert st.main(["quick"]) == 0 and st.main([]) == 1
    assert seen == [("quick",), ()]


@pytest.mark.slow
def test_whole_selftest_in_a_process_of_its_own(slow_ok):
    """``python -m dcedesign selftest``: every check passes, status 0; the time is printed (see the report of M1-T1)."""
    env = dict(os.environ)
    env["PYTHONPATH"] = os.path.dirname(os.path.dirname(os.path.abspath(dcedesign.__file__)))
    p = subprocess.run([sys.executable, "-m", "dcedesign", "selftest"], capture_output=True, text=True, env=env, timeout=1800)
    lines = p.stdout.strip().split("\n")
    assert p.returncode == 0, p.stdout[-3000:] + p.stderr[-3000:]
    assert " 0 failed, " in lines[-1] and not [ln for ln in lines if ln.startswith("FAIL")]
    assert any("Panel mixed logit: a design as good as MATLAB's" in ln for ln in lines)
    assert any("A process of its own" in ln for ln in lines)
