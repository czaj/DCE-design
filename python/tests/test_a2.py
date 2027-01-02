"""The identification check (work package M6-A2): dcedesign.identify against dd_identify, message for message.

Reference: ``identify`` of every case in tests/reference/cases (none of them has a dependency), and
tests/reference/a2: specifications written to reach every branch of dd_identify (specs.json, with what
MATLAB says about them in identify.json) and MATLAB's rref for a few matrices (rref.json).
"""
import json
import math
import os

import numpy as np
import pytest

import reference as ref
import dcedesign
from dcedesign.cli import check_summary
from dcedesign.compile import compile_spec
from dcedesign.errors import DceError
from dcedesign.identify import all_tasks, identify, rat, require_identified, rref

A2 = os.path.join(ref.REF, "a2")
HAVE = os.path.isfile(os.path.join(A2, "identify.json")) and os.path.isfile(os.path.join(A2, "rref.json"))
need_cases = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")
need_a2 = pytest.mark.skipif(not HAVE, reason="tests/reference/a2 is missing: run dce_dev_reference in MATLAB")


def load(name):
    if not HAVE:
        return []
    with open(os.path.join(A2, name), encoding="utf-8") as f:
        return json.load(f)


ENTRIES = {e["id"]: e for e in load("identify.json")}
SPECS = {e["id"]: e for e in load("specs.json")}
RREF = load("rref.json")
CASES = [c for c in ref.case_ids() if "identify" in ref.case(c)]


def texts(v):
    """A list of texts as MATLAB's jsonencode writes a cell array (always a list; a text alone would be a mistake of the dump)."""
    assert isinstance(v, list)
    return v


def tasks_of(e):
    return ref.arr(e["D"]).astype(np.int64) - 1 if "D" in e else None


def warnings_of(advice):
    return [a["text"] for a in advice if a["topic"] == "parameters" and a["level"] == "warning"
            and (" is not identified by any design: " in a["text"] or " may not be identified: " in a["text"]
                 or " cannot be identified by any design: " in a["text"])]


# ---------------------------------------------------------------- the 65 cases
@need_cases
@pytest.mark.parametrize("cid", CASES)
def test_cases(cid):
    c = ref.case(cid)
    w = c["identify"]
    assert "error" not in w
    msg, stop = identify(compile_spec(c["compiledFrom"]))
    assert msg == texts(w["msg"])
    assert stop == texts(w["stop"])


@need_cases
@pytest.mark.parametrize("cid", [c for c in CASES if "error" not in ref.case(c)["check"]])
def test_cases_check(cid):
    """dce_check reports the messages as advice: warnings on 'parameters'."""
    c = ref.case(cid)
    assert warnings_of(dcedesign.check(c["spec"])["advice"]) == warnings_of(c["check"]["advice"])


# ---------------------------------------------------------------- specifications for every branch
@need_a2
def test_entries_complete():
    assert list(ENTRIES) == list(SPECS), "identify.json is not the dump of specs.json: run the dumper again"
    for e in ENTRIES.values():
        assert "error" not in e, (e["id"], e.get("error"))
    said = [e for e in ENTRIES.values() if e["msg"]]
    assert len(said) >= 20 and sum(bool(e["stop"]) for e in said) >= 10
    assert any(len(e["msg"]) == 2 and len(e["stop"]) == 1 for e in said)           # a certain and an uncertain dependency in one model
    assert any("cannot be identified by any design: its " in t for e in said for t in e["msg"])      # fewer observations than coefficients
    assert any("(a sample)" in t for e in said for t in e["msg"]) and any("(all of them)" in t for e in said for t in e["msg"])


@need_a2
@pytest.mark.parametrize("eid", list(ENTRIES))
def test_entry(eid):
    e = ENTRIES[eid]
    C = compile_spec(e["spec"])
    assert C.K == e["K"] and float(np.prod(np.asarray(C.L, dtype=float))) == e["possibleTasks"]
    msg, stop = identify(C, tasks_of(e))
    assert msg == texts(e["msg"])
    assert stop == texts(e["stop"])
    assert all(t in msg for t in stop)
    if "D" in e:
        assert stop == []                                                          # a subset is never a certificate


@need_a2
@pytest.mark.parametrize("eid", list(ENTRIES))
def test_entry_as_written(eid):
    """The specification as it is in specs.json (before MATLAB decoded and encoded it) reads the same."""
    e = ENTRIES[eid]
    s = SPECS[eid]
    D = np.asarray(s["D"], dtype=np.int64) - 1 if "D" in s else None
    msg, stop = identify(compile_spec(json.loads(json.dumps(s["spec"]))), D)
    assert (msg, stop) == (texts(e["msg"]), texts(e["stop"]))


@need_a2
@pytest.mark.parametrize("eid", [k for k, e in ENTRIES.items() if "checkAdvice" in e])
def test_entry_check(eid):
    """The warnings in the output of check, and in the summary that the command line prints in check mode."""
    e = ENTRIES[eid]
    want = warnings_of(e["checkAdvice"])
    assert want == texts(e["msg"])                                                 # dd_advice passes them on unchanged
    assert warnings_of(dcedesign.check(e["spec"])["advice"]) == want
    s = check_summary(e["spec"])
    assert [t for t in s["warnings"] if t in want] == want
    assert all("parameters (warning): " + t in s["advice"] for t in want)


@need_a2
@pytest.mark.parametrize("eid", [k for k, e in ENTRIES.items() if "D" not in e])
def test_entry_design_error(eid):
    """dce_design stops before it searches, with dce:search:notIdentified, exactly when the check is certain."""
    e = ENTRIES[eid]
    C = compile_spec(e["spec"])
    if not e["stop"]:
        assert "designError" not in e
        require_identified(C)
        return
    w = e["designError"]
    assert w["identifier"] == "dce:search:notIdentified"
    with pytest.raises(DceError) as got:
        require_identified(C)
    assert got.value.identifier == w["identifier"]
    assert got.value.message == w["message"]


@need_a2
def test_one_task_as_a_vector():
    e = ENTRIES["given_same_task"]
    C = compile_spec(e["spec"])
    D = tasks_of(e)
    assert identify(C, D[0]) == identify(C, D[:1]) == ([], [])                     # one task: fewer observations than coefficients
    assert identify(C, D[:0]) == ([], [])


@need_a2
def test_sample_is_matlabs():
    """More possible tasks than are listed: the 4000 random tasks are MATLAB's (seed 4711), so the count in the message agrees."""
    e = ENTRIES["sample_large"]
    assert e["possibleTasks"] > 2e4 and len(e["msg"]) == 1 and e["stop"] == []
    msg, _ = identify(compile_spec(e["spec"]))
    assert "feasible choice tasks that were checked (a sample)" in msg[0] and msg == e["msg"]


@need_a2
def test_single_column():
    """One design column: MATLAB lists every task once (ndgrid with one output returns the grid vector), and so does Python."""
    e = ENTRIES["one_column_soft"]
    C = compile_spec(e["spec"])
    assert C.K == 1 and all_tasks(C.L).shape == (3, 1)
    assert "in the 3 feasible choice tasks that were checked (all of them)" in e["msg"][0]
    assert identify(C)[0] == e["msg"]


@need_a2
def test_basis_of_the_null_space_does_not_matter(monkeypatch):
    """LAPACK may return any basis of the null space, and MATLAB's library is not numpy's. rref removes the difference:
    the messages stay MATLAB's when the null-space vectors are rotated at random and the rows of the regressors shuffled."""
    todo = [(compile_spec(e["spec"]), tasks_of(e), (e["msg"], e["stop"]), e["id"]) for e in ENTRIES.values()]
    svd = np.linalg.svd
    rng = np.random.default_rng(1)

    def other_basis(a, full_matrices=True):
        U, s, Vh = svd(a[rng.permutation(a.shape[0])], full_matrices=full_matrices)
        null = s <= 1e-9 * max(s[0], np.finfo(float).tiny)
        if null.any():
            Q, _ = np.linalg.qr(rng.standard_normal((int(null.sum()), int(null.sum()))))
            Vh = Vh.copy()
            Vh[null] = Q @ Vh[null]
        return U, s, Vh

    monkeypatch.setattr(np.linalg, "svd", other_basis)
    for _ in range(3):
        for C, D, want, eid in todo:
            assert identify(C, D) == want, eid


# ---------------------------------------------------------------- rref
@need_a2
@pytest.mark.parametrize("i", range(len(RREF)))
def test_rref(i):
    q = RREF[i]
    A = ref.arr(q["A"])
    tol = None if q["tol"] in (None, []) else float(q["tol"])
    R, jb = rref(A, tol, pivots=True)
    want = ref.arr(q["R"])
    assert R.shape == want.shape
    assert np.array_equal(jb, ref.idx(q["jb"])), "pivot columns"
    assert np.array_equal(R == 0, want == 0), "the same elements are exactly zero"
    assert ref.close(R, want, rtol=1e-13), ref.explain(R, want)


def test_rat():
    """Known values: MATLAB's documentation gives 355/113 for pi (22/7 with a tolerance of 0.01); simple fractions; for
    values that are not finite the convention of rat.m. These were not dumped: rat is compared with MATLAB through
    rref, whose reference matrices take the rational path in 12 of 27 cases."""
    N, D = rat(np.array([math.pi, 0.75, -0.5, 0.0, 1 / 3, 7.0]))
    assert np.array_equal(N, [355, 3, -1, 0, 1, 7]) and np.array_equal(D, [113, 4, 2, 1, 3, 1])
    N, D = rat(np.array([math.pi]), 1e-2)
    assert (N[0], D[0]) == (22, 7)
    N, D = rat(np.array([np.inf, -np.inf, np.nan]))
    assert np.array_equal(N, [1, -1, 0]) and np.array_equal(D, [0, 0, 0])


def test_all_tasks():
    assert np.array_equal(all_tasks([2, 3]), [[0, 0], [1, 0], [0, 1], [1, 1], [0, 2], [1, 2]])
    assert np.array_equal(all_tasks([3]), [[0], [1], [2]])
    for L in ([2, 2, 4, 2, 2, 4], [3, 1, 2], [5]):
        assert np.array_equal(all_tasks(L), ref.all_tasks(L))


# ---------------------------------------------------------------- what MATLAB cannot serve as a reference for
def test_emptied_row_is_skipped():
    """Regressors of 1e17 in one dependency next to another dependency: rref empties a row. MATLAB then stops with an
    error of its own (dd_identify.m, line 73: a division by an empty matrix); Python reports the other dependency."""
    u = "b_time*time + b_cost*cost + b_s*season"
    spec = {"alternatives": ["car", "bus"], "rows": 12, "scenario": ["season"],
            "attributes": {"time": [20, 30, 40], "cost": [2, 4, 6], "season": [0, 1]},
            "fixed": {"car": {"time": 1e17, "cost": 2e17}},
            "model": {"utility": {"car": "b_tc*time + b_cc*cost + b_s*season", "bus": u},
                      "priors": {"b_time": -0.04, "b_cost": -0.2, "b_s": 0.1, "b_tc": -1e-18, "b_cc": -1e-18}}}
    msg, stop = identify(compile_spec(spec))
    assert stop == [] and len(msg) == 1
    assert "(all of them) b_s has no variation between the alternatives." in msg[0]
