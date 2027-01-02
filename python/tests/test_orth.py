"""dcedesign.orthogonal against dce_orthogonal (work package M4-O1).

Reference numbers: tests/reference/orth/orthogonal.json, written by refOrth of dce_dev_reference.m for the
calls of tests/reference/orth/calls.json (the whole result of dce_orthogonal with its report, or its error),
and the cases orthogonal and task_t16_orthogonal of tests/reference/cases and designs.

What is compared, by kind of call:

* no blocks, or blocks that are a column of the array: every field of the result, the design row for row.
  The array search and the row orders of a sequential design take MATLAB's random numbers (MatlabMT), so a
  seed gives MATLAB's design;
* blocks from dce_block: the search of dcedesign.block is as good as MATLAB's, not the same. With a stand-in
  that returns the blocks MATLAB found, every field is compared; with the search of the package, what does
  not depend on the blocks and the quality of the blocks.
"""
import json
import math

import numpy as np
import pytest

import orth_helpers as oh
import reference as ref
from dcedesign._matlab import MatlabMT
from dcedesign.cli import convert, main
from dcedesign.compile import compile_spec
from dcedesign.errors import DceError
from dcedesign.orthogonal import _best_order, oa_rows, orthogonal
from dcedesign.regressors import values
from dcedesign.report import report

pytestmark = pytest.mark.skipif(not oh.have(), reason="tests/reference/orth is missing: run dce_dev_reference in MATLAB")

CALLS = oh.calls()
ERRORS = [i for i, c in CALLS.items() if "error" in c]
RESULTS = [i for i, c in CALLS.items() if "result" in c]
SEARCHED = [i for i in RESULTS if CALLS[i]["result"]["blocking"] and not CALLS[i]["result"]["search"]["blockInArray"]]  # blocks of dce_block
EXACT = [i for i in RESULTS if i not in SEARCHED]
SEQUENTIAL = [i for i in RESULTS if CALLS[i]["result"]["search"]["type"] == "sequential"]
# Calls in which MATLAB stops with an error of its own. None since 0.6.0: spec.rows and spec.blocks are checked before
# they are used (dd_specint), with the messages of the compiler.
MATLABS_OWN: dict = {}


def test_reference_reaches_every_branch():
    """What the calls of the reference cover (so that a change of calls.json cannot quietly drop a branch)."""
    s = {i: CALLS[i]["result"]["search"] for i in RESULTS}
    assert len(RESULTS) >= 80 and len(ERRORS) >= 25 and len(SEARCHED) >= 10
    assert sum(v["type"] == "sequential" for v in s.values()) >= 30
    assert sum(v["blockInArray"] for v in s.values()) >= 10
    assert sum(not v["orthogonal"] for v in s.values()) >= 6
    assert any(v["blockInArray"] and v["type"] == "sequential" for v in s.values())
    assert any(not v["orthogonal"] and v["type"] == "sequential" for v in s.values())
    assert any(not v["orthogonal"] and CALLS[i]["result"]["blocking"] for i, v in s.items())
    assert any(v["rows"] != v["rowsRequested"] and "rows" in CALLS[i]["spec"] for i, v in s.items())
    assert {CALLS[i]["error"]["identifier"] for i in ERRORS if i not in MATLABS_OWN} == {
        "dce:orthogonal:type", "dce:orthogonal:rows", "dce:options:value", "dce:options:unknown", "dce:spec:unknownField",
        "dce:spec:blocks", "dce:spec:rows"}
    assert any(not CALLS[i]["result"]["checks"]["identified"] for i in RESULTS)
    assert any(CALLS[i]["result"]["models"][0]["bayes"] for i in RESULTS)
    assert any(CALLS[i]["result"]["models"][0]["type"] == "rp" for i in RESULTS)
    assert any(len(CALLS[i]["result"]["models"]) == 2 for i in RESULTS)
    assert sorted({CALLS[i]["result"]["rows"] for i in RESULTS}) == [3, 4, 6, 8, 9, 12, 16, 18, 24, 36, 72, 144]


# ---------------------------------------------------------------------------- the row arithmetic
def test_row_arithmetic():
    """step, the first suitable number of rows and the default MaxRows (dce_orthogonal.m:122-132); examples of the self-test."""
    assert oa_rows([3, 3, 2, 3, 3, 2], 12) == (36, 36)             # dce_selftest.m:750, default MaxRows 144
    assert oa_rows([3, 3, 2], 12) == (18, 18)                      # sequential
    assert oa_rows([4, 2, 4, 2], 2) == (16, 16)                    # dce_selftest.m:1185
    assert oa_rows([3] * 8, 20) == (9, 27)                         # dce_selftest.m:1093, default MaxRows 36
    assert oa_rows([3, 2, 4, 3, 2, 4], 24) == (144, 144)
    assert oa_rows([2, 2, 2], 7) == (4, 8) and oa_rows([2, 2, 2], 8) == (4, 8) and oa_rows([2, 2, 2], 8.5) == (4, 12)
    assert oa_rows([5], 2) == (5, 5) and oa_rows([], 7) == (1, 7)
    assert oa_rows([2, 3], math.inf) == (6, math.inf)


@pytest.mark.parametrize("cid", RESULTS)
def test_rows_of_the_reference(cid):
    """The number of rows MATLAB used follows from the columns of the array, the rows asked for and the parameters."""
    c = CALLS[cid]
    w = c["result"]
    s = w["search"]
    spec = dict(c["spec"])
    with np.errstate(over="ignore"):                # a panel model counts alternatives^rows choice sequences
        C0 = compile_spec({**{k: v for k, v in spec.items() if k not in ("frequency", "blocks", "type", "start")}, "rows": 1e6, "balance": "none"})
    L = np.asarray(C0.L)
    alt = np.asarray(C0.colAlt)
    if s["type"] == "sequential":
        first = alt[alt >= 0][0]
        Lv = L[(alt < 0) | (alt == first)]
    else:
        Lv = L
    wanted = s["rowsRequested"]
    assert wanted == (spec["rows"] if "rows" in spec else 2)
    step, S0 = oa_rows(Lv, max(wanted, math.ceil(max(m.Pt for m in C0.model) / (C0.J - 1))))
    assert w["rows"] % step == 0 and w["rows"] >= S0
    opts = {k.lower(): v for k, v in c["options"].items()}
    assert w["rows"] <= opts.get("maxrows", max(4 * step, S0))
    if s["orthogonal"]:
        assert s["construction"].endswith("for %d columns (levels %s)" % (Lv.size, " ".join(str(v) for v in Lv)))
        if opts.get("tries", 20) >= 20:
            # found at the first size that can hold the columns at all (an array has at least 1 + sum(L - 1) rows)
            assert w["rows"] == step * max(S0 // step, math.ceil((1 + int(np.sum(Lv - 1))) / step))


# ---------------------------------------------------------------------------- the cases of the corpus
@pytest.mark.parametrize("cid", ["orthogonal", "task_t16_orthogonal"])
def test_case(cid):
    """The design that dce_design made for the case (tests/reference/designs): the same rows and blocks."""
    c = ref.case(cid)
    g = ref.design_file(cid)
    r = oh.dispatch(c["spec"], {"Verbose": 0})
    assert np.array_equal(oh.design_values(r), ref.arr(g["values"])) and np.array_equal(r["blocks"], ref.vec(g["blocks"]))
    assert r["rows"] == g["rows"] == 36 and r["notes"] == g["notes"]
    oh.same_search(r["search"], g["search"])
    assert ref.close(r["objective"], g["objective"])
    assert ref.close([m["criterion"] for m in r["models"]], ref.vec(g["criterion"]))
    assert ref.close([m["Derror"] for m in r["models"]], ref.vec(g["Derror"]))
    b, wb = r["blocking"], g["blocking"]
    assert list(b.keys()) == list(wb.keys()) and b["Psi"] == 100 and np.array_equal(b["blockSizes"], wb["blockSizes"])
    assert b["extremeColumns"] == wb["extremeColumns"] and b["extremesOK"] is wb["extremesOK"] and b["absentLevels"] == 0
    w = c["designs"][0]["result"]                   # the same tasks through dce_evaluate
    assert np.array_equal(r["levels"], ref.arr(w["levels"]).astype(int) - 1)
    for f in ("probabilities", "meanShare", "maxProbability", "utilityBalance", "levelCounts"):
        assert ref.close(r[f], ref.arr(w[f]) if ref.is_arr(w[f]) else w[f], rtol=1e-12), f
    assert ref.close(r["models"][0]["information"], ref.arr(w["models"][0]["information"]), rtol=1e-12)
    assert max(np.max(np.abs(r["correlations"] - np.eye(6))), r["search"]["maxCorrelation"]) < 1e-12
    assert r["specHash"] == c["check"]["specHash"]


# ---------------------------------------------------------------------------- the calls of tests/reference/orth
@pytest.mark.parametrize("cid", ERRORS)
def test_error(cid):
    c = CALLS[cid]
    with pytest.raises(DceError) as err:
        oh.run(c)
    if cid in MATLABS_OWN:
        assert c["error"]["identifier"].startswith("MATLAB:") and err.value.identifier == MATLABS_OWN[cid]
        return
    assert err.value.identifier == c["error"]["identifier"]
    assert err.value.message == c["error"]["message"]


@pytest.mark.parametrize("cid", EXACT)
def test_same_design_as_matlab(cid):
    """No blocks, or blocks in the array: every field as in MATLAB, the design row for row, and the same report."""
    c = CALLS[cid]
    r, _ = oh.python_result(cid)
    oh.same_result(r, c["result"])
    oh.same_report(report(r), c["result"]["report"], c["result"])


@pytest.mark.parametrize("cid", SEARCHED)
def test_with_matlabs_blocks(cid, monkeypatch):
    """Blocks as dce_block found them in MATLAB, through a stand-in for the search: then every field is as in MATLAB."""
    c = CALLS[cid]
    w = c["result"]
    seen = oh.matlabs_blocks(monkeypatch, w)
    r = oh.run(c)
    oh.same_result(r, w)
    oh.same_report(report(r), w["report"], w)
    (V, B, opts), = seen                            # one search, called as dce_orthogonal.m:228
    assert B == max(ref.vec(w["blocks"])) and V.shape == (w["rows"], len(w["columns"]))
    assert sorted(opts) == ["Extremes", "Iterations", "Names", "Restarts", "Seed", "Verbose"]
    assert list(opts["Extremes"]) == [w["columns"].index(n) for n in w["blocking"]["extremeColumns"]]       # 0-based columns
    assert opts["Names"] == w["columns"] and opts["Verbose"] is False and opts["Seed"] == w["seed"]
    want = {k.lower(): v for k, v in c["options"].items()}.get("blockrestarts", 30)
    assert opts["Restarts"] == want and opts["Iterations"] == max(1000, 20 * w["rows"])
    if "plain" in c:                                # the design that went into the search is the one without blocks
        assert np.array_equal(V, ref.arr(CALLS[c["plain"]]["result"]["values"]))
    if cid in oh.sequences():                       # or the second array that dd_oa returned on that stream in MATLAB
        A = ref.arr(oh.sequences()[cid]["calls"][1]["A"]).astype(int) - 1
        assert np.array_equal(V, values(compile_spec({**c["spec"], "rows": w["rows"], "balance": "none"}), A))


@pytest.mark.parametrize("cid", [i for i in SEARCHED if "plain" in CALLS[i]])
def test_matlabs_design_before_blocking(cid):
    """In MATLAB too the blocked design is the design without blocks, its rows sorted by block (same random numbers)."""
    w, p = CALLS[cid]["result"], CALLS[CALLS[cid]["plain"]]["result"]
    assert not p["blocking"] and p["rows"] == w["rows"]
    assert oh.blocks_before_sorting(ref.arr(p["values"]), ref.arr(w["values"]), ref.vec(w["blocks"])) is not None
    assert ref.close(w["objective"], p["objective"], rtol=1e-12)


@pytest.mark.parametrize("cid", SEARCHED)
def test_blocks_of_the_package(cid):
    """The blocks of dcedesign.block itself: what does not depend on them is MATLAB's, and they are about as balanced."""
    c = CALLS[cid]
    w = c["result"]
    r, _ = oh.python_result(cid)
    assert r["rows"] == w["rows"] and r["notes"] == w["notes"] and r["specHash"] == w["specHash"]
    oh.same_search(r["search"], w["search"])
    sizes = ref.vec(w["blocking"]["blockSizes"]).astype(int)
    assert np.array_equal(r["blocks"], np.repeat(np.arange(1, sizes.size + 1), sizes))      # sorted by block, sizes as MATLAB's
    V, Vm = oh.design_values(r), ref.arr(w["values"])
    assert sorted(map(tuple, V.tolist())) == sorted(map(tuple, Vm.tolist()))               # the same tasks
    if "plain" in c:                                # rows of a block stay in the order of the design before blocking
        assert oh.blocks_before_sorting(ref.arr(CALLS[c["plain"]]["result"]["values"]), V, r["blocks"]) is not None
    for f in ("objective", "utilityBalance", "meanShare"):
        assert ref.close(r[f], ref.arr(w[f]) if ref.is_arr(w[f]) else w[f], rtol=1e-10), f
    assert ref.close(r["levelCounts"], ref.arr(w["levelCounts"]), rtol=0)
    assert ref.close(r["correlations"], ref.arr(w["correlations"]), rtol=1e-10, atol=1e-12)
    b, wb = r["blocking"], w["blocking"]
    assert list(b.keys()) == list(wb.keys()) and b["extremeColumns"] == wb["extremeColumns"]
    assert np.array_equal(b["blockSizes"], sizes) and b["Psi"] <= b["PsiBound"] + 1e-9 and ref.close(b["PsiBound"], wb["PsiBound"])
    assert b["informationShare"] is None and b["leaveOneBlockOut"] is None
    # as good as MATLAB's blocks, by the measure of the blocking tests (test_b1_search.py)
    assert b["absentLevels"] <= wb["absentLevels"] + 1
    if b["absentLevels"] >= wb["absentLevels"]:
        assert b["Psi"] >= wb["Psi"] - 5
    if cid in SEARCHED[:3]:
        again = oh.run(c)                           # the same design and blocks for the same seed
        assert np.array_equal(r["blocks"], again["blocks"]) and np.array_equal(r["levels"], again["levels"])


# ---------------------------------------------------------------------------- what an orthogonal design is
@pytest.mark.parametrize("cid", RESULTS)
def test_properties(cid):
    """Level balance, zero correlations, balanced blocks: asserted on the Python result (its design is checked elsewhere)."""
    properties(oh.python_result(cid)[0], CALLS[cid])


@pytest.mark.parametrize("seed", [11, 12, 13])
def test_properties_other_seeds(seed):
    """The same for seeds that are not in the reference: an array is found, and the design has its properties."""
    for cid in ("selftest_sim", "selftest_seq", "blocks_in_array", "seq_blocks_in_array", "sim_labelled", "seq_blocks4_in_array",
                "seq_three_alternatives", "sim_scenario_plain"):
        c = CALLS[cid]
        r = oh.run(c, Seed=seed)
        w = c["result"]
        assert r["search"]["orthogonal"] and r["rows"] == w["rows"] and r["search"]["blockInArray"] == w["search"]["blockInArray"]
        assert r["search"]["construction"] == w["search"]["construction"] and r["seed"] == seed
        assert not np.array_equal(r["levels"], ref.arr(w["levels"]).astype(int) - 1)       # another seed, another design
        properties(r, c)


def properties(r: dict, c: dict) -> None:
    """What holds for the result of a call, whatever array the search found."""
    s = r["search"]
    D = r["levels"]
    S, K = D.shape
    C0 = compile_spec({**{k: v for k, v in c["spec"].items() if k not in ("frequency", "blocks", "type", "start")}, "rows": S, "balance": "none"})
    L = np.asarray(C0.L)
    alt = np.asarray(C0.colAlt)
    for k in range(K):                              # every level equally often, with or without an array
        assert np.array_equal(np.bincount(D[:, k], minlength=L[k]), np.full(L[k], S // L[k]))
    if s["type"] == "simultaneous":
        groups = [np.arange(K)]
    else:
        alts = [a for a in dict.fromkeys(alt[alt >= 0].tolist())]
        groups = [np.flatnonzero(alt == a) for a in alts]
        groups[0] = np.concatenate([np.flatnonzero(alt < 0), groups[0]])
        first = D[:, groups[0][alt[groups[0]] >= 0]]
        for g in groups[1:]:                        # the other alternatives hold the rows of the first in another order
            assert sorted(map(tuple, D[:, g].tolist())) == sorted(map(tuple, first.tolist()))
    for g in groups:
        assert oh.is_orthogonal(D[:, g], L[g]) is s["orthogonal"]
        cr = np.abs(r["correlations"][np.ix_(g, g)] - np.eye(g.size))
        if s["orthogonal"]:
            assert np.nanmax(cr, initial=0) < 1e-12
    worst = max(float(np.nanmax(np.abs(r["correlations"][np.ix_(g, g)] - np.eye(g.size)), initial=0)) for g in groups)
    assert abs(s["maxCorrelation"] - worst) < 1e-12 and (s["maxCorrelation"] < 1e-12) == s["orthogonal"]
    assert s["ordersTried"] == ({k.lower(): v for k, v in c["options"].items()}.get("orders", 200) if s["type"] == "sequential" else 0)
    if s["blockInArray"]:
        y = r["blocks"]
        B = int(y.max())
        assert r["blocking"]["Psi"] == 100 and r["blocking"]["absentLevels"] == 0 and np.all(r["blocking"]["blockSizes"] == S // B)
        for k in range(K):                          # every level equally often in every block, in every alternative
            for b in range(1, B + 1):
                assert np.array_equal(np.bincount(D[y == b, k], minlength=L[k]), np.full(L[k], S // (B * L[k])))
        assert "The blocks are a column of the orthogonal array: every level appears equally often in every block." in r["notes"]
    assert (r["blocking"] is None) == (int(r["blocks"].max()) == 1)
    assert r["spec"]["type"] == ("orthogonal-sequential" if s["type"] == "sequential" else "orthogonal")
    assert r["spec"].get("rows") == c["spec"].get("rows") and r["advice"] is not None


@pytest.mark.parametrize("cid", ["seq_identify_seed%d" % s for s in range(1, 6)])
def test_identification_comes_first(cid):
    """dce_selftest.m:962-971: with 8 rows in 2 blocks the order with the fewest dominated tasks does not identify the model."""
    r, _ = oh.python_result(cid)
    assert r["checks"]["identified"] and r["search"]["blockInArray"] and r["rows"] == 8


# ---------------------------------------------------------------------------- row orders of a sequential design
@pytest.mark.parametrize("cid", SEQUENTIAL)
def test_row_order_is_the_best(cid):
    """The order kept is the first with the best score: identified, then fewest bad tasks, then the lowest D-error."""
    r, t = oh.python_result(cid)
    assert t.shape == (r["search"]["ordersTried"], 3)
    best = min(map(tuple, t.tolist()))
    assert best[0] == (0.0 if r["checks"]["identified"] else 1.0)
    bad = np.asarray(r["checks"]["violations"]).shape[0] + r["checks"]["duplicateTasks"].size
    assert best[1] == bad
    if r["models"][0]["type"] == "mnl":
        assert t[:, 2].min() > 0 and (not math.isfinite(best[2]) or ref.close(best[2], r["models"][0]["DerrorFixed"], rtol=1e-12))
    else:
        assert np.all(t[:, 2] == 0)                 # another first model: only the constraints rank the orders


def test_best_order_takes_matlabs_numbers():
    """One permutation of the rows per order and other alternative; with blocks in the array one of the blocks and one per block."""
    class Counting(MatlabMT):
        def __init__(self, seed):
            super().__init__(seed)
            self.calls = []

        def randperm(self, n, k=None):
            self.calls.append(n)
            return super().randperm(n, k)

    spec = {**CALLS["seq_three_alternatives"]["spec"], "rows": 12, "balance": "none"}
    C = compile_spec(spec)
    own = np.column_stack([np.tile(np.arange(3), 4), np.repeat(np.arange(4), 3)])
    D = np.zeros((12, 6), dtype=int)
    D[:, :2] = own
    rs = Counting(3)
    out = _best_order(C, D, own, [np.array([2, 3]), np.array([4, 5])], None, 1, 7, rs)
    assert rs.calls == [12] * 14 and np.array_equal(out[:, :2], own) and out is not D
    y = np.repeat(np.arange(1, 5), 3)
    rs = Counting(3)
    out = _best_order(C, D, own, [np.array([2, 3]), np.array([4, 5])], y, 4, 2, rs)
    assert rs.calls == [4, 3, 3, 3, 3] * 4
    rows = {b: {tuple(v) for v in own[y == b].tolist()} for b in range(1, 5)}
    for g in ([2, 3], [4, 5]):                      # whole blocks took the place of whole blocks
        came_from = [next(b0 for b0 in rows if rows[b0] == {tuple(v) for v in out[y == b][:, g].tolist()}) for b in range(1, 5)]
        assert sorted(came_from) == [1, 2, 3, 4]


# ---------------------------------------------------------------------------- options and odd values
def test_values_a_json_file_cannot_hold():
    """Inf, NaN, logical values and odd numbers in the specification and the options.

    They are not in the reference file. What MATLAB R2026b with the toolbox 0.6.0 does with them was run by
    hand (verify_orth.m in the scratch folder of work package M7-A, the script of M4-O1 run again; its output
    is quoted here): in every call that returns, the design is that of the call without the odd value. Since
    0.6.0 spec.rows and spec.blocks are checked before they are used, and MaxRows = Inf is refused.
    """
    spec = CALLS["selftest_sim"]["spec"]            # rows = 12, 36 needed
    sim = ref.arr(CALLS["selftest_sim"]["result"]["values"])
    seq = ref.arr(CALLS["selftest_seq"]["result"]["values"])
    for name, least in (("rows", 2), ("blocks", 1)):
        for value in (math.inf, math.nan, -5, 0, 2.5):
            with pytest.raises(DceError) as err:
                orthogonal({**spec, name: value}, Verbose=0)
            assert (err.value.identifier, err.value.message) == ("dce:spec:" + name, "spec.%s must be an integer >= %d." % (name, least))
        with pytest.raises(DceError) as err:        # a logical value is no number (MATLAB: isnumeric(true) is false)
            orthogonal({**spec, name: True}, Verbose=0)
        assert (err.value.identifier, err.value.message) == (
            "dce:spec:" + name, "spec.%s must be a number (an integer >= %d), not text." % (name, least))
    with pytest.raises(DceError) as err:
        orthogonal(spec, Verbose=0, MaxRows=math.inf)
    assert (err.value.identifier, err.value.message) == (
        "dce:options:value", "Option MaxRows must be a finite number: without a limit the search for an array may never end.")
    for more in ({"MaxRows": None}, {"MaxRows": []}, {"MaxRows": ""}, {"MaxRows": 36}, {"MaxRows": 36.5},
                 {"Tries": 20.0}, {"Tries": [20]}, {"Orders": 3.0}, {"Type": "Simultaneous"}, {"type": ["sim"]}):
        assert np.array_equal(oh.design_values(orthogonal(spec, Verbose=0, **more)), sim), more
    for more in ({"Type": "Sequential"}, {"Type": ["seq"]}, {"TYPE": "SEQ"}):
        assert np.array_equal(oh.design_values(orthogonal(spec, Verbose=0, **more)), seq), more
    with pytest.raises(DceError) as err:
        orthogonal(spec, Verbose=0, MaxRows=math.nan)
    assert err.value.identifier == "dce:orthogonal:rows" and err.value.message == (
        "MaxRows must be a number of at least 36: an orthogonal array for these columns needs a multiple of 36 rows, and the design at least 12.")
    for bad in ("", None, []):
        with pytest.raises(DceError) as err:
            orthogonal(spec, Verbose=0, Type=bad)
        assert err.value.identifier == "dce:orthogonal:type" and err.value.message == "Type must be 'simultaneous' or 'sequential'."
    for bad in (math.nan, -1, 0.5, None, [], "20", [20, 30]):
        for name in ("Tries", "Orders"):
            with pytest.raises(DceError) as err:
                orthogonal(spec, Verbose=0, **{name: bad})
            assert err.value.identifier == "dce:options:value" and err.value.message == "Options Tries and Orders must be positive integers."


def test_where_python_did_not_follow_matlab():
    """Two choices of the port that MATLAB shares since 0.6.0 (run by hand, see test_values_a_json_file_cannot_hold).

    Tries = Inf and Orders = Inf: MATLAB 0.5.0 took them and then ended only if an array was found, or never (a
    sequential design); both languages refuse them now, with the same message.
    A block count above 1 that is not whole: MATLAB 0.5.0 used it as a number of levels when the rows are a
    multiple of it and stopped with MATLAB:badsubscript in dd_oa (20 rows, blocks = 2.5); now dce:spec:blocks in both.
    """
    spec = CALLS["selftest_sim"]["spec"]
    for name in ("Tries", "Orders"):
        with pytest.raises(DceError) as err:
            orthogonal(spec, Verbose=0, **{name: math.inf})
        assert err.value.identifier == "dce:options:value" and err.value.message == "Options Tries and Orders must be positive integers."
    with pytest.raises(DceError) as err:
        orthogonal({**CALLS["sim_2level"]["spec"], "rows": 20, "blocks": 2.5}, Verbose=0)
    assert err.value.identifier == "dce:spec:blocks" and err.value.message == "spec.blocks must be an integer >= 1."


def test_does_not_change_the_specification():
    spec = json.loads(json.dumps(CALLS["seq_blocks_in_array"]["spec"]))
    before = json.dumps(spec)
    r = orthogonal(spec, Type="sequential", Orders=5, Verbose=0)
    assert json.dumps(spec) == before and r["spec"] is not spec
    assert r["spec"]["type"] == "orthogonal-sequential" and r["spec"]["rows"] == 12 and r["rows"] == 18      # rows stay as asked


def test_verbose_prints_the_report(capsys):
    c = CALLS["blocks_in_array"]
    r = oh.run(c, Verbose=1)
    out = capsys.readouterr().out
    assert out == "\n%s\n\n" % report(r) and "Construction: simultaneous orthogonal design, 36 rows" in out
    oh.run(c)
    assert capsys.readouterr().out == ""


def test_reads_a_file(tmp_path):
    c = CALLS["selftest_seq"]
    file = tmp_path / "spec.json"
    file.write_text(json.dumps(c["spec"]), encoding="utf-8")
    r = orthogonal(str(file), Verbose=0, **c["options"])
    assert np.array_equal(oh.design_values(r), ref.arr(c["result"]["values"])) and r["spec"]["source"] == str(file)


# ---------------------------------------------------------------------------- the command line, check mode
def test_cli_words():
    """The options of orthogonal as words of the command line get the types that it expects."""
    assert convert("Type", "sequential") == "sequential" and convert("Tries", "5") == 5 and convert("Orders", "20") == 20
    assert convert("MaxRows", "72") == 72 and convert("MaxRows", "Inf") == math.inf and convert("type", "seq") == "seq"


@pytest.mark.parametrize("cid", [i for i, c in CALLS.items() if "cli" in c])
def test_cli_check_mode(cid, capsys, tmp_path):
    """python -m dcedesign spec.json "" Check true for a specification with an orthogonal type: the line of dce_cli."""
    c = CALLS[cid]
    file = tmp_path / "spec.json"
    file.write_text(json.dumps(c["spec"]), encoding="utf-8")
    assert main([str(file), "", "Check", "true"]) == (1 if "checkError" in c["cli"] else 0)
    line = capsys.readouterr().out.strip().splitlines()[-1]
    assert line.startswith("DCE_RESULT ") and c["cli"]["checkLine"].startswith("DCE_RESULT ")
    # The same JSON. Not the same text: Python writes the weight of a model as 1.0, MATLAB as 1 (cli.result_line).
    assert json.loads(line[11:]) == json.loads(c["cli"]["checkLine"][11:])
