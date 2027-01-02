"""dcedesign.full against dce_full (work package M4-F1).

Reference numbers: tests/reference/f1/full.json, written by refFull of dce_dev_reference.m for the calls of
tests/reference/f1/calls.json (the whole result of dce_full, or its error), and the cases full_factorial,
task_t17_full_factorial and full_fraction of tests/reference/cases.

What is compared, by kind of call:

* without blocks: every field of the result, the tasks in MATLAB's order. That holds for a random fraction
  too: Python draws it as MATLAB's randperm does (test_f1_randperm.py), so a seed gives the same tasks;
* blocks: they come from dcedesign.block (work package M1-B1), whose search is as good as MATLAB's, not the
  same. With a stand-in that returns the blocks MATLAB found, every field is compared; the test with the
  block function of the package is skipped until that package is there.
"""
import importlib
import json
import math
import os

import numpy as np
import pytest

import reference as ref
from dcedesign import _matlab
from dcedesign.cli import convert, main
from dcedesign.compile import compile_spec, is_empty
from dcedesign.errors import DceError
from dcedesign.feasible import dups, rowok
from dcedesign.full import _blocking, _d, full, full_factorial

full_module = importlib.import_module("dcedesign.full")         # dcedesign.full itself is the function

F1 = os.path.join(ref.REF, "f1", "full.json")
pytestmark = pytest.mark.skipif(not (ref.have_reference() and os.path.isfile(F1)),
                                reason="tests/reference/f1 is missing: run dce_dev_reference in MATLAB")


def _calls() -> dict:
    if not os.path.isfile(F1):
        return {}
    with open(F1, encoding="utf-8") as f:
        return {c["id"]: c for c in json.load(f)["calls"]}


CALLS = _calls()
ERRORS = [i for i, c in CALLS.items() if "error" in c]
RESULTS = [i for i, c in CALLS.items() if "result" in c]
FRACTION = [i for i in RESULTS if CALLS[i]["result"]["search"]["construction"].startswith("random fraction")]
BLOCKED = [i for i in RESULTS if CALLS[i]["result"]["blocking"]]
PLAIN = [i for i in RESULTS if i not in BLOCKED]
# Calls in which MATLAB stops with an error of its own. None since 0.6.0: spec.blocks is checked before it is used
# (dd_specint), with the messages of the compiler.
MATLABS_OWN: dict = {}


def run(c: dict, **more):
    """The call as the dumper made it. dce_design passes spec.rows as 'Rows' in front of the other options."""
    opts = {"Verbose": 0}
    opts.update(c["options"])
    opts.update(more)
    if c["via"] == "design":
        from dcedesign.design import design

        try:
            return design(c["spec"], **opts)
        except NotImplementedError:             # design, or the blocks under it, are not ported yet
            pass
        if not is_empty(c["spec"].get("rows")):
            opts = {"Rows": c["spec"]["rows"], **opts}
    return full(c["spec"], **opts)


def distinct_tasks(c: dict) -> np.ndarray:
    """The tasks a fraction is drawn from, in the order of the list (level indices)."""
    opts = {k: v for k, v in c["options"].items() if k.lower() == "constraints"}
    spec = {k: v for k, v in c["spec"].items() if k != "blocks"}
    return full(spec, Verbose=0, MaxRows=math.inf, **opts)["levels"]


def positions(rows: np.ndarray, tasks: np.ndarray) -> np.ndarray:
    """Where each of the rows stands in the list of tasks."""
    where = {tuple(t): i for i, t in enumerate(tasks.tolist())}
    return np.array([where[tuple(v)] for v in np.asarray(rows).tolist()])


def matlabs_blocks(monkeypatch, c, tables="columns"):
    """Stands in for dcedesign.block: returns the blocks that dce_block found in MATLAB and its diagnostics."""
    w = c["result"]
    q = w["dceBlock"]
    block_of = dict(zip(map(tuple, ref.arr(w["values"]).tolist()), ref.vec(w["blocks"]).astype(int).tolist()))

    def table(t):
        cols = {k: (ref.arr(v).ravel(order="F") if ref.is_arr(v) else list(v)) for k, v in t.items()}
        if tables == "columns":
            return cols
        return [dict(zip(cols, row)) for row in zip(*cols.values())]

    out = {"Psi": q["Psi"], "PsiBound": q["PsiBound"], "blockSizes": ref.vec(q["blockSizes"]).astype(int),
           "absent": table(q["absent"]), "extremes": table(q["extremes"])}
    seen = []

    def block(V, B, **opts):
        seen.append((np.array(V, dtype=float), B, opts))
        return np.array([block_of[tuple(v)] for v in np.asarray(V, dtype=float).tolist()]), out

    monkeypatch.setattr(full_module, "block", block)
    return seen


def same_result(r: dict, w: dict) -> None:
    """Every field of a result of dcedesign.full against what dce_full returned (except created and advice)."""
    assert r["name"] == w["name"] and r["toolbox"] == w["toolbox"]
    assert r["specHash"] == w["specHash"]
    assert _matlab.jsonencode(r["spec"]) == _matlab.jsonencode(w["spec"])
    assert r["seed"] == w["seed"] and r["rows"] == w["rows"] and r["criterion"] == w["criterion"]
    assert r["columns"] == w["columns"] and r["alternatives"] == w["alternatives"]
    lev = ref.arr(w["levels"]).astype(int) - 1
    assert np.array_equal(r["levels"], lev)                                     # the tasks, in MATLAB's order
    assert list(r["design"].keys()) == w["tableNames"]
    assert np.array_equal(r["design"]["Task"], ref.vec(w["task"])) and np.array_equal(r["design"]["Block"], ref.vec(w["blocks"]))
    assert np.array_equal(np.column_stack([r["design"][n] for n in w["tableNames"][2:]]), ref.arr(w["values"]))
    assert np.array_equal(r["blocks"], ref.vec(w["blocks"]))
    assert ref.close(r["weights"], ref.vec(w["weights"]), rtol=0)
    assert ref.close(r["objective"], w["objective"]), (r["objective"], w["objective"])
    for f in ("probabilities", "meanShare", "maxProbability", "utilityBalance"):
        assert ref.close(r[f], ref.arr(w[f]) if ref.is_arr(w[f]) else w[f], rtol=1e-12), f
    assert ref.close(r["levelCounts"], ref.arr(w["levelCounts"]), rtol=0)
    assert ref.close(r["correlations"], ref.arr(w["correlations"]), rtol=1e-10, atol=1e-14), ref.explain(r["correlations"], ref.arr(w["correlations"]))
    ch, wc = r["checks"], w["checks"]
    for f in ("constraintsOK", "frequenciesOK", "identified", "violationRules"):
        assert ch[f] == wc[f], f
    assert np.array_equal(ch["violations"], ref.arr(wc["violations"]).reshape(-1, 2))
    assert np.array_equal(ch["duplicateTasks"], ref.vec(wc["duplicateTasks"]))
    assert r["notes"] == w["notes"]
    assert r["search"] == w["search"]
    if w["blocking"]:
        b, wb = r["blocking"], w["blocking"]
        assert list(b.keys()) == [k for k in wb.keys()]
        assert ref.close(b["Psi"], wb["Psi"]) and ref.close(b["PsiBound"], wb["PsiBound"])
        assert b["absentLevels"] == wb["absentLevels"] and b["absentAvoidable"] == wb["absentAvoidable"]
        assert np.array_equal(b["blockSizes"], ref.vec(wb["blockSizes"]))
        assert b["extremeColumns"] == wb["extremeColumns"] and b["extremesOK"] is wb["extremesOK"]
        assert b["informationShare"] is None and wb["informationShare"] == []
        assert b["leaveOneBlockOut"] is None and wb["leaveOneBlockOut"] == []
    else:
        assert r["blocking"] is None and w["blocking"] == []

    assert len(r["models"]) == len(w["models"])
    for mm, q in zip(r["models"], w["models"]):
        for f in ("name", "type", "method", "stat", "identified", "parameters"):
            assert mm[f] == q[f], f
        assert np.array_equal(mm["inCriterion"], ref.vec(q["inCriterion"]).astype(bool))
        assert ref.close(mm["prior"], ref.vec(q["prior"]), rtol=0)
        info = ref.arr(q["information"])
        assert ref.close(mm["information"], info, rtol=1e-12), ref.explain(mm["information"], info)
        for f in ("DerrorFixed", "AerrorFixed", "Derror", "Aerror", "criterion"):
            assert ref.close(mm[f], q[f], rtol=1e-10), (f, mm[f], q[f])
        # the covariance is an inverse: rounding errors grow with the condition number of the information matrix
        wcov = ref.arr(q["avc"])
        fin = np.isfinite(wcov)
        tol = 1e-10
        if mm["identified"]:
            est = np.isfinite(np.diag(wcov))
            sc = np.sqrt(np.diag(info)[est])
            tol = max(1e-10, 50 * np.finfo(float).eps * np.linalg.cond(info[np.ix_(est, est)] / np.outer(sc, sc)))
        assert np.array_equal(np.isfinite(mm["avc"]), fin)
        if fin.any():
            sd = np.sqrt(np.abs(np.diag(wcov)))
            sd[~np.isfinite(sd)] = 1
            assert ref.close(mm["avc"] / np.outer(sd, sd), wcov / np.outer(sd, sd), rtol=tol), ref.explain(mm["avc"], wcov)
        for f in ("se", "tRatio", "Sestimate"):
            assert ref.close(mm[f], ref.vec(q[f]), rtol=2 * tol), (f, ref.explain(mm[f], ref.vec(q[f])))
        assert mm["bayes"] is None and q["bayes"] == []
        assert mm["panelIntegration"] is None and q["panelIntegration"] == []

    assert len(r["sampleSize"]) == len(w["sampleSize"])
    for a, b in zip(r["sampleSize"], w["sampleSize"]):
        assert a["model"] == b["model"]
        if a["weakest"] != b["weakest"]:
            # two parameters need the same sample (a symmetric design): rounding decides which one is named
            mm = next(q for q in w["models"] if q["name"] == a["model"])
            se = dict(zip(mm["parameters"], ref.vec(mm["Sestimate"])))
            assert abs(se[a["weakest"]] - se[b["weakest"]]) <= 1e-12 * se[b["weakest"]]
        assert ref.close(a["tasksPerRespondent"], b["tasksPerRespondent"], rtol=1e-14)
        assert ref.close(a["replications"], b["replications"], rtol=1e-8)
        if math.isfinite(b["replications"]) and abs(b["replications"] * r["blocks"].max() % 1 - 0.5) < 0.49:
            assert a["respondents"] == b["respondents"]


# ---------------------------------------------------------------------------- the list of all tasks
def test_order_of_the_list():
    """First column fastest, as ndgrid (dce_full.m:62-67); also for a single column and for chosen positions."""
    for L in ([3], [2, 3], [3, 2, 4], [2, 2, 2, 2, 2, 2], [4, 1, 3]):
        D = full_factorial(L)
        assert D.shape == (math.prod(L), len(L)) and np.array_equal(D, ref.all_tasks(L))
        pick = np.array([0, D.shape[0] - 1, D.shape[0] // 2])
        assert np.array_equal(full_factorial(L, pick), D[pick])
    assert np.array_equal(full_factorial([2, 3])[:, 0], [0, 1, 0, 1, 0, 1])


# ---------------------------------------------------------------------------- the cases of the corpus
@pytest.mark.parametrize("cid", ["full_factorial", "task_t17_full_factorial"])
def test_case(cid):
    """The design that dce_design made for the case (tests/reference/designs), and its evaluation by dce_evaluate."""
    c = ref.case(cid)
    d = c["designs"][0]
    g = d["madeBy"]
    r = full(c["spec"], Verbose=0)
    assert np.array_equal(np.column_stack(list(r["design"].values())[2:]), ref.arr(d["values"]))
    assert np.array_equal(r["blocks"], np.ones(r["rows"]))
    assert r["rows"] == g["rows"] and r["search"] == g["search"] and r["notes"] == g["notes"] and r["blocking"] is None
    assert ref.close(r["objective"], g["objective"])
    assert ref.close([m["criterion"] for m in r["models"]], ref.vec(g["criterion"]))
    assert ref.close([m["Derror"] for m in r["models"]], ref.vec(g["Derror"]))
    w = d["result"]                             # the same tasks through dce_evaluate: another specification, the same numbers
    assert np.array_equal(r["levels"], ref.arr(w["levels"]).astype(int) - 1)
    for f in ("probabilities", "meanShare", "maxProbability", "utilityBalance", "levelCounts"):
        assert ref.close(r[f], ref.arr(w[f]) if ref.is_arr(w[f]) else w[f], rtol=1e-12), f
    assert ref.close(r["models"][0]["information"], ref.arr(w["models"][0]["information"]), rtol=1e-12)
    assert ref.close(r["models"][0]["se"], ref.vec(w["models"][0]["se"]), rtol=1e-9)
    assert r["specHash"] == c["check"]["specHash"]          # without rows, the specification is the one that was given


def test_case_full_fraction():
    """Case full_fraction asks for 12 of 9 tasks: the error of dce_design, identifier and message."""
    c = ref.case("full_fraction")
    e = c["designs"][0]["error"]
    with pytest.raises(DceError) as err:
        full(c["spec"], Rows=c["spec"]["rows"], Verbose=0)
    assert err.value.identifier == e["identifier"] == "dce:full:rows" and err.value.message == e["message"]


# ---------------------------------------------------------------------------- the calls of tests/reference/f1
@pytest.mark.parametrize("cid", ERRORS)
def test_error(cid):
    c = CALLS[cid]
    with pytest.raises(DceError) as err:
        run(c)
    if cid in MATLABS_OWN:
        assert c["error"]["identifier"].startswith("MATLAB:") and err.value.identifier == MATLABS_OWN[cid]
        return
    assert err.value.identifier == c["error"]["identifier"]
    assert err.value.message == c["error"]["message"]


@pytest.mark.parametrize("cid", PLAIN)
def test_full_factorial(cid):
    """All tasks or a random fraction, no blocks: every field as in MATLAB, the tasks in the same order."""
    same_result(run(CALLS[cid]), CALLS[cid]["result"])


@pytest.mark.parametrize("cid", BLOCKED)
def test_with_matlabs_blocks(cid, monkeypatch):
    """Blocks as MATLAB found them, through a stand-in for dcedesign.block: then every field is as in MATLAB."""
    c = CALLS[cid]
    w = c["result"]
    seen = matlabs_blocks(monkeypatch, c)
    r = run(c)
    same_result(r, w)
    (V, B, opts), = seen                            # one call of block, as dce_full.m:111
    assert B == max(ref.vec(w["blocks"])) and V.shape == (w["rows"], len(w["columns"]))
    assert np.all(np.diff(positions(V, task_values(c, r))) > 0)            # level values, in the order of the list
    assert sorted(opts) == ["Extremes", "Iterations", "Names", "Restarts", "Seed", "Verbose"]
    assert list(opts["Extremes"]) == [w["columns"].index(n) for n in w["blocking"]["extremeColumns"]]       # 0-based columns
    assert opts["Names"] == w["columns"] and opts["Verbose"] is False and opts["Seed"] == w["seed"]
    assert opts["Restarts"] == 10 and opts["Iterations"] == max(1000, 5 * w["rows"])


def task_values(c: dict, r: dict) -> np.ndarray:
    """The tasks a fraction is drawn from, in level values (the levels are those of the specification of the result)."""
    LV = compile_spec(full_module._base_spec(r["spec"], 1e6)).LV
    return np.column_stack([np.asarray(lv)[i] for lv, i in zip(LV, distinct_tasks(c).T)])


@pytest.mark.parametrize("cid", [i for i in FRACTION if i not in BLOCKED])
def test_fraction(cid):
    """What holds for any fraction, whatever draws it: a subset of the distinct tasks in the order of the list."""
    c = CALLS[cid]
    w = c["result"]
    r = run(c)
    pos = positions(r["levels"], distinct_tasks(c))
    assert r["rows"] == w["rows"] == pos.size and np.all(np.diff(pos) > 0)
    assert np.array_equal(r["levels"], run(c)["levels"])                         # the same fraction for the same seed
    if not any(k.lower() == "constraints" for k in c["options"]):
        assert r["checks"]["constraintsOK"] and r["checks"]["duplicateTasks"].size == 0


def test_fraction_seed_and_rows():
    """Another seed gives another fraction; spec.rows through the option Rows; a list with one number is that number."""
    c = CALLS["labels_search"]                  # 20 of 120 tasks
    a = run(c)["levels"]
    assert not np.array_equal(a, run(c, Seed=4)["levels"])
    assert np.array_equal(a, run(c, Seed=3)["levels"])                           # the seed of spec.search
    assert np.array_equal(a, run(c, rows=[20])["levels"])


@pytest.mark.parametrize("cid", BLOCKED)
def test_blocks_of_the_package(cid):
    """The blocks of dcedesign.block itself: what holds for any blocking. Skipped until work package M1-B1 is merged."""
    c = CALLS[cid]
    w = c["result"]
    try:
        r = run(c)
    except NotImplementedError as err:
        assert "M1-B1" in str(err)
        pytest.skip("blocks of a full factorial need dcedesign.block: work package M1-B1")
    plain = run({**c, "spec": {k: v for k, v in c["spec"].items() if k != "blocks"}})
    sizes = ref.vec(w["blocking"]["blockSizes"]).astype(int)
    assert np.array_equal(r["blocks"], np.repeat(np.arange(1, sizes.size + 1), sizes))      # sorted by block, sizes as equal as possible
    assert sorted(map(tuple, r["levels"].tolist())) == sorted(map(tuple, plain["levels"].tolist()))
    pos = positions(r["levels"], plain["levels"])
    assert all(np.all(np.diff(pos[r["blocks"] == b]) > 0) for b in range(1, sizes.size + 1))  # the order of the list within a block
    b = r["blocking"]
    assert list(b.keys()) == list(w["blocking"].keys()) and b["extremeColumns"] == w["blocking"]["extremeColumns"]
    assert np.array_equal(b["blockSizes"], sizes) and b["Psi"] <= b["PsiBound"] + 1e-9
    assert b["informationShare"] is None and b["leaveOneBlockOut"] is None
    assert r["search"] == w["search"] and r["specHash"] == w["specHash"]


def test_blocks_stub_or_package():
    """Until package M1-B1 is merged, asking for blocks raises the NotImplementedError of its stub."""
    c = CALLS["blocks_all"]
    try:
        run(c)
    except NotImplementedError as err:
        assert "M1-B1" in str(err)


def test_blocking_summary_from_either_table_form(monkeypatch):
    """result['blocking'] from tables as dicts of columns or as lists of rows, with and without rows."""
    c = CALLS["blocks_extremes"]                # levels absent from blocks, an extreme missing
    w = c["result"]
    for tables in ("columns", "rows"):
        with monkeypatch.context() as m:
            matlabs_blocks(m, c, tables)
            same_result(run(c), w)
    out = {"Psi": 100.0, "PsiBound": 100.0, "blockSizes": [3, 3], "absent": {"Block": [], "Column": [], "Level": [], "Avoidable": []},
           "extremes": None}
    b = _blocking(out, [])
    assert b["absentLevels"] == 0 and b["absentAvoidable"] == 0 and b["extremesOK"] is True and b["extremeColumns"] == []
    assert list(b.keys()) == ["Psi", "PsiBound", "absentLevels", "absentAvoidable", "blockSizes", "extremeColumns", "extremesOK",
                              "informationShare", "leaveOneBlockOut"]


@pytest.mark.parametrize("cid", [i for i in PLAIN if i not in FRACTION])
def test_mirror_images(cid):
    """Mirror images are found from the positions of the tasks in the list: the same tasks as feasible.dups flags."""
    C0 = compile_spec(full_module._base_spec(CALLS[cid]["spec"], 1e6))
    D = full_factorial(C0.L)
    pos = np.flatnonzero(rowok(C0, D))
    assert np.array_equal(full_module._mirror_images(C0, pos), dups(C0, D[pos]))
    part = np.sort(np.random.default_rng(1).choice(pos, pos.size // 2, replace=False))     # a list with gaps
    assert np.array_equal(full_module._mirror_images(C0, part), dups(C0, D[part]))


def test_list_in_pieces(monkeypatch):
    """The tasks are checked against the constraints piece by piece: the size of a piece does not matter."""
    c = CALLS["labelled"]
    whole = run(c)["levels"]
    monkeypatch.setattr(full_module, "_CHUNK", 7)
    assert np.array_equal(run(c)["levels"], whole)


def test_numbers_in_messages():
    """sprintf('%d', x) of MATLAB for the numbers of the messages.

    Rows = Inf and NaN are not in the reference file (JSON has neither); the two messages are those that
    MATLAB R2026b gave when tried by hand.
    """
    assert _d(50) == "50" and _d(50.0) == "50" and _d(50.5) == "5.050000e+01" and _d(math.inf) == "Inf"
    with pytest.raises(DceError) as err:
        full(CALLS["full_factorial"]["spec"], Rows=math.inf, Verbose=0)
    assert err.value.identifier == "dce:full:rows" and err.value.message == "Rows = Inf, but only 9 distinct feasible choice tasks exist."
    for bad in (math.nan, True, None):
        if bad is None:
            assert full(CALLS["full_factorial"]["spec"], Rows=None, Verbose=0)["rows"] == 9     # [] in MATLAB: no fraction
            continue
        with pytest.raises(DceError) as err:
            full(CALLS["full_factorial"]["spec"], Rows=bad, Verbose=0)
        assert err.value.message == "Rows must be an integer of at least 2."


def test_does_not_change_the_specification():
    spec = json.loads(json.dumps(CALLS["fraction_6"]["spec"]))
    before = json.dumps(spec)
    r = full(spec, Rows=6, Verbose=0)
    assert json.dumps(spec) == before and r["spec"] is not spec and r["spec"]["rows"] == 6 and r["spec"]["type"] == "full"


# ---------------------------------------------------------------------------- the command line, check mode
def test_cli_words():
    """The options of full as words of the command line get the types that full expects."""
    assert convert("Rows", "6") == 6 and convert("MaxRows", "50000") == 50000 and convert("MaxRows", "Inf") == math.inf
    assert convert("Constraints", "false") is False and convert("Constraints", "0") is False and convert("constraints", "1") is True


@pytest.mark.parametrize("cid", [i for i, c in CALLS.items() if "cli" in c])
def test_cli_check_mode(cid, capsys, tmp_path):
    """python -m dcedesign spec.json "" Check true for a specification with type = 'full': the line of dce_cli."""
    c = CALLS[cid]
    file = tmp_path / "spec.json"
    file.write_text(json.dumps(c["spec"]), encoding="utf-8")
    assert main([str(file), "", "Check", "true"]) == 0
    line = capsys.readouterr().out.strip().splitlines()[-1]
    assert line.startswith("DCE_RESULT ") and c["cli"]["checkLine"].startswith("DCE_RESULT ")
    # The same JSON. Not the same text: Python writes the weight of a model as 1.0, MATLAB as 1 (cli.result_line).
    assert json.loads(line[11:]) == json.loads(c["cli"]["checkLine"][11:])
