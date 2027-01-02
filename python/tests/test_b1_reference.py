"""dcedesign.block against dce_block: everything that is a deterministic function of a design and given blocks.

* ``blockingOfDceBlock`` of every blocked design in tests/reference/cases (default options);
* tests/reference/b1/evaluate.json: given blocks with every option (groups, extremes, information, unequal
  blocks, constant columns, tables), with the printed summary and the warning;
* tests/reference/b1/errors.json: identifier and message of every error, and the order of the checks;
* tests/reference/b1/search.json: the blocked designs evaluated as dce_design does it (Info, Extremes), the
  blocks that MATLAB's searches returned evaluated here, and ``result.blocking`` of the reference designs;
* the random designs that test_dce_block.m draws from a MATLAB stream, reproduced here.

Tolerance: 1e-10 relative for every number (``b1_helpers.compare``); counts, labels, ranks and texts are equal.
"""
import warnings

import numpy as np
import pytest

import b1_helpers as h
import reference as ref
from dcedesign import DceError
from dcedesign._matlab import MatlabMT
from dcedesign.betas import beta0
from dcedesign.block import BlockWarning, _canon_labels, block, blocking_summary
from dcedesign.compile import compile_spec
from dcedesign.regressors import X as regressors
from dcedesign.regressors import lincols, to_levels

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")
needs_b1 = pytest.mark.skipif(not h.have("evaluate"), reason="tests/reference/b1 is missing: run dce_dev_reference('Only', 'b1_blocking')")


# ---- 1. the blocked designs of the case files, default options -------------------------------------------
CASE_ITEMS = []
for _cid in ref.case_ids():
    for _i, _d in enumerate(ref.case(_cid).get("designs", [])):
        if isinstance(_d.get("blockingOfDceBlock"), dict) and "error" not in _d["blockingOfDceBlock"]:
            CASE_ITEMS.append((_cid, _i))


def _a(x):
    a = np.atleast_1d(np.asarray([] if x is None else x, dtype=float))
    return {"size": [1, a.size], "data": a.tolist()}


def _table(rows, names):
    rows = rows if isinstance(rows, list) else [rows]
    t = {n: _a([r[n] for r in rows]) for n in names if n != "Column"}
    t["Column"] = [r["Column"] for r in rows]
    return t


def normalise(ob: dict) -> dict:
    """The struct that jsonencode wrote for the second output of dce_block, in the layout of b1Out."""
    w = {k: ob[k] for k in ("Psi", "h", "hmax", "PsiWithin", "PsiBound", "PsiWithinBound", "absentRequired", "corrNgene",
                            "designBalanced", "names")}
    for k in ("y", "blockSizes", "CramerV"):
        w[k] = _a(ob[k])
    g = ob["grouping"]
    w["grouping"] = {"groups": [_a(c) for c in g["groups"]], "levels": [_a(c) for c in g["levels"]], "dropped": _a(g["dropped"])}
    w["levels"] = [_a(c) for c in ob["levels"]]
    rows = ob["counts"]
    names = list(rows[0].keys())
    data = np.array([[np.nan if r[n] is None else r[n] for n in names] for r in rows], dtype=float)
    w["counts"] = {"names": names, "data": {"size": list(data.shape), "data": data.ravel(order="F").tolist()}}
    w["absent"] = _table(ob["absent"], ["Block", "Column", "Level", "Avoidable"])
    w["extremes"] = _table(ob["extremes"], ["Block", "Column", "HasLowest", "HasHighest"])
    w["info"] = ob["info"]
    w["search"] = dict(ob["search"])
    gw = w["search"]["groupWarnings"]
    w["search"]["groupWarnings"] = gw if isinstance(gw, list) else [gw]
    return w


@pytest.mark.parametrize("cid, i", CASE_ITEMS, ids=["%s-%s" % (c, ref.case(c)["designs"][i]["tag"]) for c, i in CASE_ITEMS])
def test_case_file_blocking(cid, i):
    d = ref.case(cid)["designs"][i]
    V = ref.arr(d["values"])
    y = ref.vec(d["blocks"])
    yb, out = block(V, int(y.max()), Evaluate=y, Verbose=False)
    assert np.array_equal(yb, y)
    bad = h.compare(out, normalise(d["blockingOfDceBlock"]))
    assert not bad, "; ".join(bad)
    assert len(out["candidates"]["Solution"]) == 0 and out["search"]["restartPsi"].size == 0


def test_case_files_hold_blocked_designs():
    assert len(CASE_ITEMS) >= 100


# ---- 2. given blocks with every option --------------------------------------------------------------------
EVAL_IDS = [c["id"] for c in h.load("evaluate")["cases"]] if h.have("evaluate") else []


def _eval_case(cid):
    return next(c for c in h.load("evaluate")["cases"] if c["id"] == cid)


@needs_b1
@pytest.mark.parametrize("cid", EVAL_IDS)
def test_evaluate_options(cid, capsys):
    c = _eval_case(cid)
    design = h.design_of(c["X"])
    options = h.options_of(c["options"])
    w = c["out"]
    if cid == "table_categorical":
        # MATLAB numbers the values of a categorical column in the order of its categories (leisure, business);
        # Python has no such type and numbers text in sorted order. Only the table of counts depends on it.
        w = {k: v for k, v in w.items() if k != "counts"}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        y, out = block(design, c["B"], **options)
    bad = h.compare(out, w)
    assert not bad, "; ".join(bad)
    assert np.array_equal(y, out["y"])
    # the warning
    mine = [x.message for x in caught if isinstance(x.message, BlockWarning)]
    if c["warning"]["identifier"]:
        assert len(mine) == 1 and mine[0].identifier == c["warning"]["identifier"] and mine[0].message == c["warning"]["message"]
    else:
        assert not mine
    # the printed summary, character for character (MATLAB prints its warning before it)
    text = c["summary"]
    assert capsys.readouterr().out == text[text.rindex("\ndce_block:"):]


@needs_b1
def test_evaluate_reference_covers_the_options():
    used = set()
    for c in h.load("evaluate")["cases"]:
        used.update(c["options"].keys())
    assert {"Evaluate", "Groups", "Names", "Extremes", "Info", "RequireAll", "BlockSizes", "Select"} <= used


# ---- 3. errors --------------------------------------------------------------------------------------------
def _error_calls():
    X, y1 = h.X, h.BLK[:, 0]
    Xn = X.copy()
    Xn[2, 1] = np.nan
    yz = y1.astype(float).copy()
    yz[0] = 0
    yf = y1.astype(float).copy()
    yf[0] = 1.5
    ye = y1.copy()
    ye[ye == 2] = 1
    info = h.hotel_info()
    Xi = info["X"]
    Xt = {name: X[:, k] for k, name in enumerate(h.NAMES)}
    Xt["Meals1"] = [["none", "breakfast", "all"][int(v)] for v in X[:, 3]]
    q = dict(Verbose=False)
    return {
        "names": lambda: block(X, 3, Names=["a", "b"], **q),
        "nan": lambda: block(Xn, 3, **q),
        "B": lambda: block(X[:2], 3, **q),
        "evaluate_length": lambda: block(X, 3, Evaluate=[1, 2, 3, 1, 2], **q),
        "evaluate_zero": lambda: block(X, 3, Evaluate=yz, **q),
        "evaluate_fraction": lambda: block(X, 3, Evaluate=yf, **q),
        "evaluate_max": lambda: block(X, 3, Evaluate=np.minimum(y1, 2), **q),
        "evaluate_empty": lambda: block(X, 3, Evaluate=ye, **q),
        "sizes_count": lambda: block(X, 3, BlockSizes=[9, 9], **q),
        "sizes_sum": lambda: block(X, 3, BlockSizes=[6, 6, 5], **q),
        "sizes_zero": lambda: block(X, 3, BlockSizes=[9, 9, 0], **q),
        "sizes_fraction": lambda: block(X, 3, BlockSizes=[6.5, 5.5, 6], **q),
        "groups_index_zero": lambda: block(X, 3, Groups=[[-1, 0]], **q),            # MATLAB: {[0 1]}
        "groups_index_high": lambda: block(X, 3, Groups=[[0, 9]], **q),             # MATLAB: {[1 10]}
        "groups_index_fraction": lambda: block(X, 3, Groups=[[0.5, 1]], **q),
        "groups_twice": lambda: block(X, 3, Groups=[[0, 1], [1, 2]], **q),
        "groups_length": lambda: block(X, 3, Groups=[1, 1, 2], **q),
        "constant": lambda: block(np.ones((6, 2)), 2, **q),
        "extremes_zero": lambda: block(X, 3, Extremes=-1, **q),                     # MATLAB: 0
        "extremes_high": lambda: block(X, 3, Extremes=9, **q),                      # MATLAB: 10
        "extremes_fraction": lambda: block(X, 3, Extremes=0.5, **q),
        "extremes_not_numeric": lambda: block(Xt, 3, Extremes=[1, 3], **q),
        "info_fields": lambda: block(X, 3, Info={"X": Xi}, **q),
        "info_rows": lambda: block(X, 3, Info={"X": Xi[:17], "beta": info["beta"]}, **q),
        "info_beta": lambda: block(X, 3, Info={"X": Xi, "beta": np.arange(1.0, 7.0)}, **q),
        "select": lambda: block(X, 3, Info=info, Select="information", Restarts=1, **q),
        "select_without_info": lambda: block(X, 3, Select="best", **q),
        "order_names_nan": lambda: block(Xn, 3, Names=["a", "b"], **q),
        "order_nan_B": lambda: block(Xn[:3], 4, **q),
        "order_B_evaluate": lambda: block(X[:2], 3, Evaluate=[1, 2, 3, 1, 2], **q),
        "order_sizes_groups": lambda: block(X, 3, BlockSizes=[9, 9], Groups=[1, 1, 2], **q),
        "order_groups_extremes": lambda: block(X, 3, Groups=[1, 1, 2], Extremes=9, **q),
        "order_extremes_info": lambda: block(X, 3, Extremes=9, Info={"X": Xi}, **q),
        "order_info_select": lambda: block(X, 3, Info={"X": Xi}, Select="best", **q),
        "parser_B_one": lambda: block(X, 1, **q),
        "parser_B_fraction": lambda: block(X, 2.5, **q),
        "parser_B_text": lambda: block(X, "three", **q),
        "parser_unknown": lambda: block(X, 3, Foo=1, **q),
        "restarts_zero": lambda: block(X, 3, Restarts=0, **q),
    }


# What MATLAB's inputParser rejects with identifiers of its own, and what MATLAB does not check: identifiers of the package.
OWN = {"parser_B_one": "dce_block:B", "parser_B_fraction": "dce_block:B", "parser_B_text": "dce_block:B",
       "parser_unknown": "dce:options:unknown"}
ERROR_IDS = [e["id"] for e in h.load("errors")["errors"] if e["id"] != "parser_missing_value"] if h.have("errors") else []


@needs_b1
@pytest.mark.parametrize("eid", ERROR_IDS)
def test_errors(eid):
    w = next(e for e in h.load("errors")["errors"] if e["id"] == eid)
    with pytest.raises(DceError) as err:
        _error_calls()[eid]()
    if eid in OWN:
        assert not w["identifier"].startswith("dce")            # MATLAB: an identifier of inputParser, or an internal error
        assert err.value.identifier == OWN[eid]
    else:
        assert err.value.identifier == w["identifier"]
        assert err.value.message == w["message"]


@needs_b1
def test_error_identifiers_are_those_of_dce_block():
    ids = {e["identifier"] for e in h.load("errors")["errors"] if e["identifier"].startswith("dce")}
    assert ids == {"dce_block:" + s for s in ("names", "nan", "B", "evaluate", "sizes", "groups", "constant", "extremes", "info", "select",
                                              "options")}


# ---- 4. the blocked designs as dce_design blocks and evaluates them ------------------------------------------
SEARCH, SEARCH_IDS, search_options, _quiet = h.SEARCH, h.SEARCH_IDS, h.search_options, h.quiet


@pytest.mark.skipif(not SEARCH, reason="tests/reference/b1/search.json is missing")
@pytest.mark.parametrize("n", range(len(SEARCH)), ids=SEARCH_IDS)
def test_given_blocks_with_information_and_extremes(n):
    q = SEARCH[n]
    _, out = _quiet(ref.arr(q["V"]), q["B"], Evaluate=ref.vec(q["y"]), **search_options(q))
    bad = h.compare(out, q["evaluate"])
    assert not bad, "; ".join(bad)


@pytest.mark.skipif(not SEARCH, reason="tests/reference/b1/search.json is missing")
@pytest.mark.parametrize("n", range(len(SEARCH)), ids=SEARCH_IDS)
def test_blocks_of_matlab_searches_evaluated_here(n):
    """The blocks MATLAB's searches returned have, evaluated by ``block``, the criteria MATLAB reported for them."""
    q = SEARCH[n]
    V = ref.arr(q["V"])
    for key in ("design", "balance", "plain"):
        if key not in q:
            continue
        w = q[key]
        y = ref.vec(w["y"]).astype(int)
        opts = {"Verbose": False} if key == "plain" else search_options(q, info=key == "design")
        _, out = _quiet(V, q["B"], Evaluate=y, **opts)
        w = dict(w, search=dict(w["search"], evaluateOnly=True))
        bad = h.compare(out, w)
        assert not bad, key + ": " + "; ".join(bad)
        # MATLAB's labels are canonical: blocks of the same size are numbered in the order of their first rows
        assert np.array_equal(_canon_labels(y - 1, out["blockSizes"]) + 1, y)
        # the chosen candidate carries the criteria of the result. MATLAB's table of candidates takes h^2 from another
        # sum than its out.Psi (dce_block.m, lines 295 and 645); for a perfectly balanced blocking the rounding error
        # of that sum, 1e-15, becomes 1e-6 in Psi (task_t21_no_priors: 99.9999988 in the table, 100 in out.Psi).
        c = h.candidates_of(w)
        k = int(np.flatnonzero(c["Chosen"])[0])
        assert abs(c["Psi"][k] - out["Psi"]) < 1e-5 and abs(c["PsiWithin"][k] - out["PsiWithin"]) < 1e-5
        assert c["AbsentRequired"][k] == out["absentRequired"]
        if out["info"] is not None:
            assert ref.close(c["WorstLOBOratio"][k], out["info"]["LOBOratio"].max())


BLOCKING_ITEMS = [(c, i) for c, i in CASE_ITEMS
                  if isinstance(ref.case(c)["designs"][i].get("madeBy"), dict)
                  and isinstance(ref.case(c)["designs"][i]["madeBy"].get("blocking"), dict)
                  and "result" in ref.case(c)["designs"][i]]


@pytest.mark.parametrize("cid, i", BLOCKING_ITEMS, ids=["%s" % c for c, _ in BLOCKING_ITEMS])
def test_result_blocking_of_reference_designs(cid, i):
    """``result.blocking`` of the designs that dce_design, dce_full and dce_orthogonal made, from the Python modules alone."""
    c = ref.case(cid)
    d = c["designs"][i]
    w = d["madeBy"]["blocking"]
    V = ref.arr(d["values"])
    y = ref.vec(d["blocks"])
    C = compile_spec(d["result"]["spec"], True)
    D = to_levels(C, V, "The design")
    lin = lincols(C)
    opts = {"Names": list(C.colName), "Verbose": False}
    if lin.any():
        opts["Extremes"] = np.flatnonzero(lin)
    if c["kind"] == "efficient":            # dce_design gives the information of model 1 at its prior means
        opts["Info"] = {"X": regressors(C.model[0], D), "beta": beta0(C.model[0])}
    _, out = _quiet(V, int(y.max()), Evaluate=y, **opts)
    b = blocking_summary(out, [C.colName[k] for k in np.flatnonzero(lin)])
    assert list(b.keys()) == list(w.keys())
    assert ref.close(b["Psi"], w["Psi"]) and ref.close(b["PsiBound"], w["PsiBound"])
    assert b["absentLevels"] == w["absentLevels"] and b["absentAvoidable"] == w["absentAvoidable"]
    assert b["blockSizes"].tolist() == list(np.atleast_1d(w["blockSizes"]))
    wx = w["extremeColumns"]
    assert b["extremeColumns"] == (wx if isinstance(wx, list) else [wx])
    assert b["extremesOK"] == w["extremesOK"]
    if np.size(w["informationShare"]) == 0:
        assert b["informationShare"] is None and b["leaveOneBlockOut"] is None
    else:
        assert ref.close(b["informationShare"], w["informationShare"])
        assert ref.close(b["leaveOneBlockOut"], [np.inf if v is None else v for v in w["leaveOneBlockOut"]])


# ---- 5. MATLAB's random designs of test_dce_block.m, section 6 ----------------------------------------------
@needs_b1
def test_stream_6_designs_are_matlabs():
    t = h.load("tests")
    rs = MatlabMT(6)
    for q in t["pooled"]:
        assert np.array_equal(np.column_stack([rs.randi(4, 9, 2), rs.randi(2, 9, 2)]), ref.arr(q["X"]))
    for q in t["bound"]:
        assert np.array_equal(np.column_stack([rs.randi(2, 7, 1), rs.randi(3, 7, 1), rs.randi(2, 7, 1)]), ref.arr(q["X"]))


@needs_b1
def test_matlab_reaches_the_optima_of_its_own_tests():
    """What MATLAB's searches found in test_dce_block.m, as recorded: the yardstick for the searches here."""
    t = h.load("tests")
    for q in t["exhaustive"]:
        assert abs(q["search1"]["Psi"] - q["psiOpt"]) < 1e-9 and abs(q["search2"]["Psi"] - q["psiLex"]) < 1e-9
        assert q["refMiss2"] == q["mOpt"]
    for q in t["pooled"]:
        assert q["search"]["absentRequired"] == q["minMissing"] == q["refMissing"]
    for q in t["bound"]:
        if not q["skipped"]:
            assert q["bestPsi"] - q["PsiBound"] < 1e-9
