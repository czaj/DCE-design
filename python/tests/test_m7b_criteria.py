"""The C-error, the S-error and the willingness to pay against MATLAB (tests/reference/m7b, written by refM7B).

The specifications of specs.json are compiled and checked, stored designs are
evaluated, the criteria and their gradients are computed as the search does
(with the surrogates of panel models and the stand-in for the median), scripts
of Ngene are translated, and dce_cli is run. Every draw is a Halton point,
which Python makes itself, number for number, so nothing is fed in.
"""
import copy
import dataclasses
import hashlib
import json
import math
import os

import numpy as np
import pytest

import m7b_common as m7
import o1_reference as o1
import o2_reference as o2
import reference as ref
import dcedesign
from advice_reference import masked
from dcedesign.compile import compile_spec
from dcedesign.crit import crit, critgrad, critvec, grad_is_bound
from dcedesign.draws import draws
from dcedesign.errors import DceError
from dcedesign.evaluate import _evaluate
from dcedesign.export import export, have_openpyxl, json_view
from dcedesign.info import rowinfo
from dcedesign.ngene import ngene
from dcedesign.options import make_options
from dcedesign.regressors import X as _X
from dcedesign.report import report_text
from dcedesign.search import kernel
from dcedesign.search.model import search_model
from dcedesign.spec import spec_hash
from test_n1_ngene import _same
from test_o2_cli import SHAPE_ALWAYS, SHAPE_BLOCKS
from test_o1_export import minified, read, same_cells, same_json

pytestmark = pytest.mark.skipif(not m7.have("specs"), reason="tests/reference/m7b is missing: run dce_dev_reference in MATLAB")

SPECS = m7.load("specs") if m7.have("specs") else {}
ENTRY = {e["id"]: e for e in SPECS.get("evaluate", [])}


def runs(name: str) -> list:
    return m7.load(name)["runs"] if m7.have(name) else []


def ident(rec) -> str:
    return rec["id"]


def spec_of(id: str) -> dict:
    return copy.deepcopy(ENTRY[id]["spec"])


# ----------------------------------------------------------------------------- dce_check and the errors
CHECKS = [(r["id"], spec, r["check"]) for name, lst in (("evaluate", "evaluate"), ("check", "check"))
          for r, spec in ((r, next(e["spec"] for e in SPECS[lst] if e["id"] == r["id"])) for r in runs(name))]


@pytest.mark.parametrize("cid, spec, w", CHECKS, ids=[c[0] for c in CHECKS])
def test_check(cid, spec, w):
    """What dce_check says about criterion and wtp, its notes and advice, or the error, word for word."""
    spec = copy.deepcopy(spec)
    if "error" in w:
        with pytest.raises(DceError) as got:
            dcedesign.check(spec)
        assert (got.value.identifier, got.value.message) == (w["error"]["identifier"], w["error"]["message"])
        return
    info = dcedesign.check(spec)
    assert info["specHash"] == w["specHash"] and info["notes"] == w["notes"]
    assert len(info["models"]) == len(w["models"])
    for mm, q in zip(info["models"], w["models"]):
        for f in ("name", "type", "stat", "weight", "reading", "criterion", "costCoefficient", "wtp"):
            assert mm[f] == q[f], f
    assert masked(info["advice"]) == masked(w["advice"])


def test_check_covers():
    err = [w["error"] for _, _, w in CHECKS if "error" in w]
    assert {e["identifier"] for e in err} == {"dce:spec:wtp", "dce:spec:criterion", "dce:spec:unknownField"}
    assert len({e["message"] for e in err}) >= 25
    notes = [n for _, _, w in CHECKS if "error" not in w for n in w["notes"]]
    for start in ("every ratio is weighted by 1 / value^2", "also multiplies the cost attribute", "for random coefficients the ratios",
                  "an effects coded level", "more than one coefficient looks like a cost", "no linear coefficient of a single attribute",
                  "is not negative", "no coefficient is left to divide", "is summarised by the median", "is optimised for the C-error with",
                  "is optimised for the S-error with"):
        assert any(start in n for n in notes), start


def test_check_prints(capsys):
    dcedesign.check(spec_of("c_relative"), Verbose=True)
    out = capsys.readouterr().out
    assert "Criterion of model M1: C-error (variances of the willingness to pay).\n" in out
    assert "Willingness to pay that the priors of model M1 imply:\n  b_noise: -(-0.5) / (-0.004) = -125 in units of the cost attribute" in out


# ----------------------------------------------------------------------------- evaluation
EVALUATED: dict = {}
ITEMS = [(r, i) for r in runs("evaluate") for i in range(len(r["designs"]))]


def evaluated(rec: dict, i: int) -> dict:
    """Design i of a record evaluated here (once: several tests read it)."""
    key = (rec["id"], i)
    if key not in EVALUATED:
        EVALUATED[key] = evaluate_design(rec, i)
    return copy.deepcopy(EVALUATED[key])


def evaluate_design(rec: dict, i: int) -> dict:
    z = rec["designs"][i]
    opts = dict(ENTRY[rec["id"]]["options"], Verbose=0)
    y = ref.vec(z["result"]["blocks"])
    if y.max() > 1:
        opts["Blocks"] = y
    r = _evaluate(spec_of(rec["id"]), ref.arr(z["values"]), opts, None)
    r["created"] = z["created"]
    return r


def tolerance(q: dict) -> float:
    """1e-10, or what the condition number of the information matrix allows (as in test_evaluate.py)."""
    I = ref.arr(q["information"])
    est = np.isfinite(np.diag(ref.arr(q["avc"])))
    if not q["identified"] or not est.any():
        return 1e-10
    sc = np.sqrt(np.diag(I)[est])
    return max(1e-10, 50 * np.finfo(float).eps * np.linalg.cond(I[np.ix_(est, est)] / np.outer(sc, sc)))


@pytest.mark.parametrize("rec, i", ITEMS, ids=["%s-%s" % (r["id"], r["designs"][i]["tag"]) for r, i in ITEMS])
def test_evaluate(rec, i):
    """Every field of this package field by field; the other fields through the exported file and the report."""
    same_evaluation(evaluated(rec, i), rec["designs"][i])


def same_evaluation(r: dict, z: dict) -> None:
    """The result r against an evaluation that o1Item and m7Models of the dumper wrote; changes the advice of r."""
    w = z["result"]
    assert r["criterion"] == w["criterion"] and ref.close(r["objective"], w["objective"])
    assert r["notes"] == w["notes"]
    for mm, q, n in zip(r["models"], w["models"], z["models"]):
        tol = tolerance(q)
        assert list(mm) == n["fields"]
        for f in ("Sweakest", "costCoefficient", "SerrorStat", "CerrorStat", "criterionName"):
            if f == "Sweakest" and mm[f] != n[f]:       # two parameters need the same sample: rounding decides
                s = dict(zip(q["parameters"], ref.vec(q["Sestimate"])))
                assert abs(s[mm[f]] - s[n[f]]) <= 1e-12 * s[n[f]]
                continue
            assert mm[f] == n[f], f
        for f in ("SerrorFixed", "Serror", "CerrorFixed", "Cerror"):
            v = ref.vec(n[f]) if ref.is_arr(n[f]) else np.atleast_1d(n[f])
            assert (mm[f] is None) == (v.size == 0), f
            if v.size:
                assert ref.close([mm[f]], v, rtol=tol), (f, mm[f], v)
        for f in ("DerrorFixed", "AerrorFixed", "Derror", "Aerror", "criterion"):
            assert ref.close(mm[f], q[f], rtol=tol), f
        t = n["wtp"]
        assert list(mm["wtp"]) == [c for c in t["columns"] if c]
        for c in mm["wtp"]:
            if ref.is_arr(t[c]):
                assert ref.close(mm["wtp"][c], ref.vec(t[c]), rtol=2 * tol), c
            else:
                assert mm["wtp"][c] == t[c], c
        b = q["bayes"]
        assert (mm["bayes"] is None) == (not isinstance(b, dict))
        if isinstance(b, dict):
            for f in ("Serror", "Cerror"):
                assert (mm["bayes"][f] is None) == (not isinstance(b[f], dict))
                for k in b[f] or ():
                    assert ref.close(mm["bayes"][f][k], b[f][k], rtol=tol), (f, k)
    r["advice"] = w["advice"]
    mine, theirs = report_text(r).split("\n"), z["report"].split("\n")
    assert len(mine) == len(theirs)
    for a, b in zip(mine, theirs):
        assert a == b or ("weakest" in a and a.split("weakest")[0] == b.split("weakest")[0]), (a, b)


@pytest.mark.parametrize("rec, i", ITEMS, ids=["%s-%s" % (r["id"], r["designs"][i]["tag"]) for r, i in ITEMS])
def test_advice(rec, i):
    """The advice on an evaluated design, word for word (the measured speed is masked)."""
    same_advice(evaluated(rec, i)["advice"], rec["designs"][i]["result"]["advice"])


def same_advice(got: list, w: list) -> None:
    assert len(got) == len(w)
    for a, b in zip(masked(got), masked(w)):
        assert a == b or ("weakest" in str(a) and "weakest" in str(b))


EXPORTED = [(r, i) for r, i in ITEMS if "exported" in r["designs"][i]]


@pytest.mark.parametrize("rec, i", EXPORTED, ids=["%s-%s" % (r["id"], r["designs"][i]["tag"]) for r, i in EXPORTED])
def test_export(rec, i, tmp_path):
    """The exported .json file and the workbook of the design evaluated here."""
    e = rec["designs"][i]["exported"]
    r = evaluated(rec, i)
    got, want = json.loads(json.dumps(json_view(r))), json.loads(e["json"])
    assert same_numbers(got, want) == ""
    if "sheets" in e and have_openpyxl():
        from test_o1_export import read_sheets

        files = export(r, tmp_path, Formats=["xlsx"], Verbose=False)
        sheets = read_sheets(files["xlsx"])
        want = e["sheets"]
        assert [n for n, _ in sheets] == [s["name"] for s in want]
        for (name, cells), s in zip(sheets, want):
            assert same_cells(cells, s["cells"], rtol=1e-8) == "", name


def same_numbers(a, b) -> str:
    """same_json of test_o1_export.py; NaN is null in MATLAB's file."""
    def clean(v):
        if isinstance(v, dict):
            return {k: clean(x) for k, x in v.items()}
        if isinstance(v, list):
            return [clean(x) for x in v]
        return None if isinstance(v, float) and not math.isfinite(v) else v

    return same_json(clean(a), b)


@pytest.mark.parametrize("rec, i", EXPORTED, ids=["%s-%s" % (r["id"], r["designs"][i]["tag"]) for r, i in EXPORTED])
def test_files_of_matlab_result(rec, i, tmp_path):
    """MATLAB's own result, as the package holds it: the .json file byte for byte, the report character for character."""
    same_files(rec["designs"][i], tmp_path)


def same_files(z: dict, tmp_path) -> None:
    e = z["exported"]
    w = copy.deepcopy(z["result"])
    r = m7.add_criteria(o1.from_matlab(w, ref.arr(z["values"]), z["created"], o1.typed(z["blocking"]), o1.typed(z["search"])), e["json"])
    files = export(r, tmp_path, Formats=["txt", "json"], Verbose=False)
    assert read(files["report"]) == e["report_txt"]
    assert minified(read(files["json"])) == e["json"]
    raw = open(files["json"], "rb").read()
    assert len(raw) == e["jsonBytes"] and hashlib.sha256(raw).hexdigest() == e["jsonSha256"]


def test_evaluate_covers():
    texts = "\n".join(z["report"] for r, i in ITEMS for z in [r["designs"][i]])
    for s in ("  Criterion of this model: C-error, ", "  Criterion of this model: S-error, ", "weighted sum of the variances of the", "read the median",
              "(median over the prior draws; at the prior means", "(mean over the prior draws; at the prior means",
              "Weighted sum of raw criterion values (D-error, C-error): ", "NOT IDENTIFIED"):
        assert s in texts, s


# ----------------------------------------------------------------------------- the criteria as the search computes them
@pytest.mark.parametrize("rec", runs("gradient"), ids=ident)
def test_gradient(rec):
    """Value, gradient and the vectors behind them, for the draws and surrogates of the search, and after changes of the design."""
    C = compile_spec(spec_of(rec["id"]))
    o = make_options(C.spec, Verbose=0, **m7.load("gradient")["options"])
    DR, Cs = draws(search_model(C, o), o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0)
    D = ref.arr(rec["D"]).astype(int) - 1
    for m, w in enumerate(rec["models"]):
        Mm, d = Cs.model[m], DR[m]
        assert (Mm.crit, Mm.stat, Mm.type) == (w["crit"], w["stat"], w["type"])

        def info(Dq, r=slice(None)):
            return rowinfo(Mm, _X(Mm, Dq), d)[:, r].sum(axis=0)[None]

        It = info(D)
        f, fr = crit(It, Mm, Mm.crit, d)
        assert ref.close(f[0], w["f"]) and ref.close(fr[0], ref.vec(w["fr"]))
        if ref.is_arr(w["A"]):
            T = critvec(Mm, Mm.crit, d)
            A = ref.pages_first(ref.arr(w["A"]), 1)
            assert ref.close(T.A, A.reshape(T.A.shape), rtol=1e-13) and ref.close(T.w, ref.vec(w["w"]), rtol=1e-14)
            assert np.array_equal(T.idx, ref.idx(w["idx"]))
        assert grad_is_bound(Mm) == w["exact"]
        G = critgrad(It, Mm, Mm.crit, d=d)
        Gw = ref.pages_first(ref.arr(w["G"]), 1)
        assert G is not None and ref.close(G, Gw.reshape(G.shape), rtol=1e-9), ref.explain(G, Gw.reshape(G.shape))
        changed = [info(ref.arr(q).astype(int) - 1) for q in rec["changed"]]
        assert ref.close([crit(q, Mm, Mm.crit, d)[0][0] for q in changed], ref.vec(w["changed"]))
        for name, n in (("few", 3), ("four", 4)):
            n = min(n, d.R)
            assert ref.close(crit(info(D, slice(0, n)), Mm, Mm.crit, d, range(n))[0][0], w[name]), name
        # the fast version of the local search gives the same numbers
        pl = kernel.plan(Mm, Mm.crit, d)
        f2, fr2 = kernel.criterion(np.concatenate([It] + changed), pl)
        assert ref.close(f2, np.append(w["f"], ref.vec(w["changed"]))) and ref.close(fr2[0], fr[0])
        for n in (min(3, d.R), min(4, d.R)):
            assert ref.close(kernel.criterion(info(D, slice(0, n)), pl)[0], crit(info(D, slice(0, n)), Mm, Mm.crit, d, range(n))[0])
        if w["exact"]:
            # the first-order value is a lower bound on the criterion of every other design
            for q, v in zip(changed, ref.vec(w["changed"])):
                assert w["f"] + (G * (q[0] - It[0])).sum() <= v * (1 + 1e-12)


@pytest.mark.parametrize("id", ["c_fixed", "s_fixed", "bayes_c_mean", "bayes_s_mean", "c_known", "s_nuisance", "panel_s", "panel_bayes_c", "rp_s"])
def test_gradient_is_the_derivative(id):
    C = compile_spec(spec_of(id))
    o = make_options(C.spec, Verbose=0, BayesDraws=8, RandomDraws=16, LaplaceDraws=8, DrawType="halton")
    DR, Cs = draws(search_model(C, o), o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0)
    Mm, d = Cs.model[0], DR[0]
    rec = next(r for r in runs("gradient") if r["id"] == id)
    A, B = (rowinfo(Mm, _X(Mm, ref.arr(q).astype(int) - 1), d).sum(axis=0) for q in (rec["D"], rec["changed"][4]))
    G = critgrad(A, Mm, Mm.crit, d=d)
    h = 1e-5
    num = (crit((A + h * (B - A))[None], Mm, Mm.crit, d)[0][0] - crit((A - h * (B - A))[None], Mm, Mm.crit, d)[0][0]) / (2 * h)
    f = crit(A[None], Mm, Mm.crit, d)[0][0]
    assert abs(num - (G * (B - A)).sum()) <= 1e-6 * max(abs(num), f)


def test_not_identified():
    """A design that does not identify the model: an infinite criterion, no gradient; the other designs of a batch are not touched."""
    for id in ("c_fixed", "s_fixed", "bayes_c", "panel_s"):
        C = compile_spec(spec_of(id))
        o = make_options(C.spec, Verbose=0, BayesDraws=8, LaplaceDraws=8, DrawType="halton")
        DR, Cs = draws(search_model(C, o), o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, 0)
        Mm, d = Cs.model[0], DR[0]
        D = ref.arr(next(r for r in runs("gradient") if r["id"] == id)["D"]).astype(int) - 1
        good = rowinfo(Mm, _X(Mm, D), d).sum(axis=0)
        bad = rowinfo(Mm, _X(Mm, D[[0] * len(D)]), d).sum(axis=0)
        f = crit(np.stack([bad, good]), Mm, Mm.crit, d)[0]
        assert np.isinf(f[0]) and np.isfinite(f[1]) and critgrad(bad, Mm, Mm.crit, d=d) is None
        assert ref.close(kernel.criterion(np.stack([bad, good]), kernel.plan(Mm, Mm.crit, d))[0], f)


def test_draws_are_needed():
    C = compile_spec(spec_of("c_fixed"))
    with pytest.raises(DceError) as got:
        crit(np.eye(4)[None, None], C.model[0], "c")
    assert got.value.identifier == "dce:internal:draws"
    d = draws(C, 1, 1, 1)[0][0]
    with pytest.raises(DceError):
        crit(np.zeros((1, 3, 4, 4)) + np.eye(4), dataclasses.replace(C.model[0]), "c", dataclasses.replace(
            d, cv=None, Bm=np.stack([d.Bm[0], 2 * d.Bm[0] + 1])))


# ----------------------------------------------------------------------------- Ngene
SCRIPTS = [(rec, run) for rec in (m7.load("ngene") if m7.have("ngene") else []) for run in rec["runs"]]


@pytest.mark.parametrize("rec, run", SCRIPTS, ids=["%s-%s" % (r["id"], "emulate" if q["emulate"] else "default") for r, q in SCRIPTS])
def test_ngene(rec, run):
    if "error" in run:
        with pytest.raises(DceError) as got:
            ngene(rec["script"], Emulate=run["emulate"])
        assert (got.value.identifier, got.value.message) == (run["error"]["identifier"], run["error"]["message"])
        return
    spec = ngene(rec["script"], Emulate=run["emulate"])
    _same(spec, run["spec"])
    assert spec["notes"] == run["notes"] and spec_hash(spec) == run["hash"]
    if "compileError" in run:
        with pytest.raises(DceError) as got:
            compile_spec(spec)
        assert (got.value.identifier, got.value.message) == (run["compileError"]["identifier"], run["compileError"]["message"])
        return
    C = compile_spec(spec)
    assert C.notes == run["compiledNotes"]
    assert [q.crit for q in C.model] == m7.listed(run["crit"]) and [q.stat for q in C.model] == m7.listed(run["stat"])


def test_ngene_covers():
    ok = [run["spec"] for _, run in SCRIPTS if "spec" in run]
    assert {s["criterion"] for s in ok} == {"d", "s", "c"}
    assert sum("error" in run for _, run in SCRIPTS) >= 20


# ----------------------------------------------------------------------------- the command line
@pytest.mark.parametrize("rec", runs("cli"), ids=ident)
def test_command_line(rec, tmp_path):
    """dce_cli: the DCE_RESULT line with the criteria and the willingness to pay (check mode: character for character)."""
    done = o2.replay(rec, tmp_path)
    assert done.code == 0, done.err
    m, p = json.loads(rec["line"]), done.summary
    if p.get("mode") == "check":
        assert o2.mask_text(o2.python_text(done, done.line)) == o2.mask_text(o2.matlab_text(rec, rec["line"]))
        return
    m["files"].pop("mat")
    assert list(p) == list(m) and list(p["files"]) == list(m["files"])
    for a, b in zip(m7.as_list(m["models"]), m7.as_list(p["models"])):
        assert list(a) == list(b)
    if rec["id"] == "generate_no_cost":
        # the search of this specification meets ties (it does for the D-error too) and ends in another design that is as good
        a, b = m["models"], p["models"]
        assert all(a[k] == b[k] == [] for k in ("Cerror", "CerrorAtPriorMeans", "wtp")) and a["costCoefficient"] == b["costCoefficient"] == ""
        assert abs(p["objective"] / m["objective"] - 1) < 0.01 and p["notes"] == m["notes"]
        return
    assert {k: os.path.basename(v) for k, v in p.pop("files").items()} == {k: v.split("\\")[-1] for k, v in m.pop("files").items()}
    # the blocks come from random numbers of each language's own; the design, and every number of the models, is MATLAB's
    diff = o2.compare(m, p, shape=SHAPE_ALWAYS + SHAPE_BLOCKS, text=o2.mask_text)
    assert not diff, str(diff)
