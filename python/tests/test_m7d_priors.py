"""Correlated Bayesian priors (model.priorCovariance) against MATLAB: compiler, draws, check, evaluation, search.

Reference: tests/reference/m7d/priors.json. All draws are Halton draws, which Python makes itself, so every number is
compared to 1e-10; the messages of the errors word for word.
"""
import json

import numpy as np
import pytest

import dcedesign
import m7b_common as m7b
import m7d_helpers as m7d
import reference as ref
import s4_common as s4
import test_s4_design as design_tests
from advice_reference import masked
from dcedesign._matlab import jsonencode
from dcedesign.compile import compile_spec
from dcedesign.draws import draws
from dcedesign.errors import DceError
from dcedesign.options import make_options
from dcedesign.report import report_text
from dcedesign.search.model import search_model

pytestmark = pytest.mark.skipif(not m7d.have("priors"), reason="tests/reference/m7d is missing: run dce_dev_reference('Only', '^m7d') in MATLAB")
RUNS = m7d.runs("priors")
ERRORS = m7d.runs("priors", "errors")
SEARCHES = m7d.runs("priors", "searches")


def ids(lst):
    return [r["id"] for r in lst]


def same_pcov(pc, w):
    if not w:
        assert pc is None
        return
    assert pc.names == w["names"]
    assert np.array_equal(pc.par, ref.idx(w["par"])) and np.array_equal(pc.spread, ref.arr(w["spread"]).ravel())
    for f in ("V", "sd", "L"):
        # the factor of a singular matrix is a difference of nearly equal numbers: rounding is that of the matrix
        assert np.allclose(getattr(pc, f), ref.arr(w[f]).reshape(np.shape(getattr(pc, f))), rtol=1e-10, atol=1e-12 * np.max(ref.arr(w["sd"]))), f


@pytest.mark.parametrize("rec", RUNS, ids=ids(RUNS))
def test_compile_and_draws(rec):
    C = compile_spec(json.loads(rec["specText"]))
    Mm = C.model[0]
    same_pcov(Mm.pcov, rec["pcov"])
    for f in ("bdist", "ba", "bb", "sdist", "sa", "sb"):
        assert ref.close(getattr(Mm, f), ref.vec(rec[f])), f
    assert Mm.stat == rec["stat"] and C.notes == rec["compiledNotes"]
    d = draws(C, 64, 8, 3, "halton")[0][0]
    assert ref.close(d.B.T, ref.arr(rec["draws"]["B"])) and ref.close(d.Sg.T, ref.arr(rec["draws"]["Sg"]))
    for q in rec["surrogates"]:
        Cs = search_model(C, make_options(C.spec, PanelSurrogate=q["surrogate"], LaplaceDraws=8))
        same_pcov(Cs.model[0].pcov, q["pcov"])
        assert Cs.model[0].stat == q["stat"]
        d = draws(Cs, 32, 8, 3, "halton")[0][0]
        assert ref.close(d.B.T, ref.arr(q["B"])), q["surrogate"]
        assert ref.close(np.zeros(0) if d.Sg is None else d.Sg.T, ref.arr(q["Sg"])), q["surrogate"]


@pytest.mark.parametrize("rec", RUNS, ids=ids(RUNS))
def test_check(rec, capsys):
    info = dcedesign.check(json.loads(rec["specText"]), Verbose=True)
    w = rec["check"]
    mm, q = info["models"][0], w["models"][0]
    assert mm["reading"] == q["reading"] and mm["stat"] == q["stat"] and info["specHash"] == w["specHash"]
    assert mm["coefficients"]["Prior"] == [c["Prior"] for c in q["coefficients"]]
    assert mm["coefficients"]["Random"] == [c["Random"] for c in q["coefficients"]]
    assert info["notes"] == w["notes"] and masked(info["advice"]) == masked(w["advice"])
    pc = rec["priorCorrelation"]
    assert ("priorCorrelation" in mm) == bool(pc)
    if pc:
        assert mm["priorCorrelation"]["names"] == pc["names"]
        assert np.allclose(mm["priorCorrelation"]["matrix"], ref.arr(pc["matrix"]), rtol=0, atol=1e-12)
    line = [s for s in rec["printed"].splitlines() if s.startswith("Correlated normal prior")]
    assert [s for s in capsys.readouterr().out.splitlines() if s.startswith("Correlated normal prior")] == line


@pytest.mark.parametrize("rec", RUNS, ids=ids(RUNS))
def test_evaluate(rec):
    r = dcedesign.evaluate(json.loads(rec["specText"]), ref.arr(rec["values"]), Blocks=ref.vec(rec["blocks"]), Verbose=0, **m7d.pairs(rec["options"]))
    w = rec["result"]
    mm = r["models"][0]
    assert r["specHash"] == w["specHash"]
    assert ref.close(mm["Derror"], ref.vec(w["Derror"])) and ref.close(mm["DerrorFixed"], ref.vec(w["DerrorFixed"]))
    assert ref.close(r["objective"], w["objective"])
    if w["bayes"]:
        assert m7b.same_bayes(mm["bayes"], w["bayes"])
    assert r["notes"] == w["notes"]
    want, got = rec["report"], report_text(r)
    from o2_reference import mask_text

    assert mask_text(got).splitlines() == mask_text(want).splitlines()


@pytest.mark.parametrize("rec", ERRORS, ids=ids(ERRORS))
def test_errors(rec):
    spec = json.loads(rec["specText"])
    if not rec["identifier"]:
        assert dcedesign.check(spec)["specHash"] == rec["specHash"]
        return
    with pytest.raises(DceError) as got:
        dcedesign.check(spec)
    assert (got.value.identifier, got.value.message) == (rec["identifier"], rec["message"])


def test_diagonal_matrix_is_independent_priors():
    """Bit for bit: the draws and the D-error of N(mean, sd)."""
    a, b = (json.loads(next(r for r in RUNS if r["id"] == k)["specText"]) for k in ("diagonal", "independent"))
    for method in ("halton", "sobol"):
        da, db = (draws(compile_spec(s), 256, 1, 3, method)[0][0].B for s in (a, b))
        assert np.array_equal(da, db)
    V = ref.arr(RUNS[0]["values"])
    ra, rb = (dcedesign.evaluate(s, V, Blocks=ref.vec(RUNS[0]["blocks"]), Verbose=0)["models"][0] for s in (a, b))
    assert ra["Derror"] == rb["Derror"] and ra["bayes"]["q95"] == rb["bayes"]["q95"]


@pytest.mark.parametrize("name", ["scrambled", "repaired", "panel"])
def test_sobol_draws_have_the_covariance(name):
    C = compile_spec(json.loads(next(r for r in RUNS if r["id"] == name)["specText"]))
    pc = C.model[0].pcov
    d = draws(C, 8192, 4, 3, "sobol")[0][0]
    Z = np.column_stack([d.Sg[:, list(C.model[0].ridx).index(p)] if s else d.B[:, p] for p, s in zip(pc.par, pc.spread)])
    assert np.max(np.abs(np.cov(Z.T) - pc.V) / np.outer(pc.sd, pc.sd)) < 0.01


def test_sizes_of_json_matrices():
    """jsonencode(jsondecode(text)): a matrix with one row or one column loses its inner brackets."""
    for q in m7d.load("priors")["json"]:
        if q["text"] != "-0":               # MATLAB reads a zero without its sign; Python keeps it
            assert jsonencode(json.loads(q["text"])) == q["again"], q["text"]


QUICK = ("scrambled", "small_free")


@pytest.mark.parametrize("rec", SEARCHES, ids=[s4.label(r) for r in SEARCHES])
def test_search(rec, request):
    """The same seed gives MATLAB's design (Halton draws); ``run`` of test_s4_design says what else is compared."""
    if not design_tests.slow(request) and not (rec["id"] in QUICK and rec["options"]["Seed"] == 1):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    how = design_tests.run(rec)
    print(s4.label(rec), how)
    assert how in ("same", "tie, same design")
