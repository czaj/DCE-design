"""Panel information (work package M3-P1): panel.panelinfo and the panel branch of info.designinfo against MATLAB.

The panel cases of tests/reference/cases are compared by test_evaluate.py. Here: tests/reference/p1, written by the
section refP1 of dce_dev_reference.m. Each file is a case with one design of random levels, evaluated by dce_evaluate
with PanelIntegration = 'prior' and the draws in the file: blocks of unequal size with labels in any order, blocks
whose choice sequences are listed next to blocks that are simulated, the limit PanelExactMax, panelUnit, Bayesian
priors, four distributions, two alternatives, a model without random coefficients, probabilities that underflow,
and the errors. "pieces" hold what dd_designinfo adds up: the information of one respondent for every prior draw
and block (dd_panelinfo) and the choice sequences.

Importance sampling is work package M3-P2 (panel.panelis). What dd_designinfo makes of its results (sums, the pooled
estimate, the diagnostics, the simulation error of the D-error) is tested here by replaying the values MATLAB's
dd_panelis and dd_critgrad returned (pieces.importance; pooled.json); the tests that need panel.panelis itself
(test_importance) are skipped until it is there, and those that need the draws of the package until M2-D1.
"""
import copy
import json
import os
from functools import lru_cache

import numpy as np
import pytest

import dcedesign.crit as crit_mod
import dcedesign.info as info_mod
import dcedesign.panel as panel_mod
import m7b_common
import m7c_helpers as m7c
import reference as ref
from dcedesign.betas import betas
from dcedesign.compile import compile_spec
from dcedesign.draws import draws_from_matlab
from dcedesign.errors import DceError
from dcedesign.evaluate import _evaluate
from dcedesign.info import PanelDiag, designinfo
from dcedesign.options import make_options
from dcedesign.panel import all_sequences, panelinfo, simulated_sequences
from dcedesign.regressors import X as regressors, to_levels

P1 = os.path.join(ref.REF, "p1")
pytestmark = pytest.mark.skipif(not os.path.isdir(P1), reason="tests/reference/p1 is missing: run dce_dev_reference in MATLAB")


@lru_cache(maxsize=None)
def p1_case(name: str) -> dict:
    with open(os.path.join(P1, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def p1_names() -> list:
    return sorted(f[:-5] for f in os.listdir(P1) if f.endswith(".json")) if os.path.isdir(P1) else []


def design_of(c: dict) -> dict:
    return c["designs"][0]


EVALUATED = [n for n in p1_names() if "designs" in p1_case(n) and "result" in design_of(p1_case(n))]
FAILED = [n for n in p1_names() if "designs" in p1_case(n) and "error" in design_of(p1_case(n))]


def unpack(x: dict) -> dict:
    return {k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in x.items()}


def model_draws(q, Mm):
    """The draws of one model as MATLAB wrote them (None if the file has none for it)."""
    if not isinstance(q, dict):
        return None
    d = draws_from_matlab(unpack(q), Mm)
    if d.eta is None and Mm.type != "mnl":
        # no random coefficients: MATLAB's eta is 0-by-Rr, and every draw of the coefficients is their mean
        d.eta = np.zeros((ref.arr(q["eta"]).shape[1], 0))
        out = [betas(Mm, d.B[r], d.Sg[r], d.eta) for r in range(d.R)]
        d.Beta, d.dmu, d.dsig = (np.stack([v[k] for v in out]) for k in range(3))
        if ref.arr(q["uSim"]).size:         # and its simulated respondents are 0-by-nSim: empty for MATLAB
            d.uSim = ref.arr(q["uSim"])
            d.etaSim = np.zeros((d.uSim.shape[0], 0))
    return d


def imported_draws(dz: dict, C):
    """The draws of the design as two lists (at the prior means, over the prior distribution)."""
    out = [[model_draws(dz["draws"][key][m], Mm) for m, Mm in enumerate(C.model)] for key in ("fixed", "bayes")]
    for m in range(C.M):                    # a model summarised at the prior means has no second set
        if out[1][m] is None:
            out[1][m] = out[0][m]
    return tuple(out)


def setup(c: dict, dz: dict):
    """What dce_evaluate hands to dd_measures: the compiled specification, the options, level indices and blocks 1..B."""
    spec = copy.deepcopy(c["spec"])
    V = ref.arr(dz["values"])
    y = ref.vec(dz["blocks"])
    spec["rows"] = V.shape[0]
    blocks, sizes = None, None
    if y.size:
        blocks = np.unique(y, return_inverse=True)[1].ravel() + 1
        spec["blocks"] = int(blocks.max())
        sizes = np.bincount(blocks)[1:]
    else:
        spec.pop("blocks", None)
    C = compile_spec(spec, True, sizes)
    opts = dict(c.get("evaluate") or {})
    opts["Verbose"] = 0
    o = make_options(C.spec, **opts)
    D = to_levels(C, V, "The design")
    Cf = copy.copy(C)
    Cf.model = [copy.copy(Mm) for Mm in C.model]
    for Mm in Cf.model:
        Mm.stat = "fixed"
    return C, Cf, o, D, blocks


def evaluate_case(c: dict, dz: dict, options=None, draws=None):
    C = setup(c, dz)[0]
    y = ref.vec(dz["blocks"])
    opts = dict(c.get("evaluate") or {}) if options is None else dict(options)
    opts["Verbose"] = 0
    if y.size:
        opts["Blocks"] = y
    dr = imported_draws(dz, C) if draws is None else draws
    dr = m7c.with_repetitions(dr, "p1", c["id"], C, ref.arr(dz["values"]).shape[0], y.size > 0, also=options is not None)
    return _evaluate(c["spec"], ref.arr(dz["values"]), opts, dr), C


def check_pdg(pdg, w, rtol=1e-10):
    """A PanelDiag against MATLAB's struct pdg."""
    assert isinstance(pdg, PanelDiag)
    got = vars(pdg)
    assert got["integration"] == w["integration"]
    for f, v in w.items():
        if f != "integration" and f not in m7c.NOISE:
            assert ref.close(got[f], ref.arr(v) if ref.is_arr(v) else v, rtol=rtol), (f, got[f], v)
    assert (got["drawsPerSetByBlock"] is None) == ("drawsPerSetByBlock" not in w)


def check_models(r: dict, w: dict):
    """Every field of the models of a result against dce_evaluate."""
    for mm, q in zip(r["models"], w["models"]):
        for f in ("name", "type", "method", "stat", "identified", "parameters"):
            assert mm[f] == q[f], f
        assert np.array_equal(mm["inCriterion"], ref.vec(q["inCriterion"]).astype(bool))
        assert ref.close(mm["prior"], ref.vec(q["prior"]), rtol=0)
        info = ref.arr(q["information"])
        assert ref.close(mm["information"], info, rtol=1e-10), ref.explain(mm["information"], info)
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
        if isinstance(q["bayes"], dict):
            assert m7b_common.same_bayes(mm["bayes"], q["bayes"]), (mm["bayes"], q["bayes"])
        else:
            assert mm["bayes"] is None
        if isinstance(q["panelIntegration"], dict):
            check_pdg(mm["panelIntegration"], q["panelIntegration"])
            m7c.same_noise(mm["panelIntegration"], q["panelIntegration"])
        else:
            assert mm["panelIntegration"] is None


# ---------------------------------------------------------------- dce_evaluate, PanelIntegration = 'prior'
@pytest.mark.parametrize("name", EVALUATED)
def test_evaluate_panel(name):
    c = p1_case(name)
    dz = design_of(c)
    w = dz["result"]
    r, C = evaluate_case(c, dz)
    assert r["specHash"] == w["specHash"] and r["rows"] == w["rows"]
    assert np.array_equal(r["blocks"], ref.vec(w["blocks"]))
    assert np.array_equal(r["levels"], ref.arr(dz["levels"]).astype(int) - 1)
    check_models(r, w)
    assert ref.close(r["objective"], w["objective"]), (r["objective"], w["objective"])
    for f in ("probabilities", "meanShare", "maxProbability", "utilityBalance"):
        assert ref.close(r[f], ref.arr(w[f]) if ref.is_arr(w[f]) else w[f], rtol=1e-12), f
    assert r["checks"]["identified"] == w["checks"]["identified"]
    assert r["notes"] == w["notes"]
    assert len(r["sampleSize"]) == len(w["sampleSize"])
    for a, b in zip(r["sampleSize"], w["sampleSize"]):
        assert a["model"] == b["model"] and a["weakest"] == b["weakest"]
        assert ref.close(a["tasksPerRespondent"], b["tasksPerRespondent"], rtol=1e-14)
        assert ref.close(a["replications"], b["replications"], rtol=1e-10)
        assert a["respondents"] == b["respondents"]


def test_scenarios_cover_the_methods():
    """The reference holds every way dd_designinfo describes a panel evaluation."""
    how = {n: [q["method"] for q in design_of(p1_case(n))["result"]["models"] if q["type"] == "rppanel"] for n in EVALUATED}
    assert how["unequal_exact"] == ["exact over choice sequences"]
    assert how["unequal_mixed"] == ["exact or 100 simulated respondents, by block"]
    assert how["bayes_simulated"] == ["100 simulated respondents"]
    assert how["binary_mixed"] == ["exact or 100 simulated respondents, by block"]
    # J^T = 729 sequences per block: listed when PanelExactMax is 729, simulated when it is 728
    assert how["exact_limit"] == ["exact over choice sequences"] and how["below_limit"] == ["100 simulated respondents"]
    tasks ={n: design_of(p1_case(n))["result"]["models"][-1]["panelIntegration"]["tasks"] for n in EVALUATED}
    assert tasks["unequal_exact"] == 6 and tasks["unequal_mixed"] == 6 and tasks["unit_design_blocks"] == 8 and tasks["no_blocks"] == 6


# ---------------------------------------------------------------- dd_panelinfo, block by block
PIECES = [(n, m) for n in EVALUATED for m, q in enumerate(design_of(p1_case(n)).get("pieces", [])) if isinstance(q, dict)]


@pytest.mark.parametrize("name, m", PIECES, ids=["%s-model%d" % (n, m + 1) for n, m in PIECES])
def test_panelinfo_blocks(name, m):
    c = p1_case(name)
    dz = design_of(c)
    C, Cf, o, D, y = setup(c, dz)
    q = dz["pieces"][m]
    DR = imported_draws(dz, C)
    Xd = regressors(C.model[m], D)
    groups = [ref.idx(g) for g in q["groups"]]
    assert ref.close(Xd, ref.X_of(dz["X"][m]), rtol=1e-14)
    seen = 0
    for key, Cx, d in (("fixed", Cf, DR[0][m]), ("bayes", C, DR[1][m])):
        for b in q.get(key, []):
            rows = groups[b["block"] - 1]
            r = b["draw"] - 1
            I, method, dg = panelinfo(Cx.model[m], Xd[rows], d, r, o.PanelExactMax)
            assert method == b["method"] and dg is None
            want = ref.arr(b["information"])
            assert ref.close(I, want, rtol=1e-10), (key, b["draw"], b["block"], ref.explain(I, want))
            if method == "exact":
                Y = all_sequences(C.J, rows.size)
            else:
                Y = simulated_sequences(Cx.model[m], Xd[rows], d.B[r], d.Sg[r], d.etaSim, d.uSim)
            assert Y.shape == (b["sequences"], rows.size)
            if "Y" in b:
                assert np.array_equal(Y, ref.arr(b["Y"]).astype(int) - 1)
            seen += 1
    assert seen == len(q["fixed"]) + len(q.get("bayes", []))


@pytest.mark.parametrize("name, block, times", [("bayes_simulated", 2, 1000), ("unequal_exact", 2, 200)])
def test_panelinfo_chunks(name, block, times):
    """Sequences are processed in chunks of 4e6 / draws. Repeating every draw many times changes no mean over the
    draws, only the chunks (62 or 312 sequences each): the information stays the one MATLAB computed in one chunk."""
    c = p1_case(name)
    dz = design_of(c)
    C, Cf, o, D, y = setup(c, dz)
    q = dz["pieces"][0]
    b = next(v for v in q["fixed"] if v["block"] == block)
    d = copy.copy(imported_draws(dz, C)[0][0])
    d.Beta, d.dmu, d.dsig = (np.tile(a, (1, times, 1)) for a in (d.Beta, d.dmu, d.dsig))
    assert 4e6 // d.Beta.shape[1] < b["sequences"]
    Xd = regressors(C.model[0], D)
    I, method, _ = panelinfo(Cf.model[0], Xd[ref.idx(q["groups"][block - 1])], d, 0, o.PanelExactMax)
    assert method == b["method"]
    assert ref.close(I, ref.arr(b["information"]), rtol=1e-10), ref.explain(I, ref.arr(b["information"]))


def test_sequences_first_task_fastest():
    Y = all_sequences(3, 2)
    assert Y.tolist() == [[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1], [0, 2], [1, 2], [2, 2]]
    assert all_sequences(2, 1).tolist() == [[0], [1]]


def test_designinfo_rsub():
    """A list of prior draws is a loop range for a panel model: the pages follow its order."""
    c = p1_case("bayes_simulated")
    dz = design_of(c)
    C, Cf, o, D, y = setup(c, dz)
    w = dz["pieces"][0]["rsub"]
    d = imported_draws(dz, C)[1][0]
    rsub = ref.idx(w["rsub"])
    assert rsub.tolist() == [2, 0]
    It, how, pdg = designinfo(C, 0, D, y, d, o, rsub)
    want = ref.pages_first(ref.arr(w["information"]), 2)
    assert It.shape == want.shape == (1, 2, C.model[0].Pt, C.model[0].Pt)
    assert ref.close(It, want, rtol=1e-10), ref.explain(It, want)
    assert how == w["method"]
    check_pdg(pdg, w["panelIntegration"])
    full = designinfo(C, 0, D, y, d, o)[0]
    assert np.array_equal(full[0, [2, 0]], It[0])
    assert np.array_equal(designinfo(C, 0, D, y, d, o, [])[0], full)       # empty: all draws, as in MATLAB


def test_blocks_are_the_labels_not_their_order():
    """Rows are grouped by label whatever the labels are; without labels, or with panelUnit 'design', one respondent answers all."""
    c = p1_case("small_blocks")
    dz = design_of(c)
    C, Cf, o, D, y = setup(c, dz)
    d = imported_draws(dz, C)[0][0]
    It = designinfo(Cf, 0, D, y, d, o)[0]
    assert np.array_equal(designinfo(Cf, 0, D, np.array([-3.0, 0.5, 40.0])[y - 1], d, o)[0], It)
    other_order = designinfo(Cf, 0, D, np.array([7, 9, 2])[y - 1], d, o)[0]      # the same blocks, added up in another order
    assert ref.close(other_order, It, rtol=1e-13)
    one = designinfo(Cf, 0, D, None, d, replace_option(o, PanelExactMax=1e6))
    Cd = copy.copy(Cf)
    Cd.panelUnit = "design"
    same = designinfo(Cd, 0, D, y, d, replace_option(o, PanelExactMax=1e6))
    assert one[1] == same[1] == "exact over choice sequences" and one[2].tasks == same[2].tasks == D.shape[0]
    assert np.array_equal(one[0], same[0]) and not ref.close(one[0], It, rtol=1e-3)


@pytest.mark.parametrize("name", ["unequal_exact", "unequal_mixed", "bayes_simulated", "unit_design_blocks", "no_blocks"])
def test_blocks_in_the_order_of_dd_designinfo(monkeypatch, name):
    """One call of panelinfo per prior draw and block: blocks by ascending label, their rows in the order of the design."""
    c = p1_case(name)
    dz = design_of(c)
    C, Cf, o, D, y = setup(c, dz)
    q = dz["pieces"][0]
    d = imported_draws(dz, C)[1][0]
    Xd = regressors(C.model[0], D)
    calls = []

    def recorder(model, X, dd, r, exactMax):
        calls.append((r, X))
        return np.zeros((model.Pt, model.Pt)), "exact", None

    monkeypatch.setattr(info_mod, "panelinfo", recorder)
    designinfo(C, 0, D, y, d, o)
    want = [(b["draw"] - 1, ref.idx(q["groups"][b["block"] - 1])) for b in q.get("bayes", q["fixed"])]
    assert len(calls) == len(want)
    for (r, X), (wr, rows) in zip(calls, want):
        assert r == wr and np.array_equal(X, Xd[rows])


def replace_option(o, **kw):
    o = copy.copy(o)
    for k, v in kw.items():
        setattr(o, k, v)
    return o


# ---------------------------------------------------------------- dce:panel:draws
def without_respondents(d):
    d = copy.copy(d)
    d.etaSim, d.uSim = None, None           # dd_draws with nSim = 0
    return d


@pytest.mark.parametrize("name", FAILED)
def test_panel_draws_error(name):
    """Sequences that must be simulated without simulated respondents: identifier and message of dce_evaluate."""
    c = p1_case(name)
    dz = design_of(c)
    C = setup(c, dz)[0]
    # the draws MATLAB had: those of a scenario with the same model and the same seed (they do not depend on the design)
    src = design_of(p1_case("no_random_exact" if C.model[0].Pr == 0 else "unequal_mixed"))
    DR = imported_draws(src, C)
    if c["evaluate"].get("EvalPanelRespondents", 100) == 0:
        DR = tuple([without_respondents(d) for d in lst] for lst in DR)
    if c["evaluate"]["PanelIntegration"] == "importance":
        for d in DR[0] + DR[1]:
            d.zIS, d.nIS = np.zeros((2, 16, C.model[0].Pr)), 64      # the error comes before any point is used
    with pytest.raises(DceError) as err:
        evaluate_case(c, dz, draws=DR)
    assert err.value.identifier == dz["error"]["identifier"] == "dce:panel:draws"
    assert err.value.message == dz["error"]["message"]


@pytest.mark.parametrize("name", FAILED)
def test_panel_draws_error_own_draws(name):
    """The same through dcedesign.evaluate with the draws of the package (needs work package M2-D1)."""
    import dcedesign

    c = p1_case(name)
    dz = design_of(c)
    try:
        dcedesign.evaluate(c["spec"], ref.arr(dz["values"]), Blocks=ref.vec(dz["blocks"]), Verbose=0, **c["evaluate"])
    except NotImplementedError as err:
        pytest.skip(str(err))
    except DceError as err:
        assert err.identifier == dz["error"]["identifier"] and err.message == dz["error"]["message"]
    else:
        pytest.fail("dce:panel:draws was not raised")


def test_no_random_coefficients_importance():
    """Without random coefficients there are no points to sample: MATLAB takes the 'prior' path and says so."""
    c = p1_case("no_random_exact")
    dz = design_of(c)
    w = dz["also"]["result"]
    C = setup(c, dz)[0]
    DR = imported_draws(dz, C)
    for d in DR[0] + DR[1]:
        d.zIS, d.nIS = np.zeros((2, 2 ** 17, 0)), 64                 # randn(rz, 0, 2^17, 2) of dd_draws
    r, _ = evaluate_case(c, dz, options=dz["also"]["evaluate"], draws=DR)
    check_models(r, w)
    assert w["models"][0]["panelIntegration"]["integration"] == "prior"
    assert w["models"][0]["DerrorFixed"] == dz["result"]["models"][0]["DerrorFixed"]


# ---------------------------------------------------------------- importance sampling: what dd_designinfo makes of dd_panelis
def importance_draws(dz: dict, C, m: int, run: dict, key: str = "fixed"):
    """The draws of the design with the small pool of points that MATLAB used for the run."""
    if "zIS" in dz["draws"]:                                        # one model, draws with their pool
        d = model_draws(dz["draws"], C.model[m])
    else:
        d = copy.copy(imported_draws(dz, C)[key == "bayes"][m])
        d.zIS = np.transpose(ref.arr(dz["importance"][m]["zIS"]), (2, 1, 0))
    d.nIS = int(run["nIS"])
    d.fill = bool(run["fill"])
    return d


def replay(monkeypatch, C, m, D, y, d, o, run):
    """designinfo with a stand-in for panel.panelis that returns what MATLAB's function returned."""
    Mm = C.model[m]
    blocks = iter(run["blocks"])
    rsub = ref.idx(run["rsub"])

    def panelis(model, X, mu, sg, Y, allSequences, Z, Rh, share=0.8):
        b = next(blocks)
        r = b["draw"] - 1
        n = b["sequences"]
        assert model is Mm and Z is d.zIS and share == 0.8
        assert np.array_equal(mu, d.B[r]) and np.array_equal(sg, d.Sg[r])
        assert bool(allSequences) == b["exact"] == (b["method"] == "exact") and Rh == b["draws"]
        assert Y.shape == (n, X.shape[0])
        if "Y" in b:
            assert np.array_equal(Y, ref.arr(b["Y"]).astype(int) - 1)
        # The scores of the sequences (MATLAB: Pt-by-n-by-2) are not in the file since 0.6.0, whose dd_panelinfo no
        # longer returns them (they served the delta-method figure of 0.5.0): designinfo must not use them.
        S = np.full((2, n, Mm.Pt), 1e3)
        wy = ref.vec(b["wy"]) if "wy" in b else np.full(n, np.nan)
        return ref.arr(b["information"]), {"ess": b["ess"], "noise": b["noise"], "pooled": ref.arr(b["pooled"]), "wy": wy}, S

    monkeypatch.setattr(panel_mod, "panelis", panelis)
    It, how, pdg = designinfo(C, m, D, y, d, o, rsub)
    assert next(blocks, None) is None                               # every block of every prior draw was asked for, in order
    want = ref.pages_first(ref.arr(run["information"]), 2)
    assert ref.close(It, want, rtol=1e-12), ref.explain(It, want)
    assert how == run["method"]
    check_pdg(pdg, run["panelIntegration"], rtol=1e-10)
    return It, pdg


REPLAY = [(n, m, k) for n, m in PIECES for k in range(len(design_of(p1_case(n))["pieces"][m].get("importance", [])))]


@pytest.mark.parametrize("name, m, k", REPLAY, ids=["%s-model%d-run%d" % (n, m + 1, k + 1) for n, m, k in REPLAY])
def test_importance_replay(monkeypatch, name, m, k):
    c = p1_case(name)
    dz = design_of(c)
    C, Cf, o, D, y = setup(c, dz)
    run = dz["pieces"][m]["importance"][k]
    d = importance_draws(dz, Cf, m, run)
    It, pdg = replay(monkeypatch, Cf, m, D, y, d, o, run)
    assert pdg.integration == "importance" and not pdg.pooled
    # what the same evaluation gave through dce_dev_reference's own call of dd_designinfo (the case format)
    twin = next(w for w in dz["importance"][m]["runs"] if bool(w["fill"]) == bool(run["fill"]))
    assert ref.close(It, ref.pages_first(ref.arr(twin["information"]), 2), rtol=1e-12)
    check_pdg(pdg, twin["panelIntegration"])


def test_importance_replay_draws_per_set():
    """With few listed sequences the pool is shared out (fill); simulated blocks keep the draws asked for."""
    runs = design_of(p1_case("unequal_mixed"))["pieces"][0]["importance"]
    per = {bool(w["fill"]): ref.vec(w["panelIntegration"]["drawsPerSetByBlock"]).tolist() for w in runs}
    assert per[False] == [8, 8, 8] and per[True] == [36, 12, 8]      # 2*floor(1024/27/2), 2*floor(1024/81/2), simulated


def test_importance_replay_bayes(monkeypatch):
    """Several prior draws: diagnostics over all of them."""
    c = p1_case("bayes_simulated")
    dz = design_of(c)
    C, Cf, o, D, y = setup(c, dz)
    run = dz["pieces"][0]["importanceBayes"]
    d = importance_draws(dz, C, 0, run, "bayes")
    It, pdg = replay(monkeypatch, C, 0, D, y, d, o, run)
    assert It.shape[1] == 3
    assert pdg.ess == pytest.approx(np.mean([b["ess"] for b in run["blocks"]]), rel=1e-14)
    assert pdg.noise == max(b["noise"] for b in run["blocks"])


def test_importance_replay_pooled(monkeypatch):
    """The noise-corrected sum over blocks is not positive definite: the pooled estimate is reported."""
    c = p1_case("pooled")
    if not c["found"]:
        pytest.skip("dce_dev_reference found no pool of points for which dd_designinfo uses the pooled estimate")
    dz = design_of(c)
    C, Cf, o, D, y = setup(c, dz)
    run = dz["pieces"][0]["importance"][0]
    d = importance_draws(dz, Cf, 0, run)
    It, pdg = replay(monkeypatch, Cf, 0, D, y, d, o, run)
    assert pdg.pooled and pdg.tasks == 1
    xs = Cf.model[0].xs
    corrected = sum(ref.arr(b["information"]) for b in run["blocks"])
    assert ref.close(It[0, 0], sum(ref.arr(b["pooled"]) for b in run["blocks"]), rtol=1e-14)
    assert not np.isfinite(info_mod.logdet(corrected, xs)) and np.isfinite(info_mod.logdet(It[0, 0], xs))


# ---------------------------------------------------------------- importance sampling itself (needs M3-P2, and M1-S2 for the simulation error)
def importance_items():
    out = []
    for cid in ref.case_ids():
        for i, dz in enumerate(ref.case(cid).get("designs", [])):
            for m, q in enumerate(dz.get("importance", [])):
                if isinstance(q, dict):
                    out += [("cases", cid, i, m, k) for k in range(len(q["runs"]))]
    for n in EVALUATED:
        for m, q in enumerate(design_of(p1_case(n)).get("importance", [])):
            if isinstance(q, dict):
                out += [("p1", n, 0, m, k) for k in range(len(q["runs"]))]
    return out


IMPORTANCE = importance_items()


@pytest.mark.parametrize("where, cid, i, m, k", IMPORTANCE, ids=["%s-%s-%d-model%d-run%d" % (a, b, i, m + 1, k + 1) for a, b, i, m, k in IMPORTANCE])
def test_importance(where, cid, i, m, k):
    """designinfo with importance sampling (a pool of 1024 points per set, fill false and true) against dd_designinfo."""
    c = ref.case(cid) if where == "cases" else p1_case(cid)
    dz = c["designs"][i]
    src = dz if "draws" in dz else next(q for q in c["designs"] if q["tag"] == dz["drawsOf"])
    C, Cf, o, D, y = setup(c, dz)
    q = dz["importance"][m]
    run = q["runs"][k]
    d = copy.copy(imported_draws(src, C)[0][m])
    d.zIS = np.transpose(ref.arr(q["zIS"]), (2, 1, 0))
    d.nIS = int(q["nIS"])
    d.fill = bool(run["fill"])
    try:
        It, how, pdg = designinfo(Cf, m, D, y, d, o)
    except NotImplementedError as err:
        pytest.skip(str(err))
    want = ref.pages_first(ref.arr(run["information"]), 2)
    assert ref.close(It, want, rtol=1e-10), ref.explain(It, want)
    assert how == run["method"]
    check_pdg(pdg, run["panelIntegration"])
    assert ref.close(crit_mod.crit(It, Cf.model[m], "d")[0][0], run["DerrorFixed"], rtol=1e-10)
