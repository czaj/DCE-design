"""dcedesign.evaluate against dce_evaluate, design by design; simulated models get the draws MATLAB used."""
import math

import numpy as np
import pytest

import m7b_common
import m7c_helpers as m7c
import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.draws import draws_from_matlab
from dcedesign.evaluate import _evaluate
from dcedesign.regressors import X, to_levels

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")

ITEMS = []
for _cid in ref.case_ids():
    for _i, _d in enumerate(ref.case(_cid).get("designs", [])):
        if "result" in _d:
            ITEMS.append((_cid, _i))


def unpack(x):
    return {k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in x.items()}


def imported_draws(c, d, C):
    """The draws of the case as two lists (at the prior means, over the prior distribution), or None."""
    src = d
    if "drawsOf" in d:
        src = next(q for q in c["designs"] if q["tag"] == d["drawsOf"])
    if "draws" not in src:
        return None
    out = []
    for key in ("fixed", "bayes"):
        lst = []
        for m, Mm in enumerate(C.model):
            q = src["draws"][key][m]
            lst.append(draws_from_matlab(unpack(q), Mm) if isinstance(q, dict) else None)
        out.append(lst)
    for m in range(C.M):                    # a model summarised at the prior means has no second set
        if out[1][m] is None:
            out[1][m] = out[0][m]
    return tuple(out)


@pytest.mark.parametrize("cid, i", ITEMS, ids=["%s-%s" % (c, ref.case(c)["designs"][i]["tag"]) for c, i in ITEMS])
def test_evaluate(cid, i):
    c = ref.case(cid)
    d = c["designs"][i]
    w = d["result"]
    V = ref.arr(d["values"])
    y = ref.vec(d["blocks"])
    opts = dict(c.get("evaluate") or {})
    opts["Verbose"] = 0
    if y.size:
        opts["Blocks"] = y
    Ce = compile_spec(w["spec"], True)
    dr = m7c.with_repetitions(imported_draws(c, d, Ce), "cases", cid, Ce, V.shape[0], y.size > 0)
    r = _evaluate(c["spec"], V, opts, dr)

    assert r["specHash"] == w["specHash"]
    assert r["columns"] == w["columns"] and r["alternatives"] == w["alternatives"]
    assert list(r["design"].keys()) == w["tableNames"]
    assert r["rows"] == w["rows"] and r["criterion"] == w["criterion"] and r["seed"] == w["seed"]
    assert np.array_equal(r["levels"], ref.arr(w["levels"]).astype(int) - 1)
    assert np.array_equal(r["blocks"], ref.vec(w["blocks"]))
    assert np.array_equal(to_levels(Ce, V), ref.arr(d["levels"]).astype(int) - 1)
    for m, Mm in enumerate(Ce.model):
        Xm = X(Mm, r["levels"])
        assert ref.close(Xm, ref.X_of(d["X"][m]), rtol=1e-14)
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
        fin = np.isfinite(ref.arr(q["avc"]))
        tol = 1e-10
        if mm["identified"]:
            est = np.isfinite(np.diag(ref.arr(q["avc"])))
            sc = np.sqrt(np.diag(info)[est])
            cond = np.linalg.cond(info[np.ix_(est, est)] / np.outer(sc, sc))
            tol = max(1e-10, 50 * np.finfo(float).eps * cond)
        assert np.array_equal(np.isfinite(mm["avc"]), fin)
        cov, wcov = mm["avc"], ref.arr(q["avc"])
        if fin.any():
            sd = np.sqrt(np.abs(np.diag(wcov)))
            sd[~np.isfinite(sd)] = 1
            assert ref.close(cov / np.outer(sd, sd), wcov / np.outer(sd, sd), rtol=tol), ref.explain(cov, wcov)
        for f in ("se", "tRatio", "Sestimate"):
            assert ref.close(mm[f], ref.vec(q[f]), rtol=2 * tol), (f, ref.explain(mm[f], ref.vec(q[f])))
        if isinstance(q["bayes"], dict):
            assert m7b_common.same_bayes(mm["bayes"], q["bayes"]), (mm["bayes"], q["bayes"])
        else:
            assert mm["bayes"] is None
        if isinstance(q["panelIntegration"], dict):                 # a panel model: how the coefficients were integrated out
            pdg = vars(mm["panelIntegration"])
            assert pdg["integration"] == q["panelIntegration"]["integration"]
            for f, v in q["panelIntegration"].items():
                if f != "integration" and f not in m7c.NOISE:
                    assert ref.close(pdg[f], ref.arr(v) if ref.is_arr(v) else v, rtol=1e-10), f
            m7c.same_noise(mm["panelIntegration"], q["panelIntegration"])
            assert (pdg["drawsPerSetByBlock"] is None) == ("drawsPerSetByBlock" not in q["panelIntegration"])
        else:
            assert mm["panelIntegration"] is None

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
        if math.isfinite(b["replications"]) and abs(b["replications"] * (r["blocks"].max()) % 1 - 0.5) < 0.49:
            assert a["respondents"] == b["respondents"]


def test_evaluate_forms():
    """A matrix, a table with either naming, a result and a csv file are the same design."""
    c = ref.case("base3")
    d = next(q for q in c["designs"] if "result" in q)
    V = ref.arr(d["values"])
    y = ref.vec(d["blocks"])
    r0 = _evaluate(c["spec"], V, {"Blocks": y, "Verbose": 0}, None)
    names = d["result"]["tableNames"][2:]
    t1 = {"Task": np.arange(V.shape[0]) + 1, "Block": y, **{n: V[:, k] for k, n in enumerate(names)}}
    t2 = {"block": y, **{n.upper(): V[:, k] for k, n in enumerate(d["result"]["columns"])}, "extra": y * 0}
    for t in (t1, t2, r0):
        r = _evaluate(c["spec"], t, {"Verbose": 0}, None)
        assert r["objective"] == r0["objective"] and np.array_equal(r["blocks"], r0["blocks"])


def test_evaluate_csv(tmp_path):
    c = ref.case("base3")
    d = next(q for q in c["designs"] if "result" in q)
    V = ref.arr(d["values"])
    y = ref.vec(d["blocks"])
    names = d["result"]["tableNames"]
    f = tmp_path / "old_design.csv"
    with open(f, "w") as h:
        h.write(",".join(names) + "\n")
        for s in range(V.shape[0]):
            h.write(",".join(["%d" % (s + 1), "%d" % y[s]] + ["%.15g" % v for v in V[s]]) + "\n")
    import dcedesign

    r = dcedesign.evaluate(c["spec"], str(f), Verbose=0)
    assert ref.close(r["objective"], d["result"]["objective"])
