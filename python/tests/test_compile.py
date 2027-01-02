"""The compiled specification: every field equal to what dd_compile gives in MATLAB."""
import numpy as np
import pytest

import reference as ref
from dcedesign.betas import beta0
from dcedesign.compile import compile_spec
from dcedesign.regressors import lincols, regrange
from dcedesign.spec import spec_hash

pytestmark = pytest.mark.skipif(not ref.have_reference(), reason="tests/reference is missing: run dce_dev_reference in MATLAB")
IDS = [c for c in ref.case_ids() if "error" not in ref.case(c)["compiled"]]


def same(a, b):
    assert ref.close(a, b, rtol=0, atol=0), ref.explain(a, b)      # exactly equal: reading a specification involves no arithmetic


@pytest.mark.parametrize("cid", IDS)
def test_compiled(cid):
    c = ref.case(cid)
    w = c["compiled"]
    C = compile_spec(c["compiledFrom"])
    for f in ("name", "J", "S", "B", "K", "M", "criterion", "constantsIn", "balance", "panelUnit", "unique", "mirror",
              "altNames", "colName", "colAttr", "attrNames", "constantNames", "rejectExpr", "requireExpr", "notes", "version"):
        assert getattr(C, f) == w[f], f
    assert np.array_equal(C.colAlt, ref.idx(w["colAlt"]))
    assert np.array_equal(C.L, ref.vec(w["L"]))
    assert np.array_equal(C.colIndex, ref.arr(w["colIndex"]).astype(int) - 1)
    assert np.array_equal(C.scenCol, ref.idx(w["scenCol"]))
    same(C.w, ref.vec(w["w"]))
    assert (C.maxProb is None) == (ref.vec(w["maxProb"]).size == 0)
    if C.maxProb is not None:
        assert C.maxProb == ref.vec(w["maxProb"])[0]
    for k in range(C.K):
        same(C.levels[k], ref.vec(w["levels"][k]))
        same(C.lo[k], ref.vec(w["lo"][k]))
        same(C.hi[k], ref.vec(w["hi"][k]))
    assert C.fixed == {a: {k: float(v) for k, v in sub.items()} for a, sub in w["fixed"].items()}
    assert C.base == {k: float(v) for k, v in w["base"].items()}
    assert {k: (v if isinstance(v, list) else [v]) for k, v in w["labels"].items()} == C.labels
    assert list(C.globalLevels) == list(w["globalLevels"])
    for a in C.globalLevels:
        same(C.globalLevels[a], ref.vec(w["globalLevels"][a]))
    assert np.array_equal(lincols(C), ref.vec(w["lincols"]).astype(bool))
    assert len(C.mirrorPairs) == len(w["mirrorPairs"])
    for mp, q in zip(C.mirrorPairs, w["mirrorPairs"]):
        assert np.array_equal(mp.ka, ref.idx(q["ka"])) and np.array_equal(mp.kb, ref.idx(q["kb"]))
    assert len(C.dom) == len(w["dom"])
    for d, q in zip(C.dom, w["dom"]):
        assert (d.a, d.b) == (q["a"] - 1, q["b"] - 1)
        assert np.array_equal(d.ka, ref.idx(q["ka"])) and np.array_equal(d.kb, ref.idx(q["kb"]))
        same(d.va, ref.vec(q["va"]))
        same(d.vb, ref.vec(q["vb"]))
        assert np.array_equal(d.comp, ref.vec(q["comp"]).astype(bool))
        for u, v in zip(d.ua + d.ub, q["ua"] + q["ub"]):
            assert ref.close(np.atleast_1d(u), ref.vec(v), rtol=1e-14), ref.explain(np.atleast_1d(u), ref.vec(v))


@pytest.mark.parametrize("cid", IDS)
def test_models(cid):
    c = ref.case(cid)
    C = compile_spec(c["compiledFrom"])
    for Mm, w in zip(C.model, c["compiled"]["model"]):
        for f in ("name", "type", "J", "P", "T", "Pr", "Pt", "Peff", "isBayes", "stat", "exMode", "parNames", "parBase",
                  "thNames", "thBase", "zeroPrior", "zeroPriorLn"):
            assert getattr(Mm, f) == w[f], f
        assert np.array_equal(Mm.tAlt, ref.idx(w["tAlt"]))
        assert np.array_equal(Mm.tPar, ref.idx(w["tPar"]))
        assert np.array_equal(Mm.ridx, ref.idx(w["ridx"]))
        assert np.array_equal(Mm.tCol, ref.arr(w["tCol"]).astype(int).reshape(Mm.T, 3) - 1)
        assert np.array_equal(Mm.tNF, ref.vec(w["tNF"]))
        for f in ("tConst", "b0", "bdist", "ba", "bb", "rdist", "rsign", "s0", "sdist", "sa", "sb"):
            same(getattr(Mm, f), ref.vec(w[f]))
        assert np.array_equal(Mm.eff, ref.vec(w["eff"]).astype(bool))
        assert ref.close(Mm.xs, ref.vec(w["xs"]), rtol=1e-14)
        assert ref.close(beta0(Mm), ref.vec(w["beta0"]), rtol=1e-15)
        for t in range(Mm.T):
            for f in range(3):
                tab = ref.vec(w["tTab"][t][f])
                assert (Mm.tTab[t][f] is None) == (tab.size == 0)
                if tab.size:
                    same(Mm.tTab[t][f], tab)
        for k in range(C.K):
            assert np.array_equal(Mm.colTerms[k], ref.idx(w["colTerms"][k]))
        assert len(Mm.reg) == len(w["reg"])
        for r, q in zip(Mm.reg, w["reg"]):
            assert (r.name, r.coding, r.attr, r.inline) == (q["name"], q["coding"], q["attr"], q["inline"])
            assert np.array_equal(r.idx, ref.idx(q["idx"]))
            same(r.nb, ref.vec(q["nb"]))
        lo, hi, names = regrange(C, Mm)
        same(lo, ref.vec(w["regrange"]["lo"]))
        same(hi, ref.vec(w["regrange"]["hi"]))
        assert names == w["regrange"]["names"]


@pytest.mark.parametrize("cid", IDS)
def test_hash(cid):
    """The identification of a specification is the same in both languages, also for the file as a person wrote it."""
    c = ref.case(cid)
    assert spec_hash(c["compiledFrom"]) == c["compiled"]["hash"]
    orig = ref.original_spec(cid)
    if orig is not None and c["kind"] == "efficient":
        assert spec_hash(orig) == c["compiled"]["hash"]
        C1 = compile_spec(orig)
        C2 = compile_spec(c["compiledFrom"])
        assert C1.colName == C2.colName and C1.notes == C2.notes
        assert all(np.array_equal(a.b0, b.b0) and a.parNames == b.parNames for a, b in zip(C1.model, C2.model))
