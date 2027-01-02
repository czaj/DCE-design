"""What the surrogate is for: it orders designs as the panel criterion does. Work package M3-L1.

tests/reference/l1/ranking.json (l1Ranking of dce_dev_reference.m): for designs of two specifications
(starts of dd_initial, and designs that dd_localsearch reached with the surrogate), the criterion of the
surrogate as the search sees it (every block taken as the average block), the Laplace criterion block
by block with eight times the draws (the last stage of dce_design) and the panel D-error that
dce_evaluate reports (exact over the choice sequences, coefficients integrated by importance sampling).
"""
import dataclasses
import os

import numpy as np
import pytest
from scipy.stats import rankdata

import l1_common as l1
import reference as ref
from dcedesign.crit import crit
from dcedesign.evaluate import evaluate
from dcedesign.info import rowinfo
from dcedesign.laplace import lapdesign
from dcedesign.regressors import X, values
from dcedesign.search.model import search_model

pytestmark = pytest.mark.skipif(not l1.have("ranking.json"), reason="tests/reference/l1 is missing: run dce_dev_reference('Only', '^l1$') in MATLAB")
RECS = l1.load("ranking.json")["records"] if l1.have("ranking.json") else []


def spearman(a, b) -> float:
    """Rank correlation; values equal to nine digits share a rank (the same design in other blocks has the same surrogate)."""
    ra, rb = (rankdata(np.array([float("%.9g" % v) for v in x])) for x in (a, b))
    return float(np.corrcoef(ra, rb)[0, 1])


def surrogates(rec):
    """(search criterion, criterion block by block) of every design, with the draws MATLAB used."""
    C, Cs, DR, o = l1.search_setup(rec)
    Mm, d = Cs.model[0], DR[0]
    oL = dataclasses.replace(o, LaplaceDraws=8 * o.LaplaceDraws, Seed=o.Seed + 7331)
    CL, DRL = l1.with_matlab_draws(search_model(C, oL), [rec["BL"]], rec["lapL"])
    ML = CL.model[0]
    groups = l1.groups_of(ref.vec(rec["y"]))
    fs, fl = [], []
    for D in (l1.levels(D) for D in rec["designs"]):
        Xd = X(Mm, D)
        fs.append(crit(rowinfo(Mm, Xd, d).sum(axis=0)[None], Mm, "d")[0][0])
        fl.append(crit(lapdesign(ML, Xd, DRL[0], groups), dataclasses.replace(ML, lap=None), "d")[0][0])
    return C, np.array(fs), np.array(fl)


@pytest.mark.parametrize("rec", RECS, ids=[r["id"] for r in RECS])
def test_surrogate_orders_designs_like_the_panel_criterion(rec):
    C, fs, fl = surrogates(rec)
    assert ref.close(fs, ref.vec(rec["surrogate"]), rtol=1e-10)
    assert ref.close(fl, ref.vec(rec["laplaceByBlock"]), rtol=1e-10)
    panel = ref.vec(rec["panel"])
    assert all(m == "exact over choice sequences" for m in rec["method"])
    r_search, r_block = spearman(fs, panel), spearman(fl, panel)
    print("\n%s, %d designs: rank correlation with the panel D-error of dce_evaluate: surrogate of the search %.3f, block by block %.3f; "
          "ratio to the panel D-error %.3f to %.3f and %.3f to %.3f"
          % (rec["id"], fs.size, r_search, r_block, (fs / panel).min(), (fs / panel).max(), (fl / panel).min(), (fl / panel).max()))
    assert r_search > 0.85 and r_block > 0.85
    # the searched designs are better than the starts under the panel criterion too: that is what the surrogate is for
    kind = np.array(rec["kind"])
    assert panel[kind == "searched"].max() < panel[kind == "start"].min()


@pytest.mark.slow
@pytest.mark.parametrize("rec", RECS, ids=[r["id"] for r in RECS])
def test_panel_criterion_of_evaluate(rec, request):
    """Python's own evaluation of these designs (its own draws) gives MATLAB's panel D-errors within the simulation error.

    About 20 seconds per specification: runs with ``-m slow`` or DCE_SLOW=1.
    """
    if os.environ.get("DCE_SLOW") != "1" and "slow" not in (request.config.getoption("markexpr") or ""):
        pytest.skip("slow: run with -m slow or DCE_SLOW=1")
    C, fs, fl = surrogates(rec)
    y = ref.vec(rec["y"]).astype(int)
    panel = ref.vec(rec["panel"])
    mine = np.array([evaluate(rec["spec"], values(C, l1.levels(D)), Blocks=y, Verbose=0)["models"][0]["Derror"] for D in rec["designs"]])
    assert np.max(np.abs(mine / panel - 1)) < 0.005
    assert spearman(mine, panel) > 0.98
