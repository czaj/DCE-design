"""dcedesign.block: the checks of test_dce_block.m, one test (or one parameter set) per check of the MATLAB script.

The numbers come from Bliemer, Hess, Collins & Amaris (2026), ITLS-WP-26-22
(the hotel design), and from exhaustive enumeration on small designs. The
random designs of section 3 are MATLAB's own when tests/reference/b1 is
there (they come from MATLAB's global stream), and designs drawn here in any
case; those of section 6 are reproduced number for number (``MatlabMT``).
"""
import math
from itertools import combinations, permutations

import numpy as np
import pytest

import b1_helpers as h
import reference as ref
from dcedesign import DceError
from dcedesign._matlab import MatlabMT
from dcedesign.block import block

X, BLK, NAMES, ACROSS = h.X, h.BLK, h.NAMES, h.ACROSS


def evaluate(j, **options):
    return block(X, 3, Evaluate=BLK[:, j], Verbose=False, **options)[1]


@pytest.fixture(scope="module")
def within():
    """Section 2: the default search on the hotel design (100 restarts of 2000 proposals, polish, seed 1)."""
    return block(X, 3, Names=NAMES, Verbose=False)


@pytest.fixture(scope="module")
def info_searches():
    """Section 4: the three searches with information."""
    info = h.hotel_info()
    sel0 = block(X, 3, Info=info, Tolerance=0, Verbose=False)[1]
    sel2 = block(X, 3, Info=info, Tolerance=2, Verbose=False)[1]
    bal = block(X, 3, Info=info, Select="balance", Verbose=False)[1]
    return sel0, sel2, bal


# ---- 1. The balance measure reproduces the paper's figures -------------------------------------------
@pytest.mark.parametrize("j, expected", [(0, 55), (1, 67), (2, 88.89), (3, 70)], ids=["N", "O", "B1", "B2"])
def test_1_within_alternative_psi(j, expected):
    assert abs(evaluate(j, Names=NAMES)["Psi"] - expected) < 0.5


@pytest.mark.parametrize("j, expected", [(0, 78), (1, 79), (3, 100)], ids=["N", "O", "B2"])
def test_1_across_alternative_psi(j, expected):
    assert abs(evaluate(j, Names=NAMES, Groups=ACROSS)["Psi"] - expected) < 0.5


def test_1_b1_h2_is_the_global_optimum():
    assert abs(evaluate(2)["h"] ** 2 - 5 / 9) < 1e-12


def test_1_ngene_criterion_of_naive_blocking():
    assert abs(evaluate(0)["corrNgene"] - 0.221) < 5e-4


def test_1_ngene_criterion_of_ngene_blocking_is_zero():
    assert evaluate(1)["corrNgene"] < 1e-12


def test_1_relabelling_changes_the_ngene_criterion_but_not_psi():
    # the six relabellings of the naive blocking: Ngene's criterion runs from 0.221 to 0.424 (the paper), Psi stays
    cr, ps = [], []
    for pm in permutations([1, 2, 3]):
        o = block(X, 3, Evaluate=np.array(pm)[BLK[:, 0] - 1], Verbose=False)[1]
        cr.append(o["corrNgene"])
        ps.append(o["Psi"])
    assert abs(min(cr) - 0.221) < 5e-4 and abs(max(cr) - 0.424) < 5e-4          # check: Ngene criterion range 0.221-0.424
    assert max(ps) - min(ps) < 1e-10                                            # check: Psi invariant to block labels


def test_1_naive_blocking_five_columns_with_an_absent_level():
    assert len(set(evaluate(0)["absent"]["Column"])) == 5


def test_1_ngene_blocking_price_of_hotel_2_absent_from_block_2():
    a = evaluate(1)["absent"]
    assert any(b == 2 and c == "X6" and lv == 0 for b, c, lv in zip(a["Block"], a["Column"], a["Level"]))


# ---- 2. Search finds the paper's optima -----------------------------------------------------------------
def test_2_within_alternative_search_reaches_the_global_optimum(within):
    assert within[1]["Psi"] >= 88.888


def test_2_equal_block_sizes(within):
    assert sorted(np.bincount(within[0])[1:].tolist()) == [6, 6, 6]


def test_2_across_alternative_search_reaches_100():
    _, oA = block(X, 3, Names=NAMES, Groups=ACROSS, Verbose=False)
    assert oA["Psi"] > 99.999


def test_2_same_seed_gives_the_same_blocking(within):
    y2, _ = block(X, 3, Names=NAMES, Verbose=False)
    assert np.array_equal(within[0], y2)


# ---- 3. Global optimum on small designs (exhaustive enumeration) -----------------------------------------
CONFIGS = [(12, 3, [2, 3, 3, 4, 2, 3]), (12, 2, [2, 3, 4, 3, 2, 4, 3]), (12, 4, [3, 2, 3, 2, 3])]


def _numpy_design(c, seed):
    S, B, Lk = CONFIGS[c]
    g = np.random.default_rng(100 * (c + 1) + seed)
    return np.column_stack([g.permutation(np.tile(np.arange(1, L + 1), S // L)) for L in Lk]).astype(float)


def _matlab_design(c, seed):
    for q in h.load("tests")["exhaustive"]:
        if q["config"] == c + 1 and q["seed"] == seed:
            return ref.arr(q["X"]).astype(float), q
    raise KeyError((c, seed))


EXHAUSTIVE = [("numpy", c, seed) for c in range(3) for seed in (1, 2, 3)]
if h.have("tests"):
    EXHAUSTIVE += [("matlab", c, seed) for c in range(3) for seed in (1, 2, 3)]


@pytest.fixture(scope="module")
def partitions():
    return {c: h.all_partitions(S, B) for c, (S, B, _) in enumerate(CONFIGS)}


@pytest.mark.parametrize("source, c, seed", EXHAUSTIVE, ids=["%s-config%d-seed%d" % (s, c + 1, d) for s, c, d in EXHAUSTIVE])
def test_3_search_reaches_the_exhaustive_optimum(source, c, seed, partitions):
    S, B, Lk = CONFIGS[c]
    Sb = [S // B] * B
    Xr, q = (_numpy_design(c, seed), None) if source == "numpy" else _matlab_design(c, seed)
    P = partitions[c]
    assert P.shape[0] == [5775, 462, 15400][c]
    h2all, mall = h.ref_objective_all(Xr, P, B, Sb)
    hmax = math.sqrt(B * sum(L - 1 for L in Lk))
    psi_opt = 100 * (1 - math.sqrt(h2all.min()) / hmax)
    m_opt = int(mall.min())
    psi_lex = 100 * (1 - math.sqrt(h2all[mall == m_opt].min()) / hmax)
    if q is not None:                   # the enumeration here agrees with MATLAB's
        assert abs(psi_opt - q["psiOpt"]) < 1e-9 and m_opt == q["mOpt"] and abs(psi_lex - q["psiLex"]) < 1e-9
    _, o1 = block(Xr, B, RequireAll=False, Restarts=50, Iterations=500, Verbose=False)
    y2, o2 = block(Xr, B, Restarts=50, Iterations=500, Verbose=False)
    h2c, mc = h.ref_objective(Xr, y2, B, Sb)
    assert abs(o1["Psi"] - psi_opt) < 1e-9                                      # check: search reaches global optimum of h^2
    assert mc == m_opt and abs(o2["Psi"] - psi_lex) < 1e-9                      # check: search reaches lexicographic optimum
    assert abs(100 * (1 - math.sqrt(h2c) / hmax) - o2["Psi"]) < 1e-9            # check: objective matches independent implementation


# ---- 4. MNL information diagnostics (Ngene priors of Appendix A) ----------------------------------------
def _exp_ll(Xi, b0, b):
    """Expected log-likelihood at b when choices follow the MNL at b0."""
    v = 0.0
    for Xs in Xi:
        p0 = np.exp(Xs @ b0)
        p0 = p0 / p0.sum()
        u = Xs @ b
        v += p0 @ (u - u.max() - np.log(np.sum(np.exp(u - u.max()))))
    return v


def test_4_information_matrix_matches_the_numerical_hessian():
    info = h.hotel_info()
    oI = evaluate(2, Info=info)
    Xi, b0 = info["X"], info["beta"]
    Hn = np.zeros((7, 7))
    e = 1e-4
    for a in range(7):
        for b in range(7):
            ea = np.zeros(7)
            ea[a] = e
            eb = np.zeros(7)
            eb[b] = e
            Hn[a, b] = (_exp_ll(Xi, b0, b0 + ea + eb) - _exp_ll(Xi, b0, b0 + ea - eb)
                        - _exp_ll(Xi, b0, b0 - ea + eb) + _exp_ll(Xi, b0, b0 - ea - eb)) / (4 * e ** 2)
    rel = np.linalg.norm(-Hn - oI["info"]["I"], 2) / np.linalg.norm(oI["info"]["I"], 2)
    assert rel < 1e-5


def test_4_information_shares_sum_to_one():
    assert abs(evaluate(2, Info=h.hotel_info())["info"]["share"].sum() - 1) < 1e-10


def test_4_single_blocks_are_rank_deficient_and_leave_one_out_is_finite():
    i = evaluate(2, Info=h.hotel_info())["info"]
    assert np.all(np.isinf(i["DerrorBlock"])) and np.all(np.isfinite(i["DerrorLOBO"]))


def test_4_ranks_and_ratios_do_not_depend_on_the_unit_of_the_price():
    info = h.hotel_info()
    oI = evaluate(2, Info=info)
    for unit in (1e-8, 1e8):
        Xu = info["X"].copy()
        Xu[:, :, [0, 6]] *= unit
        oU = evaluate(2, Info={"X": Xu, "beta": info["beta"] / np.array([unit, 1, 1, 1, 1, 1, unit])})
        assert oU["info"] is not None
        assert np.array_equal(oU["info"]["blockRank"], oI["info"]["blockRank"])
        assert np.max(np.abs(oU["info"]["LOBOratio"] / oI["info"]["LOBOratio"] - 1)) < 1e-6
        assert abs(oU["info"]["Derror"] * unit ** (2 * 2 / 7) / oI["info"]["Derror"] - 1) < 1e-6


def test_4_info_selection_at_tolerance_0_keeps_the_best_balance(info_searches):
    sel0, _, bal = info_searches
    assert sel0["info"]["LOBOratio"].max() <= bal["info"]["LOBOratio"].max() + 1e-12 and sel0["Psi"] >= bal["Psi"] - 1e-9


def test_4_info_selection_at_tolerance_2_stays_within_2_points(info_searches, within):
    sel0, sel2, _ = info_searches
    assert sel2["Psi"] >= within[1]["Psi"] - 2 - 1e-9 and sel2["info"]["LOBOratio"].max() <= sel0["info"]["LOBOratio"].max() + 1e-12


# ---- 5. Options: extremes, unequal blocks, tables ---------------------------------------------------------
def test_5_both_price_extremes_in_every_block():
    yE, oE = block(X, 3, Names=NAMES, Extremes=[1, 5], Verbose=False)
    for b in (1, 2, 3):
        for k in (1, 5):
            z = X[yE == b, k]
            assert np.any(z == 0) and np.any(z == 2)
    assert np.all(oE["extremes"]["HasLowest"] & oE["extremes"]["HasHighest"])


def test_5_unequal_block_sizes_respected():
    yU, _ = block(X, 3, BlockSizes=[7, 6, 5], Verbose=False)
    assert np.bincount(yU)[1:].tolist() == [7, 6, 5]


def test_5_table_input_with_a_categorical_column(within):
    Xt = {name: X[:, k] for k, name in enumerate(NAMES)}
    Xt["Purpose"] = [["leisure", "business"][int(v)] for v in X[:, 0]]
    _, oT = block(Xt, 3, Verbose=False)
    assert abs(oT["Psi"] - within[1]["Psi"]) < 1e-9
    assert oT["names"] == NAMES


# ---- 6. Pooled columns, unequal block sizes, rare levels -------------------------------------------------
@pytest.fixture(scope="module")
def stream6():
    """The designs that test_dce_block.m draws from RandStream('mt19937ar', 'Seed', 6), in its order."""
    rs = MatlabMT(6)
    pooled = [np.column_stack([rs.randi(4, 9, 2), rs.randi(2, 9, 2)]).astype(float) for _ in range(8)]
    bound = [np.column_stack([rs.randi(2, 7, 1), rs.randi(3, 7, 1), rs.randi(2, 7, 1)]).astype(float) for _ in range(40)]
    return pooled, bound


def test_6_extremes_with_groups(stream6):
    P9 = h.all_partitions(9, 3)
    assert P9.shape[0] == 280
    for Xr in stream6[0]:
        best = min(h.ref_missing(Xr, y, 3, [1, 1, 2, 2], [0, 1]) for y in P9)
        yG, oG = block(Xr, 3, Groups=[1, 1, 2, 2], Extremes=[0, 1], Restarts=30, Iterations=300, Verbose=False)
        # check: the lowest and highest level are required in each column named
        assert oG["absentRequired"] == h.ref_missing(Xr, yG, 3, [1, 1, 2, 2], [0, 1])
        # check: as few of them missing as in the best of all 280 blockings
        assert oG["absentRequired"] == best


def test_6_no_blocking_has_a_psi_above_the_bound(stream6):
    # blocks of 4 and 3 tasks: the best of all 35 blockings against PsiBound
    over = -math.inf
    used = 0
    for Xr in stream6[1]:
        if np.unique(Xr[:, 0]).size < 2 or np.unique(Xr[:, 1]).size < 3 or np.unique(Xr[:, 2]).size < 2:
            continue
        used += 1
        Lk = Xr.max(axis=0)
        h2 = []
        for comb in combinations(range(7), 4):
            yy = np.full(7, 2)
            yy[list(comb)] = 1
            h2.append(h.ref_objective(Xr, yy, 2, [4, 3])[0])
        _, oB = block(Xr, 2, Evaluate=yy, Verbose=False)
        over = max(over, 100 * (1 - math.sqrt(min(h2)) / math.sqrt(2 * np.sum(Lk - 1))) - oB["PsiBound"])
    assert used > 0 and over < 1e-9


def _avoidable(o):
    a = o["absent"]
    return [(int(b), float(lv)) for b, lv, av in zip(a["Block"], a["Level"], a["Avoidable"]) if av]


def test_6_a_level_that_occurs_once_is_not_avoidably_absent_from_the_other_blocks():
    _, oR = block([1, 2, 2, 2, 2, 3, 3, 3, 2, 2, 3, 3], 3, Evaluate=np.repeat([1, 2, 3], 4), Verbose=False)
    assert _avoidable(oR) == [(1, 3.0)] and len(oR["absent"]["Block"]) == 3


def test_6_two_tasks_with_a_level_could_have_gone_to_the_two_large_blocks():
    _, oS = block([1, 1, 2, 2, 3, 2, 2, 2, 3, 3, 2, 3], 3, Evaluate=np.repeat([1, 2, 3], [5, 5, 2]), Verbose=False)
    assert _avoidable(oS) == [(2, 1.0)] and len(oS["absent"]["Block"]) == 2


def test_6_an_unknown_value_of_select_is_an_error():
    with pytest.raises(DceError) as err:
        block(X, 3, Info=h.hotel_info(), Select="information", Restarts=1, Verbose=False)
    assert err.value.identifier == "dce_block:select"
