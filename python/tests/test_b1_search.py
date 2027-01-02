"""dcedesign.block: the search for an assignment.

A search here does not return MATLAB's blocks (other random numbers), so the
tests compare what can be compared:

* pieces of the search by their definitions: the change of the objective by an
  exchange equals the difference of two full evaluations, a polished blocking
  admits no improving exchange, labels are canonical;
* rules that hold exactly for every result: block sizes, labels, the table of
  candidates and the choice among them (``Select``, ``Tolerance``);
* quality against MATLAB: on the blocked designs of the case files, with the
  options of dce_design (information, extremes, 30 restarts), of dce_orthogonal
  (balance only) and with all defaults, the blocks found here are compared
  with the blocks MATLAB found (tests/reference/b1/search.json), criterion by
  criterion, both evaluated by ``block`` itself.
"""
import math
import os

import numpy as np
import pytest

import b1_helpers as h
import reference as ref
from dcedesign import DceError
from dcedesign.block import (_canon_labels, _count_cells, _counts, _make_grouping, _parse_groups, _polish_swaps,
                             _required_cells, _swap_delta, block)

X, NAMES, ACROSS = h.X, h.NAMES, h.ACROSS
SEARCH, search_options, _quiet = h.SEARCH, h.search_options, h.quiet


# ---- pieces of the search -----------------------------------------------------------------------------------
def _setup(V, B, Sb, groups=None, extremes=(), require_all=True):
    """Groupings, required cells and weights as ``block`` builds them, and the lists the search works on."""
    K = V.shape[1]
    gid = _parse_groups(groups, K)
    G = _make_grouping(V, gid)
    Gw = _make_grouping(V, np.arange(K))
    ext = np.unique(np.asarray(extremes, dtype=np.int64))
    ext_group = np.zeros(G.M, dtype=bool)
    ext_group[G.colGroup[ext[G.colGroup[ext] >= 0]]] = True
    own = ext[(G.colGroup[ext] >= 0) & (Gw.colGroup[ext] >= 0)]
    own = own[G.gsize[G.colGroup[own]] > 1]
    Gs = G
    if own.size:
        Gs = _make_grouping(np.column_stack([V, V[:, own]]), np.concatenate([gid, gid.max() + 1 + np.arange(own.size)]))
    Sb = np.asarray(Sb)
    req = _required_cells(G, Gs, Sb, B, require_all, ext_group)
    W = Gs.L[None, :] / np.outer(Sb.astype(float) ** 2, Gs.gsize.astype(float) ** 2)
    W[:, G.M:] = 0.0
    ncell = Gs.M * Gs.Lmax
    code = Gs.colGroup[Gs.active][None, :] * Gs.Lmax + Gs.Z[:, Gs.active]
    codes = [tuple(r) for r in code.tolist()]
    Wc = np.repeat(W, Gs.Lmax, axis=1).tolist()
    Rq = req.reshape(B, ncell).tolist()
    dup = bool(np.any(G.gsize > 1))
    return G, Gs, req, W, codes, Wc, Rq, dup, ncell


def _objective(Gs, G, y, B, W, req):
    C = _count_cells(Gs, np.asarray(y), B)
    return int(np.count_nonzero(req & (C == 0))), float(np.sum(W[:, :, None] * C ** 2)) - B * G.M


SETUPS = [
    dict(name="own columns", K=5, groups=None, extremes=()),
    dict(name="pooled", K=6, groups=[0, 1, 2, 0, 1, 2], extremes=()),
    dict(name="pooled with extremes", K=6, groups=[[0, 3], [1, 4]], extremes=(0, 3, 5)),
    dict(name="no priority of absent levels", K=4, groups=None, extremes=(1,), require_all=False),
]


@pytest.mark.parametrize("cfg", SETUPS, ids=[c["name"] for c in SETUPS])
def test_change_by_an_exchange_equals_the_difference_of_two_evaluations(cfg):
    g = np.random.default_rng(7)
    for trial in range(12):
        S = int(g.integers(8, 20))
        B = int(g.integers(2, 5))
        V = np.column_stack([g.integers(0, int(g.integers(2, 5)), S) for _ in range(cfg["K"])]).astype(float)
        V[: 2, :] = [[0] * cfg["K"], [1] * cfg["K"]]                # no constant column
        Sb = np.full(B, S // B)
        Sb[: S - Sb.sum()] += 1
        G, Gs, req, W, codes, Wc, Rq, dup, ncell = _setup(V, B, Sb, cfg["groups"], cfg["extremes"], cfg.get("require_all", True))
        y = g.permutation(np.repeat(np.arange(B), Sb)).tolist()
        C = _counts(y, codes, B, ncell)
        m0, h0 = _objective(Gs, G, y, B, W, req)
        for _ in range(60):
            s1, s2 = (int(v) for v in g.integers(0, S, 2))
            b1, b2 = y[s1], y[s2]
            if b1 == b2:
                continue
            dm, dh, pairs = _swap_delta(codes[s1], codes[s2], C[b1], C[b2], Wc[b1], Wc[b2], Rq[b1], Rq[b2], dup)
            y2 = list(y)
            y2[s1], y2[s2] = b2, b1
            m1, h1 = _objective(Gs, G, y2, B, W, req)
            assert dm == m1 - m0 and abs(dh - (h1 - h0)) < 1e-10
            assert (pairs is None) == np.array_equal(_count_cells(Gs, np.asarray(y), B), _count_cells(Gs, np.asarray(y2), B))


@pytest.mark.parametrize("cfg", SETUPS, ids=[c["name"] for c in SETUPS])
def test_a_polished_blocking_admits_no_improving_exchange(cfg):
    g = np.random.default_rng(11)
    for trial in range(6):
        S, B = 16, int(g.integers(2, 5))
        V = np.column_stack([g.integers(0, int(g.integers(2, 5)), S) for _ in range(cfg["K"])]).astype(float)
        V[: 2, :] = [[0] * cfg["K"], [1] * cfg["K"]]
        Sb = np.full(B, S // B)
        Sb[: S - Sb.sum()] += 1
        G, Gs, req, W, codes, Wc, Rq, dup, ncell = _setup(V, B, Sb, cfg["groups"], cfg["extremes"], cfg.get("require_all", True))
        y0 = g.permutation(np.repeat(np.arange(B), Sb)).tolist()
        y = _polish_swaps(y0, codes, B, ncell, Wc, Rq, dup)
        assert np.array_equal(np.bincount(y, minlength=B), Sb)
        m0, h0 = _objective(Gs, G, y, B, W, req)
        ms, hs = _objective(Gs, G, y0, B, W, req)
        assert (m0, h0) <= (ms, hs + 1e-9)
        for s1 in range(S - 1):
            for s2 in range(s1 + 1, S):
                if y[s1] != y[s2]:
                    y2 = list(y)
                    y2[s1], y2[s2] = y[s2], y[s1]
                    m1, h1 = _objective(Gs, G, y2, B, W, req)
                    assert not (m1 < m0 or (m1 == m0 and h1 < h0 - 1e-9 - 1e-12))


def test_canonical_labels():
    g = np.random.default_rng(3)
    for Sb in ([4, 4, 4], [5, 4, 4, 3], [7, 6, 5], [3, 3, 2, 2, 2]):
        Sb = np.array(Sb)
        for _ in range(20):
            y = g.permutation(np.repeat(np.arange(Sb.size), Sb))
            yc = _canon_labels(y, Sb)
            assert np.array_equal(np.bincount(yc), Sb)                                  # a block keeps its size class
            assert np.array_equal(_canon_labels(yc, Sb), yc)                            # idempotent
            assert len(set(zip(y.tolist(), yc.tolist()))) == Sb.size                    # a relabelling
            for size in set(Sb.tolist()):                                               # equal sizes: in the order of the first rows
                first = [int(np.flatnonzero(yc == b)[0]) for b in np.flatnonzero(Sb == size)]
                assert first == sorted(first)


# ---- rules that hold for every result -------------------------------------------------------------------------
def _check_result(V, B, y, out, R=None):
    V = np.asarray(V, dtype=float)
    S = V.shape[0]
    assert y.shape == (S,) and set(y.tolist()) == set(range(1, B + 1))
    assert np.array_equal(np.bincount(y)[1:], out["blockSizes"])
    assert np.array_equal(_canon_labels(y - 1, out["blockSizes"]) + 1, y)
    c = out["candidates"]
    n = len(c["Solution"])
    assert sorted(c["Solution"].tolist()) == list(range(1, n + 1))
    assert int(np.count_nonzero(c["Chosen"])) == 1
    R = out["search"]["restarts"] if R is None else R
    assert int(c["Restarts"].sum()) == R and out["search"]["restartPsi"].shape == (R,)
    key = list(zip(c["AbsentRequired"].tolist(), (-c["Psi"]).tolist()))
    assert key == sorted(key)                                                           # fewest absent first, then best balance
    k = int(np.flatnonzero(c["Chosen"])[0])
    assert abs(c["Psi"][k] - out["Psi"]) < 1e-9
    assert c["AbsentRequired"][k] == out["absentRequired"] and abs(c["PsiWithin"][k] - out["PsiWithin"]) < 1e-9
    # the choice among the candidates
    least = c["AbsentRequired"] == c["AbsentRequired"].min()
    best = c["Psi"][least].max()
    if out["search"]["select"] == "info":
        pool = least & (c["Psi"] >= best - out["search"]["tolerance"] - 1e-9)
        assert pool[k] and c["WorstLOBOratio"][k] == c["WorstLOBOratio"][pool].min()
        assert abs(c["WorstLOBOratio"][k] - out["info"]["LOBOratio"].max()) < 1e-9 * max(1.0, c["WorstLOBOratio"][k])
    else:
        pool = least & (c["Psi"] >= best - 1e-9)
        assert pool[k] and c["PsiWithin"][k] == c["PsiWithin"][pool].max()
    assert abs(out["search"]["restartPsi"].max() - c["Psi"].max()) < 1e-9


def test_search_rules_on_the_hotel_design():
    info = h.hotel_info()
    for opts in (dict(), dict(Groups=ACROSS), dict(Groups=ACROSS, Extremes=[1, 5]), dict(Info=info), dict(Info=info, Tolerance=2),
                 dict(Info=info, Select="balance"), dict(BlockSizes=[7, 6, 5]), dict(BlockSizes=[5, 6, 7], Info=info),
                 dict(Polish=False), dict(AcceptEqual=False), dict(RequireAll=False), dict(Iterations=0), dict(Restarts=1)):
        opts = dict(dict(Restarts=20, Iterations=400, Verbose=False), **opts)
        y, out = block(X, 3, **opts)
        _check_result(X, 3, y, out)
        if "BlockSizes" in opts:
            assert out["blockSizes"].tolist() == opts["BlockSizes"]
        assert out["search"]["select"] == ("info" if "Info" in opts and opts.get("Select") != "balance" else "balance")
        y2, out2 = block(X, 3, **opts)
        assert np.array_equal(y, y2) and out2["Psi"] == out["Psi"]                      # the same blocks for the same seed
        # the result is what the given-blocks mode says about these blocks
        ev = {k: v for k, v in opts.items() if k in ("Groups", "Extremes", "Info", "RequireAll")}
        _, oe = block(X, 3, Evaluate=y, Verbose=False, **ev)
        for f in ("Psi", "PsiWithin", "PsiBound", "absentRequired", "corrNgene"):
            assert oe[f] == out[f]


def test_information_changes_the_choice_not_the_search():
    # the same seed gives the same restart solutions with and without Info; only the pick among them can differ
    a = block(X, 3, Restarts=20, Iterations=400, Verbose=False)[1]
    b = block(X, 3, Restarts=20, Iterations=400, Info=h.hotel_info(), Verbose=False)[1]
    assert np.array_equal(a["search"]["restartPsi"], b["search"]["restartPsi"])
    for f in ("Solution", "Psi", "PsiWithin", "AbsentRequired", "Restarts"):
        assert np.array_equal(a["candidates"][f], b["candidates"][f])
    assert np.all(np.isnan(a["candidates"]["WorstLOBOratio"])) and np.all(np.isfinite(b["candidates"]["WorstLOBOratio"]))
    assert a["search"]["select"] == "balance" and b["search"]["select"] == "info"


def test_more_than_60_tasks_only_the_ten_best_starts_are_polished():
    g = np.random.default_rng(5)
    V = np.column_stack([g.permutation(np.resize(np.arange(L), 72)) for L in (4, 3, 2, 4, 3, 2)]).astype(float)
    y, out = block(V, 6, Restarts=14, Iterations=200, Extremes=[0, 3], Verbose=False)
    _check_result(V, 6, y, out)
    assert out["blockSizes"].tolist() == [12] * 6 and out["search"]["polish"]
    # the returned blocks are among the polished ones: no exchange of two tasks improves them
    _, raw = block(V, 6, Restarts=14, Iterations=200, Extremes=[0, 3], Polish=False, Verbose=False)
    assert (out["absentRequired"], -out["Psi"]) <= (raw["absentRequired"], -raw["Psi"])
    Sb = out["blockSizes"]
    G, Gs, req, W, codes, Wc, Rq, dup, ncell = _setup(V, 6, Sb, None, (0, 3))
    y0 = (y - 1).tolist()
    assert _polish_swaps(y0, codes, 6, ncell, Wc, Rq, dup) == y0


def test_seeds_give_different_blocks_of_the_same_quality():
    ys = [block(X, 3, Seed=s, Verbose=False) for s in (1, 2, 3)]
    assert all(abs(o["Psi"] - 100 * (1 - math.sqrt(5 / 9) / math.sqrt(45))) < 1e-9 for _, o in ys)
    assert len({tuple(y.tolist()) for y, _ in ys}) > 1


def test_default_settings():
    for S, B, R, n in ((18, 3, 100, 2000), (18, 4, 100, 2000), (20, 5, 20, 10000), (60, 20, 20, 10000), (63, 21, 5, 40000),
                       (300, 2, 100, 3000), (301, 7, 20, 15050)):
        V = np.column_stack([np.arange(S) % 2, np.arange(S) % 3])
        _, o = block(V, B, Evaluate=np.arange(S) % B + 1, Verbose=False)
        assert (o["search"]["restarts"], o["search"]["iterations"], o["search"]["polish"]) == (R, n, S <= 300)
    # round as MATLAB does: halves away from zero (Python's round would give 1562)
    _, o = block(np.column_stack([np.arange(12) % 2, np.arange(12) % 3]), 2, Evaluate=np.arange(12) % 2 + 1, Restarts=128, Verbose=False)
    assert o["search"]["iterations"] == 1563


def test_options_are_not_case_sensitive_and_unknown_ones_are_refused():
    y1, _ = block(X, 3, restarts=5, ITERATIONS=100, verbose=False)
    y2, _ = block(X, 3, Restarts=5, Iterations=100, Verbose=False)
    assert np.array_equal(y1, y2)
    with pytest.raises(DceError) as err:
        block(X, 3, Restart=5, Verbose=False)
    assert err.value.identifier == "dce:options:unknown"
    for bad in (dict(Seed=-1), dict(Seed=1.5), dict(Tolerance="a")):
        with pytest.raises(DceError) as err:
            block(X, 3, Verbose=False, **bad)
        assert err.value.identifier == "dce:options:value"
    # Restarts and Iterations: the error of dce_block itself since MATLAB 0.6.0
    for bad, text in ((dict(Restarts=2.5), "Restarts must be a whole number of at least 1."), (dict(Restarts=0), "Restarts must be a whole number of at least 1."),
                      (dict(Restarts=math.inf), "Restarts must be a whole number of at least 1."),
                      (dict(Iterations=-1), "Iterations must be a whole number of at least 0."), (dict(Iterations=0.5), "Iterations must be a whole number of at least 0.")):
        with pytest.raises(DceError) as err:
            block(X, 3, Verbose=False, **bad)
        assert (err.value.identifier, err.value.message) == ("dce_block:options", text)


def test_printed_summary_of_a_search(capsys):
    block(X, 3, Names=NAMES, Groups=ACROSS, Info=h.hotel_info(), Restarts=10, Iterations=300)
    lines = capsys.readouterr().out.split("\n")
    assert lines[0] == "" and lines[1] == "dce_block: 18 tasks, 9 columns, 3 blocks (sizes 6 6 6)"
    assert lines[2].startswith("  Search: 10 restarts x 300 swaps, polish 1, seed 1, ") and lines[2].endswith(" s")
    assert lines[3].startswith("  Block level balance Psi = ") and "(pooled groups); within alternatives" in lines[3]
    assert lines[4].startswith("  Relaxation bounds: pooled ")
    assert lines[5].startswith("  Absent levels (block x column): ")
    assert lines[6].startswith("  Ngene correlation criterion (for comparison): ")
    assert lines[7].startswith("  MNL D-error (full design) ") and "; information shares by block: " in lines[7]
    assert lines[8].startswith("  D-error without one block, relative to full: ")
    assert lines[9].startswith("  Distinct restart solutions: ") and lines[9].endswith("; selected by info")
    assert lines[10:] == [""]


@pytest.mark.skipif(not h.have("tests"), reason="tests/reference/b1 is missing")
def test_printed_summary_of_a_search_has_matlabs_lines(capsys):
    """The summary of a search, line by line against MATLAB's, with the numbers that depend on the random numbers masked."""
    import re

    def mask(text):
        text = text[text.rindex("\ndce_block:"):]
        text = re.sub(r"\d+\.\d+ s\n", "# s\n", text)
        text = re.sub(r"Distinct restart solutions: \d+; at best balance: \d+", "Distinct restart solutions: #; at best balance: #", text)
        return re.sub(r"-?\d+\.\d+", "#", text)

    for q in h.load("tests")["hotel"]:
        if q["id"] not in ("no_polish", "across_extremes", "info_tol2"):         # three of MATLAB's searches: enough for the lines
            continue
        block(h.design_of(q["X"]), q["B"], **h.options_of(q["options"]))
        mine = capsys.readouterr().out
        assert mask(mine).split("\n")[:3] == mask(q["summary"]).split("\n")[:3]
        assert [ln.split(":")[0] for ln in mask(mine).split("\n")] == [ln.split(":")[0] for ln in mask(q["summary"]).split("\n")], q["id"]


# ---- quality against MATLAB --------------------------------------------------------------------------------
def _best(c):
    """Fewest absent required cells among the candidates, and the best Psi among those."""
    least = c["AbsentRequired"] == c["AbsentRequired"].min()
    return int(c["AbsentRequired"].min()), float(c["Psi"][least].max())


def compare_with_matlab(q: dict, key: str, seed: int = 1) -> dict:
    """One design of search.json searched here with MATLAB's options; both results by the criteria of ``block``.

    Returns the verdicts 'search' (the best balance any restart reached: absent required cells, then Psi) and
    'chosen' (the blocks returned: absent required cells, Psi within the tolerance of Select, then the worst
    leave-one-block-out ratio or, without information, Psi within alternatives), each -1 (worse than MATLAB),
    0 (equal) or 1 (better), with the numbers.
    """
    V = ref.arr(q["V"])
    w = q[key]
    opts = {"Verbose": False} if key == "plain" else search_options(q, info=key == "design")
    opts["Seed"] = seed
    y, out = _quiet(V, q["B"], **opts)
    _check_result(V, q["B"], y, out)
    # MATLAB's blocks by the same function
    ev = {k: v for k, v in opts.items() if k in ("Names", "Extremes", "Info")}
    _, om = _quiet(V, q["B"], Evaluate=ref.vec(w["y"]), Verbose=False, **ev)
    assert np.array_equal(out["blockSizes"], om["blockSizes"])
    eps = 1e-5              # MATLAB's Psi of a perfectly balanced candidate carries rounding errors of 1e-6 (see test_b1_reference)
    mb, mp = _best(h.candidates_of(w))
    pb, pp = _best(out["candidates"])
    search = (mb > pb) - (mb < pb) or (pp > mp + eps) - (pp < mp - eps)
    if om["absentRequired"] != out["absentRequired"]:
        chosen = 1 if out["absentRequired"] < om["absentRequired"] else -1
    elif out["search"]["select"] == "info":
        a, b = float(out["info"]["LOBOratio"].max()), float(om["info"]["LOBOratio"].max())
        chosen = int(a < b * (1 - 1e-9)) - int(a > b * (1 + 1e-9))
    else:
        chosen = (out["Psi"] > om["Psi"] + eps) - (out["Psi"] < om["Psi"] - eps) \
            or (out["PsiWithin"] > om["PsiWithin"] + eps) - (out["PsiWithin"] < om["PsiWithin"] - eps)
    cm = h.candidates_of(w)                 # what a typical restart of MATLAB reached: the median over its restarts
    typical = float(np.median(np.repeat(np.asarray(cm["AbsentRequired"], dtype=float).ravel(), np.asarray(cm["Restarts"], dtype=int).ravel())))
    return {"search": search, "chosen": chosen, "absent": (out["absentRequired"], om["absentRequired"]), "psi": (out["Psi"], om["Psi"]),
            "bestPsi": (pp, mp), "bestAbsent": (pb, mb), "matlabTypicalAbsent": typical, "select": out["search"]["select"],
            "lobo": (None, None) if out["info"] is None else (float(out["info"]["LOBOratio"].max()), float(om["info"]["LOBOratio"].max())),
            "extremes": (bool(np.all(out["extremes"]["HasLowest"] & out["extremes"]["HasHighest"])),
                         bool(np.all(om["extremes"]["HasLowest"] & om["extremes"]["HasHighest"]))),
            "seconds": (out["search"]["seconds"], w["search"]["seconds"])}


def _slow(config) -> bool:
    return "slow" in (config.getoption("markexpr") or "") or bool(os.environ.get("DCE_SLOW"))


QUICK = list(range(0, len(SEARCH), 5))


def _assert_as_good(results: list) -> None:
    """'As good as MATLAB' over a set of designs.

    Both searches are random: where the best blocking is found by one restart in thirty, which of the two finds
    it is chance (MATLAB reached Psi 100 on the orthogonal design in 1 of its 30 restarts; the search here in
    0 to 2 of 30, depending on the seed). So a single design may be worse, within bounds, but not many of them.
    The counts for five seeds are in the report of M1-B1.

    Absent required cells: at most one more than MATLAB's best. One design of a set (at most 2% of a large set) may
    exceed that when MATLAB's best is one lucky restart: then the blocks found here must still be no worse than
    what a typical restart of MATLAB reached (the median over its restarts). This happens for the design that
    MATLAB 0.6.0 makes for task_t23_large (60 rows in 10 blocks): MATLAB's 30 restarts end with 7, 10, 10, 11, 11,
    11, 13, ... 21 absent cells (median 15.5), the 30 restarts here with 13, 13, 13, 14, ... 21 (seed 1; best 11
    and 12 with seeds 2 and 3). See the report of M7-A.
    """
    lucky = 0
    for r in results:
        if r["bestAbsent"][0] > r["bestAbsent"][1] + 1 or r["absent"][0] > r["absent"][1] + 1:
            assert max(r["bestAbsent"][0], r["absent"][0]) <= r["matlabTypicalAbsent"], r
            lucky += 1
        if r["bestAbsent"][0] == r["bestAbsent"][1]:
            assert r["bestPsi"][0] >= r["bestPsi"][1] - 5.0, r              # and Psi within five points
        assert r["extremes"][0] == r["extremes"][1], r                      # lowest and highest levels in every block: as MATLAB
    assert lucky <= max(1, round(0.02 * len(results))), "in %d of %d designs MATLAB's best blocks have fewer absent cells by more than one" % (
        lucky, len(results))
    worse = sum(r["search"] < 0 for r in results)
    assert worse <= max(2, round(0.15 * len(results))), "the search here is worse than MATLAB's in %d of %d designs" % (worse, len(results))


@pytest.mark.skipif(not SEARCH, reason="tests/reference/b1/search.json is missing")
@pytest.mark.parametrize("key", ["design", "balance"])
def test_quality_against_matlab_quick(key):
    """Every fifth distinct blocked design of the case files, with the options of dce_design and of dce_orthogonal."""
    _assert_as_good([compare_with_matlab(SEARCH[n], key) for n in QUICK])


@pytest.mark.slow
@pytest.mark.skipif(not SEARCH, reason="tests/reference/b1/search.json is missing")
@pytest.mark.parametrize("key", ["design", "balance", "plain"])
def test_quality_against_matlab_all(key, request):
    """All distinct blocked designs of the case files (run with ``-m slow`` or DCE_SLOW=1)."""
    if not _slow(request.config):
        pytest.skip("slow: run with -m slow (or set DCE_SLOW=1)")
    _assert_as_good([compare_with_matlab(q, key) for q in SEARCH if key in q])
