"""Exchanges within blocks on the objective with the panel model itself. Port of private/dd_panelpolish.m. Work package M3-L2.

The search of ``search.localsearch`` needs models that add up over choice
tasks, so a panel mixed logit enters it through a surrogate. This stage works
on the real objective: the panel information is computed per respondent, that
is per block (``C.panelUnit`` 'block') or over all rows ('design').

Moves: exchange the levels of two tasks in one column, both tasks in the same
block. This keeps the level frequencies of every column in the whole design
and inside every block, so the blocking stays as balanced as it was. A move is
applied as soon as it lowers the objective; passes repeat until none does, the
allowed number of passes has run, or ``o.MaxTime`` is reached.

The order in which blocks, columns and pairs of tasks are visited comes from
substream 9001 of MATLAB's generator of the search (``_mrg``), with MATLAB's
calls in MATLAB's order. A move is accepted when it lowers the objective by
more than 1e-9 of it, so rounding does not decide: with the same draws the
stage makes MATLAB's exchanges for a seed.
"""
from __future__ import annotations

import copy
import time
from dataclasses import replace
from typing import Any, Optional, Sequence

import numpy as np

from . import rng as _rng
from .crit import crit
from .draws import draws as make_draws
from .feasible import dups, rowok
from .info import rowinfo
from .laplace import lapinfo
from .panel import panelinfo
from .regressors import X as _X

#: A move must lower the objective by more than this share of it (dd_panelpolish.m, lines 166 and 188; not ``o.Tol``).
GAIN = 1e-9
#: Seed offset of the respondents on whom a move is confirmed (dd_panelpolish.m, line 93).
CONFIRM_SEED = 4409
#: Numbers in the task informations of a Laplace model (rows * draws * P * P) up to which they are kept between
#: moves, so that a move computes two tasks and not its whole block.
_KEEP_ELEMENTS = 3e7


def _repeat_check(C):
    """``f(D) -> bool``: does the design hold a repeated task? The same answer as ``dups(C, D).any()``, much faster.

    The stage asks for every move, so the rows are compared through exact
    whole-number codes (one per task, mixed radix over the levels) and not by
    sorting them. A task repeats another when the two are equal, or, with
    ``C.mirror``, when one equals the other after two interchangeable
    alternatives have changed places. A task that is its own mirror image is
    no repeat.
    """
    if not C.unique:
        return lambda D: False
    sizes = [int(v) for v in C.L]
    total = 1
    for v in sizes:
        total *= v
    if total >= 2 ** 62:                    # the codes would not fit: the general function
        return lambda D: bool(dups(C, D).any())
    radix = np.cumprod([1] + sizes[:-1]).astype(np.int64)
    pairs = []
    if C.mirror:
        pairs = [(np.concatenate([mp.ka, mp.kb]), np.concatenate([mp.kb, mp.ka])) for mp in C.mirrorPairs]

    def any_repeat(D: np.ndarray) -> bool:
        code = D @ radix
        if len(set(code.tolist())) < code.size:
            return True
        for a, b in pairs:
            Dm = D.copy()
            Dm[:, a] = D[:, b]
            eq = (Dm @ radix)[:, None] == code[None, :]
            np.fill_diagonal(eq, False)
            if eq.any():
                return True
        return False

    return any_repeat


def _group_rows(C, y: np.ndarray):
    """(rows_of, grp_of, grp_rows): the rows of every block, and the rows that one respondent answers.

    Exchanges are always within blocks. A respondent answers a block
    (``C.panelUnit`` 'block') or every row ('design').
    """
    S = y.size
    rows_of = [np.flatnonzero(y == b) for b in np.unique(y)]
    if C.panelUnit == "block":
        grp_of = np.zeros(S, dtype=np.int64)
        for g, rows in enumerate(rows_of):
            grp_of[rows] = g
        return rows_of, grp_of, rows_of
    return rows_of, np.zeros(S, dtype=np.int64), [np.arange(S)]


def panelpolish(C, D: np.ndarray, y: Optional[np.ndarray], o, scale: Sequence[float], Cs=None, DRs: Optional[Sequence] = None, *,
                draws: Optional[Sequence] = None, confirm_draws: Optional[Sequence] = None, rng: Any = None):
    """Improve a blocked design by exchanges within blocks (dd_panelpolish): (D, st).

    D [S, K]: level indices; y [S]: the block of every row (None: one block);
    scale [M]: one positive number per model; the objective is the sum over
    the active models of ``w[m] * criterion[m] / scale[m]``.

    With Cs and DRs (from ``search_model`` and ``draws``, surrogate 'laplace';
    the pair that ``draws`` returned) the panel information is the Laplace
    approximation, block by block, which is fast and has no simulation noise.
    ``scale[m]`` then also turns the approximate criterion of model m into the
    units of the panel criterion. The passes are limited by ``o.MaxPasses``.

    Otherwise panel models are evaluated at their prior means, and the passes
    are limited by ``o.PanelPolish``. Where a block has too many choice
    sequences to list, they are simulated: moves are screened on
    ``o.PanelRespondents`` respondents and those that lower the objective are
    confirmed on up to four times as many others before they are applied
    (``st['confirmed']``).

    st: ``passes``, ``moves``, ``evaluations``, ``before`` and ``after`` [M]
    (the criteria of the models on the sample that decides: the confirming
    one, if there is one; 0 for a model without weight), ``timedOut``,
    ``confirmed``.

    draws, confirm_draws: for tests. The draws of every model in place of
    those generated from ``o.Seed`` (and ``o.Seed + 4409``), so that MATLAB's
    can be fed in. rng: the generator of the visiting order (``permutation``);
    default substream 9001 of MATLAB's generator for ``o.Seed``.
    """
    D = np.array(D, dtype=np.int64)
    S, K, M = D.shape[0], C.K, C.M
    w = np.asarray(C.w, dtype=float).ravel()
    act = [int(m) for m in np.flatnonzero(w > 0)]
    scale = np.asarray(scale, dtype=float).ravel()
    y = np.ones(S, dtype=np.int64) if y is None or np.size(y) == 0 else np.asarray(y).ravel()
    is_panel = [C.model[m].type == "rppanel" for m in range(M)]
    lap = Cs is not None
    if lap:
        Cp, DR = Cs, DRs
    else:
        Cp = copy.copy(C)
        Cp.model = list(C.model)
        for m in act:
            if is_panel[m]:
                Cp.model[m] = replace(C.model[m], stat="fixed")
        n_is = o.PanelDraws * (o.PanelIntegration == "importance")
        DR = draws
        if DR is None:
            DR, Cp = make_draws(Cp, o.BayesDraws, o.RandomDraws, o.Seed, o.DrawType, o.PanelRespondents, n_is)
    rows_of, grp_of, grp_rows = _group_rows(C, y)
    any_repeat = _repeat_check(C)
    pos = np.zeros(S, dtype=np.int64)                   # place of a row among the rows of its respondent
    for rows in grp_rows:
        pos[rows] = np.arange(rows.size)
    # the information of a panel model already is that of means and spreads: its criterion is taken without the surrogate
    plain = {m: replace(Cp.model[m], lap=None) for m in act}
    # Laplace: every block enters with its own tasks (laplace.lapdesign with one group)
    unit = {m: replace(Cp.model[m], lap=replace(Cp.model[m].lap, units=1)) for m in act if lap and is_panel[m]}

    def crit_of(m: int, I: np.ndarray) -> float:
        return float(crit(I, plain[m], plain[m].crit, DR[m])[0][0])

    def group_info(m: int, Xg: np.ndarray, d, Hg: Optional[np.ndarray] = None) -> np.ndarray:
        """Information of the respondents who answer the tasks Xg, [1, R, Pt, Pt]; Hg: their task informations, if kept."""
        if lap:
            if Hg is None:
                Hg = rowinfo(unit[m], Xg, d)
            return lapinfo(Hg.sum(axis=0)[None], unit[m])
        return panelinfo(Cp.model[m], Xg, d, 0, o.PanelExactMax)[0][None, None]

    def objective(v: np.ndarray) -> float:
        total = 0.0
        for m in act:                                   # added in the order of the models, as MATLAB's sum
            total += w[m] * v[m] / scale[m]
        return total

    Xm: dict = {}
    Is: dict = {}               # other models: the information of every task [S, R, Pt, Pt]
    Hs: dict = {}               # panel models under the Laplace approximation: the same of the multinomial logit at the draws
    Ig: dict = {}               # panel models: the information of every respondent group, list of [1, R, Pt, Pt]
    It: dict = {}
    f = np.zeros(M)
    for m in act:
        Mm = Cp.model[m]
        Xm[m] = _X(Mm, D)
        if is_panel[m]:
            if lap and S * DR[m].R * Mm.P ** 2 <= _KEEP_ELEMENTS:
                Hs[m] = rowinfo(unit[m], Xm[m], DR[m])
                Ig[m] = [group_info(m, Xm[m][rows], DR[m], Hs[m][rows]) for rows in grp_rows]
            else:
                Ig[m] = [group_info(m, Xm[m][rows], DR[m]) for rows in grp_rows]
            tot = Ig[m][0]
            for Ib in Ig[m][1:]:
                tot = tot + Ib
            It[m] = tot
        else:
            Is[m] = rowinfo(Mm, Xm[m], DR[m])
            It[m] = Is[m].sum(axis=0)[None]
        f[m] = crit_of(m, It[m])
    obj = objective(f)

    # Where the choice sequences of a block are simulated, a move that lowers the objective on the
    # o.PanelRespondents respondents of the search is confirmed on a larger sample of other respondents before it
    # is applied: with few respondents the search would otherwise fit their sample.
    J = Xm[act[0]].shape[1]
    n_confirm = min(o.EvalPanelRespondents, 4 * o.PanelRespondents)
    confirm = (not lap and any(is_panel) and n_confirm > o.PanelRespondents
               and any(float(J) ** rows.size > o.PanelExactMax for rows in grp_rows))
    panel_act = [m for m in act if is_panel[m]]
    fc = f.copy()
    Igc: dict = {}
    Itc: dict = {}
    DRc = None
    if confirm:
        DRc = confirm_draws
        if DRc is None:
            DRc, _ = make_draws(Cp, o.BayesDraws, o.RandomDraws, o.Seed + CONFIRM_SEED, o.DrawType, n_confirm,
                                o.PanelDraws * (o.PanelIntegration == "importance"))
        for m in panel_act:
            Igc[m] = [panelinfo(Cp.model[m], Xm[m][rows], DRc[m], 0, o.PanelExactMax)[0] for rows in grp_rows]
            tot = Igc[m][0]
            for Ib in Igc[m][1:]:
                tot = tot + Ib
            Itc[m] = tot
            fc[m] = float(crit(Itc[m][None, None], Cp.model[m], Cp.model[m].crit, DRc[m])[0][0])
    objc = objective(fc)
    st = {"passes": 0, "moves": 0, "evaluations": 0, "before": fc.copy(), "after": fc.copy(), "timedOut": False,
          "confirmed": bool(confirm)}
    if not (np.all(np.isfinite(f[act])) and np.all(np.isfinite(fc[act]))):
        return D, st
    if rng is None:
        from .search import multistart

        rng = multistart.default_streams(o.Seed)(_rng.POLISH)

    max_pass = int(o.MaxPasses if lap else o.PanelPolish)
    for pass_ in range(1, max_pass + 1):
        improved = False
        for b in rng.permutation(len(rows_of)):
            rb = rows_of[int(b)]
            nb = rb.size
            if nb < 2:
                continue
            # pairs of tasks in MATLAB's order: find(triu(true(nb), 1)), the second task varies slowest
            i1 = np.array([i for j in range(1, nb) for i in range(j)], dtype=np.int64)
            i2 = np.array([j for j in range(1, nb) for i in range(j)], dtype=np.int64)
            for k in rng.permutation(K):
                k = int(k)
                users = [m for m in act if len(Cp.model[m].colTerms[k]) > 0]    # the models whose utility uses the column
                for q in rng.permutation(i1.size):
                    s1, s2 = int(rb[i1[q]]), int(rb[i2[q]])
                    if D[s1, k] == D[s2, k]:
                        continue
                    Dn = D.copy()
                    Dn[s1, k] = D[s2, k]
                    Dn[s2, k] = D[s1, k]
                    two = Dn[[s1, s2]]
                    if not rowok(C, two).all() or any_repeat(Dn):
                        continue
                    fn = f.copy()
                    Xn: dict = {}
                    new: dict = {}
                    Hn: dict = {}
                    Itn: dict = {}
                    g = int(grp_of[s1])
                    rows = grp_rows[g]
                    p1, p2 = int(pos[s1]), int(pos[s2])
                    for m in users:
                        Mm = Cp.model[m]
                        Xn[m] = _X(Mm, two)
                        if is_panel[m]:
                            if m in Hs:
                                Hn[m] = rowinfo(unit[m], Xn[m], DR[m])
                                Hg = Hs[m][rows]
                                Hg[p1] = Hn[m][0]
                                Hg[p2] = Hn[m][1]
                                new[m] = group_info(m, None, DR[m], Hg)
                            else:
                                Xg = Xm[m][rows]
                                Xg[p1] = Xn[m][0]
                                Xg[p2] = Xn[m][1]
                                new[m] = group_info(m, Xg, DR[m])
                            Itn[m] = It[m] - Ig[m][g] + new[m]
                        else:
                            new[m] = rowinfo(Mm, Xn[m], DR[m])
                            Itn[m] = It[m] - Is[m][s1] - Is[m][s2] + new[m].sum(axis=0)
                        fn[m] = crit_of(m, Itn[m])
                    st["evaluations"] += 1
                    objn = objective(fn)
                    if objn >= obj * (1 - GAIN):
                        continue
                    fcn = fn.copy()
                    objcn = objn
                    newc: dict = {}
                    Itcn: dict = {}
                    if confirm:
                        for m in panel_act:
                            fcn[m] = fc[m]
                            if m not in Xn:
                                continue
                            Xg = Xm[m][rows]
                            Xg[p1] = Xn[m][0]
                            Xg[p2] = Xn[m][1]
                            newc[m] = panelinfo(Cp.model[m], Xg, DRc[m], 0, o.PanelExactMax)[0]
                            Itcn[m] = Itc[m] - Igc[m][g] + newc[m]
                            fcn[m] = float(crit(Itcn[m][None, None], Cp.model[m], Cp.model[m].crit, DRc[m])[0][0])
                        st["evaluations"] += 1
                        objcn = objective(fcn)
                        if objcn >= objc * (1 - GAIN):
                            continue
                    D = Dn
                    for m in users:
                        Xm[m][[s1, s2]] = Xn[m]
                        if is_panel[m]:
                            Ig[m][g] = new[m]
                            if m in Hs:
                                Hs[m][[s1, s2]] = Hn[m]
                            if confirm:
                                Igc[m][g] = newc[m]
                                Itc[m] = Itcn[m]
                        else:
                            Is[m][[s1, s2]] = new[m]
                        It[m] = Itn[m]
                    f, obj, fc, objc = fn, objn, fcn, objcn
                    improved = True
                    st["moves"] += 1
                if time.time() > o.deadline:
                    st["timedOut"] = True
                    break
            if st["timedOut"]:
                break
        st["passes"] = pass_
        if not improved or st["timedOut"]:
            break
    st["after"] = fc.copy()
    return D, st
