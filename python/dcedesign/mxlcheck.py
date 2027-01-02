"""Would a design for multinomial logits also serve a mixed logit? Ports of private/dd_mxlcheck.m,
private/dd_mxlcompanion.m, private/dd_mxltext.m and private/dd_people.m.

``mxlcheck(C, D, y, o)`` evaluates, for a finished design, the panel mixed
logit that goes with the first multinomial logit of the specification
(``companion``) and returns what ``result['mxlCheck']`` holds (SPEC.md, "Mixed
logit check"). The points of the integration are fixed, so the numbers depend
only on the design and its blocks, and for the same design and blocks they are
MATLAB's to rounding.
"""
from __future__ import annotations

import dataclasses
import math
import time
from functools import lru_cache
from typing import Any, Optional, Sequence

import numpy as np
from scipy.special import erfcinv

from ._matlab import mround
from .crit import crit, logdet
from .draws import Draws
from .info import rowinfo
from .panel import panelinfo
from .regressors import X as _X, regrange
from .report import sprintf


# ---------------------------------------------------------------------------- the model
def companion(C, spread: Sequence[float]) -> tuple:
    """The panel mixed logit that goes with a multinomial logit: (model, rule, range) (dd_mxlcompanion).

    It is the first model of C with the same utility functions, in which
    every coefficient that multiplies an attribute (main effects and
    interactions) is normal with its prior mean as the mean and the spread
    ``max(Rel * |prior mean|, Abs / range)``, spread = [Rel, Abs]. range [P]
    is the difference between the largest and the smallest value of the
    regressor, as it is coded, over the levels that the specification gives to
    the alternatives with this coefficient (1 for a dummy coded level; 2 for
    an effects coded one that is shown together with the base level).
    rule [P] says where the spread comes from: 'relative', 'minimum'
    (Abs / range), 'constant' (no spread: the coefficient stands alone in a
    utility function) or 'known' (no spread: taken as known). Bayesian priors
    enter with their means. Every field that the evaluation of a panel model
    reads is set as ``compile_spec`` sets it for the same model written into
    the specification.
    """
    M = C.model[0]
    P = M.P
    b0 = np.asarray(M.b0, dtype=float)
    eff = np.asarray(M.eff, dtype=bool)[:P]
    constant = np.array([b in M.constantNames for b in M.parBase], dtype=bool)
    known = ~eff if M.exMode == "known" else np.zeros(P, dtype=bool)
    lo, hi, _ = regrange(C, M, True)
    rng = hi - lo
    flat = ~(rng > 0)                       # the attribute has one level where the coefficient is: take the other alternatives in
    if flat.any():
        lo, hi, _ = regrange(C, M)
        rng[flat] = hi[flat] - lo[flat]
        rng[~(rng > 0)] = 1.0
    rel = spread[0] * np.abs(b0)
    least = spread[1] / rng
    sd = np.maximum(rel, least)
    rule = ["constant" if constant[p] else "known" if known[p] else "minimum" if least[p] > rel[p] else "relative" for p in range(P)]
    random = ~constant & ~known & (sd > 0)
    sd[~random] = 0.0
    rng[constant] = np.nan
    ridx = np.flatnonzero(random)
    Pr = ridx.size
    allEff = np.concatenate([eff, eff[ridx]])
    xs = np.asarray(M.xs, dtype=float)[:P]
    Mm = dataclasses.replace(
        M, type="rppanel", bdist=np.zeros(P, dtype=int), rdist=random.astype(int), rsign=np.ones(P), s0=sd, sdist=np.zeros(P, dtype=int),
        sa=sd.copy(), sb=np.zeros(P), ridx=ridx, Pr=int(Pr), Pt=int(P + Pr),
        thNames=list(M.parNames) + ["sd(%s)" % M.parNames[p] for p in ridx], thBase=list(M.parBase) + [M.parBase[p] for p in ridx],
        isBayes=False, stat="fixed", pcov=None, pcovNote="", crit="d", lap=None, eff=allEff, Peff=int(np.count_nonzero(allEff)),
        xs=np.concatenate([xs, xs[ridx]]))
    return Mm, rule, rng


# ---------------------------------------------------------------------------- the check
def mxlcheck(C, D: np.ndarray, y: Optional[np.ndarray], o) -> Optional[dict]:
    """The field ``mxlCheck`` of a result for the design D (level indices) with the blocks y (dd_mxlcheck).

    None when ``o.MxlCheck`` is 'off', when the specification has a mixed
    logit of its own, when no coefficient would be random, or when a
    respondent would answer more than 100 tasks (a full factorial without
    blocks: nobody does, and the evaluation would take long).

    The evaluation is that of a panel model (``panel.panelinfo``) at the prior
    means, made cheap:

    - about 8000 simulated respondents for the whole design, every block with
      its own; fewer when a respondent answers many tasks and the model has
      many coefficients (``_respondents``). The sequences of a block are all
      listed instead where the blocks together have at most 20000;
    - two sets of 8 draws for a choice sequence, and more where the sequences
      that are listed are few. The simulation error of one sequence averages
      out over the sequences, and the number of sequences is what the result
      depends on.

    The points are multiples of the square roots of the prime numbers, modulo
    one (a Kronecker sequence): no random number generator, no seed.

    A model is identified when its information matrix is positive definite
    (``crit.logdet``, as everywhere in the toolbox). A simulated matrix needs
    more: a combination of parameters about which the design says nothing has
    an information of zero plus simulation error, and can pass. So every
    combination must also have several times the information that the
    simulation error in the scores amounts to (``_telling``). Where that
    fails, the evaluation is repeated with four and sixteen times as many
    draws for a sequence, which brings the error down, before the model is
    called not identified.
    """
    if o.MxlCheck == "off" or any(M.type != "mnl" for M in C.model):
        return None
    t0 = time.perf_counter()
    Mm, rule, rng = companion(C, o.MxlSpread)
    if Mm.Pr == 0:
        return None
    P = Mm.P
    D = np.asarray(D)
    if C.panelUnit == "block" and y is not None and np.size(y) > 0:
        yv = np.asarray(y).ravel()
        groups = [np.flatnonzero(yv == b) for b in np.unique(yv)]
    else:
        groups = [np.arange(D.shape[0])]
    T = [int(g.size) for g in groups]
    B = len(groups)
    if max(T) > 100:
        return None
    X = _X(Mm, D)
    est = np.asarray(Mm.eff, dtype=bool) if Mm.exMode == "known" else np.ones(Mm.Pt, dtype=bool)
    nEst = int(np.count_nonzero(est))

    # ---- information --------------------------------------------------------------
    free = float(sum(float(Mm.J) ** t - 1 for t in T))      # independent probabilities of the choice sequences
    identified = False
    hidden: list = []
    why = ""
    I = np.full((Mm.Pt, Mm.Pt), np.nan)
    run = {"respondents": 0, "listed": 0, "draws": 0}
    xse = Mm.xs[est]
    if nEst > free:
        why = sprintf("it has %d parameters, and %d block(s) of %s task(s) with %d alternatives give %d independent probabilities of choice sequences",
                      nEst, B, " or ".join("%d" % t for t in sorted(set(T))), Mm.J, free)
    else:
        n = _respondents(Mm, T)
        sub = np.ix_(est, est)
        names = [nm for nm, e in zip(Mm.thNames, est) if e]
        for level in range(3):
            I, Ip, run = _information(Mm, X, groups, max(2 * Mm.Pt, math.ceil(n / 2 ** level / B)), 20000 // B, 8 * 4 ** level)
            identified, hidden = _telling(I[sub], Ip[sub], xse, names)
            if identified or not np.all(np.isfinite(Ip)) or np.any(np.diag(Ip[sub]) <= 1e-20 * xse ** 2):
                break                       # nothing at all is known about a parameter: more draws cannot help

    # ---- respondents for a t-ratio of 1.96 ----------------------------------------------
    k = B                                   # respondents in one replication of the design
    need = np.full(Mm.Pt, np.nan)
    Derror = math.inf
    if identified:
        Derror = float(crit(I[None, None], Mm, "d")[0][0])
        unit = np.outer(xse, xse)
        Om = np.linalg.inv(I[np.ix_(est, est)] / unit) / unit
        se = np.full(Mm.Pt, np.nan)
        se[est] = np.sqrt(np.maximum(np.diag(Om), 0))
        th = np.concatenate([Mm.b0, Mm.s0[Mm.ridx]])
        with np.errstate(all="ignore"):
            need = (1.96 * se / np.abs(th)) ** 2 * k
        need[th == 0] = np.nan
    counted = np.where(Mm.eff, need, np.nan)                # as in sampleSize: the parameters of the criterion
    rMean, wMean = _largest(counted[:P], Mm.thNames[:P])
    rSpread, wSpread = _largest(counted[P:], Mm.thNames[P:])
    rMnl = _largest(_mnl_needs(C, X) * k, Mm.parNames)[0]
    with np.errstate(all="ignore"):
        ratio = float(np.float64(rSpread) / rMnl)
    needSpread = np.full(P, np.nan)
    needSpread[Mm.ridx] = need[P:]
    return {
        "model": C.model[0].name,
        "spreadRule": np.asarray(o.MxlSpread, dtype=float),
        "coefficients": {"Parameter": list(Mm.parNames), "PriorMean": np.array(Mm.b0, dtype=float), "Range": rng, "Spread": Mm.s0.copy(), "Rule": rule,
                         "RespondentsMean": _up_to(need[:P]), "RespondentsSpread": _up_to(needSpread)},
        "priorMeansOnly": bool(C.model[0].isBayes),
        "identified": bool(identified),
        "notIdentified": hidden,
        "reason": why,
        "Derror": Derror,
        "respondentsMeans": rMean,
        "weakestMean": wMean,
        "respondentsSpreads": rSpread,
        "weakestSpread": wSpread,
        "respondentsMnl": rMnl,
        "ratioToMnl": ratio,
        "tasksPerRespondent": D.shape[0] / B,
        "evaluation": {"respondents": run["respondents"], "blocksListed": run["listed"], "drawsPerSet": run["draws"]},
        "guard": None,
        "seconds": time.perf_counter() - t0,
    }


def _respondents(Mm, T: Sequence[int]) -> int:
    """Simulated respondents for the whole design: 8000, and fewer (at least 4000) where the tasks of a respondent
    times the random coefficients are more than 200, so that the time grows slowly with the size of the problem (nRespondents)."""
    return int(mround(min(8000.0, max(4000.0, 8000 * 200 / (sum(T) / len(T) * Mm.Pr)))))


def _information(Mm, X: np.ndarray, groups: Sequence[np.ndarray], n: int, nList: int, Rh: int) -> tuple:
    """Information of one replication of the design (I) and the estimate that contains the simulation error (Ip), see ``panel.panelis``."""
    I = np.zeros((Mm.Pt, Mm.Pt))
    Ip = np.zeros((Mm.Pt, Mm.Pt))
    sizes = [Mm.J ** int(g.size) for g in groups]           # exact integers, however long the block is
    sizes = [v if v <= nList else 0 for v in sizes]         # 0: this block is simulated
    Rlist = Rh
    if any(sizes):
        # the time of 5000 sequences is always spent on the blocks that are listed
        Rlist = Rh * max(1, min(128, 5000 // sum(sizes)))
    run = {"respondents": 0, "listed": sum(v > 0 for v in sizes), "draws": Rh}
    d = Draws(R=1, B=np.asarray(Mm.b0, dtype=float)[None, :], Sg=Mm.s0[Mm.ridx][None, :], zIS=_pools(Mm.Pr), fill=False)
    for g, size in zip(groups, sizes):
        d.nIS = Rh
        d.etaSim = d.uSim = None
        if size == 0:
            u = _points(n, Mm.Pr + int(g.size), run["respondents"])
            d.etaSim = _normal(u[:, :Mm.Pr])
            d.uSim = u[:, Mm.Pr:]
            run["respondents"] += n
        else:
            d.nIS = Rlist
            run["draws"] = Rlist
        Ig, _, dg = panelinfo(Mm, X[g], d, 0, size)
        I += Ig
        Ip += dg["pooled"]
    return I, Ip, run


@lru_cache(maxsize=2)
def _pools(Pr: int) -> np.ndarray:
    """The two pools of standard normal points, [2, 2^16, Pr]. Kept: an update and a search with the guard check several designs."""
    z = _normal(_points(2 ** 16, 2 * Pr, 0))
    z = np.stack([z[:, :Pr], z[:, Pr:]])
    z.setflags(write=False)
    return z


def _primes(n: int) -> np.ndarray:
    """The first n prime numbers."""
    top = max(20, math.ceil(n * (math.log(n + 1) + 3) * 1.3))
    sieve = np.ones(top + 1, dtype=bool)
    sieve[:2] = False
    for q in range(2, math.isqrt(top) + 1):
        if sieve[q]:
            sieve[q * q::q] = False
    return np.flatnonzero(sieve)[:n]


def _points(n: int, dim: int, skip: int) -> np.ndarray:
    """Points skip+1 to skip+n of the Kronecker sequence with the square roots of the first dim primes, [n, dim]."""
    u = np.mod((skip + np.arange(1, n + 1, dtype=float))[:, None] * np.sqrt(_primes(dim).astype(float)), 1.0)
    return np.clip(u, 1e-10, 1 - 1e-10)


def _normal(u: np.ndarray) -> np.ndarray:
    return -np.sqrt(2) * erfcinv(2 * u)


def _telling(I: np.ndarray, Ip: np.ndarray, xs: np.ndarray, names: Sequence[str]) -> tuple:
    """(ok, hidden) (telling).

    ok: I is positive definite, and in every direction the information is more
    than three times the error of simulation that Ip contains on top of it:
    v'Iv > 3 v'(Ip - I)v. hidden: the parameters in the directions in which it
    is not.
    """
    if not (np.all(np.isfinite(I)) and np.all(np.isfinite(Ip))):
        return False, []
    s = np.sqrt(np.maximum(np.diag(Ip), 0))
    none = s <= 1e-10 * xs
    s[none] = 1.0
    A = (4 * I - 3 * Ip) / np.outer(s, s)
    L, V = np.linalg.eigh((A + A.T) / 2)
    bad = L <= 1e-12
    if not bad.any() and not none.any() and np.isfinite(logdet(I, xs)):
        return True, []
    if not bad.any():
        bad = L == L.min()
    W = np.abs(V[:, bad])
    inside = none | np.any(W > 0.3 * W.max(axis=0), axis=1)
    return False, [nm for nm, q in zip(names, inside) if q]


def _mnl_needs(C, X: np.ndarray) -> np.ndarray:
    """Replications of the design for a t-ratio of 1.96 on every coefficient of the multinomial logit, as in ``measures`` (mnlNeeds)."""
    Mm = C.model[0]
    need = np.full(Mm.P, np.nan)
    eff = np.asarray(Mm.eff, dtype=bool)
    est = eff if Mm.exMode == "known" else np.ones(Mm.P, dtype=bool)
    b0 = np.asarray(Mm.b0, dtype=float)
    sub = np.ix_(est, est)
    I = rowinfo(Mm, X, Draws(R=1, B=b0[None, :])).sum(axis=0)[0][sub]
    xs = np.asarray(Mm.xs, dtype=float)[est]
    if not np.isfinite(logdet(I, xs)):
        return need
    unit = np.outer(xs, xs)
    with np.errstate(all="ignore"):
        need[est] = 1.96 ** 2 * np.diag(np.linalg.inv(I / unit) / unit) / b0[est] ** 2
    need[(b0 == 0) | ~eff] = np.nan
    return need


def _largest(x: np.ndarray, names: Sequence[str]) -> tuple:
    """The largest number as whole respondents, and whose it is; NaN and '' when there is none (largest)."""
    if not np.any(np.isfinite(x)):
        return math.nan, ""
    i = int(np.nanargmax(x))
    return float(_up_to(x[i])), names[i]


def _up_to(x):
    return np.ceil(x - 1e-9)


# ---------------------------------------------------------------------------- in words
def people(n: float) -> str:
    """A number of respondents in words that can be read: 57, 12214, 1.96 million, 5.6e+10 (dd_people)."""
    if n < 1e6:
        return sprintf("%.0f", n)
    if n < 1e9:
        return sprintf("%.3g million", n / 1e6)
    return sprintf("%.2g", n)


def mxltext(mc: Optional[dict]) -> list:
    """The lines on ``result['mxlCheck']`` for the report and for the sheet Notes of the workbook; [] without a check (dd_mxltext)."""
    if mc is None:
        return []
    c = mc["coefficients"]
    bayes = " (the Bayesian priors are not integrated)" if mc["priorMeansOnly"] else ""
    L = [sprintf("Mixed logit check: model %s as a panel mixed logit with normal coefficients, spread = max(%g x |prior mean|, %g / range of the "
                 "regressor), constants fixed, at the prior means%s; each respondent answers %g tasks",
                 mc["model"], mc["spreadRule"][0], mc["spreadRule"][1], bayes, mc["tasksPerRespondent"])]
    L.append("  Spreads assumed: " + ", ".join(
        sprintf("%s %.4g%s", nm, sd, " (minimum)" if rule == "minimum" else "")
        for nm, sd, rule in zip(c["Parameter"], c["Spread"], c["Rule"]) if sd > 0))
    if mc["identified"]:
        txt = sprintf("  Identified, D-error %.6g. Respondents for t = 1.96: ", mc["Derror"])
        if not math.isnan(mc["respondentsMeans"]):
            txt += "%s on every mean with a non-zero prior (weakest: %s), " % (people(mc["respondentsMeans"]), mc["weakestMean"])
        if not math.isnan(mc["respondentsSpreads"]):
            txt += "%s on every spread (weakest: %s)" % (people(mc["respondentsSpreads"]), mc["weakestSpread"])
        if not math.isnan(mc["ratioToMnl"]):
            txt += ". The multinomial logit needs %s" % people(mc["respondentsMnl"])
        L.append(txt)
    elif mc["reason"]:
        L.append("  NOT IDENTIFIED by any design of this size: %s" % mc["reason"])
    else:
        on = ": no usable information on " + ", ".join(mc["notIdentified"]) if mc["notIdentified"] else ""
        L.append("  NOT IDENTIFIED by this design" + on)
    g = mc["guard"]
    if g is not None:
        if g["changedDesign"]:
            L.append(sprintf("  Guard: the best design did not identify this model; the one returned is the best of the final designs of the starts that does "
                             "(%d designs checked; search score %.2g%% higher)", g["designsChecked"], 100 * g["loss"]))
        elif g["passed"]:
            L.append("  Guard: the best design identifies this model, so it was kept")
        else:
            L.append(sprintf("  Guard: none of the %d design(s) checked identifies this model; the best design was returned", g["designsChecked"]))
    return L


def mxladvice(result: dict) -> Any:
    """The remark of the advice on the check, (level, text), or None when all is well (dd_advice)."""
    mc = result.get("mxlCheck")
    if mc is None or not result["models"][0]["identified"]:
        return None
    remedy = ("list both models in models, the multinomial logit and a panel mixed logit (type 'rppanel') with the spreads that you expect, "
              "with equal weights")
    guard = mc["guard"] is not None
    level = "warning" if guard else "suggestion"
    if not mc["identified"] and mc["reason"]:
        return level, ("Mixed logit check: no design of this size identifies a panel mixed logit with a spread for every coefficient of an attribute of "
                       "model %s: %s. If a mixed logit will be estimated, let respondents answer more tasks (fewer blocks, more rows) or keep more "
                       "coefficients fixed." % (mc["model"], mc["reason"]))
    if not mc["identified"]:
        return level, ("Mixed logit check: %s a panel mixed logit with a spread for every coefficient of an attribute of model %s (no usable information "
                       "on %s). If a mixed logit will be estimated, let respondents answer more tasks (fewer blocks, more rows) or keep more coefficients "
                       "fixed, and make the design for it: %s.%s"
                       % ("MxlCheck = 'guard' found no final design of a start that identifies" if guard else "this design does not identify",
                          mc["model"], ", ".join(mc["notIdentified"]), remedy,
                          " The design returned is the best for the multinomial logit." if guard
                          else " 'MxlCheck', 'guard' looks among the final designs of the starts for one that identifies it."))
    if mc["ratioToMnl"] > 10 and mc["respondentsSpreads"] > 1000:
        return "suggestion", ("Mixed logit check: a panel mixed logit is identified, but a t-ratio of 1.96 on every spread needs about %s respondents "
                              "(weakest: %s, for the spreads that the check assumes), against %s for the multinomial logit. A sample planned for the "
                              "multinomial logit will not show this heterogeneity. If a mixed logit will be estimated, make the design for it as well (%s), "
                              "and plan more respondents or more tasks for each, or keep this coefficient fixed: the design alone changes the number little."
                              % (people(mc["respondentsSpreads"]), mc["weakestSpread"], people(mc["respondentsMnl"]), remedy))
    return None
