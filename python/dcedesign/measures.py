"""Full evaluation of a design. Port of private/dd_measures.m."""
from __future__ import annotations

import copy
import warnings
from typing import Optional, Sequence

import numpy as np
import scipy.linalg
from scipy.linalg import lapack

from .betas import beta0
from .crit import crit, critvec, logdet
from .draws import Draws, draws as make_draws
from .feasible import RULES, dups, rowok
from .info import designinfo
from .regressors import X as _X, values


def rcond(A: np.ndarray) -> float:
    """MATLAB's ``rcond``: LAPACK's estimate of the reciprocal condition number in the 1-norm."""
    A = np.asarray(A, dtype=float)
    if A.size == 0:
        return np.inf
    if not np.all(np.isfinite(A)):
        return np.nan
    lu, _, info = lapack.dgetrf(A)
    if info > 0:
        return 0.0
    rc, _ = lapack.dgecon(lu, np.abs(A).sum(axis=0).max(), norm="1")
    return float(rc)


def quant(x, p: float) -> float:
    """Quantile by linear interpolation between order statistics (quant in dd_measures)."""
    x = np.sort(np.asarray(x, dtype=float).ravel())
    n = x.size
    if n == 0:
        return float("nan")
    h = (n - 1) * p + 1
    i = int(np.floor(h))
    return float(x[i - 1] + (h - i) * (x[min(n, i + 1) - 1] - x[i - 1]))


def _over_draws(fr) -> Optional[dict]:
    """Summary of the S-error or the C-error over the prior draws (overDraws in dd_measures); None without values.

    Their mean can rest on the few draws with a coefficient near zero
    (topShare: the part of the mean that the largest 1% of the draws make up).
    """
    if fr is None:
        return None
    fin = fr[np.isfinite(fr)]
    s = {"mean": float(np.mean(fr)), "median": float(np.median(fr)), "q05": quant(fin, 0.05), "q95": quant(fin, 0.95), "topShare": float("nan")}
    if fin.size and fin.sum() > 0:
        s["topShare"] = float(np.sort(fin)[::-1][:int(np.ceil(0.01 * fin.size))].sum() / fin.sum())
    return s


def _wtp_table(Mm, Mf, d, Om, est: np.ndarray, serror: float) -> dict:
    """The willingness to pay at the prior means, one row per ratio, as a dict of columns (the table wtp of dd_measures)."""
    W = Mm.wtp
    T = critvec(Mf, "c", d)
    b = beta0(Mf)
    val = -b[T.idx] / b[W.cost]
    se = np.full(T.idx.size, np.nan)
    with np.errstate(all="ignore"):
        if Om is not None:
            v = T.A[0][est]
            se = np.sqrt(np.maximum((v * (Om @ v)).sum(axis=0), 0))
        rep = (1.96 * se / np.abs(val)) ** 2            # replications of the design for a t-ratio of 1.96 on the ratio
        rep[val == 0] = np.nan
        names = [Mm.parNames[p] for p in T.idx]
        return {"Ratio": ["-%s / %s" % (nm, W.costName) for nm in names], "Parameter": names, "Value": val, "SE": se,
                "tRatio": np.abs(val) / se, "Replications": rep, "SEatSerror": se / np.sqrt(serror), "Weight": T.w.copy()}


def _fixed_copy(C):
    Cf = copy.copy(C)
    Cf.model = [copy.copy(Mm) for Mm in C.model]
    for Mm in Cf.model:
        Mm.stat = "fixed"
    return Cf


def measures(C, D: np.ndarray, y: Optional[np.ndarray], o, draws: Optional[tuple] = None, only: Optional[Sequence[int]] = None) -> dict:
    """Full evaluation of a design (dd_measures).

    D: level indices [S, K]; y: block of each row (None if none); o: options
    (the evaluation draw counts and the seed are used). draws: optionally the
    pair (DRf, DRe) of lists of ``Draws``, at the prior means and over the
    prior distribution; without it they are generated from ``o.Seed + 1``.
    The tests pass the draws that MATLAB used.
    only: evaluate only the models listed (0-based) and return only ``models``
    (None for the others): the same computation with the same draws, without
    the rest. This is what ``evalnoise`` repeats with other seeds.

    Returns a dict with models, objective, probabilities, utilityBalance,
    maxProbability, meanShare, levelCounts, values, correlations, checks (the
    fields of the MATLAB struct). Every model holds, whatever its criterion,
    the S-error (``Serror``, ``SerrorFixed`` at the prior means, ``Sweakest``)
    and, when a cost coefficient is known, the C-error (``Cerror``,
    ``CerrorFixed``; None otherwise) and the table ``wtp`` (a dict of columns,
    empty otherwise).
    """
    D = np.asarray(D)
    S = D.shape[0]
    out: dict = {}
    Cf = _fixed_copy(C)
    nIS = o.EvalPanelDraws * (o.PanelIntegration == "importance")
    # prior draws per model: mixed logit models are costly per draw
    nB = [o.EvalBayesDraws] * C.M
    for m, Mm in enumerate(C.model):
        if Mm.type == "rppanel":
            nB[m] = min(nB[m], o.PanelBayesDraws)
        elif Mm.type == "rp":
            nB[m] = min(nB[m], 4 * o.PanelBayesDraws)
    nSim = o.EvalPanelRespondents
    if any(nB[m] > 1 and C.model[m].type == "rppanel" for m in range(C.M)):
        nSim = max(min(nSim, 2000), int(np.ceil(nSim / o.PanelBayesDraws)))     # for each prior draw
    if draws is None:
        DRf, _ = make_draws(Cf, 1, o.EvalRandomDraws, o.Seed + 1, o.DrawType, o.EvalPanelRespondents, nIS)
        DRe, _ = make_draws(C, nB, o.EvalRandomDraws, o.Seed + 1, o.DrawType, nSim, nIS)
    else:
        # imported draws: a model with fixed priors and no random coefficients needs none
        own = [Draws(R=1, B=np.asarray(Mm.b0, dtype=float).reshape(1, -1), Sg=np.zeros((1, 0))) for Mm in C.model]
        DRf = [own[m] if d is None else d for m, d in enumerate(draws[0])]
        DRe = [own[m] if d is None else d for m, d in enumerate(draws[1])]
        for d in DRf + DRe:
            if d.Bm is None:            # draws made by hand: B and Sg are the prior draws, there is no surrogate here
                d.Bm, d.Sm = d.B, d.Sg
    for d in list(DRf) + list(DRe):
        d.fill = True                   # reported values: more draws per choice sequence where the sequences are few
    obj = 0.0
    models = []
    for m, Mm in enumerate(C.model):
        if only is not None and m not in only:
            models.append(None)
            continue
        r: dict = {}
        r["name"] = Mm.name
        r["type"] = Mm.type
        r["parameters"] = list(Mm.thNames)
        r["prior"] = np.concatenate([Mm.b0, Mm.s0[Mm.ridx]])
        r["inCriterion"] = Mm.eff.copy()
        # at the prior means
        If, how, pdg = designinfo(Cf, m, D, y, DRf[m], o)
        Mf = Cf.model[m]
        r["panelIntegration"] = pdg
        I0 = If[0, 0]
        r["information"] = I0
        r["method"] = how
        r["DerrorFixed"] = float(crit(If, Mf, "d")[0][0])
        r["AerrorFixed"] = float(crit(If, Mf, "a")[0][0])
        est = np.ones(Mm.Pt, dtype=bool)
        if Mm.exMode == "known":
            est = Mm.eff.copy()         # the excluded parameters are known: they have no covariance and no standard error
        Ie = I0[np.ix_(est, est)]
        xs = Mf.xs[est]
        ld = float(logdet(Ie, xs))
        r["avc"] = np.full((Mm.Pt, Mm.Pt), np.nan)
        r["se"] = np.full(Mm.Pt, np.nan)
        r["tRatio"] = np.full(Mm.Pt, np.nan)
        r["Sestimate"] = np.full(Mm.Pt, np.nan)
        Om = None
        if np.isfinite(ld):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                if rcond(Ie) > np.finfo(float).eps:
                    Om = scipy.linalg.inv(Ie)
                else:                   # attributes in very different units: invert in the units of the regressors
                    unit = np.outer(xs, xs)
                    Om = scipy.linalg.inv(Ie / unit) / unit
            r["avc"][np.ix_(est, est)] = Om
            r["se"][est] = np.sqrt(np.maximum(np.diag(Om), 0))
            with np.errstate(all="ignore"):
                r["tRatio"] = np.abs(r["prior"]) / r["se"]
                r["Sestimate"] = (1.96 * r["se"] / np.abs(r["prior"])) ** 2
            r["Sestimate"][r["prior"] == 0] = np.nan
        r["identified"] = bool(np.isfinite(ld))
        # sample size and willingness to pay at the prior means (reported whatever the criterion of the search is)
        # S-error: the largest S-estimate among the parameters of the criterion with a non-zero prior
        r["SerrorFixed"] = float(crit(If, Mf, "s", DRf[m])[0][0])
        sest = np.where(r["inCriterion"], r["Sestimate"], np.nan)
        r["Sweakest"] = r["parameters"][int(np.nanargmax(sest))] if np.isfinite(sest).any() else ""
        # C-error: the sum of the variances of the ratios -b / b_cost; None when no cost coefficient is known
        r["costCoefficient"] = Mm.wtp.costName
        r["CerrorFixed"] = None
        r["wtp"] = {}
        if Mm.wtp.known:
            r["CerrorFixed"] = float(crit(If, Mf, "c", DRf[m])[0][0])
            r["wtp"] = _wtp_table(Mm, Mf, DRf[m], Om, est, r["SerrorFixed"])
        # over the prior draws
        r["stat"] = Mm.stat
        if Mm.stat == "fixed":
            r["Derror"] = r["DerrorFixed"]
            r["Aerror"] = r["AerrorFixed"]
            r["Serror"] = r["SerrorFixed"]
            r["Cerror"] = r["CerrorFixed"]
            r["SerrorStat"] = "fixed"
            r["CerrorStat"] = "fixed"
            r["bayes"] = None
        else:
            R = DRe[m].R
            rsub = np.arange(min(R, o.PanelBayesDraws) if Mm.type == "rppanel" else R)
            Ib, _, _ = designinfo(C, m, D, y, DRe[m], o, rsub)
            fd, frd = crit(Ib, Mm, "d")
            fa, _ = crit(Ib, Mm, "a")
            frd = frd[0]
            r["Derror"] = float(fd[0])
            r["Aerror"] = float(fa[0])
            # The S-error and the C-error over the prior draws: the statistic of the model where one of them is its
            # criterion, otherwise the median. Their means rest on the few draws with a coefficient near zero (for a
            # prior whose density is positive at zero they do not exist), so a mean D-error does not make them means
            # too. bayes keeps both.
            fs, frs = crit(Ib, Mm, "s", DRe[m], rsub)
            frs = frs[0]
            r["Serror"] = float(fs[0]) if Mm.crit == "s" else float(np.median(frs))
            r["Cerror"] = None
            frc = None
            if Mm.wtp.known:
                fc, frc = crit(Ib, Mm, "c", DRe[m], rsub)
                frc = frc[0]
                r["Cerror"] = float(fc[0]) if Mm.crit == "c" else float(np.median(frc))
            r["SerrorStat"] = Mm.stat if Mm.crit == "s" else "median"
            r["CerrorStat"] = Mm.stat if Mm.crit == "c" else "median"
            fin = frd[np.isfinite(frd)]
            with np.errstate(all="ignore"):
                r["bayes"] = {
                    "draws": int(rsub.size), "mean": float(np.mean(frd)), "median": float(np.median(frd)),
                    "sd": float(np.std(fin, ddof=1)) if fin.size > 1 else (0.0 if fin.size == 1 else float("nan")),
                    "min": float(np.min(frd)), "max": float(np.max(frd)),
                    "q05": quant(fin, 0.05), "q95": quant(fin, 0.95), "shareNotIdentified": float(np.mean(~np.isfinite(frd))),
                    "Serror": _over_draws(frs), "Cerror": _over_draws(frc)}
        r["criterionName"] = Mm.crit
        r["criterion"] = r[Mm.crit.upper() + "error"]
        if C.w[m] > 0:
            obj = obj + C.w[m] * r["criterion"]
        models.append(r)
    out["models"] = models
    if only is not None:
        return out
    out["objective"] = float(obj)

    # ---- choice probabilities at the prior means of model 1
    Mm = C.model[0]
    Xd = _X(Mm, D)
    Bm = Mm.b0.reshape(1, -1) if Mm.type == "mnl" else DRf[0].Beta[0]          # [Rr, P]
    V = np.einsum("sjp,rp->srj", Xd, Bm)
    V = V - V.max(axis=2, keepdims=True)
    p = np.exp(V)
    P = (p / p.sum(axis=2, keepdims=True)).mean(axis=1)                         # [S, J]
    out["probabilities"] = P
    out["utilityBalance"] = float(100 * np.mean(np.prod(P * C.J, axis=1)))
    out["maxProbability"] = P.max(axis=1)
    out["meanShare"] = P.mean(axis=0)

    # ---- design properties
    cnt = np.full((int(C.L.max()), C.K), np.nan)
    for k in range(C.K):
        cnt[:C.L[k], k] = np.bincount(D[:, k], minlength=C.L[k])
    out["levelCounts"] = cnt
    Vl = values(C, D)
    out["values"] = Vl
    cr = np.full((C.K, C.K), np.nan)
    with np.errstate(all="ignore"):
        sd = np.std(Vl, axis=0, ddof=1) if S > 1 else np.zeros(C.K)
        if np.all(sd > 0):
            cr = np.atleast_2d(np.corrcoef(Vl, rowvar=False))
    out["correlations"] = cr

    # ---- checks
    ok, why = rowok(C, D, True)
    dup = dups(C, D)
    freq_ok = True
    for k in range(C.K):
        c = np.bincount(D[:, k], minlength=C.L[k])
        freq_ok = freq_ok and bool(np.all(c >= C.lo[k]) and np.all(c <= C.hi[k]))
    out["checks"] = {
        "constraintsOK": bool(ok.all()),
        "violations": np.column_stack([np.flatnonzero(~ok) + 1, why[~ok]]),     # task number (1-based) and rule code
        "violationRules": list(RULES),
        "duplicateTasks": np.flatnonzero(dup) + 1,                              # task numbers (1-based)
        "frequenciesOK": freq_ok,
        "identified": bool(all(q["identified"] for q in models))}
    return out
