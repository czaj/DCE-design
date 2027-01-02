"""Fisher information of choice tasks and designs. Ports of private/dd_rowinfo.m and private/dd_designinfo.m.

The multinomial logit and the cross-sectional mixed logit (type rp), for any
number of prior draws. The information of a panel mixed logit (type rppanel)
is that of whole choice sequences and comes from panel.py (work packages
M3-P1 and M3-P2, see python/PLAN.md and port_notes/mixedlogit.md).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

from .crit import logdet
from .draws import Draws, sub_draws
from .panel import panelinfo
from .regressors import X as _X


@dataclass
class PanelDiag:
    """How the expectation over the coefficients of a panel model was taken (MATLAB: pdg)."""

    integration: str = "prior"          # 'importance' or 'prior'
    tasks: int = 0
    ess: float = float("nan")
    noise: float = float("nan")
    pooled: bool = False
    drawsPerSetByBlock: Optional[np.ndarray] = None
    # How much the criterion moves with the seed is not estimated here: evalnoise.evalnoise measures it from
    # repetitions of the whole evaluation and fills these fields (NaN, 'none' and None until then).
    se: float = float("nan")
    seInterval: np.ndarray = field(default_factory=lambda: np.full(2, np.nan))
    seFixed: float = float("nan")
    seFixedInterval: np.ndarray = field(default_factory=lambda: np.full(2, np.nan))
    seMethod: str = "none"              # 'repetitions' or 'none'
    repetitions: Optional[dict] = None


def rowinfo(model, X: np.ndarray, d: Draws) -> np.ndarray:
    """Expected Fisher information of single choice tasks (dd_rowinfo).

    X [n, J, P]: coded regressors of n tasks; d: the draws of the model.
    Returns I [n, R, Pt, Pt]: the information one respondent contributes by
    answering each task, for each of the R prior draws.

    mnl:  I = sum_j p_j (x_j - xbar)(x_j - xbar)'
    rp (cross-sectional mixed logit; also the additive surrogate of rppanel):
          I = sum_j g_j g_j' / Pbar_j, g_j = dPbar_j/dtheta,
          Pbar_j = mean over the random draws of the logit probability.
          theta: the P means, then the Pr spreads (d.Beta, d.dmu, d.dsig).
    """
    X = np.asarray(X, dtype=float)
    n, J, P = X.shape
    if model.type != "mnl":
        ridx = np.asarray(model.ridx, dtype=int)
        Xt = X.transpose(0, 2, 1)                                       # [n, P, J]
        I = np.zeros((n, d.R, model.Pt, model.Pt))
        for r in range(d.R):
            Beta = np.asarray(d.Beta[r], dtype=float)                   # [Rr, P]
            Rr = Beta.shape[0]
            V = np.matmul(Beta, Xt)                                     # [n, Rr, J]
            V = V - V.max(axis=2, keepdims=True)
            p = np.exp(V)
            p = p / p.sum(axis=2, keepdims=True)
            xbar = np.matmul(p, X)                                      # [n, Rr, P]
            # dp_j/dbeta_k draw by draw, as in MATLAB. Averaging first, x_j * mean(p_j w) - mean(p_j xbar w),
            # needs no array of this size and is about twice as fast, but where the two terms cancel (a task
            # with a certain choice) it leaves rounding noise in place of an information of exactly zero.
            G0 = p[:, :, :, None] * (X[:, None, :, :] - xbar[:, :, None, :])    # [n, Rr, J, P]
            Gm = np.einsum("nqjp,qp->njp", G0, d.dmu[r]) / Rr           # [n, J, P]: means over the draws
            Gs = np.einsum("nqjp,qp->njp", G0[:, :, :, ridx], d.dsig[r]) / Rr   # [n, J, Pr]
            # An alternative whose probability is below the smallest number for every draw has Pbar = 0 and g = 0
            # (a choice that is all but certain). Its term g g' / Pbar is zero, and 0 / 0 would make the information
            # of the whole design NaN. Where Pbar is not zero the division is what it was.
            den = np.sqrt(p.mean(axis=1))                               # [n, J]
            den[den == 0] = 1.0
            Z = np.concatenate([Gm, Gs], axis=2) / den[:, :, None]      # [n, J, Pt]
            I[:, r] = np.einsum("njp,njq->npq", Z, Z)
        if J < 2:
            I[:] = 0
        return I
    B = np.asarray(d.B, dtype=float).reshape(-1, P)                 # [R, P]
    V = np.einsum("njp,rp->nrj", X, B)
    V = V - V.max(axis=2, keepdims=True)
    p = np.exp(V)
    p = p / p.sum(axis=2, keepdims=True)                            # [n, R, J]
    xbar = np.einsum("nrj,njp->nrp", p, X)
    Z = np.sqrt(p)[:, :, :, None] * (X[:, None, :, :] - xbar[:, :, None, :])   # [n, R, J, P]
    ln = model.rdist == 2
    if ln.any():
        # surrogate of a panel model with a lognormal coefficient b: its parameter is the mean m of the
        # underlying normal, and dV/dm = b*x takes the place of x
        g = np.ones_like(B)
        g[:, ln] = B[:, ln]
        Z = Z * g[None, :, None, :]
    I = np.einsum("nrjp,nrjq->nrpq", Z, Z)
    if J < 2:
        I[:] = 0
    return I


def designinfo(C, m: int, D: np.ndarray, y: Optional[np.ndarray], d: Draws, o, rsub: Optional[Sequence[int]] = None):
    """Fisher information of a whole design for one model (dd_designinfo).

    Returns (It, how, pdg): It [1, R, Pt, Pt], the information from one
    replication of the design; how: text that says how it was computed; pdg:
    ``PanelDiag`` for a panel model, otherwise None. rsub (0-based) restricts
    the prior draws that are evaluated.
    mnl, rp: sum of the task informations. rppanel: sum over blocks of the
    information of one respondent who answers that block (C.panelUnit 'block',
    y gives the blocks), or the information of one respondent who answers
    every row ('design'); pdg then says how the expectation over the
    coefficients was taken (``PanelDiag``).
    """
    Mm = C.model[m]
    if Mm.type == "rppanel":
        return _panel_designinfo(C, m, D, y, d, o, rsub)
    if rsub is not None and len(rsub) < d.R:
        d = sub_draws(d, rsub)
    Xd = _X(Mm, D)
    n = Xd.shape[0]
    # rows in chunks, so that large designs with many prior draws fit in memory
    chunk = max(1, int(2e7 // (d.R * Mm.Pt ** 2)))
    # The size of the sum is that of the task informations: for the Laplace surrogate of a panel model they are
    # those of a multinomial logit, P-by-P, and crit turns their sum into the information of means and spreads.
    It = None
    for c0 in range(0, n, chunk):
        part = rowinfo(Mm, Xd[c0:c0 + chunk], d).sum(axis=0)
        It = part if It is None else It + part
    if It is None:
        It = np.zeros((d.R, Mm.Pt, Mm.Pt))
    how = "simulated probabilities" if Mm.type == "rp" else "analytical"
    return It[None], how, None


def _panel_designinfo(C, m: int, D: np.ndarray, y: Optional[np.ndarray], d: Draws, o, rsub: Optional[Sequence[int]] = None):
    """The panel mixed logit of ``designinfo``: (It [1, len(rsub), Pt, Pt], how, PanelDiag).

    PanelDiag: integration 'importance' or 'prior', tasks (most tasks per
    respondent), and for importance sampling ess, noise and pooled (see
    ``panel.panelis``; mean, largest and any over blocks and prior draws) and
    drawsPerSetByBlock.
    """
    Mm = C.model[m]
    Xd = _X(Mm, D)
    rsub = np.arange(d.R) if rsub is None or len(rsub) == 0 else np.asarray(rsub, dtype=int)
    # the rows one respondent answers, in the order of the design: it numbers the choice sequences
    if C.panelUnit == "block" and y is not None and np.size(y) > 0:
        yv = np.asarray(y).ravel()
        groups = [np.flatnonzero(yv == b) for b in np.unique(yv)]
    else:
        groups = [np.arange(Xd.shape[0])]
    Pt = Mm.Pt
    It = np.zeros((1, rsub.size, Pt, Pt))
    used = []
    ess = []
    noise = []
    per_set = np.full(len(groups), np.nan)
    pooled = False
    Ipool = np.zeros((rsub.size, Pt, Pt))
    for i, r in enumerate(rsub):
        for g, rows in enumerate(groups):
            Ib, meth, dg = panelinfo(Mm, Xd[rows], d, int(r), o.PanelExactMax)
            It[0, i] += Ib
            used.append(meth)
            if dg is not None:
                ess.append(dg["ess"])
                noise.append(dg["noise"])
                Ipool[i] += dg["pooled"]
                if i == 0:
                    per_set[g] = dg["draws"]
        # The noise-corrected estimate is a difference; if the sum over blocks is
        # not positive definite although the pooled estimate is, use the latter.
        if ess and not np.isfinite(logdet(It[0, i], Mm.xs)) and np.isfinite(logdet(Ipool[i], Mm.xs)):
            It[0, i] = Ipool[i]
            pooled = True
    pdg = PanelDiag(integration="prior", tasks=max(len(rows) for rows in groups))
    if ess:
        pdg.integration = "importance"
        pdg.drawsPerSetByBlock = per_set
        pdg.ess = float(np.mean(ess))
        pdg.noise = float(np.fmax.reduce(noise))                    # MATLAB's max: NaN only if all are
        pdg.pooled = pooled
    nsim = 0 if d.etaSim is None else np.shape(d.etaSim)[0]
    if all(u == "exact" for u in used):
        how = "exact over choice sequences"
    elif all(u == "simulated" for u in used):
        how = "%d simulated respondents" % nsim
    else:
        how = "exact or %d simulated respondents, by block" % nsim
    return It, how, pdg
