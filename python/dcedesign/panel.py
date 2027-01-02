"""Information of a panel mixed logit. Ports of private/dd_panelinfo.m and private/dd_panelis.m.

Work packages M3-P1 (all sequences, simulated respondents, integration with
the prior draws) and M3-P2 (importance sampling around the mode of each
sequence). Formulas and steps: port_notes/mixedlogit.md, sections 3.6 and 3.7.
Reference: ``designs[].draws`` and ``designs[].importance`` of the panel cases.
"""
from __future__ import annotations

import numpy as np

from .betas import betas
from .errors import DceError


def panelinfo(model, X, d, r: int, exactMax: float):
    """Expected Fisher information of one respondent in a panel mixed logit (dd_panelinfo).

    X [T, J, P]: the T choice tasks this respondent answers (a block); d: the
    draws of the model; r: the prior draw (0-based). Returns (I, method, dg).

    I [Pt, Pt] = E_y[ s(y) s(y)' ], s(y) the score of the probability of the
    whole choice sequence y, L(y) = E_beta[ prod_t p_t,y_t(beta) ].

    method: the expectation over sequences is 'exact' (all J^T sequences) when
    J^T <= exactMax, otherwise 'simulated': a Monte Carlo average over the
    simulated respondents in d.etaSim / d.uSim (the same ones for every
    design). Without them: ``dce:panel:draws``.

    The expectation over the coefficients is taken
    - by importance sampling around the mode of each sequence, when d.zIS
      holds the points for it (``panelis``; the default of the options), or
    - with the same draws d.Beta[r] for all sequences ('prior'). That is the
      plain simulated likelihood; it overstates the information of sequences
      of more than a few choices unless the number of draws is very large.

    dg: None with 'prior'; with importance sampling a dict with the fields of
    MATLAB's dg: ess, noise, pooled [Pt, Pt], wy [n] (from ``panelis``) and
    draws (per sequence and set), and also S [2, n, Pt] (the scores of the
    sequences from the two sets of draws) and exact, which MATLAB 0.6.0 no
    longer keeps.

    A model without random coefficients has nothing to integrate over: d.zIS
    is empty for it, so the second way is taken, and it is exact.
    """
    X = np.asarray(X, dtype=float)
    T, J, P = X.shape
    exact = J ** T <= exactMax
    if exact:
        method = "exact"
        Y = all_sequences(J, T)
    else:
        method = "simulated"
        # no simulated respondents (a model without random coefficients has them, with no coefficient to draw)
        if d.etaSim is None or np.shape(d.etaSim)[0] == 0:
            raise DceError("panel:draws", "Simulated respondents are required for this panel evaluation "
                                          "(set PanelRespondents and EvalPanelRespondents > 0).")
        Y = simulated_sequences(model, X, d.B[r], d.Sg[r], d.etaSim, d.uSim)
    n = Y.shape[0]

    if d.zIS is not None and np.size(d.zIS) > 0:
        nIS = int(d.nIS)
        if exact and d.fill:
            # Few sequences: their simulation errors do not average out, and draws are cheap.
            # Cap only the automatic increase. Respect larger user requests.
            nIS = max(nIS, min(2048, 2 * (np.shape(d.zIS)[1] // (2 * n))))
        I, dg, Sc = panelis(model, X, d.B[r], d.Sg[r], Y, exact, d.zIS, nIS, 0.8)
        return np.asarray(I, dtype=float), method, _importance_diag(dg, Sc, n, model.Pt, exact, nIS)

    # ---- the same draws for all sequences
    Beta = d.Beta[r]                                                # [Rr, P]
    dmu = d.dmu[r]                                                  # [Rr, P]
    dsig = d.dsig[r]                                                # [Rr, Pr]
    Rr = Beta.shape[0]
    ridx = np.asarray(model.ridx, dtype=int)
    V = np.einsum("tjp,qp->tjq", X, Beta)
    V = V - V.max(axis=1, keepdims=True)
    p = np.exp(V)
    p = p / p.sum(axis=1, keepdims=True)                            # [T, J, Rr]
    lp = np.log(np.maximum(p, np.finfo(float).tiny)).reshape(T * J, Rr)     # rows (t, j), j fastest
    Bsum = np.einsum("tjq,tjp->qp", p, X)                           # [Rr, P]: expected attributes over the T tasks
    X2 = X.reshape(T * J, P)
    I = np.zeros((model.Pt, model.Pt))
    # in chunks of sequences, to bound memory
    chunk = max(1, int(4e6 // Rr))
    with np.errstate(all="ignore"):
        for c0 in range(0, n, chunk):
            Yc = Y[c0:c0 + chunk]
            nc = Yc.shape[0]
            # the chosen alternatives as 0/1 columns: sums over the tasks are then matrix products
            chosen = np.zeros((nc, T * J))
            chosen[np.arange(nc)[:, None], np.arange(T) * J + Yc] = 1.0
            LP = chosen @ lp                                        # log probability of each sequence given each draw
            A = chosen @ X2                                         # attributes of the chosen alternatives
            W = np.exp(LP)
            L = W.mean(axis=1, keepdims=True)
            # A sequence whose probability is below the smallest number (a task in which a choice is all but certain,
            # answered the other way) has L = 0 and dL = 0, and 0 / 0 would make the information of the whole design NaN.
            lost = (L == 0).ravel()
            if lost.any():
                if exact:
                    # its share of the expectation, L * score * score', is zero: the score is bounded and L is not a number any more
                    L[lost] = 1.0
                else:
                    # a simulated respondent made these choices, so the sequence counts with its score, dL / L, which does
                    # not change when the probabilities of all draws are multiplied by one number: scale them to be numbers
                    W[lost] = np.exp(LP[lost] - LP[lost].max(axis=1, keepdims=True))
                    L[lost] = W[lost].mean(axis=1, keepdims=True)
            dLm = (A * (W @ dmu) - W @ (dmu * Bsum)) / Rr
            dLs = (A[:, ridx] * (W @ dsig) - W @ (dsig * Bsum[:, ridx])) / Rr
            dL = np.concatenate([dLm, dLs], axis=1)
            if exact:
                I += dL.T @ (dL / L)
            else:
                sc = dL / L
                I += (sc.T @ sc) / n
    return I, method, None


def all_sequences(J: int, T: int) -> np.ndarray:
    """All J^T choice sequences of T tasks, [J^T, T] with alternatives 0..J-1; the first task varies fastest."""
    idx = np.arange(J ** T, dtype=np.int64)
    return np.column_stack([(idx // J ** t) % J for t in range(T)])


def simulated_sequences(model, X: np.ndarray, mu: np.ndarray, sg: np.ndarray, etaSim: np.ndarray, uSim: np.ndarray) -> np.ndarray:
    """The choices of the simulated respondents in the tasks X [T, J, P]: [nSim, T], alternatives 0..J-1.

    etaSim [nSim, Pr]: their standardised coefficients; uSim [nSim, S]: the
    uniform numbers that decide their choices. Every block uses the first T
    columns of uSim and the same respondents (common random numbers).
    """
    T, J, _ = X.shape
    BetaS = betas(model, mu, sg, etaSim)[0]                         # [nSim, P]
    Vs = np.einsum("tjp,np->ntj", X, BetaS)
    Vs = Vs - Vs.max(axis=2, keepdims=True)
    ps = np.exp(Vs)
    ps = np.cumsum(ps / ps.sum(axis=2, keepdims=True), axis=2)      # [nSim, T, J]
    u = np.asarray(uSim, dtype=float)[:, :T]
    return (u[:, :, None] > ps[:, :, :J - 1]).sum(axis=2)


def _importance_diag(dg, S, n: int, Pt: int, exact: bool, draws: int) -> dict:
    """The diagnostics of ``panelis`` with the fields that dd_panelinfo adds, under MATLAB's names.

    The one place that knows what ``panelis`` returns: dg with ess, noise, the
    pooled estimate [Pt, Pt] (``pooled``, or ``pooled_info`` as in
    port_notes/mixedlogit.md, section 5) and wy [n], as a dict or as an
    object; S [2, n, Pt].
    """
    def get(*names):
        for k in names:
            if isinstance(dg, dict):
                if k in dg:
                    return dg[k]
            elif hasattr(dg, k):
                return getattr(dg, k)
        raise KeyError("panel.panelis: its diagnostics have no field '%s'" % names[0])

    S = np.asarray(S, dtype=float)
    if S.shape != (2, n, Pt):
        raise ValueError("panel.panelis must return the scores as [2, n, Pt] = %s; their shape is %s" % ((2, n, Pt), S.shape))
    return {"ess": float(get("ess")), "noise": float(get("noise")),
            "pooled": np.asarray(get("pooled", "pooled_info"), dtype=float).reshape(Pt, Pt),
            "wy": np.asarray(get("wy"), dtype=float).ravel(), "S": S, "exact": bool(exact), "draws": int(draws)}


def panelis(model, X, mu, sg, Y, allSequences: bool, Z, Rh: int, share: float = 0.8):
    """Panel information by importance sampling around the mode of each choice sequence (dd_panelis).

    X [T, J, P], mu [P], sg [Pr], Y [n, T] (alternatives 0 .. J-1), Z [2, M, Pr], Rh draws per
    sequence and set. Returns (I [Pt, Pt], dg, S [2, n, Pt]); dg is an ``_panelis.ISDiag`` with
    ``ess``, ``noise``, ``pooled`` (a matrix, also ``pooled_info``), ``wy`` and ``S``.
    The implementation and its description are in ``_panelis.py``.
    """
    from ._panelis import panelis as _impl

    return _impl(model, X, mu, sg, Y, allSequences, Z, Rh, share)
