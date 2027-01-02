"""Port of private/dd_searchmodel.m. Work packages M1-S1 (mnl) and M3-L1 (surrogates of panel models); details in port_notes/search.md."""
from __future__ import annotations

import copy
import dataclasses

import numpy as np

from ..laplace import SPREAD_TO_SD, Lap


def search_model(C, o):
    """The compiled specification as the search uses it; ``C`` itself is not changed.

    The search needs models whose information adds up over choice tasks.
    Multinomial logit (``mnl``) and cross-sectional mixed logit (``rp``)
    models are used as they are, with one change: ``stat = 'median'`` becomes
    ``'midmean'``. The median over a sample of prior draws hangs on the few
    draws in the middle, and a search lowers it for these draws only; the
    geometric mean of the middle half of the draws is close to it and much
    harder to fit to a sample.

    A panel mixed logit (``rppanel``) is replaced by a surrogate chosen with
    ``o.PanelSurrogate``:

    'laplace'  the Laplace approximation of its information (``laplace.lapinfo``):
               the type becomes 'mnl' (task informations are those of a
               multinomial logit, at draws of the coefficients) and the model
               gets ``lap`` (``laplace.Lap``), which ``draws.draws`` completes;
    'mnl'      the multinomial logit at the prior means of the coefficients
               (criterion over the means only; for a lognormal coefficient
               over the mean of the underlying normal, as in the panel model);
    'rp'       the cross-sectional mixed logit with the same parameters.

    The panel model itself is used when the candidate designs are evaluated.

    The result is a copy with models of its own (MATLAB copies by value), so
    that later stages can fill fields of the search models without touching
    ``C``. MATLAB: dd_searchmodel, port_notes/search.md, section 2.3.
    """
    Cs = copy.copy(C)
    Cs.notes = list(C.notes)
    Cs.model = [dataclasses.replace(Mm) for Mm in C.model]
    for m, Mm in enumerate(Cs.model):
        if Mm.stat == "median":
            Mm.stat = "midmean"
        if Mm.type != "rppanel":
            continue
        surrogate = getattr(o, "PanelSurrogate", "laplace")
        if surrogate == "laplace":
            Mm.type = "mnl"             # task informations are those of a multinomial logit, at draws of the coefficients
            units = int(C.B) if (C.panelUnit == "block" and C.B > 1) else 1
            ridx = np.asarray(Mm.ridx, dtype=int)
            Mm.lap = Lap(units=units, c=SPREAD_TO_SD[np.asarray(Mm.rdist, dtype=int)[ridx] - 1], t=None, nOut=1,
                         nIn=int(o.LaplaceDraws), nOutMax=int(o.PanelBayesDraws))
        elif surrogate == "rp":
            Mm.type = "rp"
        else:
            Mm.type = "mnl"
            P = Mm.P
            Mm.eff = np.array(Mm.eff[:P], dtype=bool)
            if not Mm.eff.any():
                Mm.eff[:] = True
            Mm.Peff = int(np.count_nonzero(Mm.eff))
            Mm.Pt = P
            Mm.thNames = list(Mm.parNames)
            Mm.thBase = list(Mm.parBase)
            Mm.ridx = np.zeros(0, dtype=np.asarray(Mm.ridx).dtype)
            Mm.Pr = 0
            # lognormal coefficients stay marked for draws.draws (their values) and info.rowinfo (their parameters)
            Mm.rdist = np.where(np.asarray(Mm.rdist) == 2, Mm.rdist, 0).astype(np.asarray(Mm.rdist).dtype)
            Mm.sdist = np.zeros_like(Mm.sdist)
            if Mm.pcov is not None:
                # correlated prior: only the means are left. They come first, so their part of the triangular factor
                # is the factor of their block.
                pc, keep = Mm.pcov, ~Mm.pcov.spread
                at = np.ix_(keep, keep)
                Mm.pcov = dataclasses.replace(pc, names=[q for q, k in zip(pc.names, keep) if k], par=pc.par[keep], spread=pc.spread[keep],
                                              V=pc.V[at], sd=pc.sd[keep], L=pc.L[at]) if keep.any() else None
            Mm.xs = np.array(Mm.xs[:P], dtype=float)
            Mm.isBayes = bool(np.any(np.asarray(Mm.bdist) > 0))
            if not Mm.isBayes:
                Mm.stat = "fixed"
    return Cs
