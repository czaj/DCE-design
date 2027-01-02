"""Coefficients of a model. Port of private/dd_beta0.m and private/dd_betas.m."""
from __future__ import annotations

from typing import Optional

import numpy as np


def beta0(model, B: Optional[np.ndarray] = None) -> np.ndarray:
    """Coefficients of a model at its prior means (dd_beta0).

    The priors ``model.b0``, except for lognormal random coefficients: their
    prior is the mean m of the underlying normal, and the coefficient of a
    respondent in the middle of the distribution is sign*exp(m), its median.
    ``beta0(model, B)`` does the same for prior draws B [R, P].
    """
    b = np.array(model.b0 if B is None else B, dtype=float, copy=True)
    for p in np.flatnonzero(model.rdist == 2):
        b[..., p] = model.rsign[p] * np.exp(b[..., p])
    return b


def betas(model, mu: np.ndarray, sg: np.ndarray, eta: np.ndarray):
    """Individual-level coefficients of a mixed logit model (dd_betas).

    mu [P] means, sg [Pr] spreads, eta [Rr, Pr] standardised draws. Returns
    Beta [Rr, P], dmu [Rr, P] = dBeta/dmean, dsig [Rr, Pr] = dBeta/dspread.
    normal, uniform, triangular: beta = mean + spread*eta; lognormal:
    beta = sign*exp(mean + spread*eta).
    """
    eta = np.asarray(eta, dtype=float)
    Rr = eta.shape[0]
    Beta = np.tile(np.asarray(mu, dtype=float), (Rr, 1))
    dmu = np.ones((Rr, model.P))
    dsig = np.zeros((Rr, model.Pr))
    for i, p in enumerate(model.ridx):
        if model.rdist[p] == 2:
            e = model.rsign[p] * np.exp(mu[p] + sg[i] * eta[:, i])
            Beta[:, p] = e
            dmu[:, p] = e
            dsig[:, i] = e * eta[:, i]
        else:
            Beta[:, p] = mu[p] + sg[i] * eta[:, i]
            dsig[:, i] = eta[:, i]
    return Beta, dmu, dsig
