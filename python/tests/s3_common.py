"""Shared by the tests of work package M1-S3 (candidates, row exchange, exhaustive search).

The reference files are in tests/reference/s3, written by the function refS3
of dce_dev_reference.m. ``critgrad_standin`` is a port of private/dd_critgrad.m
(without the Laplace surrogate) that stands in for ``crit.critgrad`` of work
package M1-S2 while that is a stub.
"""
from __future__ import annotations

import copy
import json
import os
from functools import lru_cache

import numpy as np

import reference as ref
from dcedesign.compile import compile_spec
from dcedesign.crit import crit, logdet
from dcedesign.draws import Draws
from dcedesign.info import designinfo
from dcedesign.options import make_options

S3 = os.path.join(ref.REF, "s3")


def have(name: str) -> bool:
    return os.path.isfile(os.path.join(S3, name))


@lru_cache(maxsize=None)
def load(name: str):
    with open(os.path.join(S3, name), encoding="utf-8") as f:
        return json.load(f)


def search_copy(C):
    """The specification as the search sees it (dd_searchmodel for models without a surrogate): a median becomes 'midmean'."""
    Cs = copy.copy(C)
    Cs.model = [copy.copy(Mm) for Mm in C.model]
    for Mm in Cs.model:
        if Mm.stat == "median":
            Mm.stat = "midmean"
    return Cs


def setup(rec: dict, **more):
    """(Cs, DR, o) as dce_design prepares them before the search (s3Setup in dce_dev_reference.m).

    The draws are those MATLAB used (``B`` of the record); for fixed priors
    that is the vector of prior means.
    """
    C = compile_spec(rec["spec"])
    opts = dict(rec["options"]) if isinstance(rec.get("options"), dict) else {}
    opts.update(more)
    o = make_options(C.spec, Verbose=0, **opts)
    Cs = search_copy(C)
    assert [Mm.stat for Mm in Cs.model] == list(rec["stat"])
    DR = []
    for m, Mm in enumerate(Cs.model):
        B = ref.arr(rec["B"][m]).reshape(Mm.P, -1, order="F").T
        DR.append(Draws(R=B.shape[0], B=np.ascontiguousarray(B), Sg=np.zeros((B.shape[0], 0))))
    assert [d.R for d in DR] == [int(v) for v in ref.vec(rec["R"])]
    return Cs, DR, o


def levels(x) -> np.ndarray:
    """A design or a list of tasks that MATLAB wrote (level indices from 1) as 0-based integers [n, K]."""
    a = ref.arr(x)
    return a.astype(np.int64).reshape(a.shape[0], -1) - 1


def objective(C, D: np.ndarray, DR, o) -> float:
    """The search objective of a design from scratch: the weighted criteria of the models with weight."""
    f = 0.0
    for m in np.flatnonzero(np.asarray(C.w) > 0):
        It, _, _ = designinfo(C, int(m), D, None, DR[m], o)
        f += C.w[m] * crit(It, C.model[m], C.criterion)[0][0]
    return float(f)


def critgrad_standin(It: np.ndarray, model, criterion: str):
    """dd_critgrad for models without a Laplace surrogate: It [1, R, P, P] or [R, P, P] -> G [R, P, P], or None.

    If the information changes by dI, the criterion changes by sum(G * dI) to
    first order. None when a parameter is not identified for some draw. The
    formulas are those of dd_critgrad.m, for all prior draws at once where the
    MATLAB file loops over them.
    """
    assert model.lap is None
    It = np.asarray(It, dtype=float)
    P0 = It.shape[-1]
    I = It.reshape(-1, P0, P0)
    R = I.shape[0]
    eff = np.asarray(model.eff, dtype=bool)
    xs = np.asarray(model.xs, dtype=float)
    keep = np.arange(P0)
    if not eff.all() and model.exMode == "known":
        keep = np.flatnonzero(eff)
        I = I[:, keep][:, :, keep]
        eff = np.ones(keep.size, dtype=bool)
    Pe = model.Peff
    lds = logdet(I, xs[keep])
    if not np.all(np.isfinite(lds)):
        return None

    def inverse(A):
        # through the correlation form, as dd_critgrad.m does; all draws in one call
        d = 1.0 / np.sqrt(np.einsum("rii->ri", A))
        return d[:, :, None] * np.linalg.inv(A * (d[:, :, None] * d[:, None, :])) * d[:, None, :]

    Om = inverse(I)
    Om = (Om + Om.transpose(0, 2, 1)) / 2
    if criterion == "d":
        ld = lds
        if not eff.all():
            An = I[:, ~eff][:, :, ~eff]
            ldn = logdet(An, xs[keep[~eff]])
            if not np.all(np.isfinite(ldn)):
                return None
            ld = ld - ldn
            Om[np.ix_(np.arange(R), ~eff, ~eff)] -= inverse(An)
        fr = np.exp(-ld / Pe)
        Gk = -(fr / Pe)[:, None, None] * Om
    else:
        fr = np.trace(Om[:, eff][:, :, eff], axis1=1, axis2=2) / Pe
        Gk = -(Om[:, :, eff] @ Om[:, eff, :]) / Pe
    if model.stat == "median" and R > 1:
        order = np.argsort(fr, kind="stable")
        wt = np.zeros(R)
        wt[order[max(1, int(np.ceil(0.35 * R))) - 1:min(R, int(np.ceil(0.65 * R)))]] = 1.0
        wt = wt / np.count_nonzero(wt)
    elif model.stat == "midmean":
        order = np.argsort(fr, kind="stable")
        mid = order[R // 4:int(np.ceil(3 * R / 4))]
        wt = np.zeros(R)
        wt[mid] = np.exp(np.mean(np.log(fr[mid]))) / (mid.size * fr[mid])
    else:
        wt = np.ones(R) / R
    Gk = Gk * wt[:, None, None]
    G = np.zeros((R, P0, P0))
    G[np.ix_(np.arange(R), keep, keep)] = Gk
    return G


class Replay:
    """Stands in for the random generator of ``row_exchange``: the orders in which MATLAB visited the rows."""

    def __init__(self, orders) -> None:
        self.orders = [np.asarray(q, dtype=np.int64) for q in orders]
        self.used = 0

    def permutation(self, n: int) -> np.ndarray:
        assert self.used < len(self.orders), "more passes than MATLAB made"
        q = self.orders[self.used]
        self.used += 1
        assert q.size == n
        return q
