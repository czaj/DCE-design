"""Helpers of the tests of work package M7-C: the noise of a simulated panel criterion, and the mixed logit in simulate.

``tests/reference/m7c`` is written by ``refM7c`` in dce_dev_reference.m. ``draws.json`` holds the draws that MATLAB
used when it repeated the evaluations of tests/reference/cases and tests/reference/p1 (Sobol points): with them the
noise figures of those files are exact numbers, which every test of an evaluation compares (``same_noise``).
"""
from __future__ import annotations

import json
import os
from functools import lru_cache

import numpy as np

import reference as ref
from dcedesign.betas import betas
from dcedesign.draws import draws_from_matlab

M7C = os.path.join(ref.REF, "m7c")
#: the fields of panelIntegration that evalnoise fills
NOISE = ("se", "seInterval", "seFixed", "seFixedInterval", "seMethod", "repetitions")


def have(name: str) -> bool:
    return os.path.isfile(os.path.join(M7C, name + ".json"))


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    with open(os.path.join(M7C, name + ".json"), encoding="utf-8") as f:
        return json.load(f)


def model_draws(q, Mm):
    """The draws of one model as MATLAB wrote them (None if the file has none for it)."""
    if not isinstance(q, dict):
        return None
    u = {k: (ref.arr(v) if ref.is_arr(v) else v) for k, v in q.items()}
    d = draws_from_matlab(u, Mm)
    if d.eta is None and Mm.type != "mnl":
        # no random coefficients: MATLAB's eta is 0-by-Rr, and every draw of the coefficients is their mean
        d.eta = np.zeros((u["eta"].shape[1], 0))
        out = [betas(Mm, d.B[r], d.Sg[r], d.eta) for r in range(d.R)]
        d.Beta, d.dmu, d.dsig = (np.stack([v[k] for v in out]) for k in range(3))
        if u["uSim"].size:                  # and its simulated respondents are 0-by-nSim: empty for MATLAB
            d.uSim = u["uSim"]
            d.etaSim = np.zeros((d.uSim.shape[0], 0))
    return d


def repetition_draws(folder: str, cid: str, C, rows: int, blocked: bool, also: bool = False):
    """The draws of the repetitions of an evaluation, as ``evalnoise`` takes them (a function of the seed), or None."""
    for e in load("draws")["evaluations"] if have("draws") else []:
        if (e["folder"], e["id"], int(e["rows"]), bool(e["blocked"]), bool(e["also"])) == (folder, cid, int(rows), bool(blocked), also):
            break
    else:
        return None
    by_seed = {int(s): z for s, z in zip(e["seeds"], e["draws"])}

    def draws(seed: int) -> tuple:
        z = by_seed[int(seed)]
        fixed = [model_draws(q, Mm) for q, Mm in zip(z["fixed"], C.model)]
        bayes = [model_draws(q, Mm) for q, Mm in zip(z["bayes"], C.model)]
        return fixed, [f if b is None else b for f, b in zip(fixed, bayes)]

    return draws


def with_repetitions(draws, folder: str, cid: str, C, rows: int, blocked: bool, also: bool = False):
    """The pair of draws of an evaluation (or None) with the draws of its repetitions, where the reference has them."""
    more = repetition_draws(folder, cid, C, rows, blocked, also)
    return draws if draws is None or more is None else tuple(draws) + (more,)


def same_noise(pdg, w: dict, rtol: float = 1e-10) -> None:
    """The noise figure of a model (a ``PanelDiag``) against the fields of MATLAB's panelIntegration.

    Not compared: ``repetitions.seconds`` (a time). The relative standard
    deviation is a difference of nearly equal numbers: an error of 1e-10 in
    the values is one of 1e-10 / se in it, so that it is compared with the
    absolute tolerance 1e-10 (relative to 1).
    """
    assert pdg.seMethod == w["seMethod"]
    rep = w["repetitions"]
    for f in ("se", "seInterval", "seFixed", "seFixedInterval"):
        assert ref.close(getattr(pdg, f), w[f], rtol=rtol, atol=10 * rtol), (f, getattr(pdg, f), w[f])
    if not rep:
        assert pdg.repetitions is None and np.isnan(pdg.se)
        return
    got = pdg.repetitions
    assert list(got) == list(rep)
    for f, v in rep.items():
        if f == "relSD":
            assert list(got[f]) == list(v)
            for k in v:
                assert ref.close(got[f][k], v[k], rtol=rtol, atol=rtol), (k, got[f][k], v[k])
        elif f != "seconds":
            assert ref.close(got[f], v, rtol=rtol), (f, got[f], v)


def slow_on(request) -> bool:
    """Are the slow tests asked for (``-m slow`` or DCE_SLOW=1)?"""
    return "slow" in (request.config.getoption("markexpr") or "") or os.environ.get("DCE_SLOW") == "1"
