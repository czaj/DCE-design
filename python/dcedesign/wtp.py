"""Willingness-to-pay ratios of a model. Ports of private/dd_wtp.m and private/dd_costnames.m."""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from ._matlab import is_bool, is_number
from .betas import beta0
from .errors import DceError
from .regressors import regrange

#: Words that mark a coefficient or an attribute as a cost (dd_costnames). Compared with the words (runs of letters,
#: lower case) in the name of a coefficient and of the attributes it multiplies. Used for the warning on the sign of a
#: cost coefficient (advice) and to find the cost coefficient when ``spec['wtp']`` does not name it.
COST_NAMES = ("cost", "costs", "price", "prices", "fee", "fees", "tax", "taxes", "fare", "fares", "rent", "bill", "payment", "toll",
              "koszt", "koszty", "cena", "ceny", "oplata", "oplaty", "podatek", "czynsz", "bid")

_TRIM = " \t\n\v\f\r\x00"           # MATLAB's strtrim


@dataclass
class Wtp:
    """The ratios -b(num) / b(cost) of one model (MATLAB: Mm.wtp). Indices are 0-based; cost = -1: none is known."""

    cost: int = -1
    costName: str = ""
    num: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=np.int64))      # [K] the coefficients in the numerators
    w: np.ndarray = field(default_factory=lambda: np.zeros(0))                        # [K] weights of the ratios in the C-error
    weighted: bool = False          # the specification gave weights (numbers or 'relative')
    relative: bool = False          # the weights are 1 / value^2 at the prior means
    declared: bool = False          # the specification named the cost coefficient
    why: str = ""                   # no ratio: the reason, as the end of a sentence
    notes: list = field(default_factory=list)

    @property
    def known(self) -> bool:
        """There is a cost coefficient and at least one ratio."""
        return self.cost >= 0 and self.num.size > 0


def looks_like_cost(name: str) -> bool:
    """A cost-like word is among the words of the name."""
    return any(t in COST_NAMES for t in re.findall("[a-z]+", name.lower()))


def _g(x: float) -> str:
    return "%g" % x


def _empty(v: Any) -> bool:
    return v is None or (isinstance(v, (list, tuple, str)) and len(v) == 0)


def _plain(C, Mm, p: int):
    """(True, attribute) when p is the linear coefficient of one attribute and multiplies nothing else (isPlain)."""
    r = next(q for q in Mm.reg if p in q.idx)
    tt = np.flatnonzero(Mm.tPar == p)
    tv = tt[Mm.tNF[tt] == 1]
    ok = r.coding == "linear" and tv.size > 0 and bool(np.all(Mm.tNF[tt] <= 1)) and bool(np.all(Mm.tConst[tv] == 1))
    if ok:
        attrs = {C.colAttr[k] for k in Mm.tCol[tv, 0]}
        if len(attrs) == 1:
            return True, attrs.pop()
    return False, ""


def _numbers(v: Any):
    """A JSON value as the numbers MATLAB reads (any shape), or None when it is not numeric."""
    if is_number(v):
        return [float(v)]
    if v is None:
        return [math.nan]
    if isinstance(v, np.ndarray):
        return [float(x) for x in v.ravel()] if v.dtype.kind in "fiu" else None
    if isinstance(v, (list, tuple)) and not any(is_bool(x) for x in v):
        out = []
        for x in v:
            q = _numbers(x)
            if q is None:
                return None
            out += q
        return out
    return None


def _find(name: str, Mm) -> list:
    """The coefficients that a name stands for: its own, or all levels of a coded parameter."""
    hit = [i for i, n in enumerate(Mm.parNames) if n == name]
    return hit or [i for i, n in enumerate(Mm.parBase) if n == name]


def _coefficients(Mm) -> str:
    return ", ".join(dict.fromkeys(Mm.parBase))


def wtp_ratios(C, Mm, decl: Any, where: str) -> Wtp:
    """Willingness-to-pay ratios of one model (dd_wtp).

    decl: the declaration (``spec['wtp']`` or the ``wtp`` of the model: the
    name of the cost coefficient, or a dict with cost, parameters and
    weights; None when there is none) for the compiled model Mm (its ``eff``
    set). where names the field in error messages. weights is one number for
    each entry of parameters, or 'relative': every ratio is then weighted by
    1 / value^2, with its value at the prior means, so that the C-error is the
    sum of the squared relative standard errors there. These weights are the
    same for every prior draw.

    The k-th ratio is -b[num[k]] / b[cost], b being the coefficients at the
    middle of their distributions (``beta0``).

    A declared cost coefficient must be the linear coefficient of one
    attribute, outside interactions, with a negative prior; anything else
    raises ``dce:spec:wtp``. Without a declaration the cost coefficient is the
    only coefficient that meets this rule and carries a cost-like word
    (``COST_NAMES``) in its name or in the name of its attribute.
    """
    W = Wtp()
    P = Mm.P
    b = beta0(Mm)
    const = np.array([n in Mm.constantNames for n in Mm.parBase], dtype=bool)
    plain = [_plain(C, Mm, p) for p in range(P)]
    fits = np.array([q[0] for q in plain], dtype=bool)
    names: list = []
    weights = None
    if _empty(decl):
        # ---- no declaration: a single coefficient that looks like a cost
        reg_names = regrange(C, Mm)[2]
        like = np.array([fits[p] and not const[p] and looks_like_cost(reg_names[p]) for p in range(P)], dtype=bool)
        hit = np.flatnonzero(like & (b < 0))
        if hit.size == 1:
            W.cost = int(hit[0])
        elif hit.size == 0 and like.any():
            W.why = "the prior of %s is not negative" % ", ".join(Mm.parNames[p] for p in np.flatnonzero(like))
            return W
        elif hit.size == 0:
            W.why = "no linear coefficient of a single attribute has a cost-like name (cost, price, fee, tax, ...)"
            return W
        else:
            W.why = "more than one coefficient looks like a cost coefficient (%s)" % ", ".join(Mm.parNames[p] for p in hit)
            return W
    else:
        # ---- the declaration
        W.declared = True
        if isinstance(decl, (list, tuple)) and len(decl) == 1 and isinstance(decl[0], dict):
            decl = decl[0]                  # JSON: a list of one object is that object in MATLAB
        if isinstance(decl, str):
            cost_name = decl
        elif isinstance(decl, dict):
            bad = sorted(f for f in decl if f not in ("cost", "parameters", "weights"))
            if bad:
                raise DceError("spec:unknownField", "%s has an unknown field '%s'. Known fields: cost, parameters, weights.", where, bad[0])
            if not isinstance(decl.get("cost"), str) or decl["cost"] == "":
                raise DceError("spec:wtp", "%s.cost is required: the name of the cost coefficient, e.g. 'b_cost'.", where)
            cost_name = decl["cost"]
            if not _empty(decl.get("parameters")):
                names = decl["parameters"]
                if isinstance(names, str):
                    names = [names]
                if not isinstance(names, (list, tuple)) or not all(isinstance(x, str) for x in names):
                    raise DceError("spec:wtp", "%s.parameters must be a list of names of coefficients.", where)
                names = [x.strip(_TRIM) for x in names]
            given = decl.get("weights")
            if isinstance(given, str) and given != "":
                if given.strip(_TRIM).lower() != "relative":
                    raise DceError("spec:wtp", "%s.weights must hold one number for each entry of %s.parameters, or be 'relative' (every ratio "
                                   "weighted by 1 / value^2, with its value at the prior means).", where, where)
                W.weighted = True
                W.relative = True
            elif not _empty(given):
                W.weighted = True
                if not names:
                    raise DceError("spec:wtp", "%s.weights needs %s.parameters: one weight for each name listed there.", where, where)
                v = _numbers(given)
                if (v is None or len(v) != len(names) or not all(math.isfinite(x) for x in v) or any(x < 0 for x in v)
                        or not any(x > 0 for x in v)):
                    raise DceError("spec:wtp", "%s.weights must hold one non-negative number for each entry of %s.parameters (%d), not all zero.",
                                   where, where, len(names))
                weights = v
        else:
            raise DceError("spec:wtp", "%s must be the name of the cost coefficient, or a struct with the fields cost, parameters (optional) "
                           "and weights (optional).", where)
        ic = _find(cost_name, Mm)
        if not ic:
            raise DceError("spec:wtp", "%s.cost names '%s', which is not a coefficient of model %s. Coefficients: %s.", where, cost_name,
                           Mm.name, _coefficients(Mm))
        if len(ic) != 1 or not fits[ic[0]] or const[ic[0]]:
            raise DceError("spec:wtp", "%s.cost must name the linear coefficient of one cost attribute that is not part of an interaction; %s is not "
                           "(it is dummy or effects coded, a constant, or it multiplies a product of attributes). A willingness to pay from another "
                           "specification of the cost needs its own contrast after estimation.", where, cost_name)
        if not b[ic[0]] < 0:
            nm = Mm.parNames[ic[0]]
            raise DceError("spec:wtp", "The prior of the cost coefficient %s is %s. The willingness to pay is -b / %s and needs a negative cost "
                           "coefficient: check the sign of the prior (a zero prior gives no ratio at all).", nm, _g(b[ic[0]]), nm)
        W.cost = ic[0]
    c = W.cost
    W.costName = Mm.parNames[c]

    # ---- numerators
    # coefficients of terms that hold the cost attribute (interactions with the cost)
    on_cost = np.zeros(P, dtype=bool)
    for p in range(P):
        cols = Mm.tCol[Mm.tPar == p]
        on_cost[p] = p != c and any(C.colAttr[k] == plain[c][1] for k in cols[cols >= 0])
    eff = np.asarray(Mm.eff, dtype=bool)[:P]
    if not names:
        num = np.flatnonzero(eff & ~const & ~on_cost & (np.arange(P) != c))
        w = np.ones(num.size)
        if np.any(on_cost & eff):
            W.notes.append("Willingness to pay, model %s: %s also multiplies the cost attribute (%s), so its ratio to %s is not a willingness "
                           "to pay and is left out. The other ratios hold where %s is the whole marginal utility of the cost (the interacting "
                           "variable is zero)."
                           % (Mm.name, ", ".join(Mm.parNames[p] for p in np.flatnonzero(on_cost)), plain[c][1], W.costName, W.costName))
    else:
        idx: list = []
        wl: list = []
        for i, name in enumerate(names):
            hit = _find(name, Mm)
            if not hit:
                raise DceError("spec:wtp", "%s.parameters names '%s', which is not a coefficient of model %s. Coefficients: %s.", where, name,
                               Mm.name, _coefficients(Mm))
            if c in hit:
                raise DceError("spec:wtp", "%s.parameters lists the cost coefficient %s itself.", where, W.costName)
            if any(h in idx for h in hit):
                raise DceError("spec:wtp", "%s.parameters lists %s more than once.", where, name)
            idx += hit
            wl += [1.0 if weights is None else weights[i]] * len(hit)
        num = np.asarray(idx, dtype=np.int64)
        w = np.asarray(wl, dtype=float)
    W.num = num.astype(np.int64)
    W.w = w
    if num.size == 0:
        W.why = "no coefficient is left to divide by the cost coefficient %s" % W.costName
        return W
    if W.relative:
        val = -b[num] / b[c]
        if np.any(val == 0):
            raise DceError("spec:wtp", "%s.weights = 'relative' divides by the ratios at the prior means, and the prior of %s is zero. Give it a "
                           "prior, leave it out of %s.parameters, or give numbers as weights.", where,
                           ", ".join(Mm.parNames[p] for p in num[val == 0]), where)
        W.w = 1.0 / val ** 2
        W.notes.append("Willingness to pay, model %s: every ratio is weighted by 1 / value^2 with its value at the prior means "
                       "(wtp.weights = 'relative'), so the C-error is the sum of the squared relative standard errors of the ratios there. "
                       "The weights are the same for every prior draw." % Mm.name)
    rdist = np.asarray(Mm.rdist)
    if rdist[c] > 0 or np.any(rdist[num] > 0):
        W.notes.append("Willingness to pay, model %s: for random coefficients the ratios are those of the middle of the distributions "
                       "(means; the median of a lognormal coefficient), not the distribution of the willingness to pay between respondents."
                       % Mm.name)
    if any(r.coding == "effects" and np.isin(r.idx, num).any() for r in Mm.reg):
        W.notes.append("Willingness to pay, model %s: the ratio of an effects coded level is relative to the mean of the levels of its "
                       "attribute (of a dummy coded level: to the base level)." % Mm.name)
    return W
