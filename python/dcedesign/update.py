"""Update a design after a pilot. Port of dce_update.m.

    out = update("pilot_spec.json", "pilot_estimates.json", "pilot_design.csv")

The estimates of the pilot become the priors of the specification, the cards
that were fielded are evaluated under them, a new design is searched with
these cards as one of the starts, and the two are compared. The reading of
the estimates is in ``pilot.py``; here are the new specification, the two
designs and the comparison.
"""
from __future__ import annotations

import copy
import math
import re
from dataclasses import dataclass
from typing import Any, Optional, Sequence

import numpy as np

from ._matlab import is_bool, is_number
from .betas import beta0
from .compile import _has, compile_spec
from .crit import crit, logdet
from .draws import draws
from .errors import DceError
from .info import designinfo
from .options import make_options
from .pilot import Estimates, match_names, model_indices, no_value, read_estimates, read_map
from .regressors import regrange
from .report import mat2str, sprintf
from .spec import read_spec

_QUERY = {"Model": None, "Priors": "", "SEMultiplier": 1, "Correlated": None, "Map": None, "Partial": False, "MaxEffect": 20,
          "Field": "", "Search": True, "Verbose": 1}
_DIST = ("", "normal", "lognormal", "uniform", "triangular")


@dataclass
class _Updated:
    """What the estimates say about one model (MATLAB: M(i)); arrays have one entry per parameter [Pt]."""

    m: int                          # the model (0-based)
    src: np.ndarray                 # the estimate of every parameter (0-based), -1 = none
    scale: np.ndarray               # its multiplier
    th: np.ndarray                  # the new prior means
    sd: np.ndarray                  # the standard deviations of the new priors, NaN without
    V: Optional[np.ndarray]         # covariance matrix of the parameters with an estimate, in their order


def _tern(c: Any, a: Any, b: Any) -> Any:
    return a if c else b


def _join(names: Sequence[str]) -> str:
    return ", ".join(names)


def _pick(names: Sequence[str], mask: np.ndarray) -> list:
    return [n for n, q in zip(names, mask) if q]


# ============================================================================= dce_update
def update(spec: Any, estimates: Any = None, old_design: Any = None, **options: Any) -> dict:
    """Update a design after a pilot: new priors from the estimates, a new design from the old cards (dce_update).

    1. The estimates become the priors of the specification: by default a
       Bayesian prior with their sampling distribution (with a covariance
       matrix a correlated one, ``priorCovariance``);
    2. the old design is evaluated under the new priors;
    3. a new design is searched with the old cards as one of the starts; the
       old cards are kept when the search finds nothing better;
    4. the two are compared, at the estimates and over draws from the
       distribution of the estimates.
    Nothing is written to disk; the command line (``Update``) writes files.

    spec        a dict, a .json file or an Ngene .ngs script.
    estimates   - a dict or a .json file with names, estimates and se or
                  covariance (and map, model, source, respondents; or a list
                  ``coefficients`` of {name, estimate, se});
                - a .csv or .xlsx file, or a pandas DataFrame, with a column
                  of names, one of estimates and, if any, one of standard errors;
                - a result of the estimation package DCE: a .mat file (not
                  one saved with -v7.3), or such a struct as a dict.
    old_design  the cards of the pilot, as in ``evaluate``; None: no old design.

    Options (keywords, names without regard to case):
      Model         the model the estimates belong to, name or number (1 for
                    the first, as in MATLAB and in the files), or a list
      Priors        'bayesian' (default when there are standard errors) or 'fixed'
      SEMultiplier  1: the standard deviations of the priors are the standard
                    errors times this number
      Correlated    default True with a covariance matrix; False: independent priors
      Map           which estimate each coefficient takes: rows (coefficient,
                    estimate[, scale]), dicts with these keys, or a .json file;
                    the coefficient is scale times the estimate
      Partial       True: coefficients without an estimate keep their priors,
                    estimates that fit no coefficient are left out
      MaxEffect     20: an estimate that moves utility by more than this over
                    the range of its attribute is the error dce:update:unit
      Field         the model of a result of DCE, e.g. 'MXL_d'
      Search        False: no new design
      Blocks        blocks of the old design, when it has no column Block
      Verbose       1 prints the summary, 0 is silent, 2 also shows the search
    All others go to ``design`` and ``evaluate`` (Seed, Restarts, Kicks, ...).

    Returns a dict with name, spec (the updated specification), models,
    priors, correlated, seMultiplier, estimates, coefficients (a table as a
    dict of columns), old, new, searched, kept, startUsed, comparison (a list
    with one dict per model), notes and text, as SPEC.md describes them.
    Raises ``dce:update:*``, ``dce:spec:*``, ``dce:options:*``, ``dce:design:*``.
    """
    if estimates is None:
        raise DceError("update:estimates", "dce_update needs a specification and the estimates of the pilot: dce_update(spec, estimates, oldDesign).")
    q = dict(_QUERY)
    low = {k.lower(): k for k in q}
    opts: dict = {}
    blocks: dict = {}
    for name, v in options.items():
        key = str(name).lower()
        if key in low:
            q[low[key]] = v
        elif key == "blocks":
            blocks = {"Blocks": v}
        elif key == "start":
            raise DceError("options:value", "dce_update starts the search from the old design, its third argument; option Start is not used.")
        else:
            opts[name] = v
    _check_options(q)
    notes: list = []

    # ---- the specification as it is
    spec = read_spec(spec)
    if _has(spec, "type") and str(spec["type"]).lower() != "efficient":
        raise DceError("update:type", "The specification asks for a design of type '%s', which is constructed without priors. dce_update searches an "
                       "efficient design: take spec.type out, or evaluate the design under new priors with dce_evaluate.", str(spec["type"]))
    C0 = compile_spec(spec)
    make_options(C0.spec, **opts)           # a misspelt option is an error now, not after the first evaluation

    # ---- the estimates
    E = read_estimates(estimates, q["Field"])
    mp = E.map if no_value(q["Map"]) else q["Map"]
    which = E.model if no_value(q["Model"]) else q["Model"]
    mp = read_map(mp, from_json=E.fromJson and no_value(q["Map"]))
    mlist = model_indices(C0, 1 if no_value(which) else which)
    has_se = E.V is not None or (E.se is not None and bool(np.any(np.isfinite(E.se) & (E.se > 0))))
    if q["Priors"] == "":
        q["Priors"] = "bayesian" if has_se else "fixed"
        if not has_se:
            notes.append("The estimates come without standard errors, so they are used as fixed priors.")
    elif q["Priors"] == "bayesian" and not has_se:
        raise DceError("update:se", "Bayesian priors need the standard errors (field se) or the covariance matrix (field covariance) of the estimates; "
                       "the estimates have neither. Add them, or use 'Priors', 'fixed'.")
    if q["Correlated"] is None:
        q["Correlated"] = E.V is not None
    elif q["Correlated"] and E.V is None:
        raise DceError("update:se", "A correlated prior needs the covariance matrix of the estimates (field covariance); only standard errors were given.")

    # ---- names
    M, n_names = _assign(C0, mlist, E, mp, q)
    notes += n_names

    # ---- the new specification
    mode = "fixed" if q["Priors"] == "fixed" else ("correlated" if q["Correlated"] else "independent")
    new_spec, table, n1 = _build_spec(spec, C0, M, E, mode)
    notes += n1
    draw_mode = ""
    if E.V is not None and q["Correlated"]:
        draw_mode = "correlated"
    elif has_se:
        draw_mode = "independent"
    draw_spec = None
    if draw_mode:
        draw_spec = _build_spec(spec, C0, M, E, draw_mode)[0]
        for m in mlist:                     # the draws are those of the Bayesian priors also where the design is optimised at their means
            mdl = _get_model(draw_spec, m)
            if "stat" in mdl and str(mdl["stat"]).lower() == "fixed":
                mdl["stat"] = "mean"
        try:
            compile_spec(draw_spec)         # a covariance matrix that cannot be one is an error now, not after the search
        except DceError as err:
            if err.identifier == "dce:spec:priorCovariance":
                raise DceError("update:estimates", "The covariance matrix of the estimates cannot be the covariance of a prior. %s", err.message) from None
            raise
    Cn = compile_spec(new_spec)
    notes += _look_at_priors(C0, Cn, new_spec, M, E, mode, q)
    source = E.source or "the estimates given"
    how = {"fixed": "fixed priors at the estimates",
           "correlated": sprintf("Bayesian priors with the covariance matrix of the estimates, standard errors x %g", q["SEMultiplier"]),
           "independent": sprintf("independent Bayesian priors, standard errors x %g", q["SEMultiplier"])}[mode]
    names = [C0.model[m].name for m in mlist]
    old_notes = new_spec["notes"] if _has(new_spec, "notes") else []
    new_spec["notes"] = ([old_notes] if isinstance(old_notes, str) else list(old_notes)) \
        + ["Priors of model %s updated by dce_update from %s: %s." % (_join(names), source, how)]

    # ---- the old design under the new priors, and the new design
    old, start_ok, n2 = _evaluate_old(C0, new_spec, old_design, blocks, opts)
    notes += n2
    new, searched, kept, start_used, n3 = _search_new(new_spec, old, start_ok, opts, q)
    notes += n3
    if old is not None and new is not None and np.max(old["blocks"]) != np.max(new["blocks"]):
        bo, bn = int(np.max(old["blocks"])), int(np.max(new["blocks"]))
        notes.append(sprintf("The old design has %d block(s) and the new one %d, so a respondent answers %g and %g cards: the numbers of "
                             "respondents needed are not comparable one to one (give the blocks of the old design in a variable Block or with 'Blocks').",
                             bo, bn, old["rows"] / bo, new["rows"] / bn))

    out = {"name": C0.name, "spec": new_spec, "models": names, "priors": q["Priors"], "correlated": mode == "correlated",
           "seMultiplier": q["SEMultiplier"],
           "estimates": {"names": E.names, "estimates": E.b, "se": E.se, "covariance": E.V, "source": E.source, "respondents": E.respondents},
           "coefficients": table, "old": old, "new": new, "searched": searched, "kept": kept, "startUsed": start_used,
           "comparison": _compare(old, new, draw_spec, kept, opts, mlist), "notes": notes}
    out["text"] = _summary_text(out)
    if q["Verbose"] >= 1:
        print("\n%s\n" % out["text"])
    return out


def _check_options(q: dict) -> None:
    """The options of the update, checked and in their final types (checkOptions); changes q."""
    def bad(text: str) -> None:
        raise DceError("options:value", text)

    if no_value(q["Priors"]):
        q["Priors"] = ""
    elif not isinstance(q["Priors"], str) or q["Priors"].lower() not in ("bayesian", "fixed"):
        bad("Option Priors must be 'bayesian' or 'fixed'.")
    q["Priors"] = q["Priors"].lower()
    k = q["SEMultiplier"]
    if not (is_number(k) and math.isfinite(k) and k > 0):
        bad("Option SEMultiplier must be a positive number (1 for the standard errors as they are, 2 for twice as wide priors).")
    q["SEMultiplier"] = float(k)
    for name in ("Partial", "Search", "Correlated"):
        v = q[name]
        if name == "Correlated" and no_value(v):
            q[name] = None
            continue
        if not (is_bool(v) or is_number(v)):
            bad("Option %s must be true or false." % name)
        q[name] = bool(v)
    if not (is_number(q["MaxEffect"]) and q["MaxEffect"] > 0):
        bad("Option MaxEffect must be a positive number (Inf for no check).")
    if not (is_number(q["Verbose"]) or is_bool(q["Verbose"])):
        bad("Option Verbose must be 0 (silent), 1 (summary) or 2 (progress).")
    if not isinstance(q["Field"], str):
        bad("Option Field must be the name of a field, e.g. 'MXL_d'.")


# ============================================================================= names
def _assign(C0, mlist: Sequence[int], E: Estimates, mp: list, q: dict) -> tuple:
    """The estimate, the multiplier and the new prior of every parameter of the updated models: (list of _Updated, notes)."""
    M: list = []
    used_src = np.zeros(len(E.names), dtype=bool)
    used_map = np.zeros(len(mp), dtype=bool)
    for m in mlist:
        Mm = C0.model[m]
        src, scl, um = match_names(Mm, E.names, mp)
        used_map |= um
        used_src[src[src >= 0]] = True
        ridx = np.asarray(Mm.ridx, dtype=int)
        spread = np.arange(Mm.Pt) >= Mm.P
        par = np.concatenate([np.arange(Mm.P), ridx])
        ln = np.asarray(Mm.rdist)[par] == 2
        got = src >= 0
        if E.logScale is not None:
            _same_kind(Mm, E, src, scl, got, spread, ln, par)
        # parameter = a * estimate + shift
        a = scl.copy()
        shift = np.zeros(Mm.Pt)
        b = np.zeros(Mm.Pt)
        b[got] = E.b[src[got]]
        mean_ln = ln & ~spread
        a[mean_ln] = 1                                  # mean of the logarithm: the unit shifts it
        shift[mean_ln] = np.log(np.abs(scl[mean_ln]))
        sg = np.where(b < 0, -1.0, 1.0)
        a[spread] = np.abs(scl[spread]) * sg[spread]    # a spread is positive; estimation leaves its sign open
        a[spread & ln] = sg[spread & ln]
        th = np.concatenate([Mm.b0, np.asarray(Mm.s0)[ridx]]).astype(float)
        th[got] = a[got] * b[got] + shift[got]
        sd = np.full(Mm.Pt, np.nan)
        V = None
        if E.V is not None:
            V = np.outer(a[got], a[got]) * E.V[np.ix_(src[got], src[got])] * q["SEMultiplier"] ** 2
            sd[got] = np.sqrt(np.maximum(np.diag(V), 0))
        elif E.se is not None:
            sd[got] = np.abs(a[got]) * E.se[src[got]] * q["SEMultiplier"]
        M.append(_Updated(m, src, scl, th, sd, V))

    notes: list = []
    every = list(dict.fromkeys(n for m in mlist for n in C0.model[m].thNames))
    if not used_map.all():
        raise DceError("update:map", "Map names %s, which is not a parameter of the updated model(s). Parameters: %s.",
                       _join(r["coefficient"] for r, u in zip(mp, used_map) if not u), _join(every))
    # estimates that fit no coefficient, and coefficients without an estimate
    extra = _pick(E.names, ~used_src)
    left = ""
    if extra:
        left = " Estimates that fit no coefficient: %s." % _join(extra)
        base = {n for m in mlist for n in C0.model[m].parBase}
        coded = [n for n in extra if n in base and n not in every]
        if coded:
            left = "%s %s is dummy or effects coded and has one coefficient for each level." % (left, _join(coded))
    for u in M:
        Mm = C0.model[u.m]
        spread = np.arange(Mm.Pt) >= Mm.P
        missing = _pick(Mm.thNames, (u.src < 0) & ~spread)
        if missing and not q["Partial"]:
            raise DceError("update:missing", "The estimates have no value for %s of model %s.%s Name the estimates as the coefficients (dce_check lists "
                           "them: %s), pass 'Map' to say which estimate is which coefficient, or set 'Partial' to true to keep the present priors of the "
                           "coefficients without an estimate.", _join(missing), Mm.name, left, _join(Mm.thNames))
        if missing:
            notes.append("Model %s: no estimate for %s; the prior in the specification is kept." % (Mm.name, _join(missing)))
        no_spread = _pick(Mm.thNames, (u.src < 0) & spread)
        if no_spread:
            notes.append("Model %s: the estimates have no spread for %s; the spreads in the specification are kept. Check that they "
                         "still fit the new means." % (Mm.name, _join(no_spread)))
    if extra:
        if not q["Partial"]:
            raise DceError("update:unknown", "The estimates hold values that fit no coefficient of the updated model(s).%s Coefficients: %s. Rename the "
                           "estimates, pass 'Map', or set 'Partial' to true to leave them out.", left, _join(every))
        notes.append("Estimates left out, because they fit no coefficient: %s." % _join(extra))
    return M, notes


def _same_kind(Mm, E: Estimates, src, scl, got, spread, ln, par) -> None:
    """Errors when a parameter of the package DCE is written into a parameter of another kind.

    A result of DCE says what each of its parameters is: a mean or a
    standard deviation, of a coefficient or of its logarithm. It can only
    become the same kind of parameter here; a number in levels taken for the
    mean of a logarithm (or the reverse) is a prior for another coefficient.
    """
    at = np.flatnonzero(got)
    bad = at[(E.logScale[src[at]] != ln[at]) | (E.isSpread[src[at]] != spread[at])]
    if bad.size:
        t = int(bad[0])
        kinds = (("a coefficient in levels (fixed or normal)", "the mean of the logarithm of a lognormal coefficient"),
                 ("the standard deviation of a normal coefficient", "the standard deviation of the logarithm of a lognormal coefficient"))
        raise DceError("update:results", "In the result of the package DCE '%s' is %s, and in the specification %s of model %s is %s. "
                       "One cannot become the prior of the other as it is. Give the coefficient the same distribution in both, or convert the "
                       "estimates and their covariance matrix to the parameters of the specification and pass them as a struct "
                       "(names, estimates, covariance).", E.names[src[t]], kinds[int(E.isSpread[src[t]])][int(E.logScale[src[t]])],
                       Mm.thNames[t], Mm.name, kinds[int(spread[t])][int(ln[t])])
    for t in np.flatnonzero(got & ln & ~spread):
        negative = Mm.rsign[par[t]] < 0
        if np.sign(scl[t]) != Mm.rsign[par[t]]:
            word = _tern(negative, "negative", "positive")
            raise DceError("update:map", "A lognormal coefficient of the package DCE is positive, and %s of model %s is a %s lognormal coefficient: "
                           "the scale of '%s' in Map must be %s (the estimate then belongs to %s the attribute of the specification).",
                           Mm.thNames[t], Mm.name, word, E.names[src[t]], word, _tern(negative, "minus", "plus"))
    for t in np.flatnonzero(got & spread & ~ln):
        p = int(par[t])
        if got[p] and abs(scl[p]) != abs(scl[t]):
            raise DceError("update:map", "Map gives %s the scale %g and its standard deviation %s the scale %g. Both come from one model and "
                           "are in the same unit: give them the same scale (its sign does not matter for the standard deviation).",
                           Mm.thNames[p], scl[p], Mm.thNames[t], scl[t])


# ============================================================================= the new specification
def _get_model(spec: dict, m: int) -> dict:
    if "model" in spec:
        mdl = spec["model"]
        return mdl[0] if isinstance(mdl, list) else mdl
    ms = spec["models"]
    return ms if isinstance(ms, dict) else ms[m]


def _num(x: float) -> str:
    return "%.15g" % x


def _prior_text(dist: int, a: float, b: float, mean: float) -> Any:
    """A prior as the specification writes it."""
    if dist == 1:
        return "N(%s, %s)" % (_num(a), _num(b))
    if dist == 2:
        return "U(%s, %s)" % (_num(a), _num(b))
    return float(mean)


def _shown(mean: float, sd: float, bayes: bool, mode: str) -> str:
    """The new prior of a parameter as the summary shows it (the specification holds all digits)."""
    if not bayes:
        return "%.5g" % mean
    return "N(%.5g, %.4g)%s" % (mean, sd, ", correlated" if mode == "correlated" else "")


def _strip_inline(mdl: dict, par: str) -> None:
    """Take an inline prior, par[0.3] or par.dummy[0.3|0.6], out of the utility strings: the prior is now in priors."""
    if not isinstance(mdl.get("utility"), dict):
        return
    rule = re.compile(r"(?<![A-Za-z0-9_])(" + re.escape(par) + r"(?:\.(?:dummy|effects|linear|d|e))?)\s*\[[^\]]*\]")
    for alt, u in mdl["utility"].items():
        if isinstance(u, str):
            mdl["utility"][alt] = rule.sub(r"\1", u)


def _build_spec(spec: dict, C0, M: Sequence[_Updated], E: Estimates, mode: str) -> tuple:
    """The specification with the estimates as priors (buildSpec): (spec, table of the coefficients, notes).

    mode: 'fixed', 'independent' (N(estimate, sd) for each parameter) or
    'correlated' (priorCovariance). spec itself is not changed.
    """
    spec = copy.deepcopy(spec)
    notes: list = []
    table: dict = {k: [] for k in ("Model", "Parameter", "PriorBefore", "EstimateName", "Estimate", "SE", "Scale", "PriorMean", "PriorSD", "NewPrior")}
    for u in M:
        Mm = C0.model[u.m]
        P, Pt = Mm.P, Mm.Pt
        where = {int(p): P + i for i, p in enumerate(Mm.ridx)}          # the parameter that is the spread of a coefficient
        got = u.src >= 0
        th, sd = u.th, u.sd
        with np.errstate(invalid="ignore"):
            bayes = (mode != "fixed") & got & np.isfinite(sd) & (sd > 0)
        no_se = got & ~bayes & (mode != "fixed")
        if no_se.any():
            notes.append("Model %s: %s has no standard error, so its prior is fixed at the estimate." % (Mm.name, _join(_pick(Mm.thNames, no_se))))
        in_old = np.zeros(Pt, dtype=bool)               # members of a correlated prior that the specification already had
        if Mm.pcov is not None:
            in_old[[where[int(p)] if s else int(p) for p, s in zip(Mm.pcov.par, Mm.pcov.spread)]] = True
        keep_old = in_old & ~got
        mdl = _get_model(spec, u.m)
        pri = mdl["priors"] if isinstance(mdl.get("priors"), dict) else {}
        rnd = mdl["random"] if isinstance(mdl.get("random"), dict) else {}
        text = ["(kept)"] * Pt
        for r in Mm.reg:
            ix = [int(p) for p in r.idx]
            # ---- means
            if any(got[p] or in_old[p] for p in ix):
                ent: list = []
                for p in ix:
                    if bayes[p] and mode == "independent":
                        ent.append("N(%s, %s)" % (_num(th[p]), _num(sd[p])))
                    elif got[p] or keep_old[p]:
                        ent.append(float(th[p]))
                    else:
                        ent.append(_prior_text(Mm.bdist[p], Mm.ba[p], Mm.bb[p], Mm.b0[p]))
                    if got[p]:
                        text[p] = _shown(th[p], sd[p], bayes[p], mode)
                pri[r.name] = ent[0] if len(ent) == 1 else ent
                _strip_inline(mdl, r.name)
            # ---- spreads
            sx = [p for p in ix if Mm.rdist[p] > 0]
            if any(got[where[p]] or in_old[where[p]] for p in sx):
                ent = []
                for p in ix:
                    if Mm.rdist[p] == 0:
                        ent.append("fixed")
                        continue
                    t = where[p]
                    if bayes[t] and mode == "independent":
                        sp = "N(%s, %s)" % (_num(th[t]), _num(sd[t]))
                    elif got[t] or keep_old[t]:
                        sp = _num(th[t])
                    else:
                        sp = _prior_text(Mm.sdist[p], Mm.sa[p], Mm.sb[p], Mm.s0[p])
                        sp = sp if isinstance(sp, str) else _num(sp)
                    ent.append("%s%s(%s)" % ("-" if Mm.rsign[p] < 0 else "", _DIST[Mm.rdist[p]], sp))
                    if got[t]:
                        text[t] = _shown(th[t], sd[t], bayes[t], mode)
                rnd[r.name] = ent[0] if len(ent) == 1 else ent
        mdl["priors"] = pri
        if rnd:
            mdl["random"] = rnd
        mdl.pop("priorCovariance", None)
        cov = None
        if mode == "correlated" and bayes.any():
            sub = bayes[got]                            # u.V has the rows of the parameters with an estimate
            cov = (_pick(Mm.thNames, bayes), u.V[np.ix_(sub, sub)])
        if keep_old.any():
            # Parameters of a correlated prior that get no estimate keep their part of its covariance matrix (Mm.pcov
            # lists its members in the order of the parameters). The estimates say nothing about their covariances
            # with the parameters that are updated, so these are zero from now on.
            saved = keep_old[in_old]
            names0 = _pick(Mm.thNames, keep_old)
            V0 = Mm.pcov.V[np.ix_(saved, saved)]
            if cov is not None:
                n0, n1 = V0.shape[0], cov[1].shape[0]
                both = np.zeros((n0 + n1, n0 + n1))
                both[:n0, :n0] = V0
                both[n0:, n0:] = cov[1]
                cov = (names0 + cov[0], both)
            else:
                cov = (names0, V0)
            if np.any(Mm.pcov.V[np.ix_(saved, ~saved)] != 0):
                notes.append("Model %s: %s keep the covariances that their correlated prior had among them. Their covariances with "
                             "the parameters that were updated (%s) are set to zero, because the estimates say nothing about them."
                             % (Mm.name, _join(names0), _join(_pick(Mm.thNames, in_old & got))))
        if cov is not None:
            V = cov[1].tolist()
            mdl["priorCovariance"] = {"names": cov[0], "matrix": V[0][0] if len(V) == 1 else V}      # one number is that number, as in MATLAB's JSON
        # ---- one row per parameter for the summary
        src = np.where(got, u.src, 0)
        before = np.concatenate([Mm.b0, np.asarray(Mm.s0)[np.asarray(Mm.ridx, dtype=int)]])
        table["Model"] += [Mm.name] * Pt
        table["Parameter"] += list(Mm.thNames)
        table["PriorBefore"] += [float(x) for x in before]
        table["EstimateName"] += [E.names[s] if g else "" for s, g in zip(src, got)]
        table["Estimate"] += [float(E.b[s]) if g else math.nan for s, g in zip(src, got)]
        table["SE"] += [float(E.se[s]) if g and E.se is not None else math.nan for s, g in zip(src, got)]
        table["Scale"] += [float(x) for x in u.scale]
        table["PriorMean"] += [float(x) for x in th]
        table["PriorSD"] += [float(x) if z else math.nan for x, z in zip(sd, bayes)]
        table["NewPrior"] += text
    return spec, table, notes


def _look_at_priors(C0, Cn, new_spec: dict, M: Sequence[_Updated], E: Estimates, mode: str, q: dict) -> list:
    """Notes on the new priors, and the error for an estimate in a unit that cannot be right."""
    notes: list = []
    for u in M:
        Mo, Mn = C0.model[u.m], Cn.model[u.m]
        P = Mn.P
        got = u.src[:P] >= 0
        b = beta0(Mn)
        lo, hi, _ = regrange(Cn, Mn)
        eff = np.abs(b) * (hi - lo)
        bad = np.flatnonzero(got & (eff > q["MaxEffect"]))
        if bad.size:
            txt = _join(sprintf("%s (%.4g x range %.4g to %.4g = %.4g)", Mn.parNames[p], b[p], lo[p], hi[p], eff[p]) for p in bad)
            raise DceError("update:unit", "The estimate of %s moves utility by more than %s between the lowest and the highest value of its attribute, which no "
                           "choice data can show. The estimate is probably per another unit than the levels of the specification (per 10 or 1000 instead of per 1) "
                           "or belongs to another coefficient. Convert it with a scale in 'Map', e.g. {'%s', '%s', 0.001}, or raise 'MaxEffect'.",
                           txt, sprintf("%g", q["MaxEffect"]), Mn.parNames[bad[0]], E.names[u.src[bad[0]]])
        bo = beta0(Mo)
        both = got & (bo != 0) & (b != 0)
        flip = both & (np.sign(bo) != np.sign(b))
        if flip.any():
            notes.append("Model %s: the estimate of %s has the opposite sign of the prior it replaces." % (Mn.name, _join(_pick(Mn.parNames, flip))))
        ratio = np.ones(P)
        ratio[both] = np.abs(b[both] / bo[both])
        far = np.flatnonzero((ratio > 10) | (ratio < 0.1))
        if far.size:
            txt = _join("%s (%.4g, prior before %.4g)" % (Mn.parNames[p], b[p], bo[p]) for p in far)
            notes.append("Model %s: the estimate of %s differs from the prior it replaces by more than a factor of 10. Check that it is "
                         "per unit of the attribute as the specification codes it." % (Mn.name, txt))
        if E.se is not None:
            src = np.where(got, u.src[:P], 0)
            with np.errstate(invalid="ignore"):
                weak = got & (np.abs(E.b[src]) < E.se[src]) & (np.asarray(Mn.rdist) != 2)
            if weak.any():
                notes.append("Model %s: the estimate of %s is less than one standard error from zero. The number of respondents "
                             "computed at the estimates then says little (it grows without bound as an estimate approaches zero); read the median over "
                             "the draws instead." % (Mn.name, _join(_pick(Mn.parNames, weak))))
        if mode == "fixed":
            continue
        mdl = _get_model(new_spec, u.m)
        if "stat" in mdl and str(mdl["stat"]).lower() == "fixed":
            notes.append("Model %s has stat = 'fixed': its priors are now Bayesian, but the design is optimised at their means. "
                         "Take stat out of the model to optimise over the prior draws." % Mn.name)
        low = [Mn.parNames[p] for p in Mn.ridx if Mn.sdist[p] == 1 and Mn.sa[p] - 2 * Mn.sb[p] <= 0]
        if low:
            notes.append("Model %s: the prior of the spread of %s reaches zero within two standard deviations. Draws at zero are a model "
                         "without heterogeneity, in which the spread is not identified; they make the mean D-error very large or infinite. Use fixed priors "
                         "for these spreads, or more pilot data." % (Mn.name, _join(low)))
    return notes


# ============================================================================= the two designs
def _evaluate_old(C0, new_spec: dict, old_design: Any, blocks: dict, opts: dict) -> tuple:
    """The old design under the new priors: (result or None, it can be a start, notes)."""
    if no_value(old_design):
        return None, False, []
    from .evaluate import evaluate

    notes: list = []
    old = evaluate(new_spec, old_design, **{**opts, **blocks, "Verbose": 0})
    ck = old["checks"]
    repeated = int(np.size(ck["duplicateTasks"]))
    ok = old["rows"] == C0.S and ck["constraintsOK"] and repeated == 0 and ck["frequenciesOK"]
    if old["rows"] != C0.S:
        notes.append("The old design has %d rows and the specification asks for %d, so the search could not start from the old cards." % (old["rows"], C0.S))
    elif not ok:
        why = []
        if not ck["constraintsOK"]:
            why.append("%d task(s) break the constraints" % np.shape(ck["violations"])[0])
        if repeated:
            why.append("%d task(s) are repeated" % repeated)
        if not ck["frequenciesOK"]:
            why.append("the level frequencies are outside their bounds")
        notes.append("Under the new priors the old design does not satisfy the specification (%s; the ranking of levels in the dominance "
                     "check follows the priors, and a design made with zero priors had no such check), so the search did not start from the old cards and "
                     "the old design cannot be kept. Its D-error is not comparable with that of the new design: a design that may break the rules has more "
                     "to choose from and can have the lower D-error. If such tasks are acceptable in the main survey, relax the rule in the specification "
                     "(for dominated alternatives \"dominance\": false) and update again." % _join(why))
    return old, bool(ok), notes


def _search_new(new_spec: dict, old: Optional[dict], start_ok: bool, opts: dict, q: dict) -> tuple:
    """The new design: (new, searched, kept, the old cards were a start, notes)."""
    if not q["Search"]:
        return None, None, False, False, []
    from .design import design

    start = {"Start": old["design"]} if start_ok else {}
    new = design(new_spec, **{"Verbose": 2 * int(q["Verbose"] >= 2), **start, **opts})
    used = start_ok and new["search"]["method"] != "exhaustive"     # the exhaustive method lists all designs and has no starts
    if not start_ok:
        return new, None, False, used, []
    # no worse than the cards in the field: the search and the reported values use different prior draws, so a design
    # found on the first can lose on the second
    w = np.asarray(new["weights"], dtype=float).ravel()
    act = w > 0
    scale = np.asarray(new["search"]["evaluationReference"], dtype=float).ravel()
    cn = np.asarray([r["criterion"] for r in new["models"]], dtype=float)
    co = np.asarray([r["criterion"] for r in old["models"]], dtype=float)
    no_worse = bool(np.all(np.isfinite(co[act]))) and np.sum(w[act] * co[act] / scale[act]) <= np.sum(w[act] * cn[act] / scale[act])
    if not no_worse:
        return new, None, False, used, []
    # The old cards can take the place of the new design only with the blocks that the specification asks for: the
    # result is the design to field, and its blocks are the cards of one respondent.
    checkOld, checkNew = old["mxlCheck"], new["mxlCheck"]
    if (checkNew is not None and checkNew["guard"] is not None and checkNew["identified"]
            and checkOld is not None and not checkOld["identified"]):
        return new, None, False, used, [
            "The old cards have a criterion that is no higher than that of the new design under the new priors, but they do not identify "
            "the mixed logit of the check (MxlCheck = 'guard'), and the new design does: the new design is returned."]
    so, sn = (np.sort(np.bincount(np.asarray(r["blocks"], dtype=np.int64))[1:]) for r in (old, new))
    if np.array_equal(so, sn):
        return old, new, True, used, ["The search found no design that is better than the old cards under the new priors: the old design is kept "
                                      "(out.searched holds the result of the search)."]
    return new, None, False, used, [
        "The search found no design with a lower criterion than the old cards under the new priors, but the old design is "
        "not kept: it has %d block(s) of %s task(s) and the specification asks for %d block(s) of %s. The new design has the blocks asked "
        "for. To keep the old cards, divide them into these blocks (a variable Block in the old design, or 'Blocks') and update again."
        % (so.size, mat2str(so), sn.size, mat2str(sn))]


# ============================================================================= comparison
def _quantile(x: np.ndarray, p: float) -> float:
    """Quantile of a sorted vector by linear interpolation (dd_quant); x may hold Inf, and no Inf - Inf is formed."""
    if x.size == 0:
        return math.nan
    h = (x.size - 1) * p
    lo, hi = math.floor(h), math.ceil(h)
    if lo == hi or x[lo] == x[hi]:
        return float(x[lo])
    return float(x[lo] + (h - lo) * (x[hi] - x[lo]))


def _mean_rows(se: np.ndarray) -> np.ndarray:
    """Mean of every row without its NaN; NaN for a row that has nothing else."""
    return np.asarray([np.mean(r[~np.isnan(r)]) if np.any(~np.isnan(r)) else math.nan for r in se], dtype=float)


def _median(x: np.ndarray) -> float:
    """Median without NaN (Inf counts)."""
    x = np.sort(x[~np.isnan(x)])
    if x.size == 0:
        return math.nan
    k = x.size // 2
    if x.size % 2 or x[k - 1] == x[k]:
        return float(x[k])
    return float((x[k - 1] + x[k]) / 2)


def _needed(R: dict, m: int) -> tuple:
    """(respondents that model m needs, the weakest parameter) from ``sampleSize`` (needed).

    It has one entry for every model with a finite S-estimate, in the order
    of the models; the entry is found by counting and not by the name, which
    two models can share.
    """
    size = R.get("sampleSize") or []
    has = [bool(np.any(np.isfinite(np.asarray(r["Sestimate"], dtype=float)[np.asarray(r["inCriterion"], dtype=bool)]))) for r in R["models"]]
    if has[m] and len(size) == sum(has):
        s = size[sum(has[:m])]
        return s["respondents"], s["weakest"]
    return math.nan, ""


def _compare(old: Optional[dict], new: Optional[dict], draw_spec: Optional[dict], kept: bool, opts: dict, mlist: Sequence[int]) -> list:
    """Old against new: reported values, values at the estimates and values over the draws of the Bayesian prior (compare)."""
    ref = new if new is not None else old
    if ref is None:
        return []
    po = pn = None
    if draw_spec is not None:
        po = _per_draw(draw_spec, old, opts) if old is not None else None
        pn = po if kept else (_per_draw(draw_spec, new, opts) if new is not None else None)
    nan = math.nan
    out = []
    for m, r0 in enumerate(ref["models"]):
        c: dict = {"model": r0["name"], "type": r0["type"], "updated": m in mlist, "parameters": list(r0["parameters"]),
                   "priorMeans": np.asarray(r0["prior"], dtype=float).ravel(), "DerrorOld": nan, "DerrorNew": nan, "DerrorAtEstimatesOld": nan,
                   "DerrorAtEstimatesNew": nan, "seOld": None, "seNew": None, "respondentsOld": nan, "respondentsNew": nan,
                   "weakestOld": "", "weakestNew": "", "draws": None}
        d: dict = {"n": 0, "DerrorMeanOld": nan, "DerrorMeanNew": nan, "shareNewBetter": nan, "ratioMedian": nan, "ratioQ05": nan, "ratioQ95": nan,
                   "seMeanOld": None, "seMeanNew": None, "respondentsMedianOld": nan, "respondentsMedianNew": nan, "shareNewFewerRespondents": nan,
                   "nComparableRespondents": 0}
        a = None if po is None else po[m]
        b = None if pn is None else pn[m]
        for side, R, pd in (("Old", old, a), ("New", new, b)):
            if R is not None:
                r = R["models"][m]
                c["Derror" + side] = r["Derror"]
                c["DerrorAtEstimates" + side] = r["DerrorFixed"]
                c["se" + side] = np.asarray(r["se"], dtype=float).ravel()
                c["respondents" + side], c["weakest" + side] = _needed(R, m)
            if pd is not None:
                d["n"] = int(pd["D"].size)
                d["DerrorMean" + side] = float(np.mean(pd["D"]))
                d["seMean" + side] = _mean_rows(pd["se"])
                d["respondentsMedian" + side] = _median(pd["respondents"])
        if a is not None and b is not None and a["D"].size == b["D"].size:
            with np.errstate(all="ignore"):
                ratio = b["D"] / a["D"]
            ratio[np.isinf(a["D"]) & np.isinf(b["D"])] = 1              # neither design identifies the model at this draw
            d["shareNewBetter"] = float(np.mean(b["D"] < a["D"]))
            rs = np.sort(ratio[~np.isnan(ratio)])
            d["ratioMedian"], d["ratioQ05"], d["ratioQ95"] = (_quantile(rs, p) for p in (0.5, 0.05, 0.95))
            # the share is taken over the draws in which both designs have a number of respondents; how many these are is reported with it
            both = np.isfinite(a["respondents"]) & np.isfinite(b["respondents"])
            d["nComparableRespondents"] = int(np.count_nonzero(both))
            if both.any():
                d["shareNewFewerRespondents"] = float(np.mean(b["respondents"][both] < a["respondents"][both]))
        if d["n"] > 0:
            c["draws"] = d
        out.append(c)
    return out


def _per_draw(spec: dict, R: dict, opts: dict) -> list:
    """For every model with a Bayesian prior a dict, otherwise None: for every prior draw the D-error, ``D`` [R], the
    standard errors for one replication of the design, ``se`` [Pt, R], and ``respondents`` [R] for a t-ratio of 1.96
    on the parameters of the criterion with a non-zero prior mean (perDraw).

    The draws are those of the reported values (``measures``), so the mean of D is the reported Bayesian D-error.
    """
    y = np.asarray(R["blocks"], dtype=np.int64).ravel()
    nb = int(y.max())
    es = dict(spec)
    es["rows"] = R["rows"]
    if nb > 1:
        es["blocks"] = nb
    else:
        es.pop("blocks", None)
    C = compile_spec(es, True, np.bincount(y)[1:])
    o = make_options(C.spec, **opts)
    nB = [min(o.EvalBayesDraws, {"rppanel": o.PanelBayesDraws, "rp": 4 * o.PanelBayesDraws}.get(Mm.type, o.EvalBayesDraws)) for Mm in C.model]
    nSim = o.EvalPanelRespondents
    if any(n > 1 and Mm.type == "rppanel" for n, Mm in zip(nB, C.model)):
        nSim = max(min(nSim, 2000), math.ceil(nSim / o.PanelBayesDraws))
    DR, _ = draws(C, nB, o.EvalRandomDraws, o.Seed + 1, o.DrawType, nSim, o.EvalPanelDraws * (o.PanelIntegration == "importance"))
    out: list = []
    for m, Mm in enumerate(C.model):
        if Mm.stat == "fixed":
            out.append(None)
            continue
        d = DR[m]
        d.fill = True
        rsub = np.arange(min(d.R, o.PanelBayesDraws) if Mm.type == "rppanel" else d.R)
        It = designinfo(C, m, np.asarray(R["levels"]), y, d, o, rsub)[0]
        fr = np.asarray(crit(It, Mm, "d")[1], dtype=float).ravel()
        est = np.asarray(Mm.eff, dtype=bool) if Mm.exMode == "known" else np.ones(Mm.Pt, dtype=bool)
        xs = np.asarray(Mm.xs, dtype=float)[est]
        th = np.concatenate([d.B[rsub], d.Sg[rsub]], axis=1).T                  # [Pt, R]
        se = np.full((Mm.Pt, rsub.size), np.nan)
        Ie = np.asarray(It[0], dtype=float)[:, est][:, :, est]
        ok = np.isfinite(logdet(Ie, xs))
        if ok.any():
            unit = np.outer(xs, xs)             # inverted in the units of the regressors, so that attributes in very different units do no harm
            Om = np.linalg.inv(Ie[ok] / unit) / unit
            se[np.ix_(est, ok)] = np.sqrt(np.maximum(np.einsum("rjj->jr", Om), 0))
        with np.errstate(all="ignore"):
            N = (1.96 * se / np.abs(th)) ** 2
        N[th == 0] = np.nan
        N[~np.asarray(Mm.eff, dtype=bool) | (np.concatenate([Mm.b0, np.asarray(Mm.s0)[np.asarray(Mm.ridx, dtype=int)]]) == 0)] = np.nan
        k = 1 if Mm.type == "rppanel" and C.panelUnit == "design" else nb
        most = np.where(np.all(np.isnan(N), axis=0), np.nan, np.max(np.where(np.isnan(N), -np.inf, N), axis=0))
        out.append({"D": fr, "se": se, "respondents": np.ceil(most * k - 1e-9)})
    return out


# ============================================================================= the summary as text
def _row(label: str, a: float, b: float, fmt: str) -> str:
    def one(x: float) -> str:
        return "" if math.isnan(x) else ("Inf" if math.isinf(x) else sprintf(fmt, x).strip())

    change = ""
    if math.isfinite(a) and math.isfinite(b) and a != 0:
        change = "%+.1f%%" % (100 * (b / a - 1))
    return "  %-52s %12s %12s %9s" % (label, one(a), one(b), change)


def _summary_text(out: dict) -> str:
    if out["priors"] == "fixed":
        how = "fixed priors at the estimates"
    elif out["correlated"]:
        how = sprintf("Bayesian priors with the covariance matrix of the estimates (standard errors x %g)", out["seMultiplier"])
    else:
        how = sprintf("independent Bayesian priors (standard errors x %g)", out["seMultiplier"])
    L = ['Update of design "%s" after a pilot: model %s, %s' % (out["name"], _join(out["models"]), how)]
    if out["estimates"]["source"]:
        L.append("Estimates: %s" % out["estimates"]["source"])
    L.append("")
    T = out["coefficients"]
    several = len(set(T["Model"])) > 1
    L.append("  %-24s %12s %12s %10s   %s" % ("Parameter", "Prior before", "Estimate", "s.e.", "New prior"))
    for i, nm in enumerate(T["Parameter"]):
        if several:
            nm = T["Model"][i] + ": " + nm
        if math.isnan(T["Estimate"][i]):
            L.append("  %-24s %12.5g %12s %10s   %s" % (nm, T["PriorBefore"][i], "-", "-", T["NewPrior"][i]))
            continue
        se = "%.4g" % T["SE"][i] if math.isfinite(T["SE"][i]) else "-"
        line = "  %-24s %12.5g %12.5g %10s   %s" % (nm, T["PriorBefore"][i], T["Estimate"][i], se, T["NewPrior"][i])
        if T["Scale"][i] != 1:
            line += sprintf("   (from %s, scale %g)", T["EstimateName"][i], T["Scale"][i])
        elif T["EstimateName"][i] != T["Parameter"][i]:
            line += "   (from %s)" % T["EstimateName"][i]
        L.append(line)
    old, kept = out["old"], out["kept"]
    has_old, has_new = old is not None, out["new"] is not None
    for c in out["comparison"]:
        d = c["draws"]
        L.append("")
        L.append("Model %s (%s)%s" % (c["model"], c["type"], "" if c["updated"] else ", priors not updated"))
        L.append("  %-52s %12s %12s %9s" % ("", _tern(has_old, "old design", ""), _tern(has_new, _tern(kept, "kept", "new design"), ""),
                                            _tern(has_old and has_new, "change", "")))
        L.append(_row("D-error at the estimates", c["DerrorAtEstimatesOld"], c["DerrorAtEstimatesNew"], "%12.5g"))
        if d is not None:
            L.append(_row("D-error, mean over %d draws of the prior" % d["n"], d["DerrorMeanOld"], d["DerrorMeanNew"], "%12.5g"))
        L.append(_row("Respondents for t = 1.96 at the estimates", c["respondentsOld"], c["respondentsNew"], "%12.0f"))
        if c["weakestOld"] or c["weakestNew"]:
            L.append("  %-52s %12s %12s" % ("  weakest parameter", c["weakestOld"], c["weakestNew"]))
        if d is not None:
            L.append(_row("Respondents, median over the draws", d["respondentsMedianOld"], d["respondentsMedianNew"], "%12.0f"))
            if has_old and has_new and not kept and math.isfinite(d["shareNewBetter"]):
                L.append(sprintf("  The new design has the lower D-error in %.1f%% of the %d draws (ratio new / old: median %.3f, 5%% to 95%% %.3f to %.3f)",
                                 100 * d["shareNewBetter"], d["n"], d["ratioMedian"], d["ratioQ05"], d["ratioQ95"]))
                if math.isfinite(d["shareNewFewerRespondents"]):
                    share = 100 * d["shareNewFewerRespondents"]
                    if d["nComparableRespondents"] == d["n"]:
                        L.append("  and needs fewer respondents in %.1f%% of them." % share)
                    else:
                        L.append("  and needs fewer respondents in %.1f%% of the %d draws in which both designs have a number of respondents (of %d draws)."
                                 % (share, d["nComparableRespondents"], d["n"]))
        L.append("  Standard errors for one replication of the design, at the estimates:")
        for p, nm in enumerate(c["parameters"]):
            L.append(_row("  " + nm, math.nan if c["seOld"] is None else c["seOld"][p], math.nan if c["seNew"] is None else c["seNew"][p], "%12.4g"))
    if has_old:
        ck = old["checks"]
        repeated = int(np.size(ck["duplicateTasks"]))
        L.append("")
        L.append("Old design under the new priors: constraints %s; duplicate tasks %s; level frequencies %s%s" % (
            "OK" if ck["constraintsOK"] else "VIOLATED in %d task(s)" % np.shape(ck["violations"])[0], repeated or "none",
            _tern(ck["frequenciesOK"], "OK", "outside the bounds"),
            "" if not has_new else _tern(out["startUsed"], "; used as a start of the search", "; not used as a start of the search")))
    L += ["Note: " + n for n in out["notes"]]
    return "\n".join(L)
