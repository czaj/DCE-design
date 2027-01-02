"""Remarks on a specification and a design. Ports of private/dd_advice.m and dce_advise.m.

``advice(C, result)`` returns a list of dicts with

    topic  'size', 'rows', 'blocks', 'priors', 'constraints', 'parameters',
           'search' or 'efficiency'
    level  'info' (a fact worth knowing), 'suggestion' (something that could
           be done better) or 'warning' (something that is likely wrong)
    text   one or two sentences, with the numbers they rest on

Everything is computed from the specification and the design; nothing is a
general rule of thumb without a number behind it. The texts are those of the
MATLAB toolbox, word for word and in the same order.

One figure cannot be the same in both languages: the number of designs that
can be evaluated per second (topic 'size'). MATLAB measures it on the computer
it runs on, and so does Python, in the same way (``_evaluation_rate``): the
predicted time of an exhaustive search is then true for the language in use.
"""
from __future__ import annotations

import copy
import hashlib
import math
import re
import time
from typing import Any, Optional

import numpy as np
from scipy.linalg import lapack
from scipy.special import gammaln

from ._matlab import MatlabMT, is_bool, is_number, mround
from .betas import beta0
from .certain import certain
from .crit import crit
from .draws import Draws
from .errors import DceError
from .evalnoise import criterion_name
from .feasible import dups, rowok
from .info import rowinfo
from .mxlcheck import mxladvice
from .options import make_options
from .pct import pct
from .regressors import X as _X, regrange
from .wtp import looks_like_cost

_METHOD = {"swap": "exchanges within columns", "rowexchange": "row exchange",
           "both": "row exchange and exchanges within columns", "exhaustive": "all designs evaluated"}


# ============================================================================ the remarks
def advice(C, result: Optional[dict] = None) -> list:
    """The advice for a compiled specification, and for a design when ``result`` is given (dd_advice).

    Returns a list of dicts with ``topic``, ``level`` ('info', 'suggestion' or
    'warning') and ``text``, in the order of the MATLAB function. ``result`` is
    a result of ``design`` or ``evaluate`` (or a dict with the same fields).
    """
    adv: list = []

    def add(topic: str, level: str, text: str) -> None:
        adv.append({"topic": topic, "level": level, "text": text})

    S, J, K, B = C.S, C.J, C.K, C.B
    M1 = C.model[0]
    Pmax = max(Mm.Pt for Mm in C.model)
    L = np.asarray(C.L, dtype=np.int64).ravel()

    # ---- size of the problem ----------------------------------------------------------
    nTasks = float(np.prod(L.astype(float)))
    enumerable = nTasks <= 2e5
    if enumerable:
        Dall = _all_tasks(L)
        ok = rowok(C, Dall)
        feasShare = float(np.mean(ok))
        Dfeas = Dall[ok]
        nFeas: float = Dfeas.shape[0]
        if C.unique and len(C.mirrorPairs) <= 1:
            # with one pair of interchangeable alternatives a task and its mirror image count once; with several
            # pairs the count of dups is too small (see search.precheck), and every feasible task is counted
            nFeas = nFeas - int(np.count_nonzero(dups(C, Dfeas)))
    else:
        rs = MatlabMT(4711)                 # the same 4000 random tasks as in MATLAB
        Dr = np.column_stack([rs.randi(int(L[k]), 4000) - 1 for k in range(K)])
        feasShare = float(np.mean(rowok(C, Dr)))
        nFeas = feasShare * nTasks
        Dfeas = None
    # number of designs: sets of S feasible tasks (an upper bound when level
    # frequencies are restricted), with repeated tasks where they are allowed
    o = make_options(C.spec)
    again = (not C.unique) * (S - 1)
    log10designs = _log10sets(nFeas + again, S)
    # the sets that Method 'exhaustive' has to list: there both mirror images of a task count
    log10listed = math.inf
    if enumerable:
        log10listed = _log10sets(Dfeas.shape[0] + again, S)
    rate = _evaluation_rate(C)
    if M1.isBayes and M1.stat != "fixed":
        rate = rate / o.BayesDraws
    log10years = log10designs - _log10(rate) - math.log10(3600 * 24 * 365)
    if not math.isfinite(log10designs):
        add("size", "warning", "%s possible choice tasks, %s of them feasible and distinct: fewer than the %s rows of the design."
            % (_big(nTasks), _big(nFeas), _d(S)))
    elif log10listed <= _log10(o.ExhaustiveMax):
        add("size", "suggestion", "There are %s feasible choice tasks and about %s possible designs. That is few enough to evaluate "
            "every one (about %s): dce_design(spec, 'Method', 'exhaustive') returns the global optimum."
            % (_big(nFeas), _big(_pow10(log10designs)), _duration(_pow10(log10listed) / rate)))
    elif log10designs <= _log10(o.ExhaustiveMax):
        add("size", "info", "There are %s feasible choice tasks and about %s possible designs. Method 'exhaustive' counts both mirror images "
            "of a task and would have to list about %s sets of tasks, more than its limit (option ExhaustiveMax, %s), so the search improves designs "
            "step by step from several random starts."
            % (_big(nFeas), _big(_pow10(log10designs)), _big10(log10listed), _big(o.ExhaustiveMax)))
    else:
        add("size", "info", "%s possible choice tasks, %s of them feasible (%s); about 10^%s possible designs. "
            "Evaluating every design at about %s per second would take %s, so the search improves designs step by step from several random starts."
            % (_big(nTasks), _big(nFeas), pct(feasShare), _f(log10designs, 0), _big(rate), _long_duration(log10years)))

    # ---- rows -------------------------------------------------------------------------
    obs = S * (J - 1)
    if obs < 2 * Pmax:
        add("rows", "suggestion", "%s rows with %s alternatives give %s independent choice observations for %s parameters "
            "(ratio %s). With a ratio below 2 the design depends strongly on the priors; %s rows or more would give a ratio of 2."
            % (_d(S), _d(J), _d(obs), _d(Pmax), _f(obs / Pmax, 1), _d(_ceil(_div(2 * Pmax, J - 1)))))
    lcmAll = 1
    for l in np.unique(L):
        lcmAll = math.lcm(lcmAll, int(l))
    strictCols = np.array([bool(np.all(np.asarray(b) - np.asarray(a) <= 1)) for a, b in zip(C.lo, C.hi)], dtype=bool)
    unbal = np.flatnonzero((np.mod(S, L) != 0) & strictCols)
    if unbal.size:
        lowS = math.floor(S / lcmAll) * lcmAll
        highS = math.ceil(S / lcmAll) * lcmAll
        opts = [v for v in sorted({lowS, highS}) if v >= _ceil(_div(Pmax, J - 1)) and v > 0]
        nearest = " (nearest: %s)" % " or ".join(_d(v) for v in opts) if opts else ""
        add("rows", "suggestion", "%s rows cannot balance attributes with %s levels exactly (%s): their levels appear "
            "unequally often. Exact balance of all attributes needs a multiple of %s rows%s."
            % (_d(S), " and ".join(_d(v) for v in np.unique(L[unbal])), ", ".join(_stable([C.colAttr[k] for k in unbal])),
               _d(lcmAll), nearest))
    few = np.flatnonzero(S / L < 2)
    if few.size:
        add("rows", "warning", "Each level of %s appears fewer than twice in %s rows; its effects rest on single choice tasks."
            % (", ".join(_stable([C.colAttr[k] for k in few])), _d(S)))

    # ---- blocks -----------------------------------------------------------------------
    if B > 1:
        T = S / B
        if T != mround(T):
            add("blocks", "suggestion", "%s rows do not divide into %s equal blocks; respondents will answer %s or %s tasks."
                % (_d(S), _d(B), _d(math.floor(T)), _d(math.ceil(T))))
        Tf = math.floor(T)
        tooMany = np.flatnonzero(L > Tf)
        if tooMany.size:
            add("blocks", "warning", "A block has %s tasks, but %s has more levels than that (%s): no block can show all of them "
                "in one alternative. Fewer blocks (%s) would allow it."
                % (_d(Tf), ", ".join(_stable([C.colAttr[k] for k in tooMany])), ", ".join(_d(v) for v in np.unique(L[tooMany])),
                   _block_options(S, int(L.max()), B)))
        else:
            odd = np.flatnonzero(np.mod(Tf, L) != 0)
            if odd.size and T == Tf:
                good = _good_block_counts(S, L)
                if good:
                    tail = "With %s block(s) every block could be perfectly balanced." % " or ".join(_d(v) for v in good)
                else:
                    tail = "No number of blocks of this design allows perfect balance within blocks; a different number of rows would."
                add("blocks", "suggestion", "Blocks of %s tasks cannot show the levels of %s equally often (%s levels). %s"
                    % (_d(Tf), ", ".join(_stable([C.colAttr[k] for k in odd])), " and ".join(_d(v) for v in np.unique(L[odd])), tail))
        if T > 16:
            add("blocks", "suggestion", "Each respondent answers %s choice tasks; more blocks would shorten the task (%s blocks: %s tasks each)."
                % (_g(T), _d(2 * B), _g(T / 2)))
        elif T < 4:
            add("blocks", "suggestion", "Each respondent answers only %s choice tasks. Fewer blocks would give more choices per respondent, "
                "so fewer respondents for the same precision, and more information on preference heterogeneity in panel models." % _g(T))

    # ---- priors -----------------------------------------------------------------------
    for Mm in C.model:
        b = beta0(Mm)
        bdist = np.asarray(Mm.bdist)
        if np.all(b == 0) and (Mm.stat == "fixed" or not np.any(bdist > 0)):
            add("priors", "warning", "Model %s: all priors are zero. The design is then optimal only if no attribute matters "
                "(all alternatives equally likely), and dominated alternatives cannot be detected. Even rough priors with the right signs help."
                % Mm.name)
        ib = np.flatnonzero((bdist > 0) & (np.asarray(Mm.rdist) != 2))      # the sign of a lognormal coefficient does not depend on its prior
        hit = []
        for p in ib:
            pa = float(Mm.ba[p])
            pb = float(Mm.bb[p])
            if bdist[p] == 1:               # normal with mean pa and standard deviation pb
                wrong = 0.5 * math.erfc(_div(abs(pa), pb) / math.sqrt(2)) if not math.isnan(_div(abs(pa), pb)) else math.nan
            else:                           # uniform between pa and pb
                wrong = _div(max(0.0, min(-pa, pb)), pb - pa)
            if wrong > 0.10:
                hit.append("%s (%s%%)" % (Mm.parNames[p], _f(100 * wrong, 0)))
        if hit:
            add("priors", "info", "Model %s: the Bayesian priors put more than 10%% probability on the opposite sign for %s. "
                "The design then hedges between both directions for these coefficients, at some cost if the sign is in fact known."
                % (Mm.name, ", ".join(hit)))
        # ---- size and sign of the priors against the levels they multiply
        lo, hi, names = regrange(C, Mm)
        eff = np.abs(b) * (hi - lo)
        tooBig = np.flatnonzero(eff > 6)
        if tooBig.size:
            txt = ["%s (prior %s x range %s to %s = %s)" % (Mm.parNames[p], _g(b[p], 4), _g(lo[p], 4), _g(hi[p], 4), _f(eff[p], 1))
                   for p in tooBig]
            add("priors", "warning", "Model %s: the prior of %s moves utility by more than 6 between the lowest and the highest value "
                "of its regressor considered in isolation. Constraints and other terms may offset it. Check the units: is the prior per unit of the "
                "attribute as it is coded here (per 1, not per 10 or 100; per zloty, not per thousand)?" % (Mm.name, ", ".join(txt)))
        nz = eff[(b != 0) & ((hi - lo) > 0)]
        if nz.size and nz.max() < 0.05:
            add("priors", "suggestion", "Model %s: no prior moves utility by more than %s over the whole range of its attribute, so all "
                "alternatives are almost equally likely and the design is close to one for zero priors. If the coefficients are expected to be "
                "larger, check their units (per unit of the attribute as coded here)." % (Mm.name, _g(nz.max(), 2)))
        wrongSign = []
        for p in range(Mm.P):
            isLinear = next(q for q in Mm.reg if p in q.idx).coding == "linear"
            if (isLinear and bool(np.all(Mm.tNF[Mm.tPar == p] <= 1)) and looks_like_cost(names[p])
                    and b[p] > 0 and hi[p] > lo[p]):
                wrongSign.append("%s (%s)" % (Mm.parNames[p], _g(b[p], 4)))
        if wrongSign:
            add("priors", "warning", "Model %s: the prior of %s is positive, so a higher cost would make an alternative more attractive "
                "(unless an interaction offsets it). A cost coefficient is normally negative: check the pilot estimates and the coding "
                "before changing it. If it is a sign error, the dominance check and the design are wrong with it."
                % (Mm.name, ", ".join(wrongSign)))
        # ---- willingness to pay: an unweighted C-error over ratios of very different size
        W = Mm.wtp
        if Mm.crit == "c" and not W.weighted and W.num.size > 1:
            val = np.abs(b[W.num] / b[W.cost])
            imax = int(np.argmax(val))
            vmax = float(val[imax])
            val[val == 0] = math.inf
            imin = int(np.argmin(val))
            vmin = float(val[imin])
            if vmax > 10 * vmin:
                add("priors", "suggestion", "Model %s is optimised for the C-error without weights, and its ratios at the prior means differ by a "
                    "factor of %s in absolute size (%s: %s; %s: %s). The C-error is a sum of variances in squared units of the cost attribute, so "
                    "the largest ratios decide and the design can make the small ones less precise. wtp.weights = 'relative' weights every ratio "
                    "by 1 / value^2: the criterion is then the sum of the squared relative standard errors of the ratios."
                    % (Mm.name, _f(vmax / vmin, 0), Mm.parNames[W.num[imax]], _g(vmax, 4), Mm.parNames[W.num[imin]], _g(vmin, 4)))
    # ---- coefficients that no design can tell apart
    for msg in _identify(C):
        add("parameters", "warning", msg)
    if not C.constantsIn and C.constantNames:
        add("parameters", "info", "The constants (%s) are estimated but do not count in the criterion (spec.constants = false). "
            "The design then pays no attention to how precisely they are estimated; this is Ngene's default, not this toolbox's."
            % ", ".join(C.constantNames))

    # ---- constraints ------------------------------------------------------------------
    if feasShare < 0.25:
        add("constraints", "info", "The constraints exclude %s of all possible choice tasks. Exact level balance is then hard to "
            "combine with efficiency; spec.frequency with a minimum and a maximum count gives the search room." % pct(1 - feasShare))
    if nFeas < 3 * S:
        add("constraints", "warning", "Only about %s distinct feasible choice tasks exist for a design of %s rows, so the design uses a "
            "large part of them and has little to choose from." % (_big(nFeas), _d(S)))

    if result is None:
        return adv

    # ---- parameters -------------------------------------------------------------------
    levels = np.asarray(result["levels"])
    blocks = np.asarray(result["blocks"]).ravel().astype(np.int64)
    rows = result["rows"]
    for m, r in enumerate(result["models"]):
        if not r["identified"]:
            # a prior in the wrong unit makes choices certain: say so, with the size and the task
            why = certain(C.model[m], levels)[0]
            add("parameters", "warning", ("Model %s is not identified by this design at the prior means. %s" % (r["name"], why)).strip(" \t\n\v\f\r\x00"))
            continue
        bayes = r.get("bayes")
        if bayes and bayes["shareNotIdentified"] > 0:
            add("parameters", "warning", "Model %s is not identified for %s of the prior draws."
                % (r["name"], pct(bayes["shareNotIdentified"], 1)))
        pg = r.get("panelIntegration")
        if pg is not None and not _is_empty(pg):
            integration = _field(pg, "integration")
            noise = _field(pg, "noise")
            pooled = bool(_field(pg, "pooled"))
            if integration == "prior" and _field(pg, "tasks") > 4 and C.model[m].Pr > 0:
                add("parameters", "warning", "Model %s: the panel information was simulated with the same draws for all choice "
                    "sequences (PanelIntegration = 'prior'). With %s tasks per respondent this overstates the information, so the D-error and "
                    "the sample sizes are too low unless the number of draws is very large. The default, 'importance', does not have this problem."
                    % (r["name"], _d(_field(pg, "tasks"))))
            elif integration == "importance" and (pooled or noise > 0.05):
                add("parameters", "suggestion", "Model %s: the simulated panel information is noisy for this design "
                    "(simulation noise %s%% of the information%s). More EvalPanelDraws would make the reported D-error more exact."
                    % (r["name"], _f(100 * (noise if noise > 0 else 0.0), 0),
                       "; the noise-corrected estimate was not positive definite" if pooled else ""))
        # ---- a mean of the S-error or of the C-error over the prior draws as the criterion, when it rests on the draws
        # nearest zero (asked for with stat = 'mean': the default statistic of these two criteria is the median)
        if r.get("criterionName") in ("c", "s") and r["stat"] == "mean" and bayes:
            letter = r["criterionName"].upper()
            bs = bayes[letter + "error"]
            if bs and bs["topShare"] > 0.2:
                add("priors", "warning", "Model %s has the mean %s-error over the prior draws as its criterion, but %s%% of that mean comes from "
                    "the largest 1%% of the draws, those with a coefficient near zero (mean %s, median %s, at the prior means %s). A design for "
                    "this mean is tuned to those few draws and can be worse for typical values, and the mean itself changes with the draws. Set "
                    "stat = 'median' for this model (the default), or use priors that stay away from zero, and search again."
                    % (r["name"], letter, _f(100 * bs["topShare"], 0), _g(bs["mean"], 4), _g(bs["median"], 4), _g(r[letter + "errorFixed"], 4)))
        sest = np.array(r["Sestimate"], dtype=float).ravel()
        sest[~np.asarray(r["inCriterion"], dtype=bool).ravel()] = np.nan
        fin = np.isfinite(sest)
        if fin.any():
            iw = int(np.nanargmax(sest))
            worst = float(sest[iw])
            med = float(np.median(sest[fin]))
            nb = int(blocks.max())
            each = " answering %s tasks each" % _g(rows / nb) if nb > 1 else ""
            if nb > 1 and r["type"] == "rppanel" and C.panelUnit == "design":
                nb = 1                      # one replication is one respondent, and the information does not add up over blocks
                each = " answering all %s rows" % _d(rows)
            if worst > 5 * med and worst > 30:
                others = fin & (np.arange(sest.size) != iw)
                med = float(np.median(sest[others])) if others.any() else math.nan
                add("parameters", "info", "Model %s: %s is the weakest parameter. A t-ratio of 1.96 needs about %s replications of the "
                    "design (%s respondents%s), against a median of %s for the other parameters. A wider range of its attribute, or a "
                    "larger prior if it was set cautiously, would change this."
                    % (r["name"], r["parameters"][iw], _f(worst, 0), _f(worst * nb, 0), each, _f(med, 0)))
            else:
                add("parameters", "info", "Model %s: a t-ratio of 1.96 for every parameter with a non-zero prior needs about %s replications "
                    "of the design, i.e. %s respondents%s (weakest: %s). This holds only if the priors are right."
                    % (r["name"], _f(worst, 0), _f(worst * nb, 0), each, r["parameters"][iw]))
        if pg is not None and not _is_empty(pg):
            _noise_advice(add, C, r, pg)
    # ---- would the design also serve a mixed logit? (silent when all is well)
    remark = mxladvice(result)
    if remark is not None:
        add("parameters", *remark)
    # ---- designed alternatives that are no better than a fixed one (status quo) on any attribute
    hasCol = np.any(np.asarray(C.colIndex) >= 0, axis=1)
    designed = [C.attrNames[a] for a in np.flatnonzero(np.any(np.asarray(C.colIndex) >= 0, axis=0))]    # attributes that vary in some alternative
    # with a level of each of them: a status quo, not an opt-out
    fixedAlt = [j for j in np.flatnonzero(~hasCol)
                if C.altNames[j] in C.fixed and all(a in C.fixed[C.altNames[j]] for a in designed)]
    dominance = C.spec.get("dominance")
    if isinstance(dominance, (list, tuple)) and len(dominance) == 1 and not isinstance(dominance[0], str):
        dominance = dominance[0]            # JSON: [false] is false
    isList = isinstance(dominance, (list, tuple)) and len(dominance) > 0
    # as the compiler reads it: false, 0 and the text 'off' (any case) switch the check off
    isFalse = ((is_bool(dominance) or is_number(dominance)) and dominance == 0) or (isinstance(dominance, str) and dominance.lower() == "off")
    if fixedAlt and hasCol.any() and not isList and not isFalse:
        try:
            from .compile import compile_spec

            s2 = dict(C.spec)
            s2["rows"] = levels.shape[0]
            s2["balance"] = "none"
            s2.pop("frequency", None)
            names = [C.altNames[j] for j in sorted(list(np.flatnonzero(hasCol)) + fixedAlt)]
            s2["dominance"] = names
            if blocks.max() > 1:
                s2["blocks"] = int(blocks.max())
            else:
                s2.pop("blocks", None)
            C2 = compile_spec(s2, True, np.bincount(blocks)[1:])
            Cx = copy.copy(C)               # only the comparisons with the fixed alternative
            Cx.rejectFun = []
            Cx.requireFun = []
            Cx.maxProb = None
            Cx.dom = [q for q in C2.dom if q.a in fixedAlt or q.b in fixedAlt]
            okx, whyx = rowok(Cx, levels, True)
            nDom = int(np.count_nonzero(~okx & np.isin(whyx, [3, 4])))
            if nDom > 0:
                add("constraints", "suggestion", "In %s of the %s tasks a designed alternative and %s are identical or one of them is at "
                    "least as good as the other on every attribute by the signs of the priors (as a rule a programme that only costs more). "
                    "Whether such tasks belong in the survey is for the researcher to decide: excluding them costs efficiency. "
                    "spec.dominance = {%s} excludes them (it compares all pairs on the list in both directions; for one direction only "
                    "use reject). The constant of %s is not part of the comparison."
                    % (_d(nDom), _d(levels.shape[0]), " or ".join(C.altNames[j] for j in fixedAlt),
                       ", ".join("'%s'" % a for a in names), ", ".join(C.altNames[j] for j in fixedAlt)))
        except Exception:                   # as in MATLAB: a specification that does not compile with the list gets no remark
            pass
    P = np.asarray(result["probabilities"], dtype=float)
    dom = float(np.mean(np.asarray(result["maxProbability"], dtype=float) > 0.9))
    if dom > 0.1:
        add("priors", "suggestion", "In %s%% of the tasks one alternative is chosen with probability above 0.9 at the prior means. "
            "Such tasks tell little; spec.maxProb = 0.9 excludes them." % _f(100 * dom, 0))
    meanShare = np.asarray(result["meanShare"], dtype=float).ravel()
    jmax = int(np.nanargmax(meanShare)) if np.any(~np.isnan(meanShare)) else 0
    shareMax = float(meanShare[jmax])
    if shareMax > 0.7 and P.shape[1] > 2:
        add("priors", "warning", "%s is predicted to be chosen in %s%% of all tasks. If that is not expected in the survey, "
            "check its constant's prior; if it is, most choices will carry little information on trade-offs."
            % (result["alternatives"][jmax], _f(100 * shareMax, 0)))

    # ---- efficiency bound -------------------------------------------------------------
    first = result["models"][0]
    if (enumerable and Dfeas.shape[0] > 0 and Dfeas.shape[0] <= 5000 and M1.type == "mnl" and bool(np.all(M1.eff))
            and M1.crit == "d" and first["identified"]):
        bound = _d_bound(M1, Dfeas, S)
        eff1 = _div(bound, first["DerrorFixed"])
        if math.isfinite(eff1) and eff1 > 0 and eff1 <= 1 + 1e-6:
            add("efficiency", "info", "Model %s at the prior means: no design of %s feasible tasks can have a D-error below %s, even without "
                "level balance or whole numbers of tasks. This design has %s, i.e. at least %s%% of the highest possible D-efficiency."
                % (M1.name, _d(S), _g(bound, 5), _g(first["DerrorFixed"], 5), _f(100 * min(eff1, 1), 1)))

    # ---- search -----------------------------------------------------------------------
    s = result.get("search")
    if s is not None and not _is_empty(s) and _has_field(s, "startObjectives"):
        # the starts that were developed further say how reliable the result is; the others stopped at their first local optimum
        ends = np.asarray(_field(s, "startObjectives"), dtype=float).ravel()
        what = "starts"
        if _has_field(s, "startKicks"):
            kicks = np.asarray(_field(s, "startKicks"), dtype=float).ravel()
            if np.count_nonzero(kicks) >= 2:
                ends = ends[kicks > 0]
                what = "best starts, which were developed further,"
        best = _nanmin(ends)
        near = int(np.count_nonzero(ends <= best * 1.01))
        nEnds = ends.size
        if _has_field(s, "method"):
            method = _field(s, "method")
            add("search", "info", "Search method: %s (%s)." % (_METHOD.get(method, method), _field(s, "methodReason")))
        if _field(s, "starts") >= 3 and near < 2:
            add("search", "suggestion", "Of the %s %s only one came within 1%% of the best objective "
                "(range %s to %s). More rounds ('Kicks') or starts ('Restarts') may still find a better design."
                % (_d(nEnds), what, _g(best, 4), _g(_nanmax(ends), 4)))
        elif _field(s, "starts") >= 3:
            add("search", "info", "%s of the %s %s ended within 1%% of the best objective "
                "(range %s to %s), so a longer search is unlikely to change the result much."
                % (_d(near), _d(nEnds), what, _g(best, 4), _g(_nanmax(ends), 4)))
        if _field(s, "timedOut"):
            add("search", "warning", "The time limit stopped the search; the design is the best found until then.")
    blocking = result.get("blocking")
    if blocking is not None and not _is_empty(blocking) and _has_field(blocking, "absentAvoidable"):
        if _field(blocking, "absentAvoidable") > 0:
            add("blocks", "warning", "%s attribute level(s) never appear in some block although the block is large enough and the level "
                "occurs often enough." % _d(_field(blocking, "absentAvoidable")))
    return adv


def advise(x: Any, **options: Any) -> list:
    """Remarks on a specification or on a finished design (dce_advise).

    ``advise(spec)`` says what the toolbox can say about a specification
    before any search: how many choice tasks and designs are possible and how
    long evaluating all of them would take (and whether that is an option),
    whether the number of rows and blocks allows level balance in the design
    and inside every block and which numbers would, how many independent
    observations there are per parameter, priors that are all zero or that
    leave the sign open, and how much the constraints exclude. There are no
    remarks on specifications for full factorial and orthogonal designs, whose
    number of rows follows from the construction.

    ``advise(result)``, with a result of ``design`` or ``evaluate``, adds what
    depends on the design: the weakest parameter and the sample size it asks
    for, tasks with a near-certain choice, an alternative that takes most
    choices, a lower bound on the D-error of any design for this problem and
    how close this design is to it, which search method was used and why, and
    whether the random starts agree.

    Returns the remarks as a list of dicts with ``topic``, ``level`` ('info',
    'suggestion' or 'warning') and ``text``, and prints them, one per line,
    unless ``Verbose=False``. (MATLAB returns a table and prints only when no
    output is asked for; a Python function cannot tell.)

    Every remark rests on a number computed for this problem. The same remarks
    are part of the output of ``check``, ``design`` and ``evaluate``.
    """
    verbose: Any = True
    for k, v in options.items():
        if str(k).lower() != "verbose":
            raise DceError("options:unknown", "Unknown option '%s'. Options: %s.", k, "Verbose")
        if isinstance(v, (list, tuple)) and len(v) == 1:
            v = v[0]
        if not (is_bool(v) or is_number(v)):
            raise DceError("options:value", "Option Verbose must be true or false.")
        verbose = v
    if isinstance(x, dict) and "design" in x and "advice" in x:
        a = x["advice"]
    else:
        from .check import check           # knows the design types that set their own number of rows (no advice on those)

        a = check(x)["advice"]
    a = [dict(q) for q in (a or [])]
    if verbose:
        if not a:
            print("No remarks.")
        for q in a:
            print("%-12s %-11s %s" % (q["topic"], q["level"], q["text"]))
    return a


# ============================================================================ quantities
def _identify(C) -> list:
    """The messages of the identification check (dd_identify), for the advice."""
    from .identify import identify

    return list(identify(C)[0])


def _all_tasks(L: np.ndarray) -> np.ndarray:
    """All tasks in the order of MATLAB's ndgrid: the first column varies fastest; level indices [n, K]."""
    L = [int(v) for v in L]
    if not L:
        return np.zeros((1, 0), dtype=np.int64)
    grids = np.meshgrid(*[np.arange(n) for n in L], indexing="ij")
    return np.column_stack([g.ravel(order="F") for g in grids])


def _log10sets(n: float, S: int) -> float:
    """log10 of the number of sets of S out of n, factor by factor: a difference of
    gammaln values has no correct digit left when n is above about 1e15."""
    if n >= S:
        return float(np.sum(np.log10(n - np.arange(S)))) - float(gammaln(S + 1)) / math.log(10)
    return -math.inf


def _evaluation_rate(C) -> float:
    """Designs evaluated per second for model 1 at its prior means (order of magnitude).

    Measured on this computer, as MATLAB measures its own: the D-criterion of
    2000 information matrices is evaluated once without timing, then timed
    five times (each timing repeats the call until a millisecond has passed,
    at most 100 times), and the fastest time per call counts; the rate is
    rounded to a power of ten. The first call also pays for what is loaded,
    and on a busy computer single timings are several times too long, which
    moved the figure by powers of ten. The figure is Python's, not MATLAB's,
    and it can still differ between runs when the speed is near the middle
    between two powers of ten.
    """
    Mm = C.model[0]
    if Mm.type != "mnl":
        return 2e4
    n = 2000
    rs = MatlabMT(1)
    Dr = np.column_stack([rs.randi(int(C.L[k]), n) - 1 for k in range(C.K)])
    d = Draws(R=1, B=np.asarray(Mm.b0, dtype=float).reshape(1, -1), Sg=np.zeros((1, 0)))
    I = rowinfo(Mm, _X(Mm, Dr), d)                                              # [n, 1, P, P]
    A = I[:min(n, 4 * Mm.P)].sum(axis=0, keepdims=True) + I
    crit(A, Mm, "d")
    el = math.inf
    for _ in range(5):
        reps = 0
        t = time.perf_counter()
        while True:
            crit(A, Mm, "d")
            reps += 1
            e = time.perf_counter() - t
            if e >= 1e-3 or reps >= 100:
                break
        el = min(el, e / reps)
    return float(10.0 ** mround(math.log10(max(n / max(el, 1e-6), 1))))


def _block_options(S: int, Lmax: int, B: int) -> str:
    opts = [b for b in range(1, B) if S % b == 0 and S / b >= Lmax]
    if not opts:
        return "none with this number of rows"
    return " or ".join(_d(b) for b in opts[-3:])


def _good_block_counts(S: int, L: np.ndarray) -> list:
    return [b for b in range(2, S + 1) if S % b == 0 and bool(np.all(np.mod(S / b, L) == 0))]


def _d_bound(Mm, Dfeas: np.ndarray, S: int) -> float:
    """Lower bound on the D-error of any design of S tasks drawn from Dfeas: the
    D-optimal approximate design (weights on the candidate tasks, found by the
    multiplicative algorithm), with the standard correction for not having
    converged: log det M* <= log det M + max_i tr(M^-1 I_i) - P."""
    P = Mm.P
    d0 = Draws(R=1, B=np.asarray(Mm.b0, dtype=float).reshape(1, -1), Sg=np.zeros((1, 0)))
    I = rowinfo(Mm, _X(Mm, Dfeas), d0)[:, 0]                                    # [n, P, P]
    I2 = np.ascontiguousarray(I.reshape(I.shape[0], P * P))
    # The bound of a problem does not depend on the design: check, design and evaluate of one
    # specification, or several designs that are compared, need the 2000 iterations once.
    key = (I2.shape, hashlib.sha1(I2).digest())
    if key not in _LOGDET:
        if len(_LOGDET) >= 64:
            _LOGDET.clear()
        _LOGDET[key] = _approximate_logdet(I2, P)
    return math.exp(-_LOGDET[key] / P) / S


_LOGDET: dict = {}      # task informations (their digest) -> upper bound on log det of the information per task


def _approximate_logdet(I2: np.ndarray, P: int) -> float:
    """log det of the information of the D-optimal approximate design on the tasks with the
    informations I2 [n, P*P], plus the correction for not having converged; NaN when the
    information of all tasks together is singular."""
    n = I2.shape[0]
    w = np.full(n, 1.0 / n)
    # tr(inv(M) I_i) from the lower triangle of inv(M) alone (both matrices are symmetric): the
    # loop runs up to 2000 times on small matrices, so it calls LAPACK directly
    low = np.tril(np.ones((P, P))) + np.tril(np.ones((P, P)), -1)
    I2low = np.ascontiguousarray(I2 * low.ravel())
    R = None
    dmax = math.nan
    for _ in range(2000):
        M = (w @ I2).reshape(P, P)
        R, flag = lapack.dpotrf((M + M.T) * 0.5, lower=1)                       # NaN counts as not positive definite
        if flag != 0:
            return math.nan
        Minv, _ = lapack.dpotri(R, lower=1)
        d = I2low @ Minv.ravel()
        dmax = float(d.max())
        if dmax <= P * (1 + 1e-5):
            break
        w = w * d / P
        w = w / w.sum()
        # the weights of most tasks fall towards zero; below 1e-200 they cannot change a sum any more, and
        # numbers near the smallest double are slow to compute with (the result is the same to the last bit)
        w[w < 1e-200] = 0.0
    return 2 * float(np.sum(np.log(np.diag(R)))) + (dmax - P)


# ============================================================================ fields of a result
def _noise_advice(add, C, r: dict, pg: Any) -> None:
    """Warnings on the noise of a simulated panel criterion, measured by repeating the evaluation (``evalnoise``)."""
    rep = _field(pg, "repetitions") if _has_field(pg, "repetitions") else None
    if _is_empty(rep):
        return
    name = criterion_name(C, r).upper()
    values = np.asarray(rep["criterion"], dtype=float).ravel()
    bad = int(np.count_nonzero(~np.isfinite(values)))
    if bad > 0:
        add("parameters", "warning", "Model %s: %s of the %s evaluations of the simulated panel %s-error with independent draws "
            "are not finite (with those draws the design does not identify the model), so the noise of the reported value cannot be given as a "
            "number: it is larger than the spread of the other evaluations. The reported value is one draw from a distribution that includes "
            "such failures. Use more draws (EvalPanelRespondents where choice sequences are simulated, EvalPanelDraws where all of them are "
            "listed) before the value is compared with another, and check that the design identifies the model (rows, blocks, parameters)."
            % (r["name"], _d(bad), _d(values.size), name))
    if _has_field(pg, "seMethod") and _field(pg, "seMethod") == "repetitions" and _field(pg, "se") > 0.01:
        ci = np.asarray(_field(pg, "seInterval"), dtype=float).ravel()
        at_means = ""
        more = "EvalPanelRespondents where choice sequences are simulated, EvalPanelDraws where all of them are listed"
        if not _is_empty(r.get("bayes")):
            at_means = " At the prior means the figure is %s%%." % _f(100 * _field(pg, "seFixed"), 1)
            more = "PanelBayesDraws for the prior draws, " + more
        add("parameters", "warning", "Model %s: the reported panel %s-error is simulated, and one evaluation of it has a relative standard "
            "deviation of %s%% (the spread of %s evaluations of this design with independent draws; 95%% interval %s%% to %s%%).%s A difference "
            "of that order between two seeds, or between two designs, says nothing by itself. Evaluate designs that are to be compared with the "
            "same Seed and the same numbers of draws: designs that differ in a few levels then share nearly all of this noise. Designs with "
            "little in common share much less of it; to rank those, use more draws (%s; panelIntegration.drawsPerSetByBlock shows what was "
            "used) or the mean over several seeds. More repetitions (EvalNoiseReps in dce_evaluate) narrow the interval of the figure itself."
            % (r["name"], name, _f(100 * _field(pg, "se"), 1), _d(rep["df"] + 1), _f(100 * ci[0], 1), _f(100 * ci[1], 1), at_means, more))


def _is_empty(v: Any) -> bool:
    return v is None or (isinstance(v, (list, tuple, str, dict)) and len(v) == 0)


def _has_field(obj: Any, name: str) -> bool:
    """MATLAB ``isfield``: a key of a dict, or an attribute of an object (``info.PanelDiag``)."""
    return name in obj if isinstance(obj, dict) else hasattr(obj, name)


def _field(obj: Any, name: str) -> Any:
    v = obj[name] if isinstance(obj, dict) else getattr(obj, name)
    if isinstance(v, np.ndarray) and v.size == 1:
        v = v.ravel()[0]
    return v


def _stable(names: list) -> list:
    """``unique(names, 'stable')``."""
    out: list = []
    for n in names:
        if n not in out:
            out.append(n)
    return out


def _nanmin(x: np.ndarray) -> float:
    """MATLAB ``min``: NaN only when there is nothing else."""
    x = x[~np.isnan(x)]
    return float(x.min()) if x.size else math.nan


def _nanmax(x: np.ndarray) -> float:
    x = x[~np.isnan(x)]
    return float(x.max()) if x.size else math.nan


# ============================================================================ numbers as MATLAB computes and writes them
def _div(a: float, b: float) -> float:
    """a / b with MATLAB's results for a zero divisor."""
    if b == 0:
        return math.nan if a == 0 or math.isnan(a) else math.copysign(math.inf, a)
    return a / b


def _ceil(x: float) -> float:
    return math.ceil(x) if math.isfinite(x) else x


def _log10(x: float) -> float:
    if x > 0:
        return math.log10(x) if math.isfinite(x) else math.inf
    return -math.inf if x == 0 else math.nan


def _pow10(x: float) -> float:
    """10^x, Inf instead of an overflow."""
    try:
        return 10.0 ** x
    except OverflowError:
        return math.inf


def _special(x: float) -> Optional[str]:
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    return None


def _f(x: float, digits: int) -> str:
    """``sprintf('%.<digits>f', x)``."""
    x = float(x)
    return _special(x) or "%.*f" % (digits, x)


def _g(x: float, digits: int = 6) -> str:
    """``sprintf('%.<digits>g', x)`` (``%g`` with six digits)."""
    x = float(x)
    return _special(x) or "%.*g" % (digits, x)


def _d(x: Any) -> str:
    """``sprintf('%d', x)``: a value that is not whole is written in ``%e`` form, as MATLAB does."""
    x = float(x)
    if _special(x):
        return _special(x)
    return "%d" % x if x == math.floor(x) and abs(x) < 2.0 ** 63 else "%e" % x


def _big(x: float) -> str:
    if x < 1e4:
        return _f(x, 0)
    if x < 1e6:
        return "%s thousand" % _f(x / 1e3, 0)
    if x < 1e9:
        return "%s million" % _f(x / 1e6, 1)
    if x < 1e12:
        return "%s billion" % _f(x / 1e9, 1)
    return "10^%s" % _f(_log10(x), 0)


def _big10(l: float) -> str:
    """The number 10^l (which can overflow) in words."""
    if l < 12:
        return _big(_pow10(l))
    return "10^%s" % _f(l, 0)


def _duration(sec: float) -> str:
    if sec < 90:
        return "%s s" % _f(max(sec, 1), 0)
    if sec < 5400:
        return "%s min" % _f(sec / 60, 0)
    return "%s h" % _f(sec / 3600, 1)


def _long_duration(l: float) -> str:
    """l is log10 of the number of years: 10^l itself can overflow."""
    years = _pow10(l)
    if years < 1 / (365 * 24):
        return "about " + _duration(years * 365 * 24 * 3600)
    if years < 1 / 365:
        return "about %s hours" % _f(years * 365 * 24, 0)
    if years < 1:
        return "about %s days" % _f(years * 365, 0)
    if years < 1000:
        return "about %s years" % _f(years, 0)
    return "about 10^%s years" % _f(l, 0)
