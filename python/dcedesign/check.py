"""Validate a specification and show how it is read. Port of dce_check.m."""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from ._matlab import MatlabMT, is_bool, is_number, mat2str
from .betas import beta0
from .compile import compile_spec, is_empty
from .errors import DceError
from .feasible import rowok
from .options import make_options
from .pct import pct
from .regressors import regrange
from .spec import read_spec, spec_hash

_DIST = ["fixed", "normal", "lognormal", "uniform", "triangular"]
_TYPES = ("full", "orthogonal", "orthogonal-simultaneous", "orthogonal-sequential")


def _g(x: float) -> str:
    return "%g" % x


def check(spec: Any, Verbose: Any = False) -> dict:
    """Validate a specification and show how the toolbox reads it (dce_check).

    Checks a specification (dict, .json file or Ngene .ngs / .ngd file)
    without searching and returns a dict with:

    - ``columns``: the design columns with their levels and allowed level
      counts (a table as a dict of columns: Column, Levels, MinCount, MaxCount),
    - ``models``: every coefficient of every model with the level it belongs
      to (dummy and effects coding), its base level, its prior and, for random
      coefficients, its distribution (table ``coefficients``), and ``reading``:
      one sentence per coefficient that says what it multiplies, against which
      base level, its prior and what the prior does over the range of the
      attribute; ``criterion``, the criterion of the model ('d', 'a', 'c' or
      's'); ``costCoefficient`` and ``wtp``, the willingness to pay that the
      priors imply, one sentence per ratio (empty when no cost coefficient is
      declared in ``wtp`` or found by its name); with a correlated prior
      (``priorCovariance``) also ``priorCorrelation``, its names and
      correlation matrix,
    - ``reject``, ``require``, ``dominancePairs``, and ``feasibleShare``, the
      share of random choice tasks that the constraints allow,
    - ``notes`` about what was assumed, and ``advice`` (see ``advise``).

    Any problem raises ``DceError`` (identifier ``dce:spec:*``) that names the
    field; a sequential orthogonal design (``spec['type']``) that cannot be
    built because the alternatives differ in their numbers of levels raises
    ``dce:orthogonal:type``. With ``Verbose=True`` the same is printed. Run it before
    ``design``: it takes a moment and shows whether priors are attached to the
    intended levels.
    """
    if not (is_bool(Verbose) or is_number(Verbose)):
        raise DceError("options:value", "Option Verbose must be true or false.")
    spec = read_spec(spec)
    # full factorial and orthogonal designs set their own number of rows
    own_rows = "type" in spec and not is_empty(spec["type"]) and str(spec["type"]).lower() != "efficient"
    rows_given = False
    if own_rows:
        if str(spec["type"]).lower() not in _TYPES:
            raise DceError("spec:type", "Unknown design type. Use efficient, full, orthogonal or orthogonal-sequential.")
        spec_c = dict(spec)
        rows_given = "rows" in spec and not is_empty(spec["rows"])
        r = spec.get("rows")
        r = r[0] if isinstance(r, list) and len(r) == 1 else r
        valid_rows = rows_given and is_number(r) and r >= 2 and r == round(r)
        if not rows_given or (valid_rows and str(spec["type"]).lower() != "full"):
            spec_c["rows"] = 1e6            # spec.rows is only a lower bound for orthogonal designs
        spec_c["balance"] = "none"
        for f in ("frequency", "blocks"):
            spec_c.pop(f, None)
        C = compile_spec(spec_c)
        if str(spec["type"]).lower() == "orthogonal-sequential":
            from .orthogonal import orthcols

            orthcols(C, "sequential")       # the same numbers of levels in every alternative, or dce:orthogonal:type as from orthogonal
        if rows_given:
            spec_c["rows"] = spec["rows"]
            C.S = int(r) if is_number(r) else r
            C.hash = spec_hash(spec_c)
        C.notes.append("Design type '%s': the number of rows and the level frequencies are set by the construction "
                       "(see dce_full, dce_orthogonal); the counts below are not binding." % spec["type"])
    else:
        C = compile_spec(spec)
    make_options(C.spec)

    info: dict = {}
    info["name"] = C.name
    info["rows"] = C.S
    info["blocks"] = C.B
    info["alternatives"] = list(C.altNames)
    info["columns"] = {
        "Column": list(C.colName),
        "Levels": [mat2str(v) for v in C.levels],
        "MinCount": [mat2str(v) for v in C.lo],
        "MaxCount": [mat2str(np.minimum(v, C.S)) for v in C.hi]}
    info["fixed"] = ["%s.%s = %s" % (fa, fb, _g(v)) for fa, sub in C.fixed.items() for fb, v in sub.items()]
    info["models"] = []
    for m, Mm in enumerate(C.model):
        n = Mm.P
        coding = ["linear"] * n
        attr = [""] * n
        level = [math.nan] * n
        base = [math.nan] * n
        for r in Mm.reg:
            for e, i in enumerate(r.idx):
                coding[i] = r.coding
                if r.coding != "linear":
                    attr[i] = r.attr
                    level[i] = float(r.nb[e])
                    base[i] = float(C.base[r.attr])
        prior = []
        random = []
        for p in range(n):
            if Mm.bdist[p] == 0:
                prior.append(_g(Mm.b0[p]))
            elif Mm.bdist[p] == 1:
                prior.append("N(%s, %s)" % (_g(Mm.ba[p]), _g(Mm.bb[p])))
            else:
                prior.append("U(%s, %s)" % (_g(Mm.ba[p]), _g(Mm.bb[p])))
            if Mm.rdist[p] == 0:
                random.append("")
            else:
                sg = "-" if Mm.rsign[p] < 0 else ""
                if Mm.sdist[p] == 0:
                    sp = _g(Mm.s0[p])
                elif Mm.sdist[p] == 1:
                    sp = "N(%s, %s)" % (_g(Mm.sa[p]), _g(Mm.sb[p]))
                else:
                    sp = "U(%s, %s)" % (_g(Mm.sa[p]), _g(Mm.sb[p]))
                random.append("%s%s(%s)" % (sg, _DIST[Mm.rdist[p]], sp))
        info["models"].append({
            "name": Mm.name, "type": Mm.type, "stat": Mm.stat, "weight": float(C.w[m]),
            "coefficients": {"Coefficient": list(Mm.parNames), "Coding": coding, "Attribute": attr, "Level": level,
                             "BaseLevel": base, "Prior": prior, "Random": random, "InCriterion": [bool(v) for v in Mm.eff[:n]]},
            "reading": _read_coefficients(C, Mm, prior, random),
            "criterion": Mm.crit, "costCoefficient": Mm.wtp.costName, "wtp": _read_wtp(Mm)})
        if Mm.pcov is not None:
            # correlated normal prior: the table shows its standard deviations, this field its correlations
            info["models"][m]["priorCorrelation"] = {"names": list(Mm.pcov.names), "matrix": Mm.pcov.V / np.outer(Mm.pcov.sd, Mm.pcov.sd)}
    info["reject"] = list(C.rejectExpr)
    info["require"] = list(C.requireExpr)
    info["dominancePairs"] = ["%s-%s" % (C.altNames[d.a], C.altNames[d.b]) for d in C.dom]
    rs = MatlabMT(4711)                     # the same 4000 random tasks as in MATLAB
    Dr = np.column_stack([rs.randi(int(C.L[k]), 4000) - 1 for k in range(C.K)])
    info["feasibleShare"] = float(np.mean(rowok(C, Dr)))
    info["notes"] = list(C.notes)
    info["advice"] = []
    if not own_rows:
        from .advice import advice

        info["advice"] = advice(C)
    info["specHash"] = C.hash
    if own_rows:
        info["specHash"] = spec_hash(spec)
        if not rows_given:
            info["rows"] = math.nan
        info["blocks"] = 1
        if "blocks" in spec and not is_empty(spec["blocks"]):
            v = spec["blocks"]
            v = v[0] if isinstance(v, list) and len(v) == 1 else v
            if not (is_number(v) and math.isfinite(v) and v >= 1 and v == math.floor(v)):
                raise DceError("spec:blocks", "The block count must be a positive integer.")
            info["blocks"] = int(v)
        info["notes"].append("Rows and blocks are requests. Missing row counts and final sizes are determined at construction.")
    if Verbose:
        print(_text(C, info, own_rows))
    return info


def _read_wtp(Mm) -> list:
    """One sentence per ratio of the willingness to pay, at the middle of the priors."""
    W = Mm.wtp
    if W.cost < 0:
        return []
    b = beta0(Mm)
    txt = []
    for p, w in zip(W.num, W.w):
        s = ("%s: -(%.5g) / (%.5g) = %.5g in units of the cost attribute, per unit of its regressor."
             % (Mm.parNames[p], b[p], b[W.cost], -b[p] / b[W.cost]))
        if W.weighted:
            s = "%s Weight in the C-error: %.5g%s." % (s, w, " (1 / value^2)" if W.relative else "")
        txt.append(s)
    return txt


_CRITERIA = {"d": "D-error", "a": "A-error", "c": "C-error (variances of the willingness to pay)", "s": "S-error (sample size)"}


def _read_coefficients(C, Mm, prior: list, random: list) -> list:
    """One sentence per coefficient: what it multiplies, against which base level, its prior and what the
    prior does over the range of the attribute."""
    lo, hi, _ = regrange(C, Mm)
    b = beta0(Mm)
    txt = []
    for p in range(Mm.P):
        r = next(q for q in Mm.reg if p in q.idx)
        tt = np.flatnonzero(Mm.tPar == p)
        alts = []
        for t in tt:
            if C.altNames[Mm.tAlt[t]] not in alts:
                alts.append(C.altNames[Mm.tAlt[t]])
        cols = np.unique(Mm.tCol[tt][Mm.tCol[tt] >= 0])
        attrs = []
        for k in cols:
            if C.colAttr[k] not in attrs:
                attrs.append(C.colAttr[k])
        nm = Mm.parNames[p]
        if r.coding == "dummy":
            lvl = r.nb[p - r.idx[0]]
            s = "%s: %s = %s compared with %s = %s (the base level)" % (nm, r.attr, _g(lvl), r.attr, _g(C.base[r.attr]))
            extra = [a for a in attrs if a != r.attr]
            if extra:
                s = "%s, multiplied by %s" % (s, " x ".join(extra))
        elif r.coding == "effects":
            lvl = r.nb[p - r.idx[0]]
            s = ("%s: %s = %s compared with the average over the levels of %s (effects coding; the base level %s has minus the sum of the "
                 "other coefficients)" % (nm, r.attr, _g(lvl), r.attr, _g(C.base[r.attr])))
        elif not attrs and r.name in Mm.constantNames:
            s = "%s: constant of %s (relative to the other alternatives)" % (nm, ", ".join(alts))
        elif not attrs:
            s = "%s: enters only through fixed levels of %s" % (nm, ", ".join(alts))
        else:
            s = "%s: utility per unit of %s (values %s to %s)" % (nm, " x ".join(attrs), _g(lo[p]), _g(hi[p]))
        if Mm.rdist[p] == 2:
            s = "%s; lognormal: the coefficient is %sexp(m + s*z), prior m = %s gives a median coefficient of %.4g" % (
                s, "-" if Mm.rsign[p] < 0 else "", prior[p], b[p])
        else:
            s = "%s; prior %s" % (s, prior[p])
        if Mm.pcov is not None and len(Mm.pcov.par) > 1 and np.any((Mm.pcov.par == p) & ~Mm.pcov.spread):
            s = s + ", correlated with the priors of other parameters (priorCovariance)"
        if hi[p] > lo[p] and b[p] != 0 and r.coding == "linear" and attrs:
            s = "%s; from the lowest to the highest value utility changes by %+.3g" % (s, b[p] * (hi[p] - lo[p]))
        if random[p]:
            s = "%s; varies between respondents: %s" % (s, random[p])
        if not Mm.eff[p]:
            s = s + "; not in the criterion"
        txt.append(s + ".")
    return txt


def _table(cols: dict) -> str:
    names = list(cols)
    cells = [[str(v) for v in cols[n]] for n in names]
    width = [max([len(n)] + [len(c) for c in col]) for n, col in zip(names, cells)]
    lines = ["    " + "    ".join(n.ljust(w) for n, w in zip(names, width)),
             "    " + "    ".join("-" * w for w in width)]
    for i in range(len(cells[0]) if cells else 0):
        lines.append("    " + "    ".join(col[i].ljust(w) for col, w in zip(cells, width)))
    return "\n".join(lines) + "\n"


def _text(C, info: dict, own_rows: bool) -> str:
    """What dce_check prints. The tables are laid out by Python, not as MATLAB's disp(table)."""
    out = []
    if own_rows:
        out.append('\nSpecification "%s": rows determined at construction, %d requested block(s), alternatives %s'
                   % (C.name, info["blocks"], ", ".join(C.altNames)))
    else:
        out.append('\nSpecification "%s": %d rows, %d block(s), alternatives %s' % (C.name, C.S, C.B, ", ".join(C.altNames)))
    out.append("\nDesign columns (%d):" % C.K)
    out.append(_table(info["columns"]))
    if info["fixed"]:
        out.append("Fixed levels: %s\n" % "; ".join(info["fixed"]))
    for mm in info["models"]:
        out.append("Model %s (%s, weight %g, prior draws summarised by: %s):" % (mm["name"], mm["type"], mm["weight"], mm["stat"]))
        out.append(_table(mm["coefficients"]))
        if "priorCorrelation" in mm:
            pc = mm["priorCorrelation"]
            off = [0.0] + list(pc["matrix"][~np.eye(len(pc["names"]), dtype=bool)])
            out.append("Correlated normal prior (priorCovariance) of %s: the standard deviations are those in the table, the correlations "
                       "lie between %.2f and %.2f.\n" % (", ".join(pc["names"]), min(off), max(off)))
        out.append("How model %s reads the priors (show this to the researcher):" % mm["name"])
        out.extend("  " + s for s in mm["reading"])
        out.append("Criterion of model %s: %s." % (mm["name"], _CRITERIA[mm["criterion"]]))
        if mm["wtp"]:
            out.append("Willingness to pay that the priors of model %s imply:" % mm["name"])
            out.extend("  " + s for s in mm["wtp"])
        out.append("")
    if info["reject"]:
        out.append("Rejected when true:")
        out.extend("  " + s for s in info["reject"])
    if info["require"]:
        out.append("Required:")
        out.extend("  " + s for s in info["require"])
    out.append("Random choice tasks that satisfy all constraints: %s" % pct(info["feasibleShare"], 1))
    out.extend("Note: " + s for s in info["notes"])
    out.extend("Advice (%s, %s): %s" % (a["topic"], a["level"], a["text"]) for a in info["advice"])
    return "\n".join(out) + "\n"
