"""Validate a specification and compile it for the engine. Port of private/dd_compile.m.

``compile_spec(spec)`` returns a ``Compiled`` object with the field names of
the MATLAB struct ``C``. Differences that hold everywhere in the package:

* indices are 0-based (design columns, alternatives, coefficients, levels);
  where MATLAB writes 0 for "none" (``colIndex``, ``scenCol``, ``colAlt``,
  ``tCol``, ``dom.ka``) Python writes -1;
* MATLAB column vectors are 1-D arrays.

Every problem raises ``DceError`` with an identifier ``dce:spec:*`` and the
message of the MATLAB toolbox. See PLAN.md for the field list with shapes.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Any, Optional, Sequence

import numpy as np

from . import _matlab
from ._matlab import is_bool, is_number, isvarname, mat2str, num2str
from ._version import __version__
from .errors import DceError
from .expr import Expression, as_decimal, compile_expr
from .priors import parse_prior
from .spec import spec_hash
from .wtp import wtp_ratios

KNOWN = ["name", "type", "alternatives", "rows", "blocks", "attributes", "altLevels", "scenario",
         "fixed", "base", "labels", "model", "models", "weights", "criterion", "constants", "exclude",
         "excludeMode", "reject", "require", "dominance", "maxProb", "balance", "frequency",
         "unique", "mirror", "panelUnit", "start", "search", "notes", "source", "wtp"]
# Fields of a model.
KNOWN_MODEL = ["name", "type", "utility", "priors", "random", "stat", "criterion", "wtp", "priorCovariance"]


# ============================================================================ data structures
@dataclass
class Term:
    """One term of a utility string: parameter[.coding][[prior]] * attribute * ..."""

    par: str
    coding: str = "linear"          # 'linear', 'dummy' or 'effects'
    prior: str = ""                 # inline prior text, '' if none
    attrs: list = field(default_factory=list)


@dataclass
class Reg:
    """A parameter of a model (MATLAB: Mm.reg)."""

    name: str
    coding: str
    attr: str                       # the coded attribute, '' for linear
    idx: np.ndarray                 # its coefficients (0-based indices into 0..P-1)
    nb: np.ndarray                  # the non-base levels, one per coefficient (empty for linear)
    inline: str                     # inline prior text


@dataclass
class Pcov:
    """The correlated normal prior of some parameters of a model (MATLAB: Mm.pcov), in the order of the parameter vector."""

    names: list                     # [n] the parameters, as in thNames
    par: np.ndarray                 # [n] the coefficient of each
    spread: np.ndarray              # [n] bool: the parameter is the spread of that coefficient, sd(name)
    V: np.ndarray                   # [n, n] covariance matrix
    sd: np.ndarray                  # [n] standard deviations
    L: np.ndarray                   # [n, n] lower triangular factor, V = L L'


@dataclass
class Model:
    """A compiled model (MATLAB: C.model(m)). P coefficients, Pr random ones, Pt = P + Pr parameters."""

    name: str
    type: str                       # 'mnl', 'rp', 'rppanel'
    J: int
    P: int
    parNames: list                  # [P] 'b_cost', 'b_q[1]', ...
    parBase: list                   # [P] name of the parameter each coefficient belongs to
    T: int                          # number of terms
    tAlt: np.ndarray                # [T] alternative of the term
    tPar: np.ndarray                # [T] coefficient of the term
    tConst: np.ndarray              # [T] product of its fixed factors
    tNF: np.ndarray                 # [T] number of varying factors (0 to 3)
    tCol: np.ndarray                # [T, 3] design column of every varying factor, -1 = none
    tTab: list                      # [T][3] value of the factor for every level of that column, or None
    colTerms: list                  # [K] terms that use the column
    b0: np.ndarray                  # [P] prior means
    bdist: np.ndarray               # [P] 0 fixed, 1 normal, 2 uniform
    ba: np.ndarray
    bb: np.ndarray
    rdist: np.ndarray               # [P] 0 not random, 1 normal, 2 lognormal, 3 uniform, 4 triangular
    rsign: np.ndarray               # [P] -1 for a negative lognormal
    s0: np.ndarray                  # [P] prior mean of the spread
    sdist: np.ndarray
    sa: np.ndarray
    sb: np.ndarray
    ridx: np.ndarray                # [Pr] the random coefficients
    Pr: int
    Pt: int
    thNames: list                   # [Pt] parNames, then 'sd(name)'
    thBase: list                    # [Pt]
    isBayes: bool
    stat: str                       # 'mean', 'median', 'fixed' (and 'midmean' inside the search)
    reg: list                       # [Reg]
    zeroPrior: list
    zeroPriorLn: list
    eff: np.ndarray                 # [Pt] bool: the parameter is part of the criterion
    exMode: str                     # 'nuisance' or 'known'
    Peff: int
    xs: np.ndarray                  # [Pt] size of the regressor behind every parameter
    lap: Any = None                 # Laplace surrogate of a panel model (filled by the search)
    constantNames: list = field(default_factory=list)   # the constants of this model (parameters that multiply no attribute)
    pcov: Optional[Pcov] = None     # correlated normal prior (priorCovariance); None without one
    pcovNote: str = ""
    crit: str = "d"                 # the criterion of the model: 'd', 'a', 'c' or 's' (model.criterion, or spec.criterion)
    wtp: Any = None                 # wtp.Wtp: the cost coefficient and the ratios of the willingness to pay
    statGiven: bool = False         # the specification says how prior draws are summarised (the default depends on crit)


@dataclass
class Dom:
    """A pair of alternatives that the dominance check compares, attribute by attribute (q)."""

    a: int
    b: int
    ka: np.ndarray                  # [nq] column of the attribute in a, -1 = fixed there
    kb: np.ndarray
    va: np.ndarray                  # [nq] its fixed level (NaN where it varies)
    vb: np.ndarray
    ua: list                        # [nq] partial utility of every level ([L]) or of the fixed level (scalar)
    ub: list
    comp: np.ndarray                # [nq] bool: the priors rank the levels


@dataclass
class MirrorPair:
    ka: np.ndarray
    kb: np.ndarray


@dataclass
class Compiled:
    """A compiled specification (MATLAB: C)."""

    version: str = ""
    name: str = "design"
    notes: list = field(default_factory=list)
    J: int = 0
    altNames: list = field(default_factory=list)
    S: int = 0
    B: int = 1
    K: int = 0
    colName: list = field(default_factory=list)      # [K] 'alt.attr', or the attribute for a scenario column
    colAlt: np.ndarray = None                         # [K] alternative, -1 for a scenario column
    colAttr: list = field(default_factory=list)
    levels: list = field(default_factory=list)       # [K] level values of every column
    L: np.ndarray = None                              # [K] number of levels
    LV: list = field(default_factory=list)           # the same as levels (MATLAB keeps a column-vector copy)
    attrNames: list = field(default_factory=list)
    colIndex: np.ndarray = None                       # [J, nA] design column, -1 = none
    scenCol: np.ndarray = None                        # [nA] column of a scenario variable, -1 = none
    fixed: dict = field(default_factory=dict)        # alternative -> attribute -> value
    base: dict = field(default_factory=dict)         # attribute -> base level
    model: list = field(default_factory=list)        # [M] Model
    M: int = 0
    criterion: str = "d"
    w: np.ndarray = None                              # [M] weights
    constantNames: list = field(default_factory=list)
    constantsIn: bool = True
    balance: str = "strict"
    lo: list = field(default_factory=list)           # [K][L_k] smallest count of every level
    hi: list = field(default_factory=list)
    rejectExpr: list = field(default_factory=list)
    rejectFun: list = field(default_factory=list)
    requireExpr: list = field(default_factory=list)
    requireFun: list = field(default_factory=list)
    dom: list = field(default_factory=list)          # [Dom]
    maxProb: Optional[float] = None
    panelUnit: str = "block"
    unique: bool = True
    mirror: bool = True
    mirrorPairs: list = field(default_factory=list)
    labels: dict = field(default_factory=dict)
    globalLevels: dict = field(default_factory=dict)
    spec: dict = field(default_factory=dict)
    hash: str = ""


@dataclass
class _Ctx:
    alts: list
    attrNames: list
    G: dict
    BASE: dict
    FX: dict
    colIndex: np.ndarray
    has: np.ndarray
    scenCol: np.ndarray
    levels: list
    scen: list
    K: int
    J: int


# ============================================================================ small helpers
def is_empty(v: Any) -> bool:
    """MATLAB ``isempty`` of a decoded JSON value: null, [] and '' are empty; an object never is."""
    return v is None or (isinstance(v, (list, tuple, str)) and len(v) == 0)


def _has(s: dict, name: str) -> bool:
    return name in s and not is_empty(s[name])


def _getf(s: dict, name: str, default: Any) -> Any:
    return s[name] if _has(s, name) else default


def _scalar(v: Any) -> Any:
    """[5] is 5, as jsondecode reads it."""
    if isinstance(v, (list, tuple)) and len(v) == 1 and not isinstance(v[0], (list, tuple, dict, str)):
        return v[0]
    return v


def _is_num_scalar(v: Any) -> bool:
    return is_number(_scalar(v))


def _is_flag_scalar(v: Any) -> bool:
    v = _scalar(v)
    return is_number(v) or is_bool(v)


def _check_fields(s: dict, known: Sequence[str], where: str) -> None:
    for f in s:
        if f not in known:
            raise DceError("spec:unknownField", "%s has an unknown field '%s'. Known fields: %s.", where, f, ", ".join(known))


def to_cellstr(v: Any, where: str) -> list:
    """Text or a list of texts as a list of trimmed strings (toCellstr)."""
    if isinstance(v, str):
        c = [v]
    elif isinstance(v, (list, tuple)) and len(v) > 0 and all(isinstance(x, str) for x in v):
        c = list(v)
    else:
        raise DceError("spec:type", "%s must be text or a list of text values.", where)
    return [x.strip() for x in c]


def _req_int(spec: dict, name: str, min_val: int) -> int:
    if not _has(spec, name):
        raise DceError("spec:" + name, "spec.%s is required.", name)
    v = _scalar(spec[name])
    if isinstance(v, (list, tuple)) and all(is_number(x) for x in v):
        raise DceError("spec:" + name, "spec.%s must be an integer >= %d.", name, min_val)
    if not is_number(v):
        raise DceError("spec:" + name, "spec.%s must be a number (an integer >= %d), not text.", name, min_val)
    n = float(v)
    if not math.isfinite(n) or n != round(n) or n < min_val:
        raise DceError("spec:" + name, "spec.%s must be an integer >= %d.", name, min_val)
    return int(n)


def spec_int(spec: dict, name: str, min_val: int, default: int) -> int:
    """A whole number of the specification, checked as the compiler checks it (dd_specint).

    ``spec[name]``, or ``default`` when the field is missing or empty. A value
    that is not one whole number of at least ``min_val`` raises
    ``dce:spec:<name>`` with the message of the compiler. For the functions
    that use ``rows`` or ``blocks`` before the specification is compiled with
    its final number of rows (``full``, ``orthogonal``).
    """
    if not _has(spec, name):
        return default
    return _req_int(spec, name, min_val)


def _numeric_list(x: Any) -> Optional[list]:
    """The numbers of a JSON value that MATLAB reads as a numeric or logical vector, else None."""
    if x is None:
        return []
    if is_number(x) or is_bool(x):
        return [float(x)]
    if isinstance(x, (list, tuple)):
        if all(is_bool(v) for v in x):
            return [float(v) for v in x]
        if all(is_number(v) or v is None for v in x):
            return [math.nan if v is None else float(v) for v in x]
    return None


def _level_vector(x: Any, where: str, min_n: int) -> np.ndarray:
    v = _numeric_list(x)
    if v is None:
        raise DceError("spec:levels", "%s must be a numeric vector of levels (use spec.labels for text labels).", where)
    v = np.asarray(v, dtype=float)
    if v.size < min_n or np.any(~np.isfinite(v)):
        raise DceError("spec:levels", "%s needs at least %d finite levels.", where, min_n)
    v = as_decimal(v)
    if np.unique(v).size < v.size:
        raise DceError("spec:levels", "%s has repeated levels.", where)
    return v


def _must_be_alt(name: str, alts: list, where: str) -> None:
    if name not in alts:
        raise DceError("spec:alternatives", "%s refers to '%s', which is not an alternative (%s).", where, name, ", ".join(alts))


def _must_be_attr(name: str, attrs: list, where: str) -> None:
    if name not in attrs:
        raise DceError("spec:attributes", "%s refers to '%s', which is not an attribute (%s).", where, name, ", ".join(attrs))


def _text_of(spec: dict, name: str, default: str) -> str:
    if _has(spec, name):
        t = spec[name]
        if not isinstance(t, str):
            raise DceError("spec:" + name, "spec.%s must be text.", name)
        return t
    return default


def _crit_name(txt: str, where: str) -> str:
    """Letter of a criterion from its name in the specification (dd_compile, critName)."""
    c = _trim_ws(str(txt)).lower()
    if c in ("d", "d-error", "derror"):
        return "d"
    if c in ("a", "a-error", "aerror"):
        return "a"
    if c in ("c", "c-error", "cerror", "wtp"):
        return "c"
    if c in ("s", "s-error", "serror"):
        return "s"
    raise DceError("spec:criterion", "%s must be 'd' (D-error), 'a' (A-error), 'c' (C-error: variances of the willingness to pay) "
                   "or 's' (S-error: sample size).", where)


def _trim_ws(s: str) -> str:
    """MATLAB's strtrim: leading and trailing white space (including NUL) removed."""
    return s.strip(" \t\n\v\f\r\x00")


def _flag_of(spec: dict, name: str) -> bool:
    if _has(spec, name):
        v = _scalar(spec[name])
        if not ((is_bool(v) or is_number(v)) and (v == 0 or v == 1)):
            raise DceError("spec:" + name, "spec.%s must be true or false.", name)
        return bool(v)
    return True


def _expand_freq(x: Any, L: int, attr: str, what: str) -> np.ndarray:
    v = _numeric_list(x)
    if v is None or (isinstance(x, (list, tuple)) and any(is_bool(q) for q in x)) or is_bool(x):
        raise DceError("spec:frequency", "spec.frequency.%s.%s must be one non-negative integer, or one per level (%d), not text.", attr, what, L)
    e = np.asarray(v, dtype=float)
    if e.size == 1:
        e = np.full(L, e[0])
    if e.size != L or np.any(e < 0) or np.any(e != np.round(e)):
        raise DceError("spec:frequency", "spec.frequency.%s.%s must be one non-negative integer, or one per level (%d).", attr, what, L)
    return e


def _stable_union(a: list, b: list) -> list:
    out = []
    for x in list(a) + list(b):
        if x not in out:
            out.append(x)
    return out


# ============================================================================ the compiler
def compile_spec(spec: dict, evaluating: bool = False, blockSizes: Optional[Sequence[int]] = None) -> Compiled:
    """Validate a design specification and compile it (dd_compile).

    evaluating: the design exists already (level frequencies are not enforced);
    blockSizes: the number of rows in each of its blocks. Without them the
    blocks are those that the blocking makes, as equal as possible.
    """
    if not isinstance(spec, dict):
        raise DceError("spec:type", "The specification must be a scalar struct (or a JSON object).")
    _check_fields(spec, KNOWN, "spec")

    C = Compiled()
    C.version = __version__
    nm = _getf(spec, "name", "design")
    if not isinstance(nm, str):
        raise DceError("spec:name", "spec.name must be text.")
    C.name = nm
    C.notes = []
    if _has(spec, "notes"):
        C.notes = to_cellstr(spec["notes"], "spec.notes")

    # ---- alternatives
    if "alternatives" not in spec:
        raise DceError("spec:alternatives", "spec.alternatives is required, e.g. {'A','B','sq'}.")
    alts = to_cellstr(spec["alternatives"], "spec.alternatives")
    J = len(alts)
    if J < 2:
        raise DceError("spec:alternatives", "At least two alternatives are required.")
    for a in alts:
        if not isvarname(a):
            raise DceError("spec:alternatives", "Alternative name '%s' is not a valid identifier (letters, digits, underscore).", a)
    if len(set(alts)) < J:
        raise DceError("spec:alternatives", "Alternative names must be unique.")
    C.J = J
    C.altNames = alts

    # ---- rows and blocks
    S = _req_int(spec, "rows", 2)
    B = 1
    if _has(spec, "blocks"):
        B = _req_int(spec, "blocks", 1)
    if B > S:
        raise DceError("spec:blocks", "spec.blocks (%d) exceeds spec.rows (%d).", B, S)
    C.S = S
    C.B = B

    # ---- attributes
    if not isinstance(spec.get("attributes"), dict):
        raise DceError("spec:attributes", "spec.attributes must be a struct: attribute name -> vector of levels.")
    attrNames = list(spec["attributes"].keys())
    G: dict = {}
    for a in attrNames:
        if not isvarname(a):
            raise DceError("spec:attributes", "Attribute name '%s' is not a valid identifier (letters, digits, underscore).", a)
        if a in alts:
            raise DceError("spec:attributes", "Attribute '%s' has the same name as an alternative.", a)
        G[a] = _level_vector(spec["attributes"][a], "spec.attributes." + a, 1)

    # alternative-specific level sets
    AL: dict = {}
    if _has(spec, "altLevels"):
        if not isinstance(spec["altLevels"], dict):
            raise DceError("spec:altLevels", "spec.altLevels must be a struct: alternative -> attribute -> levels.")
        for fa, sub in spec["altLevels"].items():
            _must_be_alt(fa, alts, "spec.altLevels")
            if not isinstance(sub, dict):
                raise DceError("spec:altLevels", "spec.altLevels.%s must be a struct: attribute -> levels, e.g. {\"cost\": [20, 40, 80]}.", fa)
            for fb, lv in sub.items():
                _must_be_attr(fb, attrNames, "spec.altLevels." + fa)
                AL.setdefault(fa, {})[fb] = _level_vector(lv, "spec.altLevels.%s.%s" % (fa, fb), 2)

    # scenario variables
    scen: list = []
    if _has(spec, "scenario"):
        scen = to_cellstr(spec["scenario"], "spec.scenario")
        for sname in scen:
            _must_be_attr(sname, attrNames, "spec.scenario")

    # fixed levels (status quo / opt-out)
    FX: dict = {}
    if _has(spec, "fixed"):
        if not isinstance(spec["fixed"], dict):
            raise DceError("spec:fixed", "spec.fixed must be a struct: alternative -> attribute -> value.")
        for fa, sub in spec["fixed"].items():
            _must_be_alt(fa, alts, "spec.fixed")
            if not isinstance(sub, dict):
                raise DceError("spec:fixed", "spec.fixed.%s must be a struct: attribute -> value, e.g. {\"quality\": 0, \"cost\": 0}.", fa)
            FX.setdefault(fa, {})
            for fb, v in sub.items():
                _must_be_attr(fb, attrNames, "spec.fixed." + fa)
                v = _scalar(v)
                if not is_number(v) or not math.isfinite(v):
                    raise DceError("spec:fixed", "spec.fixed.%s.%s must be one finite number.", fa, fb)
                if fb in scen:
                    raise DceError("spec:fixed", "Attribute '%s' is a scenario variable and cannot be fixed for alternative '%s'.", fb, fa)
                FX[fa][fb] = float(as_decimal(float(v), G[fb]))
    # an attribute with a single level is a constant wherever it is used
    for a in attrNames:
        if G[a].size == 1:
            if a in scen:
                raise DceError("spec:scenario", "Scenario variable '%s' needs at least two levels.", a)
            for alt in alts:
                own = alt in AL and a in AL[alt]                 # altLevels gives this alternative levels of its own
                if not (alt in FX and a in FX[alt]) and not own:
                    FX.setdefault(alt, {})[a] = float(G[a][0])

    # base levels of dummy / effects coded attributes
    BASE = {a: float(G[a][0]) for a in attrNames}
    if _has(spec, "base"):
        if not isinstance(spec["base"], dict):
            raise DceError("spec:base", "spec.base must be a struct: attribute -> base level, e.g. {\"quality\": 2}.")
        for fb, raw in spec["base"].items():
            _must_be_attr(fb, attrNames, "spec.base")
            raw = _scalar(raw)
            if not (is_number(raw) and math.isfinite(raw)):
                raise DceError("spec:base", "spec.base.%s must be a numeric scalar.", fb)
            v = float(as_decimal(float(raw), G[fb]))
            if not np.any(G[fb] == v):
                raise DceError("spec:base", "spec.base.%s must be one of the levels of %s (%s).", fb, fb, num2str(G[fb]))
            BASE[fb] = v

    # ---- models: parse utilities
    if "model" in spec and "models" in spec:
        raise DceError("spec:models", "Give either spec.model or spec.models, not both.")
    elif "model" in spec:
        ms = [spec["model"]]
    elif "models" in spec:
        ms = spec["models"]
        if isinstance(ms, dict):
            ms = [ms]
        if not isinstance(ms, (list, tuple)) or len(ms) == 0 or not all(isinstance(q, dict) for q in ms):
            if isinstance(ms, (list, tuple)) and len(ms) > 0 and any(isinstance(q, dict) for q in ms):
                bad = [i for i, q in enumerate(ms) if not isinstance(q, dict)][0]
                raise DceError("spec:models", "model %d must be a struct.", bad + 1)
            raise DceError("spec:models", "spec.models must be a struct array or a cell array of model structs.")
        ms = list(ms)
    else:
        raise DceError("spec:models", "spec.model is required: a struct with fields type, utility, priors.")
    M = len(ms)
    U: list = [[None] * J for _ in range(M)]
    mtype: list = []
    for m, mdl in enumerate(ms):
        where = "model %d" % (m + 1)
        if not isinstance(mdl, dict):
            raise DceError("spec:models", "%s must be a struct.", where)
        _check_fields(mdl, KNOWN_MODEL, where)
        ty = str(_getf(mdl, "type", "mnl")).lower()
        if ty == "mnl":
            pass
        elif ty in ("rp", "mxl-cross", "cross"):
            ty = "rp"
        elif ty in ("rppanel", "mxl", "panel", "mxl-panel"):
            ty = "rppanel"
        else:
            raise DceError("spec:models", "%s: unknown type '%s'. Use 'mnl', 'rp' (cross-sectional mixed logit) or 'rppanel' (panel mixed logit).", where, ty)
        mtype.append(ty)
        if not isinstance(mdl.get("utility"), dict):
            raise DceError("spec:utility", "%s: utility must be a struct: alternative -> utility string.", where)
        for fu in mdl["utility"]:
            _must_be_alt(fu, alts, where + ".utility")
        for j, alt in enumerate(alts):
            if alt in mdl["utility"]:
                U[m][j] = parse_utility(mdl["utility"][alt], "%s, utility of %s" % (where, alt))
            else:
                U[m][j] = []
            for t in U[m][j]:
                for a in t.attrs:
                    _must_be_attr(a, attrNames, "%s, utility of %s" % (where, alt))

    # ---- design columns
    nA = len(attrNames)
    used = np.zeros((J, nA), dtype=bool)
    has = np.zeros((J, nA), dtype=bool)     # attributes in the utility of an alternative (in any model), designed or fixed
    scenUsed = np.zeros(nA, dtype=bool)
    referenced = np.zeros(nA, dtype=bool)
    for m in range(M):
        for j, alt in enumerate(alts):
            for t in U[m][j]:
                for a in t.attrs:
                    ia = attrNames.index(a)
                    referenced[ia] = True
                    if a in scen:
                        scenUsed[ia] = True
                    else:
                        has[j, ia] = True
                        used[j, ia] = not (alt in FX and a in FX[alt])
    unused = [a for a, r in zip(attrNames, referenced) if not r]
    if unused:
        raise DceError("spec:attributes", "Attribute(s) not used in any utility function: %s. Remove them or add them to a utility.", ", ".join(unused))
    colName: list = []
    colAlt: list = []
    colAttr: list = []
    levels: list = []
    colIndex = -np.ones((J, nA), dtype=int)
    scenCol = -np.ones(nA, dtype=int)
    for ia in np.flatnonzero(scenUsed):
        colName.append(attrNames[ia])
        colAlt.append(-1)
        colAttr.append(attrNames[ia])
        levels.append(G[attrNames[ia]])
        scenCol[ia] = len(colName) - 1
    for j, alt in enumerate(alts):
        for ia, a in enumerate(attrNames):
            if used[j, ia]:
                colName.append(alt + "." + a)
                colAlt.append(j)
                colAttr.append(a)
                levels.append(AL[alt][a] if (alt in AL and a in AL[alt]) else G[a])
                colIndex[j, ia] = len(colName) - 1
    K = len(colName)
    if K == 0:
        raise DceError("spec:attributes", "No attribute varies in the design (all are fixed).")
    C.K = K
    C.colName = colName
    C.colAlt = np.asarray(colAlt, dtype=int)
    C.colAttr = colAttr
    C.levels = [np.asarray(v, dtype=float) for v in levels]
    C.L = np.asarray([v.size for v in C.levels], dtype=int)
    C.LV = C.levels
    C.attrNames = attrNames
    C.colIndex = colIndex
    C.scenCol = scenCol
    C.fixed = FX
    C.base = BASE

    ctx = _Ctx(alts, attrNames, G, BASE, FX, colIndex, has, scenCol, C.levels, scen, K, J)

    # ---- compile models
    C.model = [_compile_model(ms[m], m, mtype[m], U[m], ctx) for m in range(M)]
    C.M = M

    # ---- criterion, weights, excluded parameters
    crit = _crit_name(_text_of(spec, "criterion", "d"), "spec.criterion")
    C.criterion = crit
    w = np.ones(M)
    if _has(spec, "weights"):
        wl = _numeric_list(spec["weights"])
        if wl is None or is_bool(_scalar(spec["weights"])) or (isinstance(spec["weights"], list) and any(is_bool(q) for q in spec["weights"])):
            raise DceError("spec:weights", "spec.weights must be numbers, one per model (%d).", M)
        w = np.asarray(wl, dtype=float)
        if w.size != M or np.any(~np.isfinite(w)) or np.any(w < 0) or not np.any(w > 0):
            raise DceError("spec:weights", "spec.weights must have one non-negative weight per model (%d).", M)
    C.w = w
    exMode = _text_of(spec, "excludeMode", "nuisance").lower()
    if exMode not in ("nuisance", "known"):
        raise DceError("spec:excludeMode", "spec.excludeMode must be 'nuisance' or 'known'.")
    ex: list = []
    if _has(spec, "exclude"):
        ex = to_cellstr(spec["exclude"], "spec.exclude")
    # Constants (parameters that multiply no attribute) are part of the criterion unless spec.constants is false.
    # What is a constant is decided model by model (Model.constantNames): a name can be a constant in one model
    # and the coefficient of an attribute in another, and there it stays in the criterion. C.constantNames lists
    # the constants of all models, for the note.
    C.constantNames = []
    for m in range(M):
        C.model[m].constantNames = []
        for j in range(J):
            for t in U[m][j]:
                if not t.attrs:
                    if t.par not in C.constantNames:
                        C.constantNames.append(t.par)
                    if t.par not in C.model[m].constantNames:
                        C.model[m].constantNames.append(t.par)
    cin = _getf(spec, "constants", True)
    if not _is_flag_scalar(cin):
        raise DceError("spec:constants", "spec.constants must be true (constants are part of the criterion; default) or false.")
    C.constantsIn = bool(_scalar(cin))
    if not C.constantsIn and C.constantNames:
        C.notes.append("spec.constants = false: the constants (%s) are estimated but left out of the criterion." % ", ".join(C.constantNames))
    for m, Mm in enumerate(C.model):
        eff = np.ones(Mm.Pt, dtype=bool)
        if not C.constantsIn:
            eff[np.asarray([b in Mm.constantNames for b in Mm.thBase], dtype=bool)] = False      # the constants of this model only
        for q in ex:
            hit = np.asarray([b == q for b in Mm.thBase], dtype=bool)
            if not hit.any() and m == 0 and not any(q in mm.thBase for mm in C.model):
                raise DceError("spec:exclude", "spec.exclude names '%s', which is not a parameter of any model. Parameters: %s.",
                               q, ", ".join(_stable_union(Mm.thBase, [])))
            eff[hit] = False
        if not eff.any():
            raise DceError("spec:exclude", "Model %d: all parameters are excluded from the criterion.", m + 1)
        Mm.eff = eff
        Mm.exMode = exMode
        Mm.Peff = int(eff.sum())

    # ---- criterion of every model; ratios of the willingness to pay
    # A model can have a criterion of its own (model.criterion), so that the same model listed twice with two criteria
    # gives a weighted sum of them. The cost coefficient and the ratios come from spec.wtp, or from model.wtp for one model.
    wtp_all = spec.get("wtp")
    if isinstance(wtp_all, (list, tuple)) and len(wtp_all) > 1 and all(isinstance(q, dict) for q in wtp_all) \
            and all(set(q) == set(wtp_all[0]) for q in wtp_all):        # what jsondecode reads as a struct array
        raise DceError("spec:wtp", "spec.wtp must be the name of the cost coefficient, or one struct with the fields cost, parameters and weights.")
    for m, mdl in enumerate(ms):
        Mm = C.model[m]
        _model_criterion(C, Mm, mdl, m, crit, wtp_all)

    # ---- identification count
    for m, Mm in enumerate(C.model):
        est = np.ones(Mm.Pt, dtype=bool)                # the parameters that are estimated
        if exMode == "known":
            est = Mm.eff.copy()
        if Mm.type == "rppanel":
            # The information of a panel model does not add up over tasks: the
            # sequence of a respondent's T choices has J^T - 1 free probabilities.
            T = np.asarray([S], dtype=float)
            if B > 1 and _text_of(spec, "panelUnit", "block").lower() == "block":
                T = np.floor(S / B) + (np.arange(1, B + 1) <= S % B)
                if blockSizes is not None and len(blockSizes) > 0:
                    T = np.asarray(blockSizes, dtype=float).ravel()
            cap = float(np.sum(float(J) ** T - 1))
            if est.sum() > cap:
                raise DceError("spec:rows", "Model %d has %d parameters, but %d rows in %d block(s) with %d alternatives give at most %d independent "
                               "probabilities of choice sequences.", m + 1, int(est.sum()), S, B, J, cap)
            est = est[:Mm.P] & (Mm.rdist != 2)          # the tasks limit the means (unless the coefficient is a nonlinear function of its mean)
        if S * (J - 1) < est.sum():
            raise DceError("spec:rows", "Model %d has %d parameters but %d rows with %d alternatives give at most %d independent observations.",
                           m + 1, int(est.sum()), S, J, S * (J - 1))

    # ---- level frequency bounds
    bal = _text_of(spec, "balance", "strict").lower()
    if bal not in ("strict", "none"):
        raise DceError("spec:balance", "spec.balance must be 'strict' (default) or 'none'. Use spec.frequency for bounds per attribute.")
    C.balance = bal
    lo: list = []
    hi: list = []
    for k in range(K):
        Lk = int(C.L[k])
        if bal == "strict":
            lo.append(np.full(Lk, float(S // Lk)))
            hi.append(np.full(Lk, float(-(-S // Lk))))
        else:
            lo.append(np.zeros(Lk))
            hi.append(np.full(Lk, float(S)))
    if _has(spec, "frequency"):
        if not isinstance(spec["frequency"], dict):
            raise DceError("spec:frequency", "spec.frequency must be a struct: attribute -> struct with exact, or min and max.")
        rule = ["exact", "min", "max"]
        for fb, fq in spec["frequency"].items():
            _must_be_attr(fb, attrNames, "spec.frequency")
            if not isinstance(fq, dict):
                raise DceError("spec:frequency", "spec.frequency.%s must be a struct with field exact, or fields min and max.", fb)
            # exact, min and max hold for every alternative; a struct under the name of an alternative holds for that one
            cols = [k for k in range(K) if colAttr[k] == fb]
            own = sorted({alts[colAlt[k]] for k in cols if colAlt[k] >= 0} - set(rule))
            _check_fields(fq, rule + own, "spec.frequency." + fb)
            for k in cols:
                fk = fq
                where = fb
                if colAlt[k] >= 0 and alts[colAlt[k]] in fq and alts[colAlt[k]] not in rule:
                    fk = fq[alts[colAlt[k]]]
                    where = fb + "." + alts[colAlt[k]]
                    if not isinstance(fk, dict):
                        raise DceError("spec:frequency", "spec.frequency.%s must be a struct with field exact, or fields min and max.", where)
                    _check_fields(fk, rule, "spec.frequency." + where)
                if not any(r in fk for r in rule):
                    continue                            # only another alternative has a rule: spec.balance holds
                Lk = int(C.L[k])
                if "exact" in fk:
                    e = _expand_freq(fk["exact"], Lk, where, "exact")
                    lo[k] = e
                    hi[k] = e.copy()
                else:
                    lo[k] = _expand_freq(fk["min"], Lk, where, "min") if "min" in fk else np.zeros(Lk)
                    hi[k] = _expand_freq(fk["max"], Lk, where, "max") if "max" in fk else np.full(Lk, float(S))
    for k in range(K):
        if not evaluating and (np.any(lo[k] > hi[k]) or lo[k].sum() > S or hi[k].sum() < S):
            raise DceError("spec:frequency", "Level frequencies of %s cannot be met with %d rows (min %s, max %s).",
                           colName[k], S, mat2str(lo[k]), mat2str(hi[k]))
    C.lo = lo
    C.hi = hi

    # ---- row constraints
    if _has(spec, "reject"):
        C.rejectExpr = to_cellstr(spec["reject"], "spec.reject")
        C.rejectFun = [compile_expr(e, ctx, "spec.reject{%d}" % (q + 1)) for q, e in enumerate(C.rejectExpr)]
    if _has(spec, "require"):
        C.requireExpr = to_cellstr(spec["require"], "spec.require")
        C.requireFun = [compile_expr(e, ctx, "spec.require{%d}" % (q + 1)) for q, e in enumerate(C.requireExpr)]

    # ---- dominance
    C.dom, note = _compile_dominance(_getf(spec, "dominance", "auto"), U[0], C, ctx)
    C.notes = C.notes + note

    mp = _getf(spec, "maxProb", None)
    if mp is not None:
        mp = _scalar(mp)
        if not is_number(mp) or mp <= 1 / J or mp > 1:
            raise DceError("spec:maxProb", "spec.maxProb must be a number in (1/J, 1].")
        mp = float(mp)
    C.maxProb = mp
    pu = _text_of(spec, "panelUnit", "block").lower()
    if pu not in ("block", "design"):
        raise DceError("spec:panelUnit", "spec.panelUnit must be 'block' (a respondent answers one block; default) or 'design' "
                       "(a respondent answers every row, as Ngene assumes).")
    C.panelUnit = pu
    C.unique = _flag_of(spec, "unique")
    C.mirror = _flag_of(spec, "mirror")
    C.mirrorPairs = _mirror_pairs(C)

    # ---- labels
    C.labels = {}
    if _has(spec, "labels"):
        if not isinstance(spec["labels"], dict):
            raise DceError("spec:labels", "spec.labels must be a struct: attribute -> list of labels, one per level.")
        for fb, raw in spec["labels"].items():
            _must_be_attr(fb, attrNames, "spec.labels")
            lab = to_cellstr(raw, "spec.labels." + fb)
            if len(lab) != G[fb].size:
                raise DceError("spec:labels", "spec.labels.%s needs one label per level (%d).", fb, G[fb].size)
            C.labels[fb] = lab
    C.globalLevels = G

    # ---- notes
    for m, Mm in enumerate(C.model):
        if Mm.zeroPrior:
            C.notes.append("Model %d: zero priors for %s (the design is then optimised as if these attributes did not matter)."
                           % (m + 1, ", ".join(Mm.zeroPrior)))
        if Mm.zeroPriorLn:
            C.notes.append("Model %d: no prior for the lognormal coefficient(s) %s; the mean of the underlying normal is taken as 0, "
                           "so the median coefficient is 1 in absolute value." % (m + 1, ", ".join(Mm.zeroPriorLn)))
        if Mm.pcovNote:
            C.notes.append("Model %d: %s" % (m + 1, Mm.pcovNote))
    C.spec = spec
    C.hash = spec_hash(spec)
    return C


def _model_criterion(C: Compiled, Mm: Model, mdl: dict, m: int, crit: str, wtp_all: Any) -> None:
    """Criterion, ratios of the willingness to pay and default statistic of model m, with their notes (dd_compile)."""
    if not is_empty(mdl.get("criterion")):
        if not isinstance(mdl["criterion"], str):
            raise DceError("spec:criterion", "model %d: criterion must be text.", m + 1)
        crit = _crit_name(mdl["criterion"], "model %d: criterion" % (m + 1))
    if not is_empty(mdl.get("wtp")):
        W = wtp_ratios(C, Mm, mdl["wtp"], "model %d: wtp" % (m + 1))
    else:
        W = wtp_ratios(C, Mm, wtp_all, "spec.wtp")
    Mm.crit = crit
    Mm.wtp = W
    if W.known:
        C.notes = C.notes + W.notes
    else:
        if crit == "c":
            raise DceError("spec:wtp", "Model %s is to be optimised for the C-error (willingness to pay), but %s. Name the cost coefficient in "
                           "spec.wtp, for example spec.wtp.cost = 'b_cost'.", Mm.name, W.why)
        C.notes.append("Model %s: no C-error and no willingness to pay are reported, because %s. Name the cost coefficient in "
                       "spec.wtp to get them." % (Mm.name, W.why))
    prior = np.concatenate([Mm.b0, Mm.s0[Mm.ridx]])
    if crit == "s" and not np.any(Mm.eff & (prior != 0)):
        raise DceError("spec:criterion", "Model %s is to be optimised for the S-error (sample size), but no parameter of the criterion has a "
                       "non-zero prior: the sample size for a t-ratio of 1.96 is defined only for a coefficient that is expected to differ "
                       "from zero.", Mm.name)
    # Bayesian priors: what a draw near zero does to these two criteria. The variance of a ratio grows as 1 / b_cost^4
    # and the sample size as 1 / b^2, so their means do not exist when the prior of a coefficient they divide by (the
    # cost coefficient; for the S-error any coefficient of the criterion) has a positive density at zero, as a normal
    # one has. The default statistic of a model with one of these criteria is therefore the median.
    if crit in ("c", "s") and Mm.stat == "mean" and not Mm.statGiven:
        Mm.stat = "median"
        C.notes.append("Model %s: its criterion, the %s-error, is summarised by the median over the prior draws, because stat was not given. "
                       "The mean of this criterion does not exist when the prior of a coefficient that it divides by (the cost coefficient for "
                       "the C-error, every coefficient of the criterion for the S-error) has a positive density at zero, as a normal prior has; "
                       "in a sample of draws it then rests on the few nearest zero. stat = 'mean' uses it all the same." % (Mm.name, crit.upper()))
    if crit == "c" and Mm.stat == "mean" and Mm.bdist[W.cost] > 0:
        C.notes.append("Model %s is optimised for the C-error with a Bayesian prior on the cost coefficient %s. Every prior draw enters "
                       "with its own ratios, and their variances grow without bound as the cost coefficient of a draw approaches zero (%.1f%% of "
                       "the prior lies between a quarter of its mean and zero, or beyond zero). Nothing is truncated, so the mean over the draws "
                       "rests on few of them: stat = 'median' is the robust summary for this model."
                       % (Mm.name, W.costName, 100 * _near_zero(Mm, W.cost)))
    elif crit == "s" and Mm.stat == "mean":
        C.notes.append("Model %s is optimised for the S-error with Bayesian priors. The sample size that a prior draw asks for grows "
                       "without bound as one of its coefficients approaches zero, and nothing is truncated, so the mean over the draws can rest "
                       "on few of them: stat = 'median' is the robust summary for this model." % Mm.name)


def _near_zero(Mm: Model, ic: int) -> float:
    """Share of the prior of a negative coefficient that lies above a quarter of its mean (nearZero in dd_compile).

    For a lognormal coefficient: of the prior of the mean of its logarithm
    that gives less than a quarter of the median.
    """
    a, b = float(Mm.ba[ic]), float(Mm.bb[ic])
    if Mm.rdist[ic] == 2:
        lim = float(Mm.b0[ic]) - math.log(4)
        if Mm.bdist[ic] == 1:
            return 0.5 * math.erfc((a - lim) / b / math.sqrt(2))
        return min(1.0, max(0.0, (lim - a) / (b - a)))
    lim = float(Mm.b0[ic]) / 4
    if Mm.bdist[ic] == 1:               # normal with mean a and standard deviation b
        return 0.5 * math.erfc((lim - a) / b / math.sqrt(2))
    return min(1.0, max(0.0, (b - lim) / (b - a)))      # uniform between a and b


# ============================================================================ models
def _compile_model(mdl: dict, m: int, ty: str, U: list, ctx: _Ctx) -> Model:
    J = ctx.J
    where = "model %d" % (m + 1)
    reg: list = []
    parNames: list = []
    parBase: list = []
    tAlt: list = []
    tPar: list = []
    tConst: list = []
    tNF: list = []
    tCol: list = []
    tTab: list = []
    for j in range(J):
        alt = ctx.alts[j]
        for term in U[j]:
            ri = next((i for i, r in enumerate(reg) if r.name == term.par), None)
            coded = term.coding != "linear"
            if coded and not term.attrs:
                raise DceError("spec:utility", "%s: parameter %s is %s coded but multiplies no attribute.", where, term.par, term.coding)
            if ri is None:
                r = Reg(term.par, term.coding, "", np.zeros(0, dtype=int), np.zeros(0), term.prior)
                if coded:
                    a = term.attrs[0]
                    gl = ctx.G[a]
                    if gl.size < 2:
                        raise DceError("spec:utility", "%s: attribute %s has one level and cannot be %s coded.", where, a, term.coding)
                    r.attr = a
                    r.nb = gl[gl != ctx.BASE[a]]
                    names = ["%s[%s]" % (term.par, num2str(v)) for v in r.nb]
                else:
                    names = [term.par]
                r.idx = len(parNames) + np.arange(len(names))
                parNames += names
                parBase += [term.par] * len(names)
                reg.append(r)
                ri = len(reg) - 1
            else:
                r = reg[ri]
                if r.coding != term.coding:
                    raise DceError("spec:utility", "%s: parameter %s is used with two codings (%s and %s). Write the coding suffix "
                                   "wherever the parameter appears.", where, term.par, r.coding, term.coding)
                if coded and r.attr != term.attrs[0]:
                    raise DceError("spec:utility", "%s: %s coded parameter %s is used with two attributes (%s and %s).",
                                   where, term.coding, term.par, r.attr, term.attrs[0])
                if term.prior:
                    if not r.inline:
                        r.inline = term.prior
                    elif r.inline.replace(" ", "") != term.prior.replace(" ", ""):
                        raise DceError("spec:priors", "%s: parameter %s has two different inline priors.", where, term.par)
            r = reg[ri]
            for e in range(r.idx.size):
                const = 1.0
                nf = 0
                cols = [-1, -1, -1]
                tabs: list = [None, None, None]
                for f, a in enumerate(term.attrs):
                    ia = ctx.attrNames.index(a)
                    is_coded = coded and f == 0
                    if ctx.scenCol[ia] >= 0 and a in ctx.scen:
                        k = int(ctx.scenCol[ia])
                        src = ctx.levels[k]
                    elif alt in ctx.FX and a in ctx.FX[alt]:
                        k = -1
                        src = np.asarray([ctx.FX[alt][a]])
                        if is_coded and not np.any(ctx.G[a] == src[0]):
                            raise DceError("spec:fixed", "%s: attribute %s is %s coded, but its fixed value for alternative %s (%g) is not one of "
                                           "its levels (%s). Add the value to spec.attributes.%s and restrict the designed alternatives with "
                                           "spec.altLevels.", where, a, term.coding, alt, src[0], num2str(ctx.G[a]), a)
                    else:
                        k = int(ctx.colIndex[j, ia])
                        src = ctx.levels[k]
                        if is_coded and not np.all(np.isin(src, ctx.G[a])):
                            raise DceError("spec:altLevels", "%s: attribute %s is %s coded, but spec.altLevels gives alternative %s the level(s) %s, "
                                           "which are not among its levels (%s) and so have no coefficient. Add them to spec.attributes.%s.",
                                           where, a, term.coding, alt, num2str(np.setdiff1d(src, ctx.G[a])), num2str(ctx.G[a]), a)
                    if is_coded:
                        val = (src == r.nb[e]).astype(float)
                        if term.coding == "effects":
                            val = val - (src == ctx.BASE[a]).astype(float)
                    else:
                        val = np.asarray(src, dtype=float)
                    if k < 0:
                        const = const * float(val[0])
                    else:
                        nf += 1
                        if nf > 3:
                            raise DceError("spec:utility", "%s: a term of parameter %s has more than three varying factors.", where, term.par)
                        cols[nf - 1] = k
                        tabs[nf - 1] = val
                if const != 0:
                    tAlt.append(j)
                    tPar.append(int(r.idx[e]))
                    tConst.append(const)
                    tNF.append(nf)
                    tCol.append(cols)
                    tTab.append(tabs)
    P = len(parNames)
    if P == 0:
        raise DceError("spec:utility", "%s has no parameters.", where)
    missing = [p for p in range(P) if p not in tPar]
    if missing:
        raise DceError("spec:utility", "%s: parameter(s) %s never enter a utility with a non-zero regressor (check fixed levels and base levels).",
                       where, ", ".join(parNames[p] for p in missing))

    # priors of the coefficients (means, for random coefficients)
    pri: dict = {}
    if _has(mdl, "priors"):
        if not isinstance(mdl["priors"], dict):
            raise DceError("spec:priors", "%s: priors must be a struct: parameter -> value.", where)
        pri = mdl["priors"]
        names = [r.name for r in reg]
        for fb in pri:
            if fb not in names:
                raise DceError("spec:priors", "%s: priors.%s does not match a parameter. Parameters: %s.", where, fb, ", ".join(names))
    b0 = np.zeros(P)
    bdist = np.zeros(P, dtype=int)
    ba = np.zeros(P)
    bb = np.zeros(P)
    zeroPrior: list = []
    for r in reg:
        n = r.idx.size
        has_inline = bool(r.inline)
        has_field = r.name in pri
        if has_inline and has_field:
            raise DceError("spec:priors", "%s: parameter %s has a prior both inline and in priors.", where, r.name)
        elif has_inline:
            q = parse_prior(r.inline, n, "%s, prior of %s" % (where, r.name))
        elif has_field:
            q = parse_prior(pri[r.name], n, "%s, priors.%s" % (where, r.name))
        else:
            q = parse_prior([0.0] * n, n, "")
            zeroPrior.append(r.name)
        b0[r.idx] = q.mean
        bdist[r.idx] = q.dist
        ba[r.idx] = q.a
        bb[r.idx] = q.b

    # random coefficients
    rdist = np.zeros(P, dtype=int)
    rsign = np.ones(P)
    s0 = np.zeros(P)
    sdist = np.zeros(P, dtype=int)
    sa = np.zeros(P)
    sb = np.zeros(P)
    has_random = _has(mdl, "random")
    if ty == "mnl":
        if has_random:
            raise DceError("spec:random", "%s is of type mnl but lists random parameters. Set type to 'rp' or 'rppanel'.", where)
    else:
        if not has_random or not isinstance(mdl["random"], dict):
            raise DceError("spec:random", "%s is of type %s and needs random: a struct parameter -> distribution, e.g. 'normal(0.3)'.", where, ty)
        names = [r.name for r in reg]
        for fb, raw in mdl["random"].items():
            if fb not in names:
                raise DceError("spec:random", "%s: random.%s does not match a parameter. Parameters: %s.", where, fb, ", ".join(names))
            r = reg[names.index(fb)]
            q = parse_prior(raw, r.idx.size, "%s, random.%s" % (where, fb), True)
            rdist[r.idx] = q.rdist
            rsign[r.idx] = q.rsign
            s0[r.idx] = q.mean
            sdist[r.idx] = q.dist
            sa[r.idx] = q.a
            sb[r.idx] = q.b
    ridx = np.flatnonzero(rdist > 0)
    # correlated normal prior: its coefficients become Bayesian, with the standard deviations of the matrix as
    # their own, and draws.draws ties their draws together
    pcov, pcov_note = _prior_covariance(mdl, where, parNames, parBase, ridx, bdist, sdist)
    if pcov is not None:
        k = pcov.par[~pcov.spread]
        bdist[k] = 1
        ba[k] = b0[k]
        bb[k] = pcov.sd[~pcov.spread]
        k = pcov.par[pcov.spread]
        sdist[k] = 1
        sa[k] = s0[k]
        sb[k] = pcov.sd[pcov.spread]
    T = len(tAlt)
    tCol_a = np.asarray(tCol, dtype=int).reshape(T, 3)
    st = str(_getf(mdl, "stat", "mean")).lower()
    if st not in ("mean", "median", "fixed"):
        raise DceError("spec:stat", "%s: stat must be 'mean', 'median' or 'fixed' (how Bayesian prior draws are summarised).", where)
    isBayes = bool(np.any(bdist > 0) or np.any(sdist[ridx] > 0))
    if not isBayes:
        st = "fixed"
    # a lognormal coefficient without a prior is not zero: the mean of the underlying normal is
    is_ln = [bool(np.any(rdist[next(r for r in reg if r.name == nm).idx] == 2)) for nm in zeroPrior]
    # Size of the regressor behind every parameter: its largest absolute value over the levels (for a lognormal
    # coefficient times the mean of the coefficient, through which its parameters move the utility). With it
    # logdet tells a parameter without information from one whose attribute is only measured in large units.
    xs = np.zeros(P)
    for t in range(T):
        v = abs(tConst[t])
        for f in range(tNF[t]):
            v = v * np.max(np.abs(tTab[t][f]))
        xs[tPar[t]] = max(xs[tPar[t]], v)
    ln = rdist == 2
    xs[ln] = xs[ln] * np.exp(b0[ln] + s0[ln] ** 2 / 2)
    xs[~(xs > 0) | ~np.isfinite(xs)] = 1
    Pt = P + ridx.size
    name = _getf(mdl, "name", "M%d" % (m + 1))
    return Model(
        name=str(name), type=ty, J=J, P=P, parNames=parNames, parBase=parBase, T=T,
        tAlt=np.asarray(tAlt, dtype=int), tPar=np.asarray(tPar, dtype=int), tConst=np.asarray(tConst, dtype=float),
        tNF=np.asarray(tNF, dtype=int), tCol=tCol_a, tTab=tTab,
        colTerms=[np.flatnonzero(np.any(tCol_a == k, axis=1)) for k in range(ctx.K)],
        b0=b0, bdist=bdist, ba=ba, bb=bb, rdist=rdist, rsign=rsign, s0=s0, sdist=sdist, sa=sa, sb=sb,
        ridx=ridx, Pr=int(ridx.size), Pt=int(Pt),
        thNames=parNames + ["sd(%s)" % parNames[i] for i in ridx], thBase=parBase + [parBase[i] for i in ridx],
        isBayes=isBayes, stat=st, reg=reg,
        zeroPrior=[z for z, q in zip(zeroPrior, is_ln) if not q], zeroPriorLn=[z for z, q in zip(zeroPrior, is_ln) if q],
        eff=np.ones(Pt, dtype=bool), exMode="nuisance", Peff=int(Pt), xs=np.concatenate([xs, xs[ridx]]), lap=None,
        pcov=pcov, pcovNote=pcov_note, statGiven=_has(mdl, "stat"))


def _square_matrix(x: Any) -> Optional[np.ndarray]:
    """A JSON value that MATLAB reads as a numeric matrix, as an array; None for anything else (text, lists of unequal length)."""
    if is_number(x):
        return np.asarray([[float(x)]])
    if not isinstance(x, (list, tuple)) or len(x) == 0:
        return None
    if not isinstance(x[0], (list, tuple)):
        x = [[v] for v in x]                                # a list of numbers is a column
    if not all(isinstance(r, (list, tuple)) and len(r) == len(x[0]) and all(is_number(v) or v is None for v in r) for r in x):
        return None
    return np.asarray([[math.nan if v is None else float(v) for v in r] for r in x], dtype=float)


def _prior_covariance(mdl: dict, where: str, parNames: list, parBase: list, ridx: np.ndarray, bdist: np.ndarray, sdist: np.ndarray):
    """Multivariate normal prior of some parameters of a model (priorCovariance in dd_compile): (Pcov or None, note).

    ``priorCovariance`` has the fields names and matrix. Its means are the
    entries of priors (for a spread, of random), which must be plain numbers
    there. Parameters with variance zero are left out: they stay fixed.
    """
    given = mdl.get("priorCovariance")
    if is_empty(given):
        return None, ""
    ident = "spec:priorCovariance"
    fld = where + ", priorCovariance"
    if isinstance(given, (list, tuple)) and len(given) == 1:
        given = given[0]
    if not isinstance(given, dict) or "names" not in given or "matrix" not in given:
        raise DceError(ident, "%s must be a struct with the fields names (parameters of the model) and matrix (their covariance matrix, "
                       "rows and columns in the order of names).", fld)
    _check_fields(given, ["names", "matrix"], fld)
    names = given["names"]
    if not (isinstance(names, str) or (isinstance(names, (list, tuple)) and any(not (is_number(v) or is_bool(v)) for v in names))):
        raise DceError(ident, "%s: names must be a list of parameter names.", fld)
    names = to_cellstr(names, fld + ": names")
    n = len(names)
    V = _square_matrix(given["matrix"])
    if V is None or V.shape != (n, n) or not np.all(np.isfinite(V)):
        raise DceError(ident, "%s: matrix must be a %d-by-%d matrix of finite numbers, one row and one column for each of the %d names.", fld, n, n, n)
    if len(set(names)) < n:
        raise DceError(ident, "%s: a name is listed twice.", fld)
    P = len(parNames)
    th = parNames + ["sd(%s)" % parNames[i] for i in ridx]
    for nm in names:
        if nm not in th:
            hint = ""
            if nm in parBase:
                hint = " %s has one coefficient for each level: %s." % (nm, ", ".join(p for p, b in zip(parNames, parBase) if b == nm))
            elif nm.startswith("sd("):
                hint = " A spread is written sd(coefficient) and exists only for the random coefficients of the model."
            raise DceError(ident, "%s: '%s' is not a parameter of this model.%s Parameters: %s.", fld, nm, hint, ", ".join(th))
    t = np.asarray([th.index(nm) for nm in names], dtype=int)
    order = np.argsort(t, kind="stable")
    t = t[order]
    names = [names[i] for i in order]
    V = V[np.ix_(order, order)]
    spread = t >= P
    par = t.copy()
    par[spread] = np.asarray(ridx, dtype=int)[t[spread] - P]
    own = np.where(spread, sdist[par] > 0, bdist[par] > 0)
    if own.any():
        raise DceError(ident, "%s: %s also has a prior distribution of its own, N(...) or U(...), in priors or random. A parameter has one prior "
                       "distribution: write its mean as a plain number there and leave the variance to the matrix, or take it out of names.",
                       fld, ", ".join(nm for nm, q in zip(names, own) if q))
    v = np.diag(V).copy()
    if np.any(v < 0):
        raise DceError(ident, "%s: the variance of %s is negative.", fld, ", ".join(nm for nm, q in zip(names, v) if q < 0))
    s = np.sqrt(v)
    ss = np.outer(s, s)
    excess = np.abs(V - V.T) - 1e-8 * ss
    if np.any(np.abs(V - V.T) > 1e-8 * ss):
        i2, i1 = divmod(int(np.argmax(excess.ravel(order="F"))), n)
        raise DceError(ident, "%s: matrix is not symmetric (the covariance of %s and %s is %.8g in one place and %.8g in the other).",
                       fld, names[i1], names[i2], V[i1, i2], V[i2, i1])
    V = (V + V.T) / 2
    pos = v > 0
    # A parameter without variance is taken out of the matrix below, so the covariances in its row are looked at here:
    # with a variance of zero they must all be zero, otherwise the matrix as it was given is not a covariance matrix.
    lone = np.flatnonzero(~pos & np.any(V != 0, axis=0))
    if lone.size:
        k = int(lone[0])
        j = int(np.argmax(np.abs(V[k])))
        raise DceError(ident, "%s: matrix is not a covariance matrix: %s has the variance 0 and the covariance %.6g with %s. A parameter "
                       "without variance has a row and a column of zeros. Check that all of the matrix was copied, in the order of names.",
                       fld, names[k], V[k, j], names[j])
    if not pos.any():
        return None, ""
    # positive semidefinite? Judged on the correlations, so that the units of the attributes do not matter.
    note = ""
    at = np.ix_(pos, pos)
    Rm = V[at] / ss[at]
    Rm = (Rm + Rm.T) / 2
    lowest = float(np.linalg.eigvalsh(Rm)[0])
    if lowest < -1e-6:
        off = np.abs(Rm) - np.eye(Rm.shape[0])
        flat = off.ravel(order="F")
        ix = int(np.argmax(flat))
        hint = ""
        if flat[ix] > 1:
            pn = [nm for nm, q in zip(names, pos) if q]
            i2, i1 = divmod(ix, Rm.shape[0])
            hint = " The covariance of %s and %s is larger than the product of their standard deviations." % (pn[i1], pn[i2])
        raise DceError(ident, "%s: matrix is not a covariance matrix: it is not positive semidefinite (smallest eigenvalue of the correlation "
                       "matrix %.3g).%s Check that all of it was copied, in the order of names, and with enough digits.", fld, lowest, hint)
    if lowest < -1e-12:
        # indefinite by rounding (a matrix copied with few digits): the negative eigenvalues of the correlation matrix
        # are set to zero and the diagonal is scaled back to one, which keeps the variances
        e, Q = np.linalg.eigh(Rm)
        Rm = (Q * np.maximum(e, 0)) @ Q.T
        Rm = (Rm + Rm.T) / 2
        d = np.sqrt(np.diag(Rm))
        V[at] = Rm / np.outer(d, d) * ss[at]
        note = ("priorCovariance was not positive semidefinite, by a rounding error (smallest eigenvalue of its correlation matrix %.2g); "
                "negative eigenvalues were set to zero and the variances kept." % lowest)
    if not pos.all():
        # a parameter without variance is fixed; the matrix has no information on it
        names = [nm for nm, q in zip(names, pos) if q]
        par, spread, V, s = par[pos], spread[pos], V[at], s[pos]
    m = s.size
    L = np.zeros((m, m))
    for j in range(m):
        # Cholesky without pivoting; a direction without variance (singular matrix) gets a zero column
        d = V[j, j] - np.sum(L[j, :j] ** 2)
        if d > 1e-12 * V[j, j]:
            L[j, j] = math.sqrt(d)
            for i in range(j + 1, m):
                L[i, j] = (V[i, j] - np.dot(L[i, :j], L[j, :j])) / L[j, j]
    return Pcov(names=names, par=par, spread=spread, V=V, sd=s, L=L), note


_HEAD = re.compile(r"([A-Za-z][A-Za-z0-9_]*)\.(dummy|effects|linear|d|e)\Z")
_ATTR = re.compile(r"[A-Za-z][A-Za-z0-9_]*\Z")


def parse_utility(text: Any, where: str) -> list:
    """The terms of a utility string (parseUtility): a sum of parameter[.coding][[prior]] * attribute * ..."""
    if not isinstance(text, str):
        if is_number(text) and text == 0:
            return []
        raise DceError("spec:utility", "%s: cannot read '%s'. A term is parameter[.dummy|.effects][[prior]] * attribute * ..., "
                       "terms are joined by +, and negative effects are written as negative priors.", where, str(text))
    text = text.strip()
    if text == "" or text == "0":
        return []
    terms = []
    for part in _split_top(text, "+"):
        part = part.strip()
        if part == "":
            raise DceError("spec:utility", "%s: empty term in '%s'.", where, text)
        fac = [f.strip() for f in _split_top(part, "*")]
        head = fac[0]
        t = Term(par="")
        ok = True
        ib = head.find("[")
        if ib >= 0:
            ok = head.endswith("]")
            if ok:
                t.prior = head[ib + 1:-1].strip()
                head = head[:ib].strip()
        tk = _HEAD.match(head)
        if tk:
            t.par = tk.group(1)
            t.coding = {"dummy": "dummy", "d": "dummy", "effects": "effects", "e": "effects", "linear": "linear"}[tk.group(2)]
        elif isvarname(head):
            t.par = head
        else:
            ok = False
        if not ok:
            raise DceError("spec:utility", "%s: cannot read '%s'. A term is parameter[.dummy|.effects][[prior]] * attribute * ..., "
                           "terms are joined by +, and negative effects are written as negative priors.", where, part)
        for f in fac[1:]:
            if not _ATTR.match(f):
                raise DceError("spec:utility", "%s: '%s' in term '%s' is not an attribute name.", where, f, part)
            t.attrs.append(f)
        terms.append(t)
    return terms


def _split_top(text: str, delim: str) -> list:
    depth = 0
    parts = []
    st = 0
    for i, ch in enumerate(text):
        if ch in "[(":
            depth += 1
        elif ch in "])":
            depth -= 1
        elif ch == delim and depth == 0:
            parts.append(text[st:i])
            st = i + 1
    parts.append(text[st:])
    return parts


# ============================================================================ dominance
def _compile_dominance(opt: Any, U1: list, C: Compiled, ctx: _Ctx):
    from .betas import beta0

    dom: list = []
    notes: list = []
    J = ctx.J
    explicit: list = []
    if is_bool(opt) or is_number(opt) or (isinstance(opt, (list, tuple)) and len(opt) > 0
                                          and all(is_bool(q) or is_number(q) for q in opt)):
        if isinstance(opt, (list, tuple)) and len(opt) != 1:
            raise DceError("spec:dominance", "spec.dominance must be 'auto', true, false or a list of names of alternatives.")
        mode = "on" if _scalar(opt) else "off"
    elif isinstance(opt, str):
        mode = opt.lower()
        if mode not in ("auto", "on", "off"):
            raise DceError("spec:dominance", "spec.dominance must be 'auto', true, false or a list of alternatives.")
    else:
        explicit = to_cellstr(opt, "spec.dominance")
        for e in explicit:
            _must_be_alt(e, ctx.alts, "spec.dominance")
        mode = "list"
    if mode == "off":
        return dom, notes
    # structural signature of each alternative in model 1
    hasCol = np.any(ctx.colIndex >= 0, axis=1)
    sig = ["+".join(sorted("%s.%s*%s" % (t.par, t.coding, "*".join(t.attrs)) for t in U1[j])) for j in range(J)]
    pairs = []
    for a in range(J - 1):
        for b in range(a + 1, J):
            if mode == "list":
                # named alternatives: also one whose levels are all fixed (a status quo) against a designed one
                take = ctx.alts[a] in explicit and ctx.alts[b] in explicit and (hasCol[a] or hasCol[b])
            else:
                take = hasCol[a] and hasCol[b] and sig[a] == sig[b] and np.array_equal(ctx.colIndex[a] >= 0, ctx.colIndex[b] >= 0)
            if take:
                pairs.append((a, b))
    if not pairs:
        if mode == "on":
            raise DceError("spec:dominance", "Dominance checks were requested, but no two designed alternatives share the same attributes.")
        elif mode == "list":
            notes.append("Dominance: not checked; among %s no two alternatives have attributes that vary in the design." % ", ".join(explicit))
        else:
            notes.append("Dominance: not checked (no two designed alternatives have the same utility structure).")
        return dom, notes
    Mm = C.model[0]
    b0 = beta0(Mm)                  # a lognormal coefficient is ranked by its own value, not by the mean of the underlying normal
    interact = False
    unknown: list = []
    for a, b in pairs:
        # every attribute counts, also one that is fixed in one of the two or in both (at the same level in both
        # it makes no difference), and one that only one of them has: it adds nothing to the utility of the other
        va = _fixed_levels(ctx, a, U1[b])
        vb = _fixed_levels(ctx, b, U1[a])
        ia = np.flatnonzero((ctx.has[a] | ctx.has[b]) & ~(va == vb))
        own = [i for i in ia if ctx.has[a, i] != ctx.has[b, i]]
        # the alternative whose utility lacks it has a fixed level of it
        shown = [i for i in own if _has_fixed(ctx, b if ctx.has[a, i] else a, i)]
        own = [i for i in own if i not in shown]
        if shown:
            notes.append("Dominance: %s and %s are compared on %s, although the utility of one of them does not use it: its fixed level "
                         "is valued with the coefficients of the other." % (ctx.alts[a], ctx.alts[b], ", ".join(ctx.attrNames[i] for i in shown)))
        if own:
            notes.append("Dominance: only one of %s and %s has %s; in the comparison such an attribute adds nothing to the utility "
                         "of the other alternative." % (ctx.alts[a], ctx.alts[b], ", ".join(ctx.attrNames[i] for i in own)))
        d = Dom(a=a, b=b, ka=ctx.colIndex[a, ia].copy(), kb=ctx.colIndex[b, ia].copy(), va=va[ia].copy(), vb=vb[ia].copy(),
                ua=[], ub=[], comp=np.zeros(ia.size, dtype=bool))
        for q, i in enumerate(ia):
            if d.ka[q] >= 0:
                ua, c1, i1 = _partial_utility(Mm, b0, a, int(d.ka[q]), int(C.L[d.ka[q]]))
            else:
                # an attribute that a's utility does not use is valued with the coefficients of b
                ua, c1, i1 = _fixed_utility(Mm, b0, U1[a if ctx.has[a, i] else b], ctx.attrNames[i], d.va[q], ctx.BASE)
            if d.kb[q] >= 0:
                ub, c2, i2 = _partial_utility(Mm, b0, b, int(d.kb[q]), int(C.L[d.kb[q]]))
            else:
                ub, c2, i2 = _fixed_utility(Mm, b0, U1[b if ctx.has[b, i] else a], ctx.attrNames[i], d.vb[q], ctx.BASE)
            d.ua.append(ua)
            d.ub.append(ub)
            d.comp[q] = c1 or c2
            interact = interact or i1 or i2
            if not d.comp[q]:
                unknown.append(ctx.attrNames[i])
        dom.append(d)
    pn = ["%s-%s" % (ctx.alts[d.a], ctx.alts[d.b]) for d in dom]
    notes.append("Dominance: a task with a dominated or identical alternative breaks the constraints, for %s "
                 "(ranking from the prior means of model 1)." % ", ".join(pn))
    if unknown:
        notes.append("Dominance: zero priors give no ranking for %s; tasks that differ on these attributes are never treated as dominated."
                     % ", ".join(_stable_union(unknown, [])))
    if interact:
        notes.append("Dominance: interaction terms are ignored in the ranking (main effects only).")
    return dom, notes


def _partial_utility(Mm: Model, b0: np.ndarray, j: int, k: int, L: int):
    u = np.zeros(L)
    comp = False
    interact = False
    for t in np.flatnonzero((Mm.tAlt == j) & np.any(Mm.tCol == k, axis=1)):
        if Mm.tNF[t] == 1:
            u = u + b0[Mm.tPar[t]] * Mm.tConst[t] * Mm.tTab[t][0]
            comp = comp or b0[Mm.tPar[t]] != 0
        else:
            interact = True
    return u, bool(comp), interact


def _fixed_levels(ctx: _Ctx, j: int, other: list) -> np.ndarray:
    """Level of every attribute that is fixed in alternative j; NaN for those that vary.

    An attribute that j does not have counts as the level at which it adds
    nothing to the utility of the other alternative (its terms in model 1): 0,
    or the base level with dummy coding. NaN if there is no such level.
    """
    v = np.full(len(ctx.attrNames), np.nan)
    alt = ctx.alts[j]
    for i in np.flatnonzero(ctx.colIndex[j] < 0):
        a = ctx.attrNames[i]
        if alt in ctx.FX and a in ctx.FX[alt]:
            v[i] = ctx.FX[alt][a]       # also a level that the card shows although the utility of j does not use it
            continue
        if ctx.has[j, i]:
            continue                     # a scenario variable never gets here; kept for safety
        z = []
        for t in other:
            if a not in t.attrs:
                continue
            f = t.attrs.index(a)
            z.append(0.0)
            if f == 0 and t.coding == "dummy":
                z[-1] = ctx.BASE[a]
            if f == 0 and t.coding == "effects":
                z[-1] = math.nan
        if z and all(q == z[0] for q in z):
            v[i] = z[0]
    return v


def _has_fixed(ctx: _Ctx, j: int, i: int) -> bool:
    return ctx.alts[j] in ctx.FX and ctx.attrNames[i] in ctx.FX[ctx.alts[j]]


def _fixed_utility(Mm: Model, b0: np.ndarray, terms: list, attr: str, v: float, base: dict):
    """The same as _partial_utility for an attribute that is fixed at level v."""
    u = 0.0
    comp = False
    interact = False
    for t in terms:
        if attr not in t.attrs:
            continue
        if len(t.attrs) > 1:
            interact = True
            continue
        r = next(q for q in Mm.reg if q.name == t.par)
        if r.coding == "linear":
            x = np.asarray([v], dtype=float)
        elif r.coding == "dummy":
            x = (v == r.nb).astype(float)
        else:
            x = (v == r.nb).astype(float) - float(v == base[attr])
        u = u + float(np.dot(x, b0[r.idx]))
        comp = comp or bool(np.any(b0[r.idx] != 0))
    return u, comp, interact


def _mirror_pairs(C: Compiled) -> list:
    """Pairs of alternatives whose columns can be exchanged to detect mirror-image duplicate tasks
    (same attributes with the same level sets, and no attribute that is fixed at different levels in the two)."""
    mp = []
    for a in range(C.J - 1):
        for b in range(a + 1, C.J):
            ia = np.flatnonzero((C.colIndex[a] >= 0) | (C.colIndex[b] >= 0))
            if ia.size == 0 or not np.array_equal(C.colIndex[a, ia] >= 0, C.colIndex[b, ia] >= 0):
                continue
            ka = C.colIndex[a, ia]
            kb = C.colIndex[b, ia]
            same = all(np.array_equal(C.levels[x], C.levels[y]) for x, y in zip(ka, kb))
            if same and any(d.a == a and d.b == b and np.all(d.ka >= 0) and np.all(d.kb >= 0) for d in C.dom):
                mp.append(MirrorPair(ka.copy(), kb.copy()))
    return mp
