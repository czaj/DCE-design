"""Ngene scripts. Port of dce_ngene.m.

``ngene(script)`` reads an Ngene script (the text itself, an ``.ngs`` file,
or an ``.ngd`` file, which carries its script) and returns the specification
that ``design`` and ``evaluate`` use: a plain dict, as a JSON file with the
same content would give it. ``spec['notes']`` lists every place where the
translation had to decide something.

Supported: ``;alts`` (with ``*`` for the dominance and repetition checks),
``;rows``, ``;block``, ``;eff`` with one or several weighted models of type
mnl, rp or rppanel and measure d, a, s (S-error, sample size; ``s(2.58)`` for
another t-ratio) or wtp(name) (C-error of the ratios that ``;wtp = name(...)``
lists), statistic fixed, mean or median, also as a weighted sum of several
measures of one model,
``;model`` with generic and alternative-specific parameters, constants,
fixed, Bayesian (``(n,..)``, ``(u,..)``) and random (``n,..`` and ``u,..``)
priors, dummy and effects coding, interactions, level lists, level
frequencies such as ``(8,8,8)`` or ``(2-4,2-4)``, scenario variables
``x[x]``, single-level (status quo) attributes, ``;cond``, ``;reject``,
``;require``, ``;con``, ``;bdraws``, ``;rdraws``, ``;rep``, ``;start``,
``;fact``, ``;orth`` and stop rules of ``;alg``. Anything else raises an
error that names it, so nothing is dropped silently.

Where Ngene's conventions differ from this toolbox, the translation uses the
toolbox's and says so in the notes:

- constants are part of the efficiency measure (Ngene leaves them out unless
  ``;con`` is given);
- Bayesian priors are integrated over (Ngene evaluates them at their means
  unless ``;eff`` asks for mean or median);
- in panel models a respondent answers one block (Ngene assumes every row);
- several models are each scaled by their own optimum and weighted equally
  (in Ngene the weights of ``;eff`` multiply raw D-errors).

``ngene(script, Emulate=True)`` keeps Ngene's four conventions instead, so
that values can be compared with the ones Ngene reported. In both cases the
base level of a dummy or effects coded attribute is the last level listed,
as in Ngene.

The translation is text processing only; it is the same as MATLAB's, field
for field, note for note and error for error (tests/test_n1_ngene.py: 602
scripts, each with and without Emulate). The functions follow the local
functions of dce_ngene.m one to one.

Not copied from MATLAB:

- where MATLAB stops with an error of its own (no ``dce:`` identifier),
  Python raises a ``dce:`` error or returns the specification and leaves the
  matter to the compiler: alternatives whose names are no identifiers, a range
  without end, a nesting ``;cond`` in a full factorial with ``;rows = all``,
  and with ``Emulate`` a rule on two attributes of one alternative that names
  an unknown attribute or cannot be evaluated with these two alone;
- hexadecimal and complex numbers (``0x1F``, ``2i``), which MATLAB's
  ``str2double`` reads, are no numbers here;
- an unknown option raises ``dce:options:unknown`` (MATLAB: the error of
  ``inputParser``).
"""
from __future__ import annotations

import importlib
import math
import os
import re
from dataclasses import dataclass, field
from types import SimpleNamespace
from typing import Any, Optional

import numpy as np

from . import _matlab
from .errors import DceError
from .expr import compile_expr

# What ;eff can ask for: [weight *] [model] ( type [, measure [, statistic [, rule]]] ).
# A further measure is one more entry of _EFF_MEASURES (the word in the script and the
# criterion of the specification that it selects); the messages list the entries.
_EFF_TYPES = ("mnl", "rp", "rppanel")
_EFF_MEASURES = {"d": "d", "a": "a", "s": "s"}          # and s(t) and wtp(name), see _parse_eff
_EFF_STATS = ("fixed", "mean", "median")
_EFF_RULES = ("rum",)

_UNSUPPORTED = ("fisher", "foldover", "gfim")
_IGNORED = ("store", "prec", "bseed", "rseed", "trimdist", "wtp", "eval")
_KNOWN = ("alts", "rows", "block", "eff", "alg", "model", "cond", "reject", "require", "con", "bdraws", "rdraws", "rep",
          "start", "fact", "rand", "orth", "wtp")

# MATLAB's strtrim removes the characters for which isspace is true (measured in R2026b):
# not the no-break spaces 160, 8199 and 8239, not 133.
_SPACE = "\t\n\x0b\x0c\r\x1c\x1d\x1e\x1f \u1680\u2000\u2001\u2002\u2003\u2004\u2005\u2006\u2008\u2009\u200a\u2028\u2029\u205f\u3000"
_NUMBER = re.compile(r"[+-]?(?:(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?|[iI][nN][fF])\Z")
_LEADING = re.compile(r"[+-]?(?:(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?|inf(?:inity)?|nan)", re.I)
_ALT_ATTR = re.compile(r"([A-Za-z_]\w*)\.([A-Za-z_]\w*)")
_ALT_ATTR_WORD = re.compile(r"\b([A-Za-z_]\w*)\.([A-Za-z_]\w*)")
_CODING = r"(dummy|effects|d|e)"


@dataclass
class _Prop:
    """One property of the script: ``;name(model) = value``."""

    name: str
    model: str
    value: str


@dataclass
class _Eff:
    """One term of ``;eff``."""

    w: float
    name: str
    type: str
    measure: str
    stat: str
    tval: float = 1.96              # the t-ratio of s(t)
    wtp: str = ""                   # the name in wtp(name)


@dataclass
class _Attr:
    """An attribute as the utility functions of all models describe it."""

    name: str
    defs: list = field(default_factory=list)        # its level lists, in the order written
    defAlt: list = field(default_factory=list)      # the alternative of each list
    freq: Optional[dict] = None                     # the first frequency list written
    scenario: bool = False                          # x[x] was used
    copyAlt: list = field(default_factory=list)     # alternatives that use x[x]
    plainAlt: list = field(default_factory=list)    # alternatives that use x without levels
    coded: bool = False                             # dummy or effects coded somewhere


# ============================================================================ the translator
def ngene(script: Any, **options: Any) -> dict:
    """Translate an Ngene script (text or the name of an .ngs / .ngd file) into a specification (dce_ngene).

    Option ``Emulate=True`` keeps Ngene's conventions where they differ from
    the toolbox's (constants outside the criterion, Bayesian priors at their
    means, a respondent answers every row, raw weights of several models).
    The fields of the result are those of SPEC.md, in MATLAB's order, with
    ``notes`` last. Raises ``dce:ngene:unsupported``, ``dce:ngene:syntax``
    and ``dce:ngene:format``.
    """
    emulate = _emulate_option(options)
    if isinstance(script, os.PathLike):
        script = os.fspath(script)
    if not isinstance(script, str):
        raise DceError("ngene:syntax", "The Ngene script must be text or the name of an .ngs or .ngd file.")
    src = script
    folder = ""
    name = "ngene"
    if len(src) < 1000 and _isfile(src):
        folder, name, ext = _fileparts(src)
        if ext.lower() == ".ngd":
            read_ngd = importlib.import_module(".ngd", __package__).read_ngd
            txt = read_ngd(src)[1]
            if not txt:
                raise DceError("ngene:format", "%s contains no script.", src)
        else:
            txt = _read_text(src)
    else:
        txt = src
    notes: list[str] = []
    txt = re.sub(r"\r\n?", "\n", txt)           # CR LF, and CR alone, end a line as LF does (comments run to the end of a line)
    txt = txt.replace("\ufeff", "")
    txt = re.sub(r"(\A|\n)\s*//[^\n]*", r"\1", txt)
    txt = re.sub(r"\?[^\n]*", "", txt)
    cut = txt.find("$")
    if cut >= 0:
        txt = txt[:cut]
    txt = re.sub(r"\Adesign\s*", "", _trim(txt), count=1, flags=re.I)

    # ---- properties
    P = _properties(txt)
    names = [p.name for p in P]
    uniq = sorted(set(names))
    unsupported = [n for n in uniq if n in _UNSUPPORTED]
    if unsupported:
        raise DceError("ngene:unsupported", "Ngene properties not supported by this toolbox: %s.", _props(unsupported))
    # ;wtp is read when ;eff optimises for it; a ;wtp that no measure uses is ignored
    ie = _find(names, "eff")
    uses_wtp = ie is not None and re.search(r"\bwtp\s*\(", P[ie].value, re.I) is not None
    ignored = [n for n in uniq if n in _IGNORED and not (n == "wtp" and uses_wtp)] + [n for n in uniq if n.startswith("format")]
    if ignored:
        notes.append("Ignored Ngene properties: %s (seeds are set with the Seed option; "
                     "an existing design is evaluated with dce_evaluate)." % _props(ignored))
    other = [n for n in uniq if n not in _KNOWN and n not in unsupported and n not in ignored]
    if other:
        raise DceError("ngene:unsupported", "Unknown Ngene properties: %s.", _props(other))

    spec: dict = {"name": name}

    # ---- alternatives
    alts, starred = _alternatives(P, names, notes)
    spec["alternatives"] = alts

    # ---- rows, blocks
    ir = _find(names, "rows")
    if ir is None:
        raise DceError("ngene:syntax", ";rows is missing.")
    rv = _str2double(P[ir].value)
    if "," in P[ir].value:
        rv = math.nan                           # '1,2' is no number of rows, but str2double reads it as 12
    if "fact" in names or "rand" in names:
        spec["type"] = "full"
        if not math.isnan(rv):
            spec["rows"] = _num(rv)
            notes.append("Full factorial with ;rows = %s: a random fraction of that size." % _fmt_d(rv))
        elif _trim(P[ir].value).lower() != "all":
            raise DceError("ngene:syntax", "Cannot read ;rows = %s.", P[ir].value)
    else:
        if math.isnan(rv):
            raise DceError("ngene:unsupported", ";rows = %s is not supported (give the number of choice situations).", P[ir].value)
        spec["rows"] = _num(rv)
    io = _find(names, "orth")
    if io is not None:
        ov = _trim(P[io].value).lower()
        if ov in ("", "sim"):
            spec["type"] = "orthogonal"
        elif ov in ("seq", "seq2"):
            spec["type"] = "orthogonal-sequential"
        else:
            raise DceError("ngene:unsupported", ";orth = %s is not supported (sim and seq are).", P[io].value)
    ib = _find(names, "block")
    if ib is not None:
        bv = _leading_number(P[ib].value)
        if bv is not None and bv > 1:
            spec["blocks"] = _num(bv)
        if "," in P[ib].value:
            notes.append("Blocking options of ;block are replaced by the balanced blocking of dce_block.")

    # ---- efficiency: models, weights, statistics
    if ie is None:
        E = [_Eff(1.0, "", "mnl", "d", "fixed")]
    else:
        E = _parse_eff(P[ie].value)
    # the first measure is the criterion of the specification; a term with another one gets a criterion of its own
    spec["criterion"] = E[0].measure
    for eff in E:
        if eff.tval != 1.96:
            notes.append("The ;eff term with s(%s) asks for a t-ratio of %s. The S-error here is for 1.96: the design that minimises it is "
                         "the same, and the sample sizes for %s are those reported times %s."
                         % (_fmt_g(eff.tval), _fmt_g(eff.tval), _fmt_g(eff.tval), _fmt_g((eff.tval / 1.96) ** 2, "%.3g")))

    # ---- models
    im = [i for i, n in enumerate(names) if n == "model"]
    if not im:
        raise DceError("ngene:syntax", ";model is missing.")
    A: list[_Attr] = []
    constants: list[str] = []
    models: list[dict] = []
    block_of: list[int] = []
    for e, eff in enumerate(E):
        if eff.name == "":
            hit = [i for i in im if P[i].model == ""]
            if not hit and len(im) == 1:
                hit = im
            elif not hit and ie is None:
                # no ;eff (full factorial, orthogonal): the first model describes the attributes
                hit = [im[0]]
                if len(im) > 1:
                    notes.append("No ;eff: of the %d ;model blocks the first (%s) is used." % (len(im), P[im[0]].model))
        else:
            hit = [i for i in im if P[i].model.lower() == eff.name.lower()]
        if len(hit) != 1:
            raise DceError("ngene:syntax", "Cannot match the ;eff term %d to exactly one ;model block.", e + 1)
        again = next((k for k in range(e) if block_of[k] == hit[0]), None)
        block_of.append(hit[0])
        if again is None:
            mdl, cst, nt = _parse_model(P[hit[0]].value, alts, A)
            notes.extend(nt)
            for c in cst:
                if c not in constants:
                    constants.append(c)
        else:
            mdl = dict(models[again])               # several measures of one model: the same ;model block
        mdl["name"] = eff.type.upper() if eff.name == "" else eff.name
        models.append(mdl)
    model_names = [q["name"] for q in models]
    for e, eff in enumerate(E):
        if model_names.count(model_names[e]) > 1:
            models[e]["name"] = "%s-%s" % (model_names[e], eff.measure)       # MNL-d, MNL-s
    # ---- willingness to pay: ;wtp = name(a, b / cost) or name(* / cost)
    decl: list = [None] * len(E)
    for e, eff in enumerate(E):
        if eff.wtp != "":
            decl[e] = _parse_wtp([p for p in P if p.name == "wtp"], eff.wtp, models[e]["parNames"])
    for e in range(len(E)):                         # the other measures of the same model report the same ratios
        src = next((k for k in range(len(E)) if block_of[k] == block_of[e] and decl[k] is not None), None)
        if decl[e] is None and src is not None:
            decl[e] = decl[src]

    # ---- attributes
    _attributes(spec, A)

    # ---- assemble the models
    for e, eff in enumerate(E):
        src_m = models[e]
        m = {"name": src_m["name"], "type": eff.type, "stat": eff.stat, "utility": src_m["utility"], "priors": src_m["priors"]}
        if not src_m["random"]:
            if eff.type != "mnl":
                raise DceError("ngene:syntax", "Model %s is of type %s but has no random parameters.", m["name"], eff.type)
        elif eff.type == "mnl":
            notes.append("Model %s is evaluated as mnl: random parameters enter with their means." % m["name"])
        else:
            m["random"] = src_m["random"]
        if src_m["bayes"] and eff.stat == "fixed":
            if emulate:
                notes.append("Model %s has Bayesian priors, but ;eff does not ask for mean or median: as in Ngene, "
                             "the design is evaluated at the prior means only." % m["name"])
            elif eff.measure in ("c", "s"):
                # the mean of these two measures does not exist for a prior that reaches zero: the median is the default
                m["stat"] = "median"
                notes.append("Model %s has Bayesian priors, but ;eff does not ask for mean or median. Ngene would then "
                             "use only the prior means; here the %s-error is the median over the prior distributions."
                             % (m["name"], eff.measure.upper()))
            else:
                m["stat"] = "mean"
                notes.append("Model %s has Bayesian priors, but ;eff does not ask for mean or median. Ngene would then "
                             "use only the prior means; here the D-error is averaged over the prior distributions." % m["name"])
        if eff.measure != E[0].measure:
            m["criterion"] = eff.measure
        if decl[e] is not None and len(E) > 1:
            m["wtp"] = decl[e]
        models[e] = m
    if len(E) == 1:
        spec["model"] = models[0]
        if decl[0] is not None:
            spec["wtp"] = decl[0]
    else:
        spec["models"] = models
        d_errors = all(eff.measure == "d" for eff in E)
        if emulate:
            # an S-error for another t-ratio is the one for 1.96 times a constant, which goes into the weight
            spec["weights"] = [_num(eff.w * (eff.tval / 1.96) ** 2) for eff in E]
            spec.setdefault("search", {})["Normalize"] = False
            if d_errors:
                notes.append("The weights of ;eff multiply the raw D-errors, as in Ngene.")
            else:
                notes.append("The weights of ;eff multiply the raw values of the measures, as in Ngene.")
        else:
            spec["weights"] = [1] * len(E)
            if d_errors:
                notes.append("The weights of ;eff (%s) multiply raw D-errors in Ngene. Here each model is scaled by its own "
                             "optimum and the models are weighted equally; set spec.weights for another balance."
                             % " ".join(_fmt_g(eff.w) for eff in E))
            else:
                notes.append("The weights of ;eff (%s) multiply the raw values of the measures in Ngene. Here each term is scaled by "
                             "its own optimum and the terms are weighted equally; set spec.weights for another balance."
                             % " ".join(_fmt_g(eff.w) for eff in E))

    # ---- constants in the criterion
    if "con" not in names and constants:
        if emulate:
            spec["constants"] = False
            notes.append("No ;con: as in Ngene, the constants (%s) are estimated but left out of the efficiency measure."
                         % ", ".join(constants))
        else:
            notes.append("No ;con: Ngene would leave the constants (%s) out of the efficiency measure; here they are part of it "
                         "(set spec.constants = false to leave them out)." % ", ".join(constants))

    # ---- constraints
    given = list(spec["frequency"]) if "frequency" in spec else []
    rej: list[str] = []
    for i in (i for i, n in enumerate(names) if n == "cond"):
        for item in _split_top(P[i].value, ","):
            it = _trim(re.sub(r"fractional\s*=\s*[\d\.]+\s*%?", "", item, flags=re.I))
            if it == "":
                continue
            tk = re.match(r"if\s*\((.*)\)\Z", it, re.I | re.S)
            if tk is None:
                raise DceError("ngene:syntax", "Cannot read the ;cond item '%s'.", it)
            ab = _split_top(tk.group(1), ",")
            if len(ab) != 2:
                raise DceError("ngene:syntax", "A ;cond item needs if(condition, consequence): '%s'.", it)
            rej.append("(%s) & ~(%s)" % (_conv_expr(ab[0]), _conv_expr(ab[1])))
            # a consequence that restricts one attribute to some of its levels nests
            # that attribute in another; as in Ngene it then loses exact level balance
            nest = re.match(r"\w+\.(\w+)\s*(?:=|<>|<=|>=|<|>)\s*(?:\[[^\]]*\]|[-+]?[\d\.]+)\Z", _trim(ab[1]), re.S)
            if nest is not None:
                _nested_bounds(spec, notes, nest.group(1),
                               ";cond restricts %s to some of its levels depending on another attribute; ")
    for i in (i for i, n in enumerate(names) if n == "reject"):
        for item in _split_top(P[i].value, ","):
            if _trim(item) != "":
                rej.append(_conv_expr(item))
    attr_all = list(spec["attributes"])
    if rej:
        spec["reject"] = [_canon_names(e, alts, attr_all) for e in rej]
    req: list[str] = []
    for i in (i for i, n in enumerate(names) if n == "require"):
        for item in _split_top(P[i].value, ","):
            if _trim(item) != "":
                req.append(_conv_expr(item))
    if req:
        spec["require"] = [_canon_names(e, alts, attr_all) for e in req]
    if starred:
        # A star on an alternative whose utility has no attribute (a constant only, as a status quo often is)
        # gives Ngene nothing to compare. In a dominance list of this toolbox such an alternative would count as
        # dominating every alternative that is at or below the base level on all of its attributes.
        used: list[str] = []
        for a in A:
            used += list(a.defAlt) + list(a.plainAlt) + list(a.copyAlt)
        bare = [x for x in starred if x not in used]
        if bare:
            notes.append("%s: starred in ;alts, but its utility has no attribute, so there is nothing to compare it on; it is left out of "
                         "the dominance check, as in Ngene." % ", ".join(bare))
            starred = [x for x in starred if x in used]
    if not starred:
        spec["dominance"] = False
        if emulate:
            spec["mirror"] = False
    else:
        spec["dominance"] = list(starred)

    # ---- algorithm and draws
    il = _find(names, "alg")
    if il is not None:
        v = P[il].value.lower()
        if "neldermead" in v or re.match(r"\s*all(?!\w)", v) is not None or "eval(" in v:      # MATLAB: '^\s*all\>'
            raise DceError("ngene:unsupported", ";alg = %s is not supported.", P[il].value)
        if "mfed" in v:
            spec["balance"] = "none"
            notes.append(";alg = mfederov does not keep level balance: spec.balance is set to 'none'. "
                         "Add spec.frequency bounds if needed.")
        tk = re.search(r"total\s*\(\s*([\d\.]+)\s*(secs?|mins?|iterations?)", v)
        if tk is not None and not tk.group(2).startswith("iter"):
            tmax = _str2double(tk.group(1))
            if tk.group(2).startswith("min"):
                tmax = tmax * 60
            spec.setdefault("search", {})["MaxTime"] = _num(tmax)
        notes.append("The search settings of ;alg are replaced by the multi-start swap search of this toolbox (it stops by itself).")
    _draws_option(spec, notes, P, names, "bdraws", "BayesDraws")
    _draws_option(spec, notes, P, names, "rdraws", "RandomDraws")
    ip = _find(names, "rep")
    if ip is not None:
        # fewer than 8000 simulated respondents make the panel criterion too noisy to optimise
        rep = _str2double(P[ip].value)
        spec.setdefault("search", {})["EvalPanelRespondents"] = _num(8000.0 if math.isnan(rep) else max(8000.0, rep))
    if emulate and "reject" in spec and "cond" in names and spec.get("balance") != "none":
        _joint_balance(spec, notes, given)
    if any(eff.type == "rppanel" for eff in E):
        if emulate:
            spec["panelUnit"] = "design"
            notes.append("Panel mixed logit: as in Ngene, a respondent is assumed to answer every row. "
                         "Set spec.panelUnit = 'block' to evaluate what respondents actually see.")
        elif "blocks" in spec:
            notes.append("Panel mixed logit: a respondent answers one block (Ngene assumes that a respondent answers every row).")
    ist = _find(names, "start")
    if ist is not None:
        sf = _trim(P[ist].value)
        hit = [c for c in (sf, _fullfile(folder, sf)) if _isfile(c)]
        if not hit:
            notes.append("The starting design '%s' was not found and is not used." % sf)
        else:
            spec["start"] = hit[0]
    spec["notes"] = notes
    return spec


def _emulate_option(options: dict) -> bool:
    emulate = False
    for k, v in options.items():
        if str(k).lower() != "emulate":
            raise DceError("options:unknown", "Unknown option '%s'. Options: %s.", k, "Emulate")
        if isinstance(v, (list, tuple)) and len(v) == 1:
            v = v[0]
        if not (_matlab.is_bool(v) or _matlab.is_number(v)) or (isinstance(v, float) and math.isnan(v)):
            raise DceError("options:value", "Option Emulate must be true or false.")
        emulate = bool(v)
    return emulate


# ============================================================================ properties
def _properties(txt: str) -> list[_Prop]:
    P = []
    for part in _split_top(txt, ";"):
        s = _trim(part)
        if s == "":
            continue
        tk = re.match(r"[A-Za-z]+", s)
        if tk is None:
            raise DceError("ngene:syntax", "Cannot read the property starting with '%s'.", s[:30])
        rest = _trim(s[tk.end():])
        # the script is split at separators outside brackets, and rules are read by
        # their brackets: one that does not match would change what is translated
        _must_balance(rest, tk.group(0).lower())
        mdl = ""
        if rest != "" and rest[0] == "(":
            close = _match_paren(rest, 0)
            mdl = _trim(rest[1:close])
            rest = _trim(rest[close + 1:])
        if rest != "" and rest[0] in "=:":
            rest = _trim(rest[1:])
        P.append(_Prop(tk.group(0).lower(), mdl, rest))
    return P


def _alternatives(P: list[_Prop], names: list[str], notes: list[str]) -> tuple[list[str], list[str]]:
    ia = [i for i, n in enumerate(names) if n == "alts"]
    if not ia:
        raise DceError("ngene:syntax", ";alts is missing.")
    alts: Optional[list[str]] = None
    starred: list[str] = []
    for i in ia:
        v = P[i].value
        if "(" in v:
            raise DceError("ngene:unsupported", "Grouped alternatives in ;alts (Ngene Online syntax) are not supported; mark them with *.")
        a = [_trim(x) for x in _strsplit(v, ",")]
        st = [x != "" and x[-1] == "*" for x in a]
        a = [_trim(x.replace("*", "")) for x in a]
        first = []
        seen = set()
        for k, x in enumerate(a):
            if x.lower() not in seen:
                seen.add(x.lower())
                first.append(k)
        if len(first) < len(a):
            notes.append(";alts lists an alternative more than once (%s); the repeats are dropped." % ", ".join(a))
            a = [a[k] for k in first]
            st = [st[k] for k in first]
        if alts is None:
            alts = a
        elif sorted(alts) != sorted(a):
            raise DceError("ngene:unsupported", "The models list different alternatives in ;alts; this is not supported.")
        for x, s in zip(a, st):
            if s and x not in starred:
                starred.append(x)
    return alts, starred


def _and_list(words) -> str:
    words = list(words)
    return words[0] if len(words) == 1 else ", ".join(words[:-1]) + " and " + words[-1]


def _parse_eff(value: str) -> list[_Eff]:
    """The terms of ``;eff``: weight, model name, type, measure and statistic of each."""
    E = []
    for term in _split_top(value, "+"):
        t = _trim(term)
        op = t.find("(")
        if op < 0 or t[-1] != ")":
            raise DceError("ngene:syntax", "Cannot read the ;eff term '%s'.", t)
        before = _trim(t[:op])
        w = 1.0
        nm = before
        star = before.find("*")
        if star >= 0:
            w = _str2double(before[:star])
            nm = _trim(before[star + 1:])
            if math.isnan(w) or "," in before[:star]:
                raise DceError("ngene:syntax", "Cannot read the weight in the ;eff term '%s'.", t)
        arg = [_trim(x) for x in _strsplit(t[op + 1:-1], ",")]
        ty = arg[0].lower()
        if ty == "imbalance":
            raise DceError("ngene:unsupported", "The ;eff term '%s' is not supported (use spec.frequency for level balance).", t)
        if len(arg) == 1:
            arg.append("d")
        if ty not in _EFF_TYPES:
            raise DceError("ngene:unsupported", "Model type '%s' in ;eff is not supported (%s are).", ty, _and_list(_EFF_TYPES))
        me = arg[1].lower()
        tval = 1.96
        wname = ""
        tk_s = re.match(r"s\s*\(\s*([\d\.]+)\s*\)\Z", me)
        tk_w = re.match(r"wtp\s*\(\s*(\w+)\s*\)\Z", arg[1], re.I)
        if tk_s is not None:                # S-error for another t-ratio than 1.96
            me = "s"
            tval = _str2double(tk_s.group(1))
            if not tval > 0:
                raise DceError("ngene:syntax", "Cannot read the t-ratio in the ;eff term '%s'.", t)
        elif tk_w is not None:              # C-error of the ratios that ;wtp lists under this name
            me = "c"
            wname = tk_w.group(1)
        elif me not in _EFF_MEASURES:
            raise DceError("ngene:unsupported", "Efficiency measure '%s' in ;eff is not supported (d, a, s and wtp(name) are).", me)
        stt = "fixed"
        if len(arg) >= 3:
            stt = arg[2].lower()
            if stt not in _EFF_STATS:
                raise DceError("ngene:unsupported", "Statistic '%s' in ;eff is not supported (%s are).", stt, _and_list(_EFF_STATS))
        if len(arg) >= 4 and arg[3].lower() not in _EFF_RULES:
            raise DceError("ngene:unsupported", "Decision rule '%s' in ;eff is not supported.", arg[3])
        E.append(_Eff(w, nm, ty, _EFF_MEASURES.get(me, me), stt, tval, wname))
    return E


# ============================================================================ ;wtp
def _parse_wtp(Pw: list[_Prop], name: str, par_names: list[str]) -> dict:
    """The ``;wtp`` property called name as the wtp field of a specification: the cost coefficient (the denominator) and
    the coefficients in the numerators (``*`` = all) (parseWtp)."""
    for p in Pw:
        tk = re.match(r"(\w+)\s*\((.*)\)\Z", _trim(p.value), re.S)
        if tk is None:
            raise DceError("ngene:syntax", "Cannot read ;wtp = %s. Write it as name(parameter / cost parameter).", p.value)
        if tk.group(1).lower() != name.lower():
            continue
        num: list[str] = []
        den: list[str] = []
        for item in (_trim(x) for x in _strsplit(tk.group(2), ",")):
            ab = [_trim(x) for x in _strsplit(item, "/")]
            if len(ab) > 2 or any(x == "" for x in ab):
                raise DceError("ngene:syntax", "Cannot read the ratio '%s' in ;wtp = %s.", item, p.value)
            num.append(ab[0])
            if len(ab) == 2:
                den.append(ab[1])
        if not den:
            raise DceError("ngene:syntax", ";wtp = %s names no cost parameter. Write it as name(parameter / cost parameter).", p.value)
        if len({x.lower() for x in den}) > 1:
            raise DceError("ngene:unsupported", ";wtp = %s divides by more than one parameter (%s); one cost parameter is supported.",
                           p.value, ", ".join(sorted(set(den))))
        decl: dict = {"cost": _as_declared(den[0], par_names, p.value)}
        if "*" not in num:
            decl["parameters"] = [_as_declared(x, par_names, p.value) for x in num]
        return decl
    raise DceError("ngene:syntax", ";eff asks for wtp(%s), but no ;wtp = %s(...) defines these ratios.", name, name)


def _as_declared(s: str, par_names: list[str], where: str) -> str:
    """Ngene is not case sensitive: the name of a parameter as the model spells it."""
    hit = next((n for n in par_names if n.lower() == s.lower()), None)
    if hit is None:
        raise DceError("ngene:syntax", ";wtp = %s names %s, which is not a parameter of the model (%s).", where, s, ", ".join(par_names))
    return hit


# ============================================================================ ;model
def _parse_model(body: str, alts: list[str], A: list[_Attr]) -> tuple[dict, list[str], list[str]]:
    """One ``;model`` block: utility texts, priors and random parameters; fills the attribute table A."""
    notes: list[str] = []
    body = re.sub(r"\s+", " ", body)
    mdl: dict = {"utility": {}, "priors": {}, "random": {}, "bayes": False}
    constants: list[str] = []
    seen: dict[str, dict] = {}
    for util in _split_top(body, "/"):
        s = _trim(util)
        if s == "":
            continue
        tk = re.match(r"U\s*\(\s*(\w+)\s*\)\s*=\s*(.*)\Z", s, re.I | re.S)
        if tk is None:
            raise DceError("ngene:syntax", "Cannot read the utility function '%s'.", s[:40])
        alt = tk.group(1)
        ja = [a for a in alts if a.lower() == alt.lower()]
        if not ja:
            raise DceError("ngene:syntax", "U(%s): %s is not listed in ;alts.", alt, alt)
        alt = ja[0]
        if not _matlab.isvarname(alt):
            raise DceError("ngene:unsupported", "Alternative name '%s' is not a valid identifier here (start it with a letter).", alt)
        out = []
        for term in _split_top(tk.group(2), "+"):
            fac = [_trim(x) for x in _split_top(_trim(term), "*")]
            # --- parameter
            head = fac[0]
            prior = ""
            # the coding suffix may also follow the prior: b[0.1|0.2].dummy
            tk0 = re.match(r"(\w+)\s*\[(.*)\]\s*\." + _CODING + r"\Z", head, re.I | re.S)
            if tk0 is not None:
                head = tk0.group(1) + "." + tk0.group(3)
                prior = tk0.group(2)
            else:
                ob = head.find("[")
                if ob >= 0:
                    if head[-1] != "]":
                        raise DceError("ngene:syntax", "Cannot read the parameter '%s'.", head)
                    prior = head[ob + 1:-1]
                    head = _trim(head[:ob])
            coding = ""
            tk2 = re.match(r"(\w+)\." + _CODING + r"\Z", head, re.I)
            if tk2 is not None:
                par = tk2.group(1)
                coding = "dummy" if tk2.group(2)[0].lower() == "d" else "effects"
            elif re.match(r"\w+\Z", head) is not None:
                par = head
            else:
                raise DceError("ngene:unsupported", "Parameter syntax '%s' is not supported.", fac[0])
            # Ngene is not case sensitive: keep the first spelling of each name
            key = par.lower()
            if key in seen:
                par = seen[key]["name"]
                if coding == "":
                    coding = seen[key]["coding"]
            else:
                if not _matlab.isvarname(par):
                    raise DceError("ngene:unsupported", "Parameter name '%s' is not a valid identifier here (start it with a letter).", par)
                seen[key] = {"name": par, "coding": coding, "prior": ""}
            if prior != "" and seen[key]["prior"] != "":
                # in Ngene the prior of a parameter is the one given where it appears first
                if prior.replace(" ", "").lower() != seen[key]["prior"].replace(" ", "").lower():
                    notes.append("Parameter %s has two priors, [%s] and [%s]; as in Ngene, the first one is used."
                                 % (par, seen[key]["prior"], prior))
            elif prior != "":
                seen[key]["prior"] = prior
                pv, rv, is_bayes = _conv_prior(prior, par)
                mdl["priors"][par] = pv
                if rv is not None:
                    mdl["random"][par] = rv
                mdl["bayes"] = mdl["bayes"] or is_bayes
            elif par not in mdl["priors"] and len(fac) == 1:
                mdl["priors"][par] = 0
            # --- attributes
            txt = par if coding == "" else par + "." + coding
            if len(fac) == 1:
                constants.append(par)
            for f in range(1, len(fac)):
                an, lev, frq, is_copy = _parse_attr(fac[f])
                ix = next((k for k, a in enumerate(A) if a.name.lower() == an.lower()), None)
                if ix is None:
                    if not _matlab.isvarname(an):
                        raise DceError("ngene:unsupported", "Attribute name '%s' is not a valid identifier here (start it with a letter).", an)
                    A.append(_Attr(an))
                    ix = len(A) - 1
                a = A[ix]
                an = a.name
                if is_copy:
                    a.scenario = True
                    a.copyAlt.append(alt)
                elif not lev:
                    a.plainAlt.append(alt)
                else:
                    a.defs.append(lev)
                    a.defAlt.append(alt)
                    if frq is not None and a.freq is None:
                        a.freq = frq
                if f == 1 and coding != "":
                    a.coded = True
                txt = txt + "*" + an
            out.append(txt)
        mdl["utility"][alt] = " + ".join(out)
    # parameters that never received a prior default to zero in the compiler
    mdl["parNames"] = [q["name"] for q in seen.values()]
    return mdl, constants, notes


def _parse_attr(s: str) -> tuple[str, Optional[list], Optional[dict], bool]:
    """One attribute of a utility term: its name, level list, level frequencies, and whether it is the copy x[x]."""
    s = _trim(s)
    lev: Optional[list] = None
    frq: Optional[dict] = None
    is_copy = False
    tk = re.match(r"\w+", s)
    if tk is None:
        raise DceError("ngene:syntax", "Cannot read the attribute '%s'.", s)
    an = tk.group(0)
    rest = _trim(s[len(an):])
    if rest == "":
        return an, lev, frq, is_copy
    if rest[0] == ".":
        raise DceError("ngene:unsupported", "Attribute modifier in '%s' (.dummy[level], .ref, .piv, .covar) is not supported.", s)
    if rest[0] != "[":
        raise DceError("ngene:syntax", "Cannot read the attribute '%s'.", s)
    cb = rest.find("]")
    if cb < 0:                                   # as MATLAB's empty index: nothing inside, nothing after
        inner, rest = "", ""
    else:
        inner, rest = _trim(rest[1:cb]), _trim(rest[cb + 1:])
    if inner.lower() == an.lower():
        is_copy = True
    elif re.search(r"fcn\s*\(", inner) is not None:
        raise DceError("ngene:unsupported", "Attribute functions (fcn) are not supported: '%s'.", s)
    elif ":" in inner:
        pr = [_str2double(x) for x in _strsplit(inner, ":")]
        if len(pr) != 3 or any(not math.isfinite(x) for x in pr):
            raise DceError("ngene:unsupported", "Continuous attribute levels '%s' are not supported.", s)
        lev = _colon(pr[0], pr[2], pr[1] + 1e-9 * pr[2])       # first:last:step, as Ngene writes a range
    elif re.match(r"[A-Za-z_]\w*\Z", inner) is not None:
        raise DceError("ngene:unsupported", "Attribute '%s' copies another attribute; only the form x[x] (scenario variable) is supported.", s)
    else:
        lev = [_str2double(_trim(x)) for x in _strsplit(inner, ",")]
        if any(math.isnan(x) for x in lev):
            raise DceError("ngene:syntax", "Cannot read the levels in '%s'.", s)
    if rest != "":
        if rest[0] != "(" or rest[-1] != ")":
            raise DceError("ngene:syntax", "Cannot read the level frequencies in '%s'.", s)
        mn, mx = [], []
        for item in (_trim(x) for x in _strsplit(rest[1:-1], ",")):
            r = re.match(r"(\d+)\s*-\s*(\d+|inf)\Z", item, re.I)
            if r is None:
                mn.append(_str2double(item))
                mx.append(mn[-1])
            else:
                mn.append(_str2double(r.group(1)))
                mx.append(1e9 if r.group(2).lower() == "inf" else _str2double(r.group(2)))
        if any(math.isnan(x) for x in mn) or len(mn) != (0 if lev is None else len(lev)):
            raise DceError("ngene:syntax", "The level frequencies in '%s' must give one count or range per level.", s)
        frq = {"min": mn, "max": mx}
    return an, lev, frq, is_copy


def _conv_prior(txt: str, par: str) -> tuple[Any, Any, bool]:
    """Ngene prior text -> priors value and random specification of the toolbox, and whether it is Bayesian."""
    ent = [_trim(x) for x in _split_top(txt, "|")]
    pv: list = []
    rv: list = []
    is_rand = []
    is_bayes = False
    for e in ent:
        if re.match(r"ec\b", e, re.I) is not None:
            raise DceError("ngene:unsupported", "Error components (parameter %s) are not supported.", par)
        if e in ("+", "-"):
            raise DceError("ngene:unsupported", "Sign-only priors (parameter %s) are not supported; give a small value with that sign.", par)
        tk = re.match(r"(n|u)\s*,(.*)\Z", e, re.I | re.S)
        if tk is not None:
            a = [_trim(x) for x in _split_top(tk.group(2), ",")]
            if len(a) != 2:
                raise DceError("ngene:syntax", "Cannot read the random parameter prior '%s' of %s.", e, par)
            if tk.group(1).lower() == "n":
                pv.append(_one_value(a[0]))
                if _str2double(a[1]) == 0:
                    rv.append("fixed")
                    is_rand.append(False)
                else:
                    rv.append("normal(%s)" % a[1])
                    is_rand.append(True)
                is_bayes = is_bayes or "(" in a[0] or "(" in a[1]
            else:
                lo = _str2double(a[0])
                hi = _str2double(a[1])
                if math.isnan(lo) or math.isnan(hi):
                    raise DceError("ngene:unsupported", "A uniform random parameter with Bayesian bounds (%s) is not supported.", par)
                pv.append(_num((lo + hi) / 2))
                rv.append("uniform(%s)" % _fmt_g((hi - lo) / 2, "%.15g"))
                is_rand.append(True)
        else:
            pv.append(_one_value(e))
            rv.append("fixed")
            is_rand.append(False)
            is_bayes = is_bayes or "(" in e
    n = len(ent)
    priors: Any = pv
    if n == 1 and not isinstance(pv[0], str):
        priors = pv[0]
    random: Any = None
    if any(is_rand):
        random = rv[0] if n == 1 else rv
    return priors, random, is_bayes


def _one_value(e: str) -> Any:
    x = _str2double(e)
    if not math.isnan(x) and "," not in e:      # '0,5' is no number here, but str2double reads it as 5
        return _num(x)
    return _trim(e)


# ============================================================================ attributes
def _attributes(spec: dict, A: list[_Attr]) -> None:
    """From the attribute table to attributes, fixed, altLevels, base, frequency and scenario."""
    spec["attributes"] = {}
    scen = []
    for a in A:
        multi = [q for q, d in enumerate(a.defs) if len(d) > 1]
        if not multi:
            if not a.defs:
                raise DceError("ngene:syntax", "Attribute %s has no levels.", a.name)
            spec["attributes"][a.name] = _vec(a.defs[0])
            for q in range(1, len(a.defs)):
                if a.defs[q] != a.defs[0]:
                    _sub(spec, "fixed", a.defAlt[q])[a.name] = _vec(a.defs[q])
        else:
            glob = a.defs[multi[0]]
            spec["attributes"][a.name] = _vec(glob)
            for q, d in enumerate(a.defs):
                if len(d) == 1:
                    _sub(spec, "fixed", a.defAlt[q])[a.name] = _vec(d)
                elif d != glob:
                    _sub(spec, "altLevels", a.defAlt[q])[a.name] = _vec(d)
            if a.coded:
                _sub(spec, "base")[a.name] = _num(glob[-1])
            if a.freq is not None:
                if a.freq["min"] == a.freq["max"]:
                    _sub(spec, "frequency", a.name)["exact"] = _vec(a.freq["min"])
                else:
                    _sub(spec, "frequency", a.name)["min"] = _vec(a.freq["min"])
                    _sub(spec, "frequency", a.name)["max"] = _vec(a.freq["max"])
        if a.scenario:
            # x[x] ties an alternative to the first one that has x. Where x stands
            # without the copy it varies on its own in Ngene.
            free = sorted(set(a.defAlt[1:] + a.plainAlt) - set(a.defAlt[:1] + a.copyAlt))
            if free:
                raise DceError("ngene:unsupported",
                               "%s[%s] gives %s the same level in the alternatives that carry it, but %s uses %s without the copy, "
                               "so that Ngene lets it vary on its own there. Write %s[%s] in every alternative, or give the attribute "
                               "another name where it differs.", a.name, a.name, a.name, ", ".join(free), a.name, a.name, a.name)
            scen.append(a.name)
    if scen:
        spec["scenario"] = scen


# ============================================================================ constraints
def _conv_expr(s: str) -> str:
    """Ngene logical expression -> MATLAB expression understood by the toolbox.

    Ngene evaluates compound comparisons strictly from left to right: 'and'
    does not take precedence over 'or'. In MATLAB & binds tighter than |, so
    whatever stands before an 'and' goes into parentheses when it contains an
    'or'.
    """
    s = _trim(re.sub(r"\s+", " ", s))
    depth = []
    d = 0
    for ch in s:
        d += (ch == "(") - (ch == ")")
        depth.append(d)
    words = [(m.start(), m.end()) for m in re.finditer(r"\b(?:and|or)\b", s, re.I) if depth[m.start()] == 0]
    st = [w[0] for w in words] + [len(s)]
    out = _conv_comparison(s[:st[0]])
    has_or = False
    for i, (a, b) in enumerate(words):
        nxt = _conv_comparison(s[b:st[i + 1]])
        if s[a:b].lower() == "or":
            out = out + " | " + nxt
            has_or = True
        else:
            if has_or:
                out = "(" + out + ")"
                has_or = False
            out = out + " & " + nxt
    return out


def _conv_comparison(s: str) -> str:
    """One comparison: value op value, value = [a,b] or value <> [a,b].

    A value can be a sum or a difference; a set belongs to the whole of it.
    """
    s = _trim(s)
    if s != "" and s[0] == "(" and _match_paren(s, 0) == len(s) - 1:
        return "(" + _conv_expr(s[1:-1]) + ")"
    tk = re.match(r"(.*?)\s*(=|<>)\s*\[([^\]]*)\]\Z", s, re.S)
    if tk is not None:
        vals = [_trim(x) for x in _strsplit(tk.group(3), ",")]
        if tk.group(2) == "=":
            return "(" + " | ".join("%s == %s" % (tk.group(1), v) for v in vals) + ")"
        return "(" + " & ".join("%s ~= %s" % (tk.group(1), v) for v in vals) + ")"
    out = s.replace("<>", "~=")
    return re.sub(r"(?<![<>=~])=(?!=)", "==", out)


def _canon_names(expr: str, alts: list[str], attrs: list[str]) -> str:
    """Ngene is not case sensitive: write alternative.attribute as declared."""
    out = expr
    for m in reversed(list(_ALT_ATTR.finditer(expr))):
        ja = [a for a in alts if a.lower() == m.group(1).lower()]
        ia = [a for a in attrs if a.lower() == m.group(2).lower()]
        if ja and ia:
            out = out[:m.start()] + ja[0] + "." + ia[0] + out[m.end():]
    return out


def _nested_bounds(spec: dict, notes: list[str], name: str, why: str) -> None:
    """Level counts of an attribute in a nesting ;cond rule.

    Between half and one and a half times the balanced count, unless the
    script gives frequencies.
    """
    hit = next((a for a in spec["attributes"] if a.lower() == name.lower()), None)
    if hit is None or len(_levels(spec["attributes"][hit])) < 2 or ("frequency" in spec and hit in spec["frequency"]):
        return
    if "rows" not in spec:
        return                                   # a full factorial without a number of rows: level counts mean nothing
    bal = spec["rows"] / len(_levels(spec["attributes"][hit]))
    lo, hi = float(np.floor(0.5 * bal)), float(np.ceil(1.5 * bal))
    _sub(spec, "frequency")[hit] = {"min": _num(lo), "max": _num(hi)}
    notes.append((why + "its level counts may vary between %s and %s instead of being exactly balanced.")
                 % (hit, _fmt_d(lo), _fmt_d(hi)))


def _joint_balance(spec: dict, notes: list[str], given: list[str]) -> None:
    """Level counts of attributes that ;cond rules tie together, as in Ngene.

    A rule on two attributes of one alternative leaves some combinations of
    their levels out. Ngene's swap algorithm uses the remaining combinations
    equally often, so a level that is part of few combinations is rare: with
    if(a.x = 1, a.z = 1), if(a.x = 2, a.z < 3) and three levels each, x takes
    its levels 3, 6 and 9 times in 18 rows. Other alternatives keep equal
    counts.
    """
    if "rows" not in spec:
        return                                   # a full factorial without a number of rows: level counts mean nothing
    links = []                                   # (alternative, attribute, attribute, rule)
    for expr in spec["reject"]:
        nm = sorted({m.group(1) + "." + m.group(2) for m in _ALT_ATTR_WORD.finditer(expr)})
        if len(nm) == 2:
            a, b = nm[0].split("."), nm[1].split(".")
            if a[0] == b[0]:
                links.append((a[0], a[1], b[1], expr))
    if not links:
        return
    count = []                                   # (attribute, alternative, lo, hi)
    for alt in sorted({k[0] for k in links}):
        here = [k for k in links if k[0] == alt]
        todo = sorted({k[1] for k in here} | {k[2] for k in here})
        while todo:
            grp = [todo[0]]                      # attributes connected through rules
            while True:
                more = [k[1] in grp or k[2] in grp for k in here]
                new = sorted(set(grp) | {k[1] for k, m in zip(here, more) if m} | {k[2] for k, m in zip(here, more) if m})
                if len(new) == len(grp):
                    break
                grp = new
            todo = [t for t in todo if t not in grp]
            if any(g not in spec["attributes"] for g in grp):
                continue                         # no attribute of that name: the compiler reports the rule
            lev = [np.asarray(_levels_of(spec, alt, g), dtype=float) for g in grp]
            if float(np.prod([float(v.size) for v in lev])) > 1e6:
                continue
            n_grp = len(grp)
            D = np.indices([v.size for v in lev]).reshape(n_grp, -1, order="F").T
            ok = np.ones(D.shape[0], dtype=bool)
            ctx = SimpleNamespace(alts=[alt], attrNames=list(grp), FX={}, scen=[], scenCol=np.full(n_grp, -1),
                                  colIndex=np.arange(n_grp).reshape(1, n_grp), levels=lev, K=n_grp)
            alone = True
            for k, m in zip(here, more):
                if m:
                    # the rule is evaluated with the attributes of this alternative alone
                    try:
                        ok &= ~compile_expr(k[3], ctx, "spec.reject")(D, lev)
                    except Exception:
                        alone = False
                        notes.append("The rule '%s' ties attributes of %s, but it cannot be evaluated with these attributes alone "
                                     "(it also uses another name, such as a scenario variable, or it is no valid expression), so the level "
                                     "counts that Ngene would use cannot be worked out. The counts of %s are not changed for it; set "
                                     "spec.frequency if they should differ." % (k[3], alt, ", ".join(grp)))
            if not alone or not ok.any():
                continue                         # nothing is allowed: no counts; the search reports the rules
            n_ok = int(np.count_nonzero(ok))
            for j, g in enumerate(grp):
                if lev[j].size == 1:
                    continue                     # one level in this alternative: no design column, so no counts
                val = lev[j][D[:, j]]
                with np.errstate(all="ignore"):
                    n = np.array([np.float64(spec["rows"]) * np.count_nonzero(ok & (val == v)) / np.float64(n_ok) for v in lev[j]])
                    count.append((g, alt, np.floor(n + 1e-9), np.ceil(n - 1e-9)))
    if not count:
        return
    for g in sorted({c[0] for c in count} - set(given)):
        here_c = [c for c in count if c[0] == g]
        fq = {}                                  # the other alternatives keep equal counts
        for c in here_c:
            fq[c[1]] = {"min": _vec(c[2].tolist()), "max": _vec(c[3].tolist())}
        _sub(spec, "frequency")[g] = fq
        txt = [", ".join(_range_text(p, q) for p, q in zip(c[2], c[3])) for c in here_c]
        for t in dict.fromkeys(txt):
            notes.append(";cond ties %s to another attribute in %s. As in Ngene, the allowed combinations of their levels occur "
                         "equally often, so its levels occur %s times there."
                         % (g, ", ".join(c[1] for c, x in zip(here_c, txt) if x == t), t))


def _levels_of(spec: dict, alt: str, attr: str) -> list:
    v = spec["attributes"][attr]
    if "altLevels" in spec and alt in spec["altLevels"] and attr in spec["altLevels"][alt]:
        v = spec["altLevels"][alt][attr]
    if "fixed" in spec and alt in spec["fixed"] and attr in spec["fixed"][alt]:
        v = spec["fixed"][alt][attr]
    return _levels(v)


def _range_text(p: float, q: float) -> str:
    return _fmt_d(p) if p == q else "%s-%s" % (_fmt_d(p), _fmt_d(q))


def _draws_option(spec: dict, notes: list[str], P: list[_Prop], names: list[str], prop: str, opt: str) -> None:
    i = _find(names, prop)
    if i is None:
        return
    tk = re.match(r"(\w+)\s*\(\s*([\d,\s]+)\)", P[i].value.lower())
    if tk is None:
        return
    n = 1.0
    for x in _strsplit(tk.group(2), ","):
        n = n * _str2double(x)
    # the search needs far fewer draws than the reported values, which use the
    # evaluation draws of the toolbox
    spec.setdefault("search", {})[opt] = _num(max(128.0, 256.0 if math.isnan(n) else min(n, 256.0)))
    if tk.group(1) in ("sobol", "halton"):
        spec["search"]["DrawType"] = tk.group(1)
    else:
        notes.append(";%s = %s: scrambled Sobol draws are used instead." % (prop, P[i].value))


# ============================================================================ text helpers
def _split_top(s: str, delim: str) -> list[str]:
    """Split at the delimiter outside brackets (round and square are not told apart, as in MATLAB)."""
    depth = 0
    parts = []
    st = 0
    for i, ch in enumerate(s):
        if ch in "[(":
            depth += 1
        elif ch in "])":
            depth -= 1
        elif ch == delim and depth == 0:
            parts.append(s[st:i])
            st = i + 1
    parts.append(s[st:])
    return parts


def _must_balance(s: str, prop: str) -> None:
    """Stop when a ( or [ of the property ``prop`` is not closed, or a ) or ] closes nothing or the other kind of bracket (mustBalance)."""
    open_: list[str] = []
    why = ""
    for ch in s:
        if ch in "([":
            open_.append(ch)
        elif ch in ")]":
            want = "(" if ch == ")" else "["
            if not open_:
                why = "a %s closes nothing" % ch
            elif open_[-1] != want:
                why = "a %s is closed by %s" % (open_[-1], ch)
            if why:
                break
            open_.pop()
    if not why and open_:
        why = "a %s is never closed" % open_[-1]
    if not why:
        return
    txt = re.sub(r"\A[=:]\s*", "", _trim(re.sub(r"\s+", " ", s)))
    if len(txt) > 80:
        txt = txt[:77] + "..."
    what = "rule" if prop in ("cond", "reject", "require") else "property"
    raise DceError("ngene:syntax", "The brackets of the ;%s %s '%s' do not match: %s. Nothing is translated, because the %s would be read as "
                   "another one. Correct the brackets in the script.", prop, what, txt, why, what)


def _match_paren(s: str, open_: int) -> int:
    """Index of the ) that closes the ( at ``open_``; -1 when nothing closes it."""
    depth = 0
    for i in range(open_, len(s)):
        if s[i] == "(":
            depth += 1
        elif s[i] == ")":
            depth -= 1
            if depth == 0:
                return i
    return -1


def _trim(s: str) -> str:
    """MATLAB's ``strtrim``."""
    return s.strip(_SPACE)


def _strsplit(s: str, delim: str) -> list[str]:
    """MATLAB's ``strsplit``: repeated delimiters count as one."""
    return re.split("(?:" + re.escape(delim) + ")+", s)


def _find(names: list[str], name: str) -> Optional[int]:
    """The first property of that name (only the first ;rows, ;block, ;eff, ... is read)."""
    return names.index(name) if name in names else None


def _props(names: list[str]) -> str:
    return ", ".join(";" + n for n in names)


def _str2double(s: str) -> float:
    """MATLAB's ``str2double`` for one real number, otherwise NaN.

    As in MATLAB (R2026b), commas are skipped wherever they stand ('0,5' is 5:
    the callers guard against decimal commas), white space around the number
    is ignored, ``inf`` is read without regard to case, and ``1d3`` is no
    number. Not copied: hexadecimal text (``0x1F`` is 31 in MATLAB) and
    complex numbers (``2i``), which are NaN here.
    """
    t = _trim(s.replace(",", ""))
    if _NUMBER.match(t) is None:
        return math.nan
    return float(t)


def _leading_number(s: str) -> Optional[float]:
    """``sscanf(s, '%f', 1)``: the number at the start of the text, or None."""
    m = _LEADING.match(s.lstrip(" \t\n\r\x0b\x0c"))
    if m is None:
        return None
    t = m.group(0).lower()
    if t.lstrip("+-").startswith("inf"):
        return -math.inf if t[0] == "-" else math.inf
    if t.lstrip("+-") == "nan":
        return math.nan
    return float(t)


def _colon(start: float, step: float, stop: float) -> list[float]:
    """MATLAB's ``start:step:stop`` for finite numbers, value for value.

    MATLAB counts the steps with a tolerance and builds the values from both
    ends towards the middle, so that 0:0.1:1 holds 0.7 and not
    0.7000000000000001 (C. Moler, "Floating Point Comparisons", 2014). The
    middle of an odd number of values is the midpoint of the two ends,
    computed as R2026b does (551 ranges of tests/reference/n1/probes.json
    agree bit for bit). The levels of a range, and with them the
    identification of the specification, are then the same numbers in both
    languages.
    """
    if step == 0 or (start < stop and step < 0) or (stop < start and step > 0):
        return []
    tol = 2.0 * np.finfo(float).eps * max(abs(start), abs(stop))
    sig = 1.0 if step > 0 else -1.0
    if start == math.floor(start) and step == 1:
        n = int(math.floor(stop) - start)
    elif start == math.floor(start) and step == math.floor(step):
        q = math.floor(start / step)
        r = start - q * step
        n = int(math.floor((stop - r) / step) - q)
    else:
        n = int(_matlab.mround((stop - start) / step))
        if sig * (start + n * step - stop) > tol:
            n -= 1
    last = start + n * step
    if sig * (last - stop) > -tol:
        last = stop
    out = [0.0] * (n + 1)
    for k in range(n // 2 + 1):
        out[k] = start + k * step
        out[n - k] = last - k * step
    if n % 2 == 0:
        # the midpoint without overflow: half the distance from the start when both ends have the same sign
        out[n // 2] = start + (last - start) / 2 if (start < 0) == (last < 0) else (start + last) / 2
    return out


def _num(x: Any) -> Any:
    """A number as a JSON file would hold it: a whole number as int."""
    if isinstance(x, (float, np.floating)):
        x = float(x)
        if math.isfinite(x) and x == math.floor(x) and abs(x) < 1e15 and not (x == 0 and math.copysign(1.0, x) < 0):
            return int(x)
    return x


def _vec(v: list) -> Any:
    """A numeric row as MATLAB's jsonencode writes it: one element is a scalar."""
    return _num(v[0]) if len(v) == 1 else [_num(x) for x in v]


def _levels(v: Any) -> list:
    return list(v) if isinstance(v, (list, tuple)) else [v]


def _sub(spec: dict, *keys: str) -> dict:
    """The nested dict spec[k1][k2]..., created where it is missing (MATLAB: spec.k1.k2.x = ...)."""
    d = spec
    for k in keys:
        d = d.setdefault(k, {})
    return d


def _fmt_d(x: float) -> str:
    """MATLAB's ``sprintf('%d', x)``: a value that is not a whole number is written in ``%e`` form."""
    x = float(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    if x == math.floor(x) and -2.0 ** 63 <= x < 2.0 ** 63:
        return "%d" % int(x)
    return "%e" % x


def _fmt_g(x: float, fmt: str = "%g") -> str:
    """MATLAB's ``sprintf('%g', x)`` (Inf and NaN are written with capitals)."""
    x = float(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    return fmt % x


# ============================================================================ files
def _isfile(s: str) -> bool:
    try:
        return os.path.isfile(s)
    except (ValueError, OSError):
        return False


def _fileparts(file: str) -> tuple[str, str, str]:
    """MATLAB's ``fileparts``: folder, name, extension (from the last dot of the name)."""
    folder, base = os.path.split(file)
    dot = base.rfind(".")
    if dot < 0:
        return folder, base, ""
    return folder, base[:dot], base[dot:]


def _fullfile(folder: str, name: str) -> str:
    """MATLAB's ``fullfile`` of a folder and a name (the parts are joined, never replaced)."""
    if folder == "" or name == "":
        s = folder + name
    else:
        s = folder + os.sep + name
    if os.sep == "\\":
        s = s.replace("/", "\\")
        s = s[:1] + re.sub(r"\\(?:\.?\\)+", r"\\", s[1:])
    else:
        s = s[:1] + re.sub(r"/(?:\.?/)+", "/", s[1:])
    return s


def _read_text(file: str) -> str:
    """The text of a script file (MATLAB's ``fileread`` detects the encoding: UTF-8, UTF-16 with a mark, else one byte per character)."""
    with open(file, "rb") as f:
        raw = f.read()
    if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
        return raw.decode("utf-16", errors="replace")
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("cp1252", errors="replace")
