"""Constraint expressions (spec.reject, spec.require). Port of compileExpr in private/dd_compile.m.

The expressions are written in MATLAB syntax, because the specification is
shared by both languages. MATLAB compiles them with ``str2func``; here a small
parser builds a tree and evaluates it on numpy arrays. Nothing is passed to
``eval``. Supported, with MATLAB's precedence (lowest first):

    |    &    == ~= < <= > >=    + -    * / .* ./    unary + - ~    ( )
    abs min max mod floor ceil round and or not xor true false

Every operator works task by task. Names are ``alternative.attribute`` or the
name of a scenario variable; a fixed level is a constant.
"""
from __future__ import annotations

import math
import re
from typing import Any, Callable, Sequence

import numpy as np

from . import _matlab
from .errors import DceError

FUNCS = ("abs", "min", "max", "mod", "floor", "ceil", "round", "and", "or", "not", "xor", "true", "false")
_TOKEN = re.compile(r"(\d+\.?\d*(?:[eE][-+]?\d+)?)|(\.\d+(?:[eE][-+]?\d+)?)|([A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z_][A-Za-z0-9_]*)?)")
_OPS = ("==", "~=", "<=", ">=", "&&", "||", ".*", "./", "<", ">", "&", "|", "~", "+", "-", "*", "/", "(", ")", ",", "=")


def as_decimal(v, others=()):
    """A level of a range (0.30000000000000004) as the decimal it stands for (asDecimal in dd_compile).

    v: number or array; others: the other levels of the attribute (they set
    the size of rounding errors). Numbers that are no short decimals stay as
    they are, bit for bit.
    """
    a = np.array(v, dtype=float, ndmin=1).ravel()
    allv = np.concatenate([a, np.asarray(others, dtype=float).ravel()])
    scale = float(np.max(np.abs(allv))) if allv.size else 0.0
    if scale > 0 and math.isfinite(scale):
        dec = 11 - math.floor(math.log10(scale))
        if 0 <= dec <= 22:
            p = 10.0 ** dec
            s = _matlab.mround(a * p) / p
            near = np.abs(a - s) <= 8 * np.spacing(scale)
            a = np.where(near, s, a)
    return a if np.ndim(v) else float(a[0])


class Expression:
    """A compiled constraint: ``f(D, LV)`` gives one true/false value per row of D.

    D: level indices [n, K] (0-based); LV: the levels of every design column.
    """

    def __init__(self, text: str, tree: tuple) -> None:
        self.text = text
        self.tree = tree

    def __call__(self, D: np.ndarray, LV: Sequence[np.ndarray]) -> np.ndarray:
        D = np.asarray(D)
        with np.errstate(all="ignore"):
            r = _eval(self.tree, D, LV)
        r = np.asarray(r)
        if r.ndim == 0:
            r = np.full(D.shape[0], r)
        if r.dtype != bool:
            if np.any(np.isnan(r)):
                raise DceError("spec:constraint", "'%s' gives a value that is not a number for some choice tasks "
                               "(a division of zero by zero?).", self.text)
            r = r != 0
        return r

    def __repr__(self) -> str:
        return "Expression(%r)" % self.text


def compile_expr(expr: str, ctx: Any, where: str) -> Expression:
    """Check and compile one expression (compileExpr).

    ctx has the attributes alts, attrNames, FX (fixed levels), scenCol,
    colIndex, scen, levels, K (see compile.py; indices 0-based, -1 = none).
    Raises ``dce:spec:constraint``; the checks and their order are those of
    MATLAB, so the same expression gives the same error in both languages.
    """
    expr = str(expr)
    refs: dict[tuple[int, int], tuple] = {}
    n_col = 0
    for mt in reversed(list(_TOKEN.finditer(expr))):
        name = mt.group(0)
        if name[0].isdigit() or name[0] == ".":
            continue
        if "." in name:
            a_n, t_n = name.split(".", 1)
            if a_n not in ctx.alts or t_n not in ctx.attrNames:
                raise DceError("spec:constraint", "%s: '%s' is not alternative.attribute. Alternatives: %s. Attributes: %s.",
                               where, name, ", ".join(ctx.alts), ", ".join(ctx.attrNames))
            ja = ctx.alts.index(a_n)
            ia = ctx.attrNames.index(t_n)
            if a_n in ctx.FX and t_n in ctx.FX[a_n]:
                refs[mt.span()] = ("num", float(ctx.FX[a_n][t_n]))
            elif ctx.scenCol[ia] >= 0 and t_n in ctx.scen:
                refs[mt.span()] = ("col", int(ctx.scenCol[ia]))
                n_col += 1
            elif ctx.colIndex[ja, ia] >= 0:
                refs[mt.span()] = ("col", int(ctx.colIndex[ja, ia]))
                n_col += 1
            else:
                raise DceError("spec:constraint", "%s: alternative %s has no attribute %s in the design.", where, a_n, t_n)
        elif name in ctx.scen and ctx.scenCol[ctx.attrNames.index(name)] >= 0:
            refs[mt.span()] = ("col", int(ctx.scenCol[ctx.attrNames.index(name)]))
            n_col += 1
        elif name in FUNCS:
            continue
        else:
            raise DceError("spec:constraint", "%s: unknown name '%s'. Refer to attributes as alternative.attribute "
                           "(scenario variables by name).", where, name)
    rest = _TOKEN.sub("", expr).replace(".*", "*").replace("./", "/")
    if re.search(r"[^\s()&|~=<>+\-*/,]", rest):
        raise DceError("spec:constraint", "%s: unsupported characters in '%s'. Use MATLAB operators: & | ~ == ~= < <= > >= + - * /.",
                       where, expr)
    if n_col == 0:
        raise DceError("spec:constraint", "%s: '%s' does not refer to any design attribute.", where, expr)
    # 20 <= a.cost <= 40 is legal in MATLAB, but compares the result (0 or 1) of the first comparison with 40
    rest = re.sub(r"[<>~=]=|[<>]", "?", expr)
    while True:
        mt = re.search(r"\([^()]*\)", rest)
        part = rest if mt is None else mt.group(0)
        if any(p.count("?") > 1 for p in re.split(r"[&|,]", part)):
            raise DceError("spec:constraint", "%s: '%s' has two comparisons in a row, which MATLAB does not read as one range. "
                           "Write both, as in 20 <= a.cost & a.cost <= 40, or use parentheses.", where, expr)
        if mt is None:
            break
        rest = rest[:mt.start()] + rest[mt.end():]
    try:
        tree = _Parser(expr, refs).parse()
        f = Expression(expr, tree)
        with np.errstate(all="ignore"):
            r = _eval(tree, np.zeros((2, ctx.K), dtype=int), [np.asarray(v, dtype=float) for v in ctx.levels])
    except _SyntaxProblem as err:
        raise DceError("spec:constraint", "%s: cannot evaluate '%s' (%s).", where, expr, str(err)) from None
    if np.shape(r) != (2,):
        raise DceError("spec:constraint", "%s: '%s' must give one true/false value per choice task.", where, expr)
    return f


# ----------------------------------------------------------------------------- parser
class _SyntaxProblem(Exception):
    pass


class _Parser:
    def __init__(self, text: str, refs: dict) -> None:
        self.toks: list[tuple] = []
        i = 0
        while i < len(text):
            ch = text[i]
            if ch.isspace():
                i += 1
                continue
            mt = _TOKEN.match(text, i)
            if mt:
                word = mt.group(0)
                if word[0].isdigit() or word[0] == ".":
                    # a number that was itself taken from a range: the same decimal as the level
                    self.toks.append(("num", float(as_decimal(float(word)))))
                elif mt.span() in refs:
                    self.toks.append(refs[mt.span()])
                else:
                    self.toks.append(("name", word))
                i = mt.end()
                continue
            for op in _OPS:
                if text.startswith(op, i):
                    self.toks.append(("op", op))
                    i += len(op)
                    break
            else:
                raise _SyntaxProblem("unexpected character '%s'" % ch)
        self.pos = 0

    def peek(self, *ops: str) -> bool:
        return self.pos < len(self.toks) and self.toks[self.pos][0] == "op" and self.toks[self.pos][1] in ops

    def take(self) -> tuple:
        if self.pos >= len(self.toks):
            raise _SyntaxProblem("the expression ends too early")
        self.pos += 1
        return self.toks[self.pos - 1]

    def expect(self, op: str) -> None:
        if not self.peek(op):
            raise _SyntaxProblem("'%s' expected" % op)
        self.pos += 1

    def parse(self) -> tuple:
        tree = self.level(0)
        if self.pos < len(self.toks):
            tok = self.toks[self.pos]
            if tok == ("op", "="):
                raise _SyntaxProblem("a single = is an assignment; use == to compare")
            if tok[0] == "op" and tok[1] in ("&&", "||"):
                raise _SyntaxProblem("use & and |, which work task by task, not && and ||")
            raise _SyntaxProblem("unexpected '%s'" % (tok[1],))
        return tree

    _LEVELS = (("|",), ("&",), ("==", "~=", "<", "<=", ">", ">="), ("+", "-"), ("*", "/", ".*", "./"))

    def level(self, n: int) -> tuple:
        if n == len(self._LEVELS):
            return self.unary()
        left = self.level(n + 1)
        while self.peek(*self._LEVELS[n]):
            op = self.take()[1]
            left = ("bin", op.lstrip(".") if op in (".*", "./") else op, left, self.level(n + 1))
        return left

    def unary(self) -> tuple:
        if self.peek("+", "-", "~"):
            op = self.take()[1]
            return ("un", op, self.unary())
        return self.primary()

    def primary(self) -> tuple:
        tok = self.take()
        if tok[0] in ("num", "col"):
            return tok
        if tok == ("op", "("):
            inner = self.level(0)
            self.expect(")")
            return inner
        if tok[0] == "name":
            name = tok[1]
            if name in ("true", "false"):
                return ("num", 1.0 if name == "true" else 0.0, True)
            self.expect("(")
            args = []
            if not self.peek(")"):
                args.append(self.level(0))
                while self.peek(","):
                    self.take()
                    args.append(self.level(0))
            self.expect(")")
            want = {"abs": (1,), "floor": (1,), "ceil": (1,), "round": (1,), "not": (1,), "min": (1, 2), "max": (1, 2),
                    "mod": (2,), "and": (2,), "or": (2,), "xor": (2,)}[name]
            if len(args) not in want:
                raise _SyntaxProblem("%s takes %s argument(s)" % (name, " or ".join(str(w) for w in want)))
            return ("fun", name, args)
        raise _SyntaxProblem("unexpected '%s'" % (tok[1],))


# ----------------------------------------------------------------------------- evaluation
def _num(x):
    return x.astype(float) if isinstance(x, np.ndarray) and x.dtype == bool else (float(x) if isinstance(x, (bool, np.bool_)) else x)


def _truth(x):
    return x if (isinstance(x, np.ndarray) and x.dtype == bool) or isinstance(x, (bool, np.bool_)) else x != 0


_BIN: dict[str, Callable] = {
    "+": lambda a, b: _num(a) + _num(b),
    "-": lambda a, b: _num(a) - _num(b),
    "*": lambda a, b: _num(a) * _num(b),
    "/": lambda a, b: np.divide(_num(a), _num(b)),
    "==": lambda a, b: _num(a) == _num(b),
    "~=": lambda a, b: _num(a) != _num(b),
    "<": lambda a, b: _num(a) < _num(b),
    "<=": lambda a, b: _num(a) <= _num(b),
    ">": lambda a, b: _num(a) > _num(b),
    ">=": lambda a, b: _num(a) >= _num(b),
    "&": lambda a, b: np.logical_and(_truth(a), _truth(b)),
    "|": lambda a, b: np.logical_or(_truth(a), _truth(b)),
}


def _mod(a, b):
    a, b = np.asarray(_num(a), dtype=float), np.asarray(_num(b), dtype=float)
    return np.where(b == 0, a, np.mod(a, np.where(b == 0, 1.0, b)))


def _eval(node: tuple, D: np.ndarray, LV: Sequence[np.ndarray]):
    kind = node[0]
    if kind == "num":
        return np.float64(node[1]) if len(node) == 2 else np.bool_(node[1] != 0)
    if kind == "col":
        k = node[1]
        return np.asarray(LV[k], dtype=float)[D[:, k]]
    if kind == "bin":
        return _BIN[node[1]](_eval(node[2], D, LV), _eval(node[3], D, LV))
    if kind == "un":
        x = _eval(node[2], D, LV)
        if node[1] == "~":
            return np.logical_not(_truth(x))
        return _num(x) if node[1] == "+" else -_num(x)
    name, args = node[1], [_eval(a, D, LV) for a in node[2]]
    if name == "abs":
        return np.abs(_num(args[0]))
    if name == "floor":
        return np.floor(_num(args[0]))
    if name == "ceil":
        return np.ceil(_num(args[0]))
    if name == "round":
        return _matlab.mround(_num(args[0]))
    if name == "not":
        return np.logical_not(_truth(args[0]))
    if name in ("min", "max"):
        f = np.minimum if name == "min" else np.maximum
        if len(args) == 1:                       # one argument: the smallest of all tasks, not one value per task
            a = np.asarray(_num(args[0]), dtype=float)
            return a.min() if name == "min" else a.max()
        return f(_num(args[0]), _num(args[1]))
    if name == "mod":
        return _mod(args[0], args[1])
    if name == "and":
        return np.logical_and(_truth(args[0]), _truth(args[1]))
    if name == "or":
        return np.logical_or(_truth(args[0]), _truth(args[1]))
    if name == "xor":
        return np.logical_xor(_truth(args[0]), _truth(args[1]))
    raise _SyntaxProblem("unknown function '%s'" % name)
