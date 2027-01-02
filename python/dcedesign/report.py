"""The text report of a design. Port of dce_report.m (with private/dd_saved.m and private/dd_fullpath.m).

``report(result)`` returns the text that ``dce_report`` prints: the same
lines in the same order, every number in MATLAB's format. ``report(result,
file)`` also writes it to a file and prints ``Report saved to: <full path>``.

Formats: MATLAB's ``sprintf`` and Python's ``%`` operator give the same text
for every finite number in the conversions used here (``%.6g``, ``%10.5g``,
``%8.3f``, ``%.0f``, ...; halves included: both round the exact binary value
to even). They differ for ``NaN`` and ``Inf`` (MATLAB writes them so, with
the field width) and for ``%d`` with a value that is not whole (MATLAB
switches to ``%e``). ``sprintf`` below covers both.
"""
from __future__ import annotations

import math
import os
import re
from typing import Any, Optional

import numpy as np

from .errors import DceError
from .pct import pct

_CONV = re.compile(r"%(?P<flags>[-+ 0#]*)(?P<width>\d+)?(?:\.(?P<prec>\d+))?(?P<conv>[dfgeEGs%])")


def sprintf(fmt: str, *args: Any) -> str:
    """MATLAB's ``sprintf`` for one pass over the format: ``%d %f %g %e %s %%`` with flags, width and precision."""
    it = iter(args)

    def one(m: "re.Match") -> str:
        conv = m.group("conv")
        if conv == "%":
            return "%"
        flags = m.group("flags") or ""
        width = m.group("width") or ""
        prec = "" if m.group("prec") is None else "." + m.group("prec")
        v = next(it)
        if conv == "s":
            return ("%" + flags + width + prec + "s") % (v,)
        x = float(v)
        if math.isnan(x) or math.isinf(x):
            word = "NaN" if math.isnan(x) else ("Inf" if x > 0 else "-Inf")
            if "+" in flags and x > 0:
                word = "+" + word
            return ("%" + ("-" if "-" in flags else "") + width + "s") % word
        if conv == "d":
            if x != math.trunc(x):
                return ("%" + flags + width + prec + "e") % x     # a value that is not whole: MATLAB writes it with %e
            return ("%" + flags + width + "d") % int(x)
        return ("%" + flags + width + prec + conv) % x

    return _CONV.sub(one, fmt)


def mat2str(v: Any, n: int = 15) -> str:
    """``mat2str(v, n)`` of a real scalar, vector (written as a row) or matrix: ``n`` significant digits, ``%g`` style."""

    def one(x: float) -> str:
        x = float(x)
        if math.isnan(x):
            return "NaN"
        if math.isinf(x):
            return "Inf" if x > 0 else "-Inf"
        return "%.*g" % (n, x)

    a = np.asarray(v, dtype=float)
    if a.size == 1:
        return one(a.ravel()[0])
    if a.size == 0:
        return "zeros(%d,%d)" % ((1, 0) if a.ndim < 2 else a.shape[:2])
    if a.ndim == 1:
        a = a.reshape(1, -1)
    return "[" + ";".join(" ".join(one(x) for x in row) for row in a) + "]"


# ---------------------------------------------------------------------------- where a file was written
def _fullfile(*parts: str) -> str:
    """MATLAB's ``fullfile``: parts joined by the separator; repeated separators and ``.`` folders inside are removed."""
    sep = os.sep
    s = sep.join(p for p in parts if p != "")
    if os.name == "nt":
        s = s.replace("/", "\\")
    lead = ""
    if os.name == "nt" and s.startswith("\\\\"):
        lead, s = "\\", s[1:]                           # \\server\share keeps its two separators
    s = re.sub(re.escape(sep) + "+", lambda m: sep, s)
    dot = sep + "." + sep
    while dot in s:
        s = s.replace(dot, sep)
    return lead + s


def full_path(p: Any) -> str:
    """Full path of a file or folder name (dd_fullpath).

    A relative name is completed with the current folder, so that the path
    still points to the file after the current folder has changed. As in
    MATLAB, ``..`` parts are kept as they are written.
    """
    p = os.fspath(p) if not isinstance(p, str) else p
    if p == "":
        return p
    here = os.getcwd()
    if os.name != "nt":
        if p == "~" or p.startswith("~/"):
            return os.environ.get("HOME", "") + p[1:]   # ~ is the home folder
        if p[0] != "/" and p[0] != "~":
            return _fullfile(here, p)
        return p
    p = p.replace("/", "\\")
    if re.match(r"[A-Za-z]:\\", p) or p.startswith("\\\\"):
        return p                                        # full already: C:\folder\file or \\server\share\file
    if p[0] == "\\":
        m = re.match(r"([A-Za-z]:|\\\\[^\\]+\\[^\\]+)", here)       # \folder\file starts at the root of the current drive or share
        return (m.group(0) if m else "") + p
    if re.match(r"[A-Za-z]:", p):
        if p[:2].lower() == here[:2].lower():           # C:file is relative to the current folder of that drive
            return _fullfile(here, p[2:])
        return p[:2] + "\\" + p[2:]
    return _fullfile(here, p)


def saved(what: str, file: str) -> None:
    """Say where a file was written (dd_saved): one line ``<what> saved to: <full path>``, nothing after the path."""
    print("%s saved to: %s" % (what, file))


# ---------------------------------------------------------------------------- the text
def _get(obj: Any, name: str, default: Any = None) -> Any:
    """A field of a struct: a dict, or a dataclass such as ``info.PanelDiag``."""
    if obj is None:
        return default
    if isinstance(obj, dict):
        return obj.get(name, default)
    return getattr(obj, name, default)


def _empty(v: Any) -> bool:
    """MATLAB's ``isempty`` for the values of a result: None, an empty list or text, an array without elements."""
    if v is None:
        return True
    if isinstance(v, np.ndarray):
        return v.size == 0
    if isinstance(v, (list, tuple, str)):
        return len(v) == 0
    return False


def _ints(v: Any) -> str:
    """``strtrim(sprintf('%d ', v))``."""
    return " ".join(sprintf("%d", x) for x in np.asarray(v, dtype=float).ravel())


def _noise_line(r: dict, pi: Any, criterion: str) -> Optional[str]:
    """How far the reported value of a panel criterion moves with the seed (``evalnoise``), or None when there is no figure.

    r: a model of the result; pi: its panelIntegration; criterion: that of the
    result, for a model that does not name its own.
    """
    rep = _get(pi, "repetitions")
    if _empty(pi) or _empty(rep):
        return None
    name = (r.get("criterionName") or criterion).upper()
    values = np.asarray(_get(rep, "criterion"), dtype=float).ravel()
    bad = int(np.count_nonzero(~np.isfinite(values)))
    if _get(pi, "seMethod") == "repetitions" and np.isfinite(_get(pi, "se")):
        ci = np.asarray(_get(pi, "seInterval"), dtype=float).ravel()
        line = sprintf("  Simulation noise: one evaluation of the %s-error has a relative standard deviation of %.2g%% (%d evaluations with "
                       "independent draws%s; 95%% interval %.2g%% to %.2g%%)", name, 100 * _get(pi, "se"), _get(rep, "df") + 1,
                       "" if _empty(r.get("bayes")) else ", also of the priors", 100 * ci[0], 100 * ci[1])
        if not _empty(r.get("bayes")) and np.isfinite(_get(pi, "seFixed")):
            cf = np.asarray(_get(pi, "seFixedInterval"), dtype=float).ravel()
            line += sprintf("; at the prior means %.2g%% (%.2g%% to %.2g%%)", 100 * _get(pi, "seFixed"), 100 * cf[0], 100 * cf[1])
        return line
    if bad > 0:
        # a repetition failed: no figure is better than one computed from the repetitions that did not
        return sprintf("  Simulation noise: not given, because %d of the %d evaluations of the %s-error with independent draws are not finite "
                       "(see the advice)", bad, values.size, name)
    return None


_CRITERION = {"d": "D-error", "a": "A-error", "c": "C-error", "s": "S-error"}


def _has_over_draws(r: dict, name: str) -> bool:
    b = r.get("bayes")
    return not _empty(b) and not _empty(_get(b, name))


def _over_draws(r: dict, name: str) -> str:
    """For Bayesian priors: which statistic over the prior draws the value is, and the value at the prior means (overDraws)."""
    if not _has_over_draws(r, name):
        return ""
    return sprintf(" (%s over the prior draws; at the prior means %.5g)", r.get(name + "Stat", r["stat"]), r[name + "Fixed"])


def _tail(r: dict, name: str) -> str:
    """For a mean over the prior draws: the median, and how much of the mean the largest draws make up (tailOf)."""
    if not _has_over_draws(r, name) or r.get(name + "Stat", r["stat"]) != "mean":
        return ""
    b = _get(r["bayes"], name)
    t = sprintf(". Median over the prior draws %.5g", _get(b, "median"))
    if _get(b, "topShare") > 0.2:
        t = sprintf("%s; the largest 1%% of the draws make up %.0f%% of the mean (draws with a coefficient near zero): read the median",
                    t, 100 * _get(b, "topShare"))
    return t


def report_text(result: dict) -> str:
    """The lines of dce_report, joined by line feeds (no line end after the last one)."""
    L: list = []
    S = result["rows"]
    alts = list(result["alternatives"])
    J = len(alts)
    blocks = np.asarray(result["blocks"]).astype(np.int64).ravel()
    nb = int(blocks.max())
    L.append(sprintf('Design "%s"  (%s, seed %d, spec %s)', result["name"], result["toolbox"], result["seed"], result["specHash"]))
    btxt = ""
    if nb > 1:
        bs = np.bincount(blocks, minlength=nb + 1)[1:]
        if np.all(bs == bs[0]):
            btxt = sprintf(", %d blocks of %d", nb, bs[0])
        else:
            btxt = sprintf(", %d blocks (%s)", nb, _ints(bs))
    L.append(sprintf("%d choice tasks x %d alternatives (%s)%s", S, J, ", ".join(alts), btxt))
    letters = str(result["criterion"]).split("+")
    mixed = len(letters) > 1                    # the models have criteria of their own
    cname = ", ".join(_CRITERION.get(c, c) for c in letters)
    if mixed:
        cname = sprintf("criterion values (%s)", cname)
    models = result["models"]
    search = result.get("search")
    if len(models) > 1:
        L.append(sprintf("Weighted sum of raw %s%s: %.6g, weights %s", cname, "" if mixed else " values", result["objective"],
                         mat2str(result["weights"], 4)))
        if isinstance(search, dict) and "evaluatedScore" in search and search.get("normalized"):
            L.append(sprintf("Normalized search score on evaluation draws: %.6g, references %s", search["evaluatedScore"],
                             mat2str(search["evaluationReference"], 6)))
    sample = result.get("sampleSize")
    spec = result.get("spec")
    for r in models:
        L.append("")
        L.append(sprintf("Model %s (%s): D-error %.6g, A-error %.6g", r["name"], r["type"], r["Derror"], r["Aerror"]))
        b = r.get("bayes")
        if not _empty(b):
            share = _get(b, "shareNotIdentified")
            L.append(sprintf("  Bayesian %s over %d prior draws; at the prior means %.6g; median %.6g; 5%%-95%% %.4g-%.4g%s",
                             r["stat"], _get(b, "draws"), r["DerrorFixed"], _get(b, "median"), _get(b, "q05"), _get(b, "q95"),
                             sprintf("; NOT identified for %s of draws", pct(share, 1)) if share > 0 else ""))
        has_cs = "Serror" in r                  # results of version 0.5.0 and earlier do not hold them
        if has_cs and result["criterion"] != "d":
            L.append(sprintf("  Criterion of this model: %s, %.6g", _CRITERION.get(r["criterionName"], r["criterionName"]), r["criterion"]))
        if r["type"] != "mnl":
            how = r["method"]
            pi = r.get("panelIntegration")
            if not _empty(pi):
                if _get(pi, "integration") == "importance":
                    how = sprintf("%s; coefficients integrated by importance sampling for each sequence (%.0f%% effective draws)",
                                  how, 100 * _get(pi, "ess"))
                else:
                    how = sprintf("%s; coefficients integrated with the same draws for all sequences", how)
            L.append(sprintf("  Information: %s", how))
            line = _noise_line(r, pi, result["criterion"])
            if line:
                L.append(line)
        if not r["identified"]:
            L.append("  NOT IDENTIFIED at the prior means: the information matrix is singular.")
            continue
        wtp = r.get("wtp") if has_cs else None
        if has_cs and not _empty(r["Serror"]) and not np.isnan(r["Serror"]):
            weakest = "" if _empty(r["Sweakest"]) else sprintf(" (weakest at the prior means: %s)", r["Sweakest"])
            L.append(sprintf("  S-error %.5g%s: replications of the design for t = 1.96 on every criterion parameter with a non-zero prior%s%s",
                             r["Serror"], _over_draws(r, "Serror"), weakest, _tail(r, "Serror")))
        if has_cs and not _empty(r["Cerror"]):
            what = "sum of the variances" if np.all(np.asarray(wtp["Weight"]) == 1) else "weighted sum of the variances"
            L.append(sprintf("  C-error %.6g%s: %s of the %d willingness-to-pay ratio(s) -b / %s, one replication of the design%s",
                             r["Cerror"], _over_draws(r, "Cerror"), what, len(wtp["Value"]), r["costCoefficient"], _tail(r, "Cerror")))
        L.append(sprintf("  %-28s %10s %10s %8s %10s", "Parameter", "Prior", "s.e.(N=1)", "t(N=1)", "N: t=1.96"))
        inc = np.asarray(r["inCriterion"], dtype=bool).ravel()
        prior = np.asarray(r["prior"], dtype=float).ravel()
        se = np.asarray(r["se"], dtype=float).ravel()
        tr = np.asarray(r["tRatio"], dtype=float).ravel()
        sest = np.asarray(r["Sestimate"], dtype=float).ravel()
        for p, nm in enumerate(r["parameters"]):
            if not inc[p] and np.isnan(se[p]):
                L.append(sprintf("  %-28s %10.5g %10s %8s %10s", nm + " (known)", prior[p], "-", "-", "-"))
                continue
            if not inc[p]:
                nm = nm + " (not in criterion)"
            stxt = "-" if np.isnan(sest[p]) else sprintf("%.1f", sest[p])
            L.append(sprintf("  %-28s %10.5g %10.4g %8.3f %10s", nm, prior[p], se[p], tr[p], stxt))
        unit = spec.get("panelUnit") if isinstance(spec, dict) else None
        if nb > 1 and r["type"] == "rppanel" and isinstance(unit, str) and unit.lower() == "design":
            L.append(sprintf("  N counts respondents who answer all %d rows (panelUnit = 'design'). For respondents who answer one block "
                             "each, evaluate the design with panelUnit = 'block'.", S))
        elif nb > 1:
            L.append(sprintf("  N counts replications of the whole design; multiply by %d for respondents (one block each).", nb))
        if wtp:
            L.append(sprintf("  %-28s %10s %10s %8s %10s %10s", "WTP = -b / " + r["costCoefficient"], "Value", "s.e.(N=1)", "t(N=1)", "N: t=1.96",
                             "s.e.(N=S)"))
            for p, nm in enumerate(wtp["Parameter"]):
                n = wtp["Replications"][p]
                L.append(sprintf("  %-28s %10.5g %10.4g %8.3f %10s %10.4g", nm, wtp["Value"][p], wtp["SE"][p], wtp["tRatio"][p],
                                 "-" if np.isnan(n) else sprintf("%.1f", n), wtp["SEatSerror"][p]))
            L.append(sprintf("  Willingness to pay at the prior means. s.e.(N=S): with the %.1f replications of the design that the S-error "
                             "asks for there.", r["SerrorFixed"]))
        ss = next((q for q in sample if q["model"] == r["name"]), None) if not _empty(sample) else None
        if ss is not None:
            L.append(sprintf("  Respondents for t = 1.96 on criterion parameters with a non-zero prior: %d, each answering %g tasks "
                             "(weakest: %s). Holds only if the priors are right.",
                             ss["respondents"], ss["tasksPerRespondent"], ss["weakest"]))
    if result.get("mxlCheck") is not None:
        from .mxlcheck import mxltext

        L += [""] + mxltext(result["mxlCheck"])
    L.append("")
    share = np.asarray(result["meanShare"], dtype=float).ravel()
    L.append(sprintf("Predicted shares at the prior means (model 1): %s",
                     ", ".join(sprintf("%s %.0f%%", alts[j], 100 * share[j]) for j in range(J))))
    mp = np.asarray(result["maxProbability"], dtype=float).ravel()
    L.append(sprintf("Utility balance %.0f%%; highest choice probability in a task: median %.2f, max %.2f",
                     result["utilityBalance"], np.median(mp) if mp.size else np.nan, np.max(mp) if mp.size else np.nan))
    L.append("Level counts (column: count of each level, in the order of its levels):")
    columns = list(result["columns"])
    counts = np.asarray(result["levelCounts"], dtype=float)
    counts = counts.reshape(-1, len(columns))
    for k, name in enumerate(columns):
        c = counts[:, k]
        L.append(sprintf("  %-28s %s", name, _ints(c[~np.isnan(c)])))
    cr = np.atleast_2d(np.asarray(result["correlations"], dtype=float))
    if not np.any(np.isnan(cr)) and cr.shape[0] > 1:
        off = np.abs(cr)
        # MATLAB's corrcoef is exactly symmetric, numpy's only to rounding: without this the pair above the diagonal
        # could be named where MATLAB names the one below it
        off = np.maximum(off, off.T)
        np.fill_diagonal(off, -1.0)                     # a column with itself does not count
        ix = int(np.argmax(off.ravel(order="F")))       # the first maximum in MATLAB's column order
        i1, i2 = ix % off.shape[0], ix // off.shape[0]
        if off[i1, i2] == 0:
            L.append("Largest correlation between design columns: 0.00 (no two columns are correlated)")
        else:
            L.append(sprintf("Largest correlation between design columns: %.2f (%s, %s)", off[i1, i2], columns[i1], columns[i2]))
    b = result.get("blocking")
    if not _empty(b):
        L.append(sprintf("Blocks: level balance Psi %.1f%% (upper bound %.1f%%); levels absent from a block: %d (%d avoidable)",
                         b["Psi"], b["PsiBound"], b["absentLevels"], b["absentAvoidable"]))
        if not _empty(b.get("extremeColumns")):
            L.append(sprintf("  Lowest and highest level in every block (%s): %s", ", ".join(b["extremeColumns"]),
                             "yes" if b["extremesOK"] else "NO"))
        if not _empty(b.get("leaveOneBlockOut")):
            L.append(sprintf("  D-error without one block, relative to all blocks: %s",
                             " ".join(sprintf("%.3f", x) for x in np.asarray(b["leaveOneBlockOut"], dtype=float).ravel())))
    ck = result["checks"]
    viol = np.asarray(ck["violations"]).reshape(-1, 2)
    dup = np.asarray(ck["duplicateTasks"]).ravel()
    L.append(sprintf("Checks: constraints %s; duplicate tasks %s; level frequencies %s",
                     "OK" if ck["constraintsOK"] else sprintf("VIOLATED in %d task(s)", viol.shape[0]),
                     "none" if dup.size == 0 else sprintf("%d", dup.size),
                     "OK" if ck["frequenciesOK"] else "outside the bounds"))
    if not ck["constraintsOK"]:
        for i in range(min(10, viol.shape[0])):
            L.append(sprintf("  task %d: %s", viol[i, 0], ck["violationRules"][int(viol[i, 1]) - 1]))
    if not _empty(search) and isinstance(search, dict) and "startObjectives" in search:
        so = np.asarray(search["startObjectives"], dtype=float).ravel()
        best = np.nanmin(so) if np.any(~np.isnan(so)) else np.nan
        with np.errstate(invalid="ignore"):
            near = int(np.count_nonzero(so <= best * 1.001))
        L.append(sprintf("Search: %d starts, %d evaluations, %.1f s; %d distinct optima; %d of %d starts within 0.1%% of the best",
                         search["starts"], search["evaluations"], search["seconds"], search["distinctOptima"], near, search["starts"]))
    elif not _empty(search) and isinstance(search, dict) and "construction" in search:
        L.append(sprintf("Construction: %s", search["construction"]))
    for note in result["notes"]:
        L.append("Note: " + note)
    advice = result.get("advice")
    if not _empty(advice):
        L.append("")
        L.append("Advice")
        for a in advice:
            L.append(("  ! " if a["level"] == "warning" else "  - ") + a["text"])
    return "\n".join(L)


def write_report(result: dict, file: Any) -> tuple:
    """Write the report to ``file`` (UTF-8, line feeds, one after the last line; an existing file is replaced).

    Returns (text, full path). Raises ``dce:export:file``.
    """
    text = report_text(result)
    path = full_path(file)
    try:
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(text + "\n")
    except OSError:
        raise DceError("export:file", "Cannot write %s.", path) from None
    return text, path


def report(result: dict, file: Optional[Any] = None, *, Verbose: Any = True) -> str:
    """The report of a result as text, line by line as dce_report writes it; with ``file`` it is also written there.

    result  a result of ``design`` or ``evaluate``.
    file    a text file that receives the report (an existing file is
            replaced). When it was written, the line ``Report saved to: <full
            path of the file>`` is printed, unless ``Verbose`` is false;
            ``write_report`` returns the full path instead.

    Print the text with ``print_report(result)`` to get what MATLAB shows.
    Raises ``dce:export:file``.
    """
    if file is None or (isinstance(file, str) and file == ""):
        return report_text(result)
    text, path = write_report(result, file)
    if not (Verbose is False or (isinstance(Verbose, (int, float)) and Verbose == 0)):
        saved("Report", path)
    return text


def print_report(result: dict) -> None:
    """Print the report as ``dce_report(result)`` does: an empty line, the text, an empty line."""
    print("\n%s\n" % report_text(result))
