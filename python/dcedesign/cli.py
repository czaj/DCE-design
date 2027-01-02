"""The command line. Port of dce_cli.m (with private/dd_asciijson.m).

    python -m dcedesign spec.json outfolder [Name value ...]
    python -m dcedesign spec.json Check true
    python -m dcedesign spec.json outputs/design_v1 Restarts 12 Seed 3
    python -m dcedesign spec.json outputs/old_check Evaluate old_design.csv
    python -m dcedesign spec.json outputs/design_v1 Simulate true Cost b_cost Respondents 300
    python -m dcedesign spec.json outputs/check Evaluate design.csv Simulate true Estimate mxl
    python -m dcedesign pilot_spec.json outputs/main_v1 Update pilot_estimates.json Start pilot_design.csv

The same arguments as ``dce_cli`` in MATLAB, as words: a specification
(.json, or an Ngene .ngs script), the folder for the files, then pairs of an
option name and its value. What it does, in this order:

* reads the specification; with ``Check true`` it only checks it (``check``),
  writes nothing and needs no folder (MATLAB's form with an empty folder
  argument, ``spec.json "" Check true``, works as well);
* looks for output files that exist already (``dce:export:exists``, before the
  search, unless ``Overwrite true``);
* generates the design (``design``), or with ``Evaluate file`` evaluates an
  existing one (``evaluate``; .csv, .xlsx or .ngd);
* with ``Update file`` updates a design after a pilot (``update``): the
  estimates in the file (.json, .csv, .xlsx or .mat) become the priors, the old
  design in ``Start`` is evaluated under them and is one start of the search.
  The files written are those of the new design (of the old one when the
  search finds nothing better), with ``<name>_spec.json``, the updated
  specification, and ``<name>_update.txt``, the summary; the field ``update``
  of ``DCE_RESULT`` compares the two designs. The options ``Model``,
  ``Priors``, ``SEMultiplier``, ``Correlated``, ``Map`` (a .json file),
  ``Partial``, ``MaxEffect``, ``Field`` and ``Search`` are those of
  ``update``; several models are written ``Model [1,2]``;
* with ``Simulate true`` simulates the survey (``simulate``; options
  ``Respondents``, ``Replications``, ``Cost``, ``Estimate``, ``Draws``,
  ``StartValues``; ``Truth``, a specification file with the true values;
  ``Model`` or ``SimModel`` (with ``Update`` only ``SimModel``), the name or
  the number of the model that generates the choices; ``Seed`` and ``Parallel`` hold for the simulation as
  well) and puts the result under ``simulation``; ``Data true`` writes the
  simulated choices of the first replication to ``<name>_simulated.csv``
  (``files.simulated``);
* writes every output of ``export`` into the folder and says where each file
  was saved, one line per file, ``<what> saved to: <full path>``; the workbook
  comes last (``Results saved to: ...``);
* prints, as the last line, ``DCE_RESULT {json}``: ``ok``, ``objective``, per
  model ``Derror``, the checks, ``notes``, ``files`` (the full paths),
  ``advice``, ``warnings``, ``sampleSize``, ``seconds``, ... in MATLAB's order
  and shape. For a specification with multinomial logits only, ``mxlCheck``
  says whether the design also identifies the panel mixed logit that goes with
  the model and how many respondents its means and spreads need.

Other options go to ``design`` / ``evaluate`` (``Seed``, ``Restarts``,
``Kicks``, ``Start``, ``MaxTime``, ``MxlCheck guard``, ``MxlSpread "0.5 0.25"``,
...), ``Name`` and ``Overwrite`` to
``export``. ``Verbose`` is 0 unless given: 1 also prints the report, 2 also a
line after each stage of the search; ``DCE_RESULT`` stays the last line.

On failure the last line of the standard output is
``DCE_RESULT {"ok":false,"error":"dce:...","message":"..."}``, the message
goes to the error stream and the exit status is 1 (0 on success).

Differences from MATLAB, on purpose: no ``.mat`` file is written, so ``files``
has no ``mat`` (``export`` says so in a line ``Note: ...`` before the
``saved to:`` lines) and a ``.mat`` file that exists is no obstacle; a command
line without an output folder and without ``Check`` is the error
``dce:export:file`` (MATLAB: not enough input arguments); a model type that
this package cannot search yet ends with the error
``dce:python:notImplemented``. As in MATLAB, an output folder given as an
empty word (``""``) is the current folder; ``files`` then still holds full
paths (MATLAB: file names only, after a warning of ``mkdir``).
"""
from __future__ import annotations

import math
import os
import re
import sys
import traceback
from typing import Any, Optional, Sequence

import numpy as np

from ._matlab import is_bool, is_number, json_number, json_string
from .check import check
from .errors import DceError
from .spec import read_spec

_BOOL = {"check", "simulate", "data", "overwrite", "fullcheck", "block", "normalize", "constraints",
         "correlated", "partial", "search"}
_TEXT = {"evaluate", "name", "cost", "truth", "estimate", "startvalues", "method", "schedule", "drawtype", "panelsurrogate", "panelintegration", "checkpoint",
         "start", "type", "update", "priors", "map", "field"}
_NUMBER = re.compile(r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?\Z")

NOT_IMPLEMENTED = "dce:python:notImplemented"       # identifier of a failure that MATLAB does not have


def convert(name: str, word: Any) -> Any:
    """A word of the command line as the value that MATLAB would get (numbers, true/false, text), by option name."""
    if not isinstance(word, str):
        return word
    key = name.lower()
    low = word.strip().lower()
    if key in _TEXT:
        return word
    if key == "model" and re.match(r"\s*\[.*\]\s*\Z", word):
        return [convert(name, x) for x in re.split(r"[\s,;]+", word.strip()[1:-1]) if x]         # several models: [1,2] or [MNL,MXL]
    if key == "blocks":
        try:
            return [float(x) for x in re.split(r"[\s,;]+", word.strip().strip("[]")) if x]
        except ValueError:
            return word
    if low in ("true", "false"):
        return low == "true"
    if key in _BOOL and low in ("1", "0"):
        return low == "1"
    if low in ("inf", "+inf", "-inf"):
        return -math.inf if low.startswith("-") else math.inf
    if _NUMBER.match(word.strip()):
        x = float(word)
        return int(x) if x == int(x) and "." not in word and "e" not in low else x
    return word


def struct_array(items: list):
    """A list of records as MATLAB's jsonencode writes a struct array: one record alone is written without brackets.

    The shape of ``DCE_RESULT`` and of the exported JSON therefore depends on the number of elements (one model:
    ``"models": {...}``; two: ``"models": [{...}, {...}]``). Python copies this so that both languages print the same
    line; a reader must accept both shapes. See PLAN.md, open points.
    """
    return items[0] if len(items) == 1 else items


# ---------------------------------------------------------------------------- the DCE_RESULT line
def _ascii(text: str) -> str:
    """Characters above code 126 as ``\\uXXXX`` (dd_asciijson): the UTF-16 code units, four lower-case hex digits each."""
    if all(ord(ch) <= 126 for ch in text):
        return text
    out = []
    for ch in text:
        c = ord(ch)
        if c <= 126:
            out.append(ch)
        elif c < 0x10000:
            out.append("\\u%04x" % c)
        else:                                               # outside the basic plane: two code units, as in MATLAB's char
            c -= 0x10000
            out.append("\\u%04x\\u%04x" % (0xD800 + (c >> 10), 0xDC00 + (c & 0x3FF)))
    return "".join(out)


def _encode(v: Any) -> str:
    """Compact JSON of a summary with MATLAB's number format; NaN and Inf are ``null``, None is MATLAB's ``[]``."""
    if v is None:
        return "[]"
    if isinstance(v, str):
        return json_string(v)
    if is_bool(v) or is_number(v):
        return json_number(v)
    if isinstance(v, dict):
        return "{" + ",".join(json_string(str(k)) + ":" + _encode(x) for k, x in v.items()) + "}"
    if isinstance(v, np.ndarray):
        v = v.tolist()
    if isinstance(v, (list, tuple)):
        return "[" + ",".join(_encode(x) for x in v) + "]"
    return json_string(str(v))


def result_line(summary: dict) -> str:
    """``DCE_RESULT {json}``: compact JSON in plain ASCII on one line (dd_asciijson), numbers as jsonencode writes them."""
    return "DCE_RESULT " + _ascii(_encode(summary))


def _advice_text(adv: Sequence[dict]):
    adv = adv or []
    return (["%s (%s): %s" % (a["topic"], a["level"], a["text"]) for a in adv],
            [a["text"] for a in adv if a["level"] == "warning"])


def check_summary(spec: dict) -> dict:
    """The summary of check mode (checkSummary in dce_cli.m): how the specification is read, as plain JSON types."""
    info = check(spec)

    def rows_of(table: dict):
        names = list(table)
        return struct_array([{n: table[n][i] for n in names} for i in range(len(table[names[0]]))])

    s: dict = {"ok": True, "mode": "check", "name": info["name"], "rows": info["rows"], "blocks": info["blocks"],
               "alternatives": info["alternatives"], "columns": rows_of(info["columns"]), "fixed": info["fixed"]}
    s["models"] = [{"name": m["name"], "type": m["type"], "stat": m["stat"], "weight": m["weight"], "criterion": m["criterion"],
                    "coefficients": rows_of(m["coefficients"]), "reading": m["reading"], "costCoefficient": m["costCoefficient"],
                    "wtp": m["wtp"]} for m in info["models"]]
    for q, m in zip(s["models"], info["models"]):
        if "priorCorrelation" in m:                         # correlated normal prior (priorCovariance)
            pc = m["priorCorrelation"]
            q["priorCorrelation"] = {"names": pc["names"], "matrix": pc["matrix"] if len(pc["names"]) > 1 else float(pc["matrix"][0, 0])}
    s["reject"] = info["reject"]
    s["require"] = info["require"]
    s["dominancePairs"] = info["dominancePairs"]
    s["feasibleShare"] = info["feasibleShare"]
    s["specHash"] = info["specHash"]
    s["notes"] = info["notes"]
    s["advice"], s["warnings"] = _advice_text(info["advice"])
    return s


def _field(obj: Any, name: str) -> Any:
    """A field of a dict or of a dataclass (``panelIntegration`` can be either); None when it is absent."""
    if obj is None:
        return None
    if isinstance(obj, dict):
        return obj.get(name)
    return getattr(obj, name, None)


def model_summary(m: dict) -> dict:
    """One model for the DCE_RESULT line (modelSummary in dce_cli.m).

    The criterion with the statistic over the prior draws, the criteria, the
    weakest coefficient, and the willingness to pay when a cost coefficient is
    known. ``simulationSE`` is the noise of a simulated panel criterion
    (``evalnoise``), with its 95% interval, the figure at the prior means and
    the number of evaluations; ``[]`` for a model without it. When one of
    these evaluations is not finite there is no figure, only the number.
    """
    from .export import json_value, table_rows

    wtp = {k: m["wtp"][k] for k in ("Ratio", "Value", "SE", "Replications", "SEatSerror")} if m["wtp"] else {}
    return {"name": m["name"], "type": m["type"], "criterion": m["criterionName"], "stat": m["stat"], "Derror": json_value(m["Derror"]),
            "DerrorAtPriorMeans": json_value(m["DerrorFixed"]), "Aerror": json_value(m["Aerror"]), "Serror": json_value(m["Serror"]),
            "SerrorAtPriorMeans": json_value(m["SerrorFixed"]), "SerrorStat": m["SerrorStat"], "weakest": m["Sweakest"],
            "Cerror": json_value(m["Cerror"]), "CerrorAtPriorMeans": json_value(m["CerrorFixed"]), "CerrorStat": m["CerrorStat"],
            "costCoefficient": m["costCoefficient"], "wtp": table_rows(wtp), "identified": bool(m["identified"]),
            **_simulation_se(m)}


def _simulation_se(m: dict) -> dict:
    """The noise of a simulated panel criterion in the summary of a model (simSE in dce_cli.m)."""
    from .export import json_value

    pg = m.get("panelIntegration")
    out = dict.fromkeys(("simulationSE", "simulationSEInterval", "simulationSEAtPriorMeans", "simulationSEEvaluations"))
    if _field(pg, "seMethod") == "repetitions":
        if math.isfinite(_field(pg, "se")):
            for key, name in (("simulationSE", "se"), ("simulationSEInterval", "seInterval"), ("simulationSEAtPriorMeans", "seFixed")):
                out[key] = json_value(_field(pg, name))
        out["simulationSEEvaluations"] = json_value(_field(pg, "repetitions")["evaluations"])
    return out


def update_summary(up: dict) -> dict:
    """The field ``update`` of the DCE_RESULT line: what ``update`` did and the comparison of the two designs."""
    from .export import json_value, table_rows

    return {"models": list(up["models"]), "priors": up["priors"], "correlated": up["correlated"], "seMultiplier": json_value(up["seMultiplier"]),
            "coefficients": table_rows(up["coefficients"]), "comparison": json_value(up["comparison"]), "oldDesignUsedAsStart": up["startUsed"],
            "oldDesignKept": up["kept"], "notes": list(up["notes"])}


def _write_update(up: dict, files: dict) -> None:
    """The updated specification and the summary of the update, two files."""
    import json

    from ._matlab import jsonencode
    from .export import _write_text, json_text
    from .report import saved

    sp = {k: v for k, v in up["spec"].items() if k != "source"}         # the file it was read from; this is a new file
    if "start" in sp and not isinstance(sp["start"], str):
        del sp["start"]
    # as MATLAB writes a decoded JSON object (one number alone without brackets, ...); a negative zero stays one
    sp = json.loads(jsonencode(sp), parse_int=lambda s: -0.0 if s == "-0" else int(s))
    _write_text(files["spec"], json_text(sp) + "\n", "\n")
    _write_text(files["update"], up["text"] + "\n", "\n")
    saved("Updated specification", files["spec"])
    saved("Summary of the update", files["update"])


def design_summary(r: dict, files: dict, sim: Optional[dict] = None, up: Optional[dict] = None) -> dict:
    """The summary of a generated or evaluated design (dce_cli.m, lines 123 to 158), in the shape of MATLAB's JSON.

    r is a result of ``design`` or ``evaluate``, files what ``export``
    returned, sim the output of ``simulate`` or None and up that of ``update``
    or None (the other fields then describe the design to field). Keys in MATLAB's
    order; a list of records with one element is that record
    (``struct_array``), an array with one number that number.
    """
    from .export import NO_MAT, json_value, table_rows

    s: dict = {"ok": True, "name": r["name"], "rows": json_value(r["rows"]), "blocks": int(np.max(r["blocks"])),
               "criterion": r["criterion"], "objective": json_value(r["objective"])}
    s["models"] = struct_array([model_summary(m) for m in r["models"]])
    checks = r["checks"]
    s["constraintsOK"] = bool(checks["constraintsOK"])
    s["duplicateTasks"] = int(np.size(checks["duplicateTasks"]))         # the count; the result holds the task numbers
    s["frequenciesOK"] = bool(checks["frequenciesOK"])
    s["seed"] = json_value(r["seed"])
    s["specHash"] = r["specHash"]
    # what export left out is said here only when it is not the standing difference from MATLAB (no .mat file)
    s["notes"] = list(r["notes"]) + [n for n in getattr(files, "notes", []) if n != NO_MAT]
    s["files"] = dict(files)
    s["advice"], s["warnings"] = _advice_text(r.get("advice"))
    size = r.get("sampleSize")
    if size is not None and len(size) > 0:
        s["sampleSize"] = struct_array([json_value(q) for q in size])
    x = r.get("mxlCheck")
    if x is not None:
        keys = ["identified", "respondentsMeans", "respondentsSpreads", "weakestSpread", "respondentsMnl", "ratioToMnl"]
        if not x["identified"]:
            keys += ["notIdentified", "reason"]
        if x["guard"] is not None:
            keys.append("guard")
        s["mxlCheck"] = {k: json_value(x[k]) for k in keys}
    if up is not None:
        s["update"] = update_summary(up)
    search = r.get("search")
    if isinstance(search, dict) and "starts" in search:
        for key in ("seconds", "evaluatedScore", "evaluationReference", "starts", "method"):
            s[key] = json_value(search[key])
    elif isinstance(search, dict) and "construction" in search:
        s["construction"] = json_value(search["construction"])
    if sim is not None:
        q: dict = {"model": sim["model"], "estimated": sim["estimated"], "respondents": json_value(sim["respondents"]),
                   "replications": json_value(sim["replications"]),
                   "converged": json_value(sim["converged"]), "parameters": table_rows(sim["parameters"]), "wtp": table_rows(sim["wtp"]),
                   "notes": list(sim["notes"]), "successfulFits": json_value(sim["successfulFits"]), "seed": json_value(sim["seed"])}
        if "costNotNegative" in sim:
            q["costNotNegative"] = json_value(sim["costNotNegative"])
        if "estimation" in sim:
            e = sim["estimation"]
            q["estimation"] = {k: json_value(e[k]) for k in ("method", "draws", "drawSets", "drawType", "startValues", "effectiveDraws", "failures")}
            q["estimation"]["spreadAtZero"] = table_rows(e["spreadAtZero"])
        s["simulation"] = q
    blocking = r.get("blocking")
    if blocking is not None and len(blocking) > 0:
        s["blockBalancePsi"] = json_value(_field(blocking, "Psi"))
        s["levelsAbsentFromABlock"] = json_value(_field(blocking, "absentLevels"))
    return s


# ---------------------------------------------------------------------------- dce_cli
def _flag(value: Any, name: str) -> bool:
    """A true/false option of the command line itself: a logical or numeric scalar, as in MATLAB."""
    if not (is_bool(value) or is_number(value)):
        raise DceError("options:value", "Option %s must be true or false.", name)
    return bool(value)


def _flag_value(value: Any, name: str) -> bool:
    """A switch of the command line: true or false, or the numbers 1 and 0 (flagValue in dce_cli.m).

    Other numbers are not taken for true: they are as a rule a value meant
    for another option.
    """
    if not ((is_bool(value) or is_number(value)) and (value == 0 or value == 1)):
        raise DceError("options:value", "Option %s must be true or false.", name)
    return bool(value)


#: Options of ``update`` (besides ``Model``): they require ``Update``.
_UPDATE_OPTIONS = ("priors", "semultiplier", "correlated", "map", "partial", "maxeffect", "field", "search")


def _is_empty(v: Any) -> bool:
    return v is None or (isinstance(v, (str, list, tuple, dict)) and len(v) == 0)


def _file_stem(name: Any, spec: dict) -> str:
    """Stem of the names of the files that ``export`` writes (fileStem in dce_cli.m)."""
    stem = "" if name is None else str(name)
    if stem == "":
        stem = "design"
        if not _is_empty(spec.get("name")):
            stem = re.sub(r"[^A-Za-z0-9_\-]", "_", str(spec["name"]))
    return stem


def _run(spec_file: Any, out_folder: Any, pairs: Sequence[Any]) -> dict:
    """The work of ``cli`` in the order of dce_cli.m; returns the summary or raises."""
    if len(pairs) % 2 != 0:
        raise DceError("options:pairs", "Options must be name-value pairs.")
    eval_file = ""
    simulate_too = False
    sim_args: dict = {}
    sim_model: Optional[list] = None            # the value of SimModel, in a list
    model_arg: Optional[list] = None            # the value of Model: the model of the simulation (of the update, when there is one)
    upd_file: Any = None                        # the estimates of a pilot
    upd_args: dict = {}
    sim_data = False
    sim_too: dict = {}                          # Seed and Parallel: for the design and for the simulation
    check_only = False
    export_args: dict = {}
    given: dict = {"name": "", "overwrite": False}
    args: dict = {}
    for i in range(0, len(pairs), 2):
        name, value = str(pairs[i]), pairs[i + 1]
        key = name.lower()
        if key == "evaluate":
            eval_file = "" if value is None else (os.fspath(value) if isinstance(value, os.PathLike) else str(value))
            if eval_file == "":
                raise DceError("options:value", "Option Evaluate needs the name of a design file; it is empty.")
        elif key == "update":
            upd_file = value
            if _is_empty(value) and not isinstance(value, dict):
                raise DceError("options:value", "Option Update needs the file with the estimates of the pilot; it is empty.")
        elif key in _UPDATE_OPTIONS:
            upd_args.pop(name, None)
            upd_args[name] = value
        elif key == "check":
            check_only = _flag_value(value, "Check")
        elif key == "simulate":
            simulate_too = _flag_value(value, "Simulate")
        elif key == "model":
            model_arg = [value]
        elif key == "simmodel":
            sim_model = [value]
        elif key == "data":
            sim_data = _flag_value(value, "Data")
            sim_args["Data"] = sim_data
        elif key in ("respondents", "replications", "cost", "estimate", "draws", "startvalues", "truth"):
            sim_args.pop(name, None)                # a name given twice: only the later pair is passed on
            sim_args[name] = value
        elif key in ("name", "overwrite"):
            export_args.pop(name, None)
            export_args[name] = value
            given[key] = value
        else:
            args.pop(name, None)
            args[name] = value
            if key in ("seed", "parallel"):
                sim_too[key] = value
    overwrite = _flag(given["overwrite"], "Overwrite")
    spec = read_spec(spec_file)
    if model_arg is not None:
        # Model names the model of the update; without an update it names the model of the simulation
        if upd_file is not None:
            upd_args["Model"] = model_arg[0]
        elif simulate_too and sim_model is None:
            sim_model = model_arg
        elif simulate_too:
            raise DceError("options:value", "Model and SimModel both name the model of the simulation: give one of them. (Together with "
                                            "'Update', Model is the model of the update and SimModel the model of the simulation.)")
        else:
            raise DceError("options:value", "Option Model needs 'Update' with the file of the estimates (it then names the model of the "
                                            "update) or 'Simulate', true (it then names the model that generates the choices).")
    if not simulate_too and (sim_args or sim_model is not None):
        raise DceError("options:value", "Respondents, Replications, Cost, Estimate, Draws, StartValues, Truth, Data and SimModel "
                                        "require Simulate=true.")
    if upd_file is None and upd_args:
        raise DceError("options:value", "Option %s belongs to an update after a pilot: it requires 'Update' with the file of the estimates.",
                       next(iter(upd_args)))
    old_design: Any = None
    if upd_file is not None:
        if check_only:
            raise DceError("options:value", "Check must be used on its own.")
        if eval_file:
            raise DceError("options:value", "Update and Evaluate cannot be combined: an update evaluates the old design given in 'Start'.")
        # the old cards: evaluated under the new priors and used as a start
        for name in [n for n in args if n.lower() == "start"]:
            old_design = args.pop(name)
    if check_only:
        if simulate_too or eval_file or args or export_args:
            raise DceError("options:value", "Check must be used on its own.")
        return check_summary(spec)

    from .export import _EXISTS, _write_text, check_free, csv_text, default_formats, export
    from .report import _fullfile, full_path, saved

    if out_folder is None:
        # MATLAB stops here with "Not enough input arguments." (MATLAB:minrhs); say what is missing
        raise DceError("export:file", "No output folder was given. Name the folder for the files (it is created if needed), or use "
                       "Check true to check the specification without writing anything.")
    folder = os.fspath(out_folder) if isinstance(out_folder, os.PathLike) else str(out_folder)
    if folder == "":
        # as in MATLAB, where fullfile('', name) is a file of the current folder (dce_cli.m:112, dce_export.m:62-64)
        folder = os.getcwd()
    if not overwrite:
        # export does not replace files: look for them now, not after the search
        check_free(full_path(folder), _file_stem(given["name"], spec), default_formats())
    sim_file = ""
    if simulate_too and sim_data:
        # the simulated choices: one more file, looked for before the search as well
        sim_file = _fullfile(full_path(folder), _file_stem(given["name"], spec) + "_simulated.csv")
        if os.path.isfile(sim_file) and not overwrite:
            raise DceError("export:exists", _EXISTS, sim_file)
    up = None
    extra: dict = {}
    if upd_file is not None:
        # update after a pilot: two more files, looked for before the search as well
        from .update import update

        stem = _file_stem(given["name"], spec)
        extra = {"spec": _fullfile(full_path(folder), stem + "_spec.json"), "update": _fullfile(full_path(folder), stem + "_update.txt")}
        for f in extra.values():
            if os.path.isfile(f) and not overwrite:
                raise DceError("export:exists", _EXISTS, f)
        up = update(spec, upd_file, old_design, **{**upd_args, "Verbose": 0, **args})
        r = up["new"] if up["new"] is not None else up["old"]
        if r is None:
            raise DceError("options:value", "With 'Search' false an update needs the old design in 'Start': there is nothing to evaluate.")
    elif eval_file == "":
        from .design import design

        r = design(spec, **{"Verbose": 0, **args})
    else:
        from .evaluate import evaluate

        r = evaluate(spec, eval_file, **{"Verbose": 0, **args})
    sim = None
    if simulate_too:
        from .simulate import simulate

        if sim_model is not None:
            sim_args["Model"] = sim_model[0]
        sim = simulate(r, **{**sim_args, **sim_too, "Verbose": 0})
        if sim_file:
            os.makedirs(full_path(folder), exist_ok=True)
            _write_text(sim_file, csv_text(sim["data"]), None)
            saved("Simulated choices", sim_file)
    if up is not None:
        os.makedirs(full_path(folder), exist_ok=True)
        _write_update(up, extra)
    files = export(r, folder, **export_args)
    files.update(extra)
    if sim_file:
        files["simulated"] = sim_file
    return design_summary(r, files, sim, up)


def cli(spec_file: Any, out_folder: Any = None, *pairs: Any) -> dict:
    """Generate, check, evaluate or update a design, write the files and print ``DCE_RESULT`` (dce_cli).

    ``cli(spec, folder, 'Restarts', 3, 'Seed', 7)``: the arguments of
    ``dce_cli`` with typed values, as in MATLAB (numbers are numbers, true is
    a bool; ``cli(spec, out, 'Overwrite', 'false')`` is ``dce:options:value``).
    spec is a file or a dict; out_folder can be left out (or be None) only
    with ``'Check', True``, and ``''`` is the current folder. Returns the
    summary that the ``DCE_RESULT`` line holds. On an error the line
    ``DCE_RESULT {"ok":false,"error":...,"message":...}`` is printed and the
    error is raised again; files written before a late error stay.
    """
    try:
        summary = _run(spec_file, out_folder, pairs)
        print(result_line(summary))
        return summary
    except DceError as err:
        print(result_line({"ok": False, "error": err.identifier, "message": err.message}))
        raise
    except NotImplementedError as err:
        # a part of the toolbox that this package does not have yet (MATLAB has no such failure)
        print(result_line({"ok": False, "error": NOT_IMPLEMENTED, "message": str(err)}))
        raise
    except Exception as err:
        print(result_line({"ok": False, "error": "python:" + type(err).__name__, "message": str(err)}))
        raise


def parse_argv(argv: Sequence[str]) -> tuple:
    """The words of the command line as (specification, output folder, pairs with converted values).

    The first word is the specification, the second the output folder, the
    rest pairs of an option name and a value (``convert``). ``spec.json Check
    true`` is accepted without a folder: when the word after the specification
    is ``Check`` and an even number of words follows the specification, there
    is no folder. (A folder called ``check`` still works with ``./check``.)
    """
    argv = list(argv)
    spec_file = argv[0]
    rest = argv[1:]
    out_folder = None                               # no folder: only check mode can do without
    if not (rest and rest[0].lower() == "check" and len(rest) % 2 == 0):
        if rest:
            out_folder = rest[0]
        rest = rest[1:]
    pairs = [word if i % 2 == 0 else convert(rest[i - 1], word) for i, word in enumerate(rest)]
    return spec_file, out_folder, pairs


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Entry point of ``python -m dcedesign``; returns the exit status (0, or 1 after a failure)."""
    if argv is None:
        argv = sys.argv[1:]
        # names, notes and folders can hold letters that the console cannot show: never stop for them
        # (DCE_RESULT itself is plain ASCII)
        for stream in (sys.stdout, sys.stderr):
            try:
                stream.reconfigure(errors="backslashreplace")
            except (AttributeError, ValueError, OSError):
                pass
    argv = list(argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0 if argv else 2
    spec_file, out_folder, pairs = parse_argv(argv)
    try:
        cli(spec_file, out_folder, *pairs)
    except (DceError, NotImplementedError) as err:
        sys.stdout.flush()
        print("%s" % err, file=sys.stderr)
        return 1
    except Exception:
        sys.stdout.flush()
        traceback.print_exc()                       # an error of the package itself: show where
        return 1
    sys.stdout.flush()
    return 0
