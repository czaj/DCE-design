"""Search and evaluation options. Port of private/dd_options.m.

The options have the names of the MATLAB toolbox (``Restarts``, ``Kicks``,
``Seed``, ...), so that a specification with a ``search`` block and AGENTS.md
serve both languages.
"""
from __future__ import annotations

import math
import os
import re
import time
from dataclasses import dataclass, fields
from typing import Any, Mapping, Optional

import numpy as np

from ._matlab import is_bool, is_number
from .errors import DceError


@dataclass
class Options:
    Seed: int = 1                       # one seed fixes starts and draws
    Restarts: Optional[int] = None      # random starts (None = 12; 4 for costly problems)
    Kicks: Optional[int] = None         # perturb-and-reoptimise rounds of the best start (None = 960; 60 panel; 24 Bayesian or rp)
    Method: str = "auto"                # 'auto', 'swap', 'rowexchange', 'both' or 'exhaustive'
    CandidateMax: int = 3000            # candidate tasks for row exchange
    ExhaustiveMax: float = 2e6          # largest number of designs that Method 'exhaustive' will evaluate
    KickSize: int = 2                   # random swaps per perturbation
    Schedule: str = "halving"           # 'halving' or 'adaptive'
    Extend: int = 2                     # Schedule 'adaptive': times the search may go on
    MaxPasses: int = 200                # passes of the local search
    Tol: float = 1e-9                   # relative improvement that counts
    MaxTime: float = math.inf           # seconds; when reached, the best design so far is returned
    Parallel: Any = "auto"              # 'auto', True or False
    BayesDraws: int = 128               # prior draws during the search
    EvalBayesDraws: int = 2048          # prior draws for the reported values
    ScreenDraws: int = 8                # prior draws on which moves are ranked before full evaluation
    ScreenTop: int = 4                  # a quarter of the moves of a column that are evaluated in full
    FullCheck: bool = False             # evaluate all moves on all prior draws before a search stops
    RandomDraws: int = 128              # random-coefficient draws during the search
    EvalRandomDraws: int = 1000         # random-coefficient draws for the reported values
    DrawType: str = "sobol"             # 'sobol' or 'halton'
    PanelSurrogate: str = "laplace"     # 'laplace', 'mnl' or 'rp'
    LaplaceDraws: int = 32              # coefficient draws of the Laplace surrogate
    PanelPolish: Optional[int] = None   # passes on the simulated panel criterion (None = 0; 3 unless PanelSurrogate is 'laplace')
    PanelIntegration: str = "importance"  # 'importance' or 'prior'
    PanelDraws: int = 32                # draws per choice sequence during the search
    EvalPanelDraws: int = 128           # draws per choice sequence for the reported values
    PanelExactMax: float = 5000         # enumerate choice sequences up to this many per respondent
    PanelRespondents: int = 500         # simulated respondents of the PanelPolish stage
    EvalPanelRespondents: int = 8000    # simulated respondents for the reported values
    PanelBayesDraws: int = 16           # prior draws used for panel evaluations
    EvalNoiseReps: int = 2              # panel models: repetitions of the final evaluation for the noise of its value (0 = none)
    Normalize: Optional[bool] = None    # scale each model by its own best value (None = when several models)
    Candidates: int = 3                 # best distinct designs that are blocked and fully evaluated
    Block: bool = True                  # assign blocks when spec.blocks > 1
    BlockRestarts: int = 30             # random starts of the blocking search
    Start: Any = None                   # starting design (level values, S-by-K) or a result
    MxlCheck: str = "report"            # multinomial logits only: evaluate the panel mixed logit that goes with the model on the finished design ('report'), not at all ('off'), or return only a design that identifies it ('guard')
    MxlSpread: Any = (0.5, 0.25)        # spreads of that mixed logit: the larger of Rel * |prior mean| and Abs / range of the regressor
    Checkpoint: str = ""                # file that receives the best design after every start
    Verbose: Any = 1
    method: str = "auto"                # the method in lower case (set here, later the one that was used)
    deadline: float = math.inf          # value of time.time() at which MaxTime is reached


_NAMES = [f.name for f in fields(Options) if f.name not in ("method", "deadline")]


def _empty(v: Any) -> bool:
    return v is None or (isinstance(v, (list, tuple, str)) and len(v) == 0)


def _int_like(v: Any) -> bool:
    return is_number(v) and math.isfinite(v) and v == round(v)


def _not_count(v: Any, lowest: float) -> bool:
    """dd_options, notCount: a count is a real, finite whole number of at least ``lowest`` (Inf equals its rounded value)."""
    return not _int_like(v) or v < lowest


def _spread(v: Any) -> list:
    """Option MxlSpread as [Rel, Abs]; from a command line it is text: '0.5 0.25' or '[0.5, 0.25]'."""
    if isinstance(v, str):
        from .ngene import _str2double

        v = [_str2double(x) for x in re.split(r"\s+", re.sub(r"[\[\],;]", " ", v).strip())]
    a = np.asarray(v) if isinstance(v, (list, tuple, np.ndarray)) else np.zeros(0)
    if a.size != 2 or a.dtype.kind not in "iuf" or not np.all(np.isfinite(a)) or np.any(a < 0) or not np.any(a > 0):
        raise DceError("options:value", "Option MxlSpread must be two non-negative numbers, not both zero: [Rel Abs], for the spreads "
                                        "max(Rel * |prior mean|, Abs / range of the regressor).")
    return [float(x) for x in a.ravel()]


def make_options(spec: Optional[Mapping[str, Any]] = None, /, **name_value: Any) -> Options:
    """Defaults, overridden by ``spec['search']``, overridden by keyword arguments (dd_options).

    Names are not case sensitive. Raises ``dce:options:unknown``,
    ``dce:options:type`` and ``dce:options:value``.
    """
    o = Options()
    if spec is not None and "search" in spec and not _empty(spec["search"]):
        if not isinstance(spec["search"], dict):
            raise DceError("options:type", "spec.search must be a struct of options.")
        for k, v in spec["search"].items():
            _set_one(o, k, v)
    for k, v in name_value.items():
        _set_one(o, k, v)

    if not _empty(o.Restarts) and (not _int_like(o.Restarts) or o.Restarts < 1):
        raise DceError("options:value", "Option Restarts must be a positive integer.")
    for name in ("KickSize", "MaxPasses", "BayesDraws", "EvalBayesDraws", "RandomDraws", "EvalRandomDraws", "PanelExactMax",
                 "PanelBayesDraws", "Candidates", "BlockRestarts", "ScreenDraws", "ScreenTop", "PanelDraws", "EvalPanelDraws",
                 "LaplaceDraws"):
        v = getattr(o, name)
        if not _int_like(v) or v < 1:
            raise DceError("options:value", "Option %s must be a positive integer.", name)
    if not _empty(o.Kicks) and (not _int_like(o.Kicks) or o.Kicks < 0):
        raise DceError("options:value", "Option Kicks must be a non-negative integer.")
    if not _empty(o.PanelPolish) and (not _int_like(o.PanelPolish) or o.PanelPolish < 0):
        raise DceError("options:value", "Option PanelPolish must be a non-negative integer.")
    if _not_count(o.PanelRespondents, 0) or _not_count(o.EvalPanelRespondents, 0):
        raise DceError("options:value", "Options PanelRespondents and EvalPanelRespondents must be non-negative integers.")
    if _not_count(o.EvalNoiseReps, 0):
        raise DceError("options:value", "Option EvalNoiseReps must be a non-negative integer (0 switches the repetitions of the evaluation off).")
    if not _int_like(o.Seed) or o.Seed < 0:
        raise DceError("options:value", "Option Seed must be a non-negative integer.")
    o.Seed = int(o.Seed)
    o.DrawType = str(o.DrawType).lower()
    if o.DrawType not in ("sobol", "halton"):
        raise DceError("options:value", "Option DrawType must be 'sobol' or 'halton'.")
    o.Schedule = str(o.Schedule).lower()
    if o.Schedule not in ("adaptive", "halving"):
        raise DceError("options:value", "Option Schedule must be 'adaptive' or 'halving'.")
    if not _int_like(o.Extend) or o.Extend < 0:
        raise DceError("options:value", "Option Extend must be a non-negative integer.")
    o.Method = str(o.Method).lower()
    if o.Method not in ("auto", "swap", "rowexchange", "both", "exhaustive"):
        raise DceError("options:value", "Option Method must be 'auto', 'swap', 'rowexchange', 'both' or 'exhaustive'.")
    if not _int_like(o.CandidateMax) or o.CandidateMax < 10:
        raise DceError("options:value", "Option CandidateMax must be an integer of at least 10.")
    o.method = o.Method
    o.PanelIntegration = str(o.PanelIntegration).lower()
    if o.PanelIntegration not in ("importance", "prior"):
        raise DceError("options:value", "Option PanelIntegration must be 'importance' or 'prior'.")
    if o.PanelDraws < 16 or o.EvalPanelDraws < 16:
        raise DceError("options:value", "Options PanelDraws and EvalPanelDraws must be at least 16.")
    o.PanelSurrogate = str(o.PanelSurrogate).lower()
    if o.PanelSurrogate not in ("laplace", "mnl", "rp"):
        raise DceError("options:value", "Option PanelSurrogate must be 'laplace', 'mnl' or 'rp'.")
    if not (is_number(o.MaxTime) and o.MaxTime > 0):
        raise DceError("options:value", "Option MaxTime must be a positive number of seconds.")
    if isinstance(o.Parallel, str):
        o.Parallel = o.Parallel.lower()
        if o.Parallel not in ("auto", "on", "off"):
            raise DceError("options:value", "Option Parallel must be 'auto', true or false.")
    elif is_bool(o.Parallel) or is_number(o.Parallel):
        o.Parallel = bool(o.Parallel)
    else:
        raise DceError("options:value", "Option Parallel must be 'auto', true or false.")
    if not (is_number(o.Verbose) or is_bool(o.Verbose)):
        raise DceError("options:value", "Option Verbose must be 0 (silent), 1 (summary) or 2 (progress).")
    if not isinstance(o.MxlCheck, str) or o.MxlCheck.lower() not in ("report", "off", "guard"):
        raise DceError("options:value", "Option MxlCheck must be 'report', 'off' or 'guard'.")
    o.MxlCheck = o.MxlCheck.lower()
    o.MxlSpread = _spread(o.MxlSpread)
    if not _empty(o.Checkpoint):
        folder = os.path.dirname(str(o.Checkpoint))
        if folder and not os.path.isdir(folder):
            raise DceError("options:value", "Option Checkpoint: the folder %s does not exist.", folder)
    o.deadline = time.time() + o.MaxTime
    return o


def _set_one(o: Options, name: str, value: Any) -> None:
    hit = [n for n in _NAMES if n.lower() == str(name).lower()]
    if not hit:
        raise DceError("options:unknown", "Unknown option '%s'. Options: %s.", name, ", ".join(_NAMES))
    if isinstance(value, (list, tuple)) and len(value) == 1 and hit[0] != "Start":
        value = value[0]
    setattr(o, hit[0], value)
