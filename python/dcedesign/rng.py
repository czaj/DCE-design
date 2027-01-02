"""Random numbers of the package: one independent stream per purpose, all determined by ``Seed``.

These are numpy's generators, not MATLAB's (its ``randn`` and scrambled Sobol
points have no public definition). Where the numbers are MATLAB's own they
come from ``_matlab.MatlabMT`` (its 'mt19937ar' streams: the fixed samples
with seed 4711, the candidate pool, random fractions) and from
``_mrg.MatlabMRG`` (its 'mrg32k3a' substreams: the starts, column orders and
perturbations of the search, which therefore follows MATLAB's path for a
seed, see ``search.multistart``). The streams below serve everything else
(blocking, Sobol draws, simulation) and a search on request
(``search.multistart.numpy_streams``).

A stream never depends on how many numbers another stream has used: every
start, every stage and every purpose has its own. That keeps results
independent of the order of the work (and of parallel execution).
"""
from __future__ import annotations

import numpy as np

# purposes (first key of a stream); add new ones at the end, never renumber
START = 0           # the random start of a design (index: number of the start)
KICK = 1            # perturbations of a chain (stage, index: chain)
FINAL = 2           # the final look at the best design
MORE_DRAWS = 3      # confirmation on more draws
POOL = 4            # the sample of candidate tasks for row exchange
BLOCK = 5           # the blocking search (index: restart)
FULL = 6            # the random fraction of a full factorial
OA = 7              # the search for an orthogonal array
SIMULATE = 8        # simulated choices of dce_simulate (index: replication)
POLISH = 9          # visiting order of the panel stage
PRIOR = 10          # prior draws of a model (index: model)
COEF = 11           # random-coefficient draws of a model
RESPONDENTS = 12    # simulated respondents of a panel model
CHOICES = 13        # uniforms that decide their choices
IMPORTANCE = 14     # pools of normal points for importance sampling


def stream(seed: int, purpose: int, stage: int = 0, index: int = 0) -> np.random.Generator:
    """The generator for one purpose: ``Generator(PCG64(SeedSequence([seed, purpose, stage, index])))``."""
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([int(seed), int(purpose), int(stage), int(index)])))
