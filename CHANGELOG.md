# Changelog

## 0.5.0 (not released; branch review-fable, 2026-12-31)

Results that change for the same specification and seed:

- **Panel integration by importance sampling.** When all sequences are listed,
  evaluation automatically raises the draw count to use available points, up
  to 2,048 per set for the automatic increase. Larger requested counts stand.
  In a 16-sequence example the relative range across six row orders fell from
  1.20% to 0.20%. One estimate changed from 0.33684 to 0.33942 against a
  20,000-draw reference of 0.33949. Effects depend on the design. This can
  change information, criteria, precision, candidate rankings and chosen cards.
- **`altLevels` for an attribute with one level in `attributes`** are used. They were
  ignored without a word: the attribute stayed a constant in every alternative.
- **A status quo named in a `dominance` list** is compared with the designed
  alternatives: both directions of dominance and identical profiles are excluded.
  Such a list had no effect on alternatives without designed columns.

New:

- **`dce_check` reads every coefficient back in one sentence** (level, base level, prior,
  and by how much the prior moves utility over the range of the attribute; field
  `reading`), and the advice warns about a prior that moves utility by more than 6 over
  its range (units), a positive prior of a cost-like coefficient (sign), constants that
  are kept out of the criterion, and coefficients that no design can tell apart. The
  last are named with the combination of regressors that is the same in every
  alternative. `dce_design` stops with that message before it searches where all feasible
  tasks were listed and the dependency is exact; otherwise it is a warning. Coefficients
  taken as known and models with zero weight are left out.
- **`dce_cli(spec, '', 'Check', true)`**: the same as JSON (`mode`, `models.reading`,
  `warnings`), without a search and without files. `DCE_RESULT` of a design run has
  `warnings`, `sampleSize` and, for panel models, `simulationSE`.
- **`result.sampleSize`**: respondents for a t-ratio of 1.96 on every parameter with a
  non-zero prior (replications of the design times the blocks), with the weakest
  parameter; also a line of the report.
- **`dce_simulate`** and `dce_cli(..., 'Simulate', true)`: simulated respondents answer
  the design and a multinomial logit is estimated on their choices: bias, standard
  errors, power and coverage for a number of respondents, the distribution of the
  willingness to pay (`'Cost'`), true coefficients other than the priors (`'Truth'`),
  and the simulated choices as data (`'Data'`), also drawn from a mixed logit.
- **Simulation error of a panel D-error**: `models(m).panelIntegration.se`, a rough noise
  diagnostic for the D-error at the prior means relative to its value, in the report, in
  `DCE_RESULT` and, above 1%, in the advice. It can miss error from simulated
  sequence weights and dependence from shared draws. Check close comparisons
  across paired seeds and increased effective draw counts.
- **Advice** flags dominance in either direction and identical profiles against
  a fully specified fixed alternative under default settings.
- **`tests/ai_tasks`**: 26 requests as a researcher writes them, each with a gold
  specification, and a checker for what an AI agent delivers.
- **Option `Schedule = 'adaptive'`** (with `Extend`): the rounds of the search go to the
  four best starts in batches, and the search ends when two chains have reached the same
  objective (`result.search.schedule.agreed`). The default remains `'halving'`, the
  search of version 0.4.0: for the 15 designs of the comparison with Ngene and seeds 1
  to 3 the cards were the same as with version 0.4.0. This does not cover all
  specifications (see the first item for panel models with few choice sequences). In the
  comparisons, made with an earlier version of the option and without equal budgets, the
  adaptive schedule gave designs of similar quality and evaluated 1.2 times as many moves
  at the median of 28 designs. Tried on five designs and ten seeds and not taken, because
  they gave no better designs while evaluating a fifth to two fifths more moves: 48 starts
  instead of 12, and perturbations of three or five exchanges. Tried on fewer designs and
  not taken: perturbations that grow while a chain does not improve, moves to designs that
  are exactly as good, and perturbations that replace whole tasks. More rounds (`Kicks`)
  do help where the search has not converged.

Fixed:

- Values of the wrong type in a specification (`"blocks": "3"`, `"fixed": {"sq": 0}`,
  `"unique": "false"`, `"dominance": [1, 2]` and others) are `dce:spec:*` errors that
  name the field. They were MATLAB errors without an identifier, or were read as
  something else (`"weights": "1"` as 49, a numeric dominance list as "no dominance
  check").
- An attribute may have the name of a MATLAB keyword (`end`).
- `dce:search:infeasible` without any constraint says that the levels give too few
  distinct tasks; it said "excluded by: )".
- The AI guide (`AGENTS.md`) describes the route from a description of the study to the
  cards and lists the mistakes that pass without an error.
## 0.4.0 (2026-12-30)

Results that change for the same specification and seed: **`dce_design` finds other,
as a rule better designs**. The D-errors reported for a given design are the same as in
0.3.0, except those of panel models with simulated respondents (more respondents, see below).

- **Search.** The best random starts are now developed further by iterated local search:
  two random exchanges, a new local optimisation, and the better design is kept
  (`Kicks`, default 240 rounds for the best start, 60 with a panel model, 24 with Bayesian priors or
  cross-sectional mixed logit; `KickSize` 2). Until 0.3.0 every start got only 3 (1) rounds, and a longer search
  meant new starts.
- **Faster local search.** The gradient of the criterion ranks all moves of a column in one
  matrix product, and only promising ones are evaluated in full. For the D-error and the
  A-error it is also a lower bound, which tells at the end of the search which moves could
  still help. The information of tasks that have not changed is kept between rounds.
- **Panel mixed logit.** The search uses a Laplace approximation of the panel information
  (`PanelSurrogate = 'laplace'`, new default; `LaplaceDraws`). The multinomial logit at the
  prior means, used until 0.3.0, can order designs very differently from the panel criterion
  when the coefficients vary widely between respondents. The best designs are improved by
  exchanges within blocks and compared on the same approximation, which has no simulation
  noise. The second stage on the simulated panel criterion (`PanelPolish`) is off by default
  with the new surrogate. `'PanelSurrogate', 'mnl'` restores the old panel search.
- **Bayesian priors.** The search replaces a median over prior draws by the geometric mean of
  the middle half of the draws; the median of a few hundred draws is easily lowered for these
  draws only. The best design is optimised once more on a larger sample of prior draws, and
  the choice among the final designs is made on draws that the search has not used. Where a
  few draws dominate the mean D-error (wide priors), a longer search runs on 4096 draws.
- **Ngene scripts with `'Emulate', true`.** Attributes tied together by `;cond` get, as in
  Ngene, the level counts that follow when their allowed combinations occur equally often,
  instead of bounds of 0.5 to 1.5 times the balanced count. The comparison with Ngene in the README of
  0.3.0 used those bounds, which let the new designs E and K depart further from level
  balance than Ngene's and kept design G closer to it.
- **Reported panel D-errors** use 8000 simulated respondents instead of 2000 (2000 for each
  prior draw of a Bayesian model) where the choice sequences cannot all be listed. Their
  simulation noise was larger than the differences between good designs.
- **Level counts for one alternative.** `frequency` accepts a struct under the name of an
  alternative, for example `"price": {"altB": {"exact": [4, 6, 8]}}`.

New: `result.search.startKicks` and `result.search.laplaceStage`; the advice on the search
compares the starts that were developed further; more self-test checks (the gradient and its
bound, the local optimum, the Laplace approximation against the exact panel criterion).

## 0.3.0 (2026-12-26)

Results that change for the same specification and seed:

- **Lognormal random coefficients.** The dominance check, `maxProb`, the search for
  panel models and the blocking information used `m`, the mean of the underlying
  normal, as if it were the coefficient. They now use the coefficient at the prior
  mean, ±exp(m). Designs generated for such specifications can change; the D-errors
  reported for a given design do not. Some specifications that stopped with
  `dce:search:notIdentified` now work.
- **Attributes in large units** (levels from about 1e6 next to 0/1 attributes) are no
  longer reported as not identified, and panel D-errors with prices in units of about
  1e8 are right (they were up to 1.8 times too large). A model that is not identified is
  still reported as such, whatever the units.
- A dummy or effects coded attribute whose `altLevels` contain a level that is not in
  `attributes` is an error (`dce:spec:altLevels`); it was coded like the base level.
- **Constraints that were not applied as written.** Designs made with them can hold
  tasks that the rule excludes, with `constraintsOK` true: check them with
  `dce_evaluate`, or generate them again. This concerns `reject` / `require` with a
  product or ratio of two attributes (`a.cost / a.size`; most of them were refused);
  rules that name a level of a range such as `0.1:0.1:0.5` or `x[0:1:0.1]`, where 0.3
  was 0.30000000000000004 (without such a rule these ranges give the same tasks as before);
  and constraints of Ngene scripts that mix `or` and `and`
  (Ngene reads them from left to right) or compare a sum with a set.
- **Dominance check and fixed levels.** An attribute that is fixed at different levels in
  two compared alternatives, or fixed in one of them, now counts. So does an attribute that
  only one of two alternatives in a `dominance` list (starred ones in an Ngene script) has:
  it adds nothing to the utility of the other, and a note names it. Before, such attributes
  were ignored: tasks that are genuine trade-offs were excluded, and a dominated task was
  accepted where the ignored attribute alone decides (two levels of another attribute with
  equal priors).
- **Ngene scripts with two different priors for one parameter** use the first one, as
  Ngene does. The last one was used, without a note.
- **Blocks.** Sequential orthogonal designs with blocks are balanced in every
  alternative, not only in the first. Sequential designs, with or without blocks, no
  longer take a row order that does not identify the model because it has fewer dominated
  tasks. Full factorial and orthogonal designs whose blocks
  have fewer tasks than the cost has levels get the lowest and highest cost in every
  block where that is possible, like efficient designs; so does `dce_block` with
  `'Extremes'` together with `'Groups'`.
- **`Method = 'exhaustive'` with `unique = false`** also evaluates designs with repeated
  tasks.
- **Reported numbers** (the design and its D-error are the same): standard errors,
  t-ratios and sample sizes with `excludeMode = 'known'`, which were too large; the number
  of respondents of panel models with `panelUnit = 'design'` and blocks, which must not be
  multiplied by the blocks; information shares and D-errors without one block after the
  second stage for panel models; the upper bound on Psi for blocks of unequal sizes; the
  number of avoidable absent levels.

Everything else gives the same designs and numbers as 0.2.1.

Fixed:

- `dce_design` runs without the Parallel Computing Toolbox.
- Sequential orthogonal designs with a mixed logit as the first model.
- Evaluating a design table or an exported csv: levels such as 1/3, names that differ
  only in case, a missing column (now an error), scenario variables as Ngene lists them,
  attributes called `Block`, `Task` or `Alternative`.
- Checks and error identifiers for `Parallel`, `Verbose`, `Tries`, `Orders`, `MaxRows`,
  `Constraints`, `Formats` and for design files that do not exist.
- Without the Statistics and Machine Learning Toolbox the result says that Halton draws
  were used.
- A random start that cannot be built under tight constraints is left out and counted in
  the notes; it ended the whole search. The search gives up when the first third of the
  starts, at least four, all fail. A valid starting design is always used, also
  when feasible tasks are too rare to be found at random.
- Panel models with few rows (four parameters from three binary choices per respondent)
  are no longer refused: rows x (alternatives - 1) limits the means only, and all
  parameters together the number of possible choice sequences, given the sizes of the
  blocks. A panel model with a single coefficient no longer crashes.
- Errors instead of a silent misreading: two comparisons in a row in a constraint
  (`20 <= a.cost <= 40` excluded nothing), priors with a decimal comma ('0,3' was read as
  3), an empty `'Evaluate'` or an `'Overwrite'` given as text in `dce_cli` and
  `dce_export`, an unknown `'Select'` in `dce_block`, a `Checkpoint` in a folder that does
  not exist, and Ngene scripts in which only some alternatives copy an attribute (`x[x]`).
- Random parameters in an Ngene script for an mnl design enter with their means; the note
  that says so is now written.
- The workbook leaves the D-error of a model that is not identified empty (it showed
  65535) and explains it on the sheet Notes.
- A search that `MaxTime` ends between two kicks says so.
- Advice: the number of possible designs of large problems, when an exhaustive search is
  recommended and how long it takes, the median of the other parameters, blocks with
  fewer tasks than levels, priors that leave the sign open. `dce_advise` accepts
  specifications for full factorial and orthogonal designs.
- Notes on dominated tasks and on the number of rows in orthogonal designs.

New:

- `dce_export` and `dce_report` return full paths and print one line per file,
  `<what> saved to: <path>` (last: `Results saved to: <...>.xlsx`); `'Verbose', false`
  silences `dce_export`.
- `dce_cli`: `'Verbose', 1` or `2` shows the report and the progress; existing output
  files are reported before the search; the line `DCE_RESULT` is plain ASCII.
- More self-test checks; `tests/run_tests.m` leaves the caller's workspace alone.
- `AGENTS.md` says how an AI agent gives the user links to the files, and `CLAUDE.md`
  points to it.

## 0.2.1 (2026-11-21)

The state described in [FEATURES.md](FEATURES.md).
