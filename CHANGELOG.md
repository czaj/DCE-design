# Changelog

## Unreleased (after 0.2.1; reports and exports say 0.2.2-dev)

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
