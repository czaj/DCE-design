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
