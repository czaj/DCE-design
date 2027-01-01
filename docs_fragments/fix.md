# Work stream `fix`: text for the documentation

Corrections of the defects that the port of the toolbox to Python found (the list `FINDINGS.md` of the
round, numbers in brackets). Four sentences of the documents were themselves findings and are already
corrected in this branch: `README.md` (row `Restarts` of the options table, paragraph **Blocks**),
`SPEC.md` (paragraph **Full factorial**) and `AGENTS.md` (a row `dce_block:*` at the end of the table of
error identifiers). Everything else is below, ready to paste.

## CHANGELOG

Under "Fixed" of 0.6.0. No design, D-error or other number of a specification that worked changes; what
changes are errors, messages, notes and the cases named here.

- **Ngene scripts: a bracket that is not closed no longer changes a rule.** `;reject: (a.x = 30 and b.x = 30`
  was translated as `(a.x == 30 & b.x == 3)`: the last character was dropped and the script compiled to
  another rule. A `(` or `[` without its closing bracket, a closing bracket without an opening one and
  brackets closed in the wrong order are now `dce:ngene:syntax`, in every property, with the text of the
  rule or property. This also stops `;model(M1: ...` (a label that is not closed) and
  `b[-0.05 * x[1,2,3]` (a prior that is not closed), which were translated to a model without attributes
  (33).
- **Ngene scripts**: `;alg = all` is refused as intended (the test never matched) (32); `;fact ;rows = all`
  with a nesting `;cond` translates instead of stopping in MATLAB (34); with `'Emulate', true` a rule
  on two attributes of one alternative that also names a scenario variable, or an attribute that does
  not exist, is translated with a note instead of a MATLAB error (35), an attribute with one level gets
  no level counts (the compiler refused them), and rules that allow nothing give no `NaN` counts (36).
  `;rows = 1,2` was read as 12 rows and is now an error; levels `x[0:inf:1]` and an alternative named
  `1` are errors of the translator, not of MATLAB. A script with line ends of CR alone is read (a `?`
  comment used to swallow the rest of it).
- **`dce_simulate(..., 'Data', true)`** returned a table error when a block had one respondent or one
  task; it returns the choices (39).
- **Coefficients that no design can tell apart** (`dce_check`, `dce_design`): an exact dependency whose
  weights are whole numbers only after multiplication (3 and -2) now stops the search like any other
  (2); a dependency between regressors of very different size (a level of 20 million next to a
  constant) names all its coefficients and stops the search, where it named one coefficient and was a
  warning (3); regressors of the order 1e17 no longer stop the check with a MATLAB error (1); a model
  whose feasible tasks give fewer observations than it has coefficients is reported in the advice (4).
- **Panel model without random coefficients**: choice sequences that must be simulated raised
  `dce:panel:draws` although the respondents were there (12). A note says that `PanelIntegration` has
  no effect for such a model, and the advice no longer warns about draws that are not used (13).
- **Priors that make a choice certain** (a utility difference above about 700, as a rule a prior in the
  wrong unit) gave an information matrix of `NaN` and "not identified" without a reason. The numbers
  are unchanged; a note of the result and the advice now say in which task the utilities differ by how
  much, also when the difference is smaller and the matrix is merely singular (above 36) (14, 38).
- **`dce_full`**: `spec.blocks` is checked before it is used (text stopped MATLAB, 0 and 0.5 silently
  meant no blocks); the option `Block` is honoured; the messages for a fraction above `MaxRows`, for a
  fraction of the raw factorial and for `MaxRows` that is not whole fit the case; `'Constraints', NaN`
  is `dce:options:value` (15, 17, 18).
- **`dce_orthogonal`**: `spec.rows` and `spec.blocks` are checked before they are used (`dce:spec:rows`,
  `dce:spec:blocks`; negative, fractional and `NaN` rows were accepted); `Tries`, `Orders` and `MaxRows`
  of `Inf` are refused, because the search then has no end; the option `Block` is honoured; notes say
  that a first model other than a multinomial logit ranks the row orders by the constraints only, and
  that another `Seed` can find an array that a search missed (45, 47, 48). `dce_check` and the check
  mode of `dce_cli` refuse a sequential orthogonal design whose alternatives differ in their numbers
  of levels, as the construction does (46).
- **`dce_block`**: the table of candidates and `search.restartPsi` show the Psi that `out.Psi` reports
  (99.9999988 stood next to 100 for the same blocks); `Restarts` and `Iterations` that are no whole
  numbers are `dce_block:options` (22).
- **Advice**: `dominance = 'off'` counts as `false` (23); the measured speed behind the predicted time of
  an exhaustive search is the fastest of five timings after a first call, so that it no longer jumps by
  powers of ten on a busy computer (24); a share that is not exactly 0 or 100 per cent is never printed
  as such ("2939 of them feasible (0.2%)", "under 0.1%", "over 99.9%"), also in `dce_check`, the report
  and the messages of the search (25).
- **Report**: with all correlations zero the line reads "0.00 (no two columns are correlated)" instead
  of naming one column twice (27).
- **Export**: an infinite number on any sheet of the workbook is an empty cell, and the sheet Notes
  lists the columns (`writetable` stores 65535 for `Inf` and `-Inf`; only the criteria of the sheet
  Models were guarded) (28).
- **`dce_evaluate`**: a `Block` column of ones no longer adds `blocks = 1` to the specification, so an
  exported design without blocks that is evaluated again from its file keeps its `specHash` (29).
- **Search**: level frequencies that force a repeated task are named as the cause, with what to change;
  the message used to read "100.0% are feasible (excluded by: )" (37). `Method = 'exhaustive'` no
  longer raises the `MaxTime` error when the limit passes while the last designs are evaluated.
- **`dce_cli`**: `Truth`, `Data` and `Model` reach the simulation, and a `Seed` given in the call is
  also the seed of the simulation, which always ran with seed 1 (40).
- **`dce_readngd`**: a byte order mark no longer hides the column `Design` (50); the number of the
  design is checked, also for a file without that column, and the error says which designs the file
  holds (51); a column name twice or a name that a table cannot have is `dce:ngd:format`; line ends of
  CR alone are line ends (52).

## README

Options of `dce_cli`: replace the rows `Model, Priors, ...` and `Respondents, ...` by

| Option | Default | Meaning |
|---|---|---|
| `Priors`, `SEMultiplier`, `Correlated`, `Map`, `Partial`, `MaxEffect`, `Field`, `Search` | as in `dce_update` | with `Update` only |
| `Model` | the first model | with `Update`: the model that the estimates belong to (as in `dce_update`). With `Simulate` and no `Update`: the model that generates the choices (name or number, as in `dce_simulate`). Without either it is an error |
| `Respondents`, `Replications`, `Cost`, `Estimate`, `Draws`, `StartValues` | as in `dce_simulate` | with `Simulate` only |
| `Truth` | none | with `Simulate`: the file of a second specification whose priors are the true values (as in `dce_simulate`) |
| `Data` | false | with `Simulate`: true writes the choices of the first replication in long format to `<name>_simulated.csv` (`files.simulated` of `DCE_RESULT`; an existing file is `dce:export:exists` before the search) |
| `SimModel` | the first model | with `Simulate`: the model that generates the choices, for a call that also has `Update` (where `Model` is the model of the update). `Model` and `SimModel` together without `Update` are an error |
| `Seed` | 1 | passed to `dce_design` or `dce_evaluate` as before; given in the call, it is also the seed of the simulation (a seed in `search` of the specification is the design's only, and the simulation then uses 1) |

Options of `dce_full` and `dce_orthogonal` (where they are described): `Block` (true) assigns blocks
when `spec.blocks` is above 1; false leaves the tasks in one block. `Tries`, `Orders` and `MaxRows` of
`dce_orthogonal` must be finite.

Paragraph on Ngene files, one sentence: "A bracket that is not closed is an error (`dce:ngene:syntax`)
that quotes the rule; nothing is translated."

## SPEC

- Result, `notes`: a panel model without random coefficients gets the note that `PanelIntegration` has
  no effect; a model that the design does not identify gets, where it applies, the note that names the
  task in which the utilities of the alternatives differ by more than 36 at the prior means (the same
  sentence is in the advice).
- `DCE_RESULT`, `files`: `simulated`, the file of simulated choices, with `'Simulate', true, 'Data', true`.
- `dce_evaluate`: block labels that are all the same are no blocking; the specification of the result
  then has no `blocks` (unless it said `blocks = 1` itself).
- Other design types, orthogonal: "`rows` must be a whole number of at least 2 where it is given."
- Check mode (`dce_check`, `dce_cli` with `Check`): a sequential orthogonal design that cannot be built
  is the error `dce:orthogonal:type`.

## AGENTS

- Step 6, simulation: replace "(`Truth`, `Model` and `Data` work in `dce_simulate` only; `dce_cli` does
  not pass them)" by "`'Truth', 'otherSpec.json'` shows what happens when the true coefficients differ
  from the priors, `'Model'` names the model that generates the choices, `'Data', true` writes the
  simulated choices to `files.simulated`, and a `'Seed'` given in the call is also the seed of the
  simulation".
- Error table, row `dce:options:unknown`, `dce:options:value`: delete "`Truth` or `Data` passed to
  `dce_cli`"; add "`Model` without `Update` or `Simulate`; `Model` next to `SimModel` without `Update`;
  `Tries`, `Orders` or `MaxRows` of `Inf` in an orthogonal design".
- Row `dce:spec:<field>`: add "also from `dce_full` and `dce_orthogonal`, which check `rows` and
  `blocks` before they build the design".
- Row `dce:search:infeasible`: add to the meaning "or the level frequencies force a repeated task (the
  message names the column and the level)"; to what to do "fewer rows, wider `frequency`, or
  `unique = false`".
- Row `dce:search:notIdentified`: add "a dependency with whole-number weights of any size counts".
- Row `dce:full:...`, `dce:orthogonal:type`: add "`dce:orthogonal:type` also from the check mode".
- Row `dce:ngene:...`: add "a bracket that is not closed (`dce:ngene:syntax`, with the rule)".
- Row `dce:ngd:...`: "`dce:ngd:design`: the design asked for is not a whole number from 1 to the number
  of designs in the file (the message says which designs it holds); `dce:ngd:format`: also a column
  name twice".
- Mistakes that pass without an error, first item (a prior in the wrong unit): add "When the design is
  then reported as not identified, a note and the advice name the task in which the utilities differ by
  how much."
