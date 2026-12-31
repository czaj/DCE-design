# DCE-design: instructions for AI agents

Use this toolbox whenever you are asked to generate, check, compare or update an experimental design for a discrete choice experiment. Do not write a one-off search script: this code is tested against published designs and against designs made in Ngene, and it is reproducible.

Field reference: [SPEC.md](SPEC.md). Functions and options: [README.md](README.md). Below, `<toolbox>` is the folder that holds this file. Every command needs a working MATLAB installation in the session that runs it; if you have none, say so at once and do not improvise a design by other means.

## From a description of the study to choice cards

1. **Collect what a design needs.** Take it from the request; ask only for what is missing and cannot be assumed, and write down every assumption.

   | Needed | If the request does not say |
   |---|---|
   | Alternatives on a card; a status quo or opt-out; labelled or not | two unlabelled alternatives; ask whether there is a status quo |
   | Attributes, their levels, and the levels of the status quo | ask: nothing can be assumed here |
   | Which attributes are numbers (linear) and which are categories (dummy or effects coded, and against which level) | cost, time, distance linear; qualitative levels dummy coded against the status-quo level or the lowest one |
   | The model that will be estimated | multinomial logit; if a mixed logit is planned, the multinomial logit and a panel mixed logit together, equal weights |
   | Priors and where they come from | see step 2 |
   | Choice cards per respondent | 6 to 12; say what you chose |
   | Combinations that must not appear | none, except what step 3 adds |

   Rows and blocks follow from this: rows = a multiple of the number of levels of every attribute (the least common multiple gives exact level balance) and of the cards per respondent; blocks = rows / cards per respondent. `dce_check` says when the numbers do not fit and which ones would.

2. **Priors.** In this order of preference, and say which it was for every coefficient:
   - estimates of a pilot or an earlier wave: the estimate as the prior; with standard errors, a Bayesian prior `N(estimate, 1 to 2 standard errors)`;
   - estimates of a similar study, or a prior computed as `-WTP * costCoefficient` for a unit improvement in a linear model;
   - only the direction is known: a small prior with that sign, chosen so that the whole range of the attribute moves utility by a few tenths, or a Bayesian `U(0, value)` for a positive value or `U(value, 0)` for a negative one; mark it as chosen by judgement;
   - nothing is known: zero priors, or an orthogonal design (`type`), and say that the design is then not tuned to the study.

   A prior is **per unit of the attribute as it is coded in the specification**: a coefficient reported per 10 zloty or for prices in thousands must be converted. For a dummy coded attribute the priors are those of the non-base levels **in the order in which the levels are listed**. The prior of a lognormal coefficient is the mean of the underlying normal, i.e. the logarithm of the absolute median of the coefficient. For a negative lognormal, specify the negative sign separately.

3. **Write the specification** as JSON and save it next to where the design will live; it is the record of how the design was made. Keep to what was asked. A rule that the request does not state (for instance "a programme must improve on the status quo") costs efficiency: add it only when it is clearly meant, list it among the assumptions, and prefer the built-in forms (`dominance`, `maxProb`) to long `reject` lists.

4. **Check before the search** and read the answer:
   ```
   matlab -batch "addpath('<toolbox>'); dce_cli('spec.json', '', 'Check', true)"
   ```
   The `DCE_RESULT` line holds, for every model, `reading`: one sentence per coefficient that says what it multiplies, against which base level, its prior and what the prior does over the range of the attribute. Compare each sentence with the request. `warnings` lists what is probably an error: a prior that moves utility by more than 6 over its range (units), a positive cost coefficient (sign), coefficients that no design can tell apart (named, with the combination that is the same in every alternative), level frequencies that cannot be met. Resolve every warning or explain it. `dce_check('spec.json')` prints the same for a person.

5. **Generate**:
   ```
   matlab -batch "addpath('<toolbox>'); dce_cli('spec.json', 'outputs/design_v1')"
   ```
   The last line printed starts with `DCE_RESULT ` followed by JSON: `ok`, `objective`, per model `Derror` (and `simulationSE` for a simulated panel criterion), the checks, `warnings`, `sampleSize`, `seconds`, `notes`, `advice` and, under `files`, the full paths of the files written (`design`: `_design.csv`, `long`: `_long.csv`, `report`: `_report.txt`, `mat`, `json`, `xlsx`). Before it, one line per file says where it was saved, in the form `<what> saved to: <full path>`; the last of these is `Results saved to: <full path of the .xlsx>`. On failure `ok` is false, `error` holds an identifier (see below) and MATLAB exits with a non-zero status.

6. **Verify the design.**
   - `constraintsOK`, `frequenciesOK`, `duplicateTasks` 0, every model `identified`, `warnings` empty or explained.
   - `sampleSize`: respondents for an expected t-ratio of 1.96 on every coefficient of the criterion with a non-zero prior (replications of the design times the number of blocks, already multiplied), and the weakest coefficient. It is an approximation: it holds only if the priors are right and the respondents are spread evenly over the blocks. Before recommending a sample size, simulate (below) and look at the power and at the share of replications that could be estimated.
   - Predicted shares in the report: is the share of the status quo plausible?
   - Simulation, when the sample size, the willingness to pay or wrong priors matter: add `'Simulate', true, 'Cost', '<cost coefficient>'` (and `'Respondents', n`) to the `dce_cli` call, or run `dce_simulate` in MATLAB. It lets simulated respondents answer the design, estimates the multinomial logit and reports bias, standard errors, power and the spread of the willingness to pay; `'Truth', otherSpec` shows what happens when the true coefficients differ from the priors.
   - One run is enough. Small differences between seeds or runs are no reason to keep searching. For a panel model `simulationSE` is a rough diagnostic of the noise in the reported D-error at the prior means, relative to it: differences of that order say nothing. To rank two close designs, evaluate both with the same seeds and more draws. The advice says how many of the best starts ended within 1% of the best; where that matters, more rounds (`'Kicks', 960`) help more than other seeds.

7. **Report to the researcher**, in plain words: what was assumed; the `reading` of the priors; D-error of each model (Bayesian mean and at the prior means); predicted choice shares; level counts and block balance; the respondents needed; the notes, warnings and advice; how the design compares with the one it replaces (step 8). **Always say where the files are**: give links to the files under `files` of `DCE_RESULT` (the same paths as on the `saved to:` lines), at least the workbook (`xlsx`: design, long format, models, choice shares, level counts, notes), the report (`report`) and the design (`design`). Quote numbers from these files or from the JSON, not from memory.

8. **Compare** with an existing design under the same specification, or update a design after a pilot (new priors, `'Start', 'old_design.csv'` to begin from the old cards):
   ```
   matlab -batch "addpath('<toolbox>'); dce_cli('spec.json', 'outputs/old_design_check', 'Evaluate', 'old_design.csv')"
   ```
   Designs are comparable only under the same priors, coding and parameters.

Within MATLAB the same steps are `dce_check(spec)`, `r = dce_design(spec)`, `dce_evaluate(spec, design)`, `dce_simulate(r)`, `files = dce_export(r, folder)`. `dce_export` returns the full paths of the files it wrote and prints the same `saved to:` lines (`'Verbose', false` silences them); `[txt, file] = dce_report(r, file)` does so for a report written on its own. `spec.type` selects a full factorial (`'full'`) or an orthogonal design (`'orthogonal'`, `'orthogonal-sequential'`) instead of an efficient one.

## Mistakes that pass without an error

The toolbox warns about some of these; the others only a comparison of the `reading` with the request can find.

- A prior in the wrong unit (per 10 or 100 instead of per 1; prices in thousands). Warned only when the effect is extreme.
- Priors of a dummy coded attribute attached to the wrong levels, or the wrong base level. The base is the first level listed unless `base` names another (in Ngene scripts: the last level).
- The wrong sign of a prior. Warned for cost-like names only.
- A lognormal prior given as the coefficient instead of the logarithm of its median.
- Bayesian priors requested but fixed numbers written, or the standard deviation taken as the standard error when two were asked for.
- Constants left out of the criterion (`constants = false`) without being asked: this is Ngene's default, not this toolbox's.
- A status-quo constant next to a dummy coded attribute whose base level only the status quo has: not identified (the toolbox stops and names the coefficients).
- Programmes that are no better than the status quo on any attribute (as a rule they only cost more). `dominance` compares only alternatives that are designed, so such tasks can be in the design; the advice counts them. Whether they belong in the survey is the researcher's decision, and excluding them costs efficiency (in one test 12% of the D-error): do not add the rule on your own. Report the number and offer the variant; if it is wanted, name the status quo in a list, `"dominance": ["a", "b", "sq"]` (it compares all pairs in both directions; for one direction only use `reject`).
- The number of respondents taken as the replications of the design without multiplying by the blocks: use `sampleSize.respondents`.
- A design edited by hand, or fielded from another file than the one the toolbox wrote.

## Rules

- **Never edit a design by hand** (for example to remove a dominated pair). Add the rule to `reject` / `require` / `dominance` and regenerate. Hand edits are how fielded cards end up different from the analysed design.
- **Field the file the toolbox wrote.** Build survey cards from `<name>_long.csv` or the xlsx, and keep the `.json` beside them.
- **Reproduction.** Keep the input specification, any starting cards, command, seed, package and MATLAB versions, and the draw method. Use a fixed number of starts and rounds for repeatable searches. A wall-clock limit can stop at different moves.
- **Zero priors** switch off the dominance check for that attribute and make the design "utility neutral" for it. If only the direction is known, use a small prior with that sign.
- **Status quo**: give its levels in `fixed`; a status-quo constant goes into its utility. If programme alternatives must not take status-quo levels, restrict them with `altLevels`.
- **Constants** enter the criterion by default. For a Bayesian design use the mean or median over prior draws and check `models(m).stat`.
- **Level balance** is strict by default. Under strong constraints use `frequency` with `min`/`max` instead of switching balance off; otherwise linear attributes collapse to their extreme levels.
- **Search**: leave `Method` and `Schedule` at their defaults. With exact level frequencies the search exchanges levels within columns; where frequencies have room it also replaces whole tasks from the feasible candidates. `result.search` and the advice say what was used and why.
- **Panel mixed logit** (`rppanel`): supply the actual block assignments when evaluating cards. The default respondent answers one block. Final D-errors integrate the priors requested in the specification. The search uses a Laplace approximation of the panel information; the reported D-error comes from the panel model itself, with its simulation error (`simulationSE`). Report `models(m).Derror` and its method. Compare designs with the same integration settings.
- **Several models.** For default normalized searches, compare designs using the same `search.evaluationReference` values and model weights. The evaluation-draw score is `search.evaluatedScore`; `objective` is the weighted sum of raw criteria.
- **Long runs** (Bayesian priors with many starts, large designs): `'Parallel', true` runs the starts on a parallel pool with the same result; `'MaxTime', seconds` returns the best design so far. `dce_cli` prints nothing while it works unless `'Verbose', 2` is given, which prints a line after each stage of the search (and the report) before the `saved to:` lines and `DCE_RESULT`.
- **Ngene files**: `dce_design('script.ngs')` works directly; `dce_readngd('file.ngd')` returns Ngene's design and its script. The translation uses this toolbox's conventions where Ngene's differ (constants in the criterion, Bayesian priors integrated, respondents answer one block, single-model reference scales) and lists each in `notes`; read them. To reproduce a value that Ngene reported, translate with `dce_ngene(script, 'Emulate', true)`. The toolbox reads Ngene scripts and does not write them. If a script is asked for, write it by hand (in Ngene the base level is the last one listed, and constants count only with `;con`) and check it: `dce_evaluate(dce_ngene('script.ngs'), design)` must give the same D-errors as `dce_evaluate(spec, design)`.
- **Do not overwrite deliverables**: `dce_export` refuses existing files; use a new `Name` or folder.

## Typical run times (one core of a desktop computer)

| Problem | Time |
|---|---|
| MNL, fixed priors, 18–36 rows | 10–60 s |
| MNL, fixed priors, 60 rows in 10 blocks, or 33 parameters | 2–3 min |
| Bayesian MNL (200 draws), 48 rows, 2–3 alternatives | 1–3.5 min |
| Panel mixed logit, 18–32 rows | 0.5–1 min |
| MNL + panel mixed logit, 20–36 rows in 3–5 blocks | 2–3.5 min |

## Error identifiers

| Identifier | Meaning | What to do |
|---|---|---|
| `dce:spec:file`, `dce:spec:json` | specification file not found, or not valid JSON | check the path (relative paths start at MATLAB's current folder) and the JSON |
| `dce:spec:unknownField` | misspelt or unsupported field | fix the name (the message lists the known ones) |
| `dce:spec:<field>` | any other problem with one field (`alternatives`, `attributes`, `altLevels`, `fixed`, `base`, `models`, `weights`, `blocks`, `type`, ...), also a value of the wrong type (text where a number is expected, a list where a struct is) | the message names the field and what it expects |
| `dce:spec:priors`, `dce:spec:random` | wrong number or form of priors | one entry per non-base level; see SPEC.md |
| `dce:spec:utility` | utility string not understood | `par[.dummy] * attr * attr + ...` |
| `dce:spec:constraint` | expression refers to an unknown name or has bad syntax | use `alternative.attribute` and MATLAB operators (`==`, `~=`, `&`, `|`) |
| `dce:spec:rows` | too few rows for the parameters: rows x (alternatives - 1) observations; in a panel model the means need these, all parameters together the independent probabilities of the choice sequences (alternatives^tasks - 1 per block) | more rows, larger blocks or fewer parameters |
| `dce:spec:frequency` | level counts cannot be met | adjust `frequency` or `rows` |
| `dce:search:infeasible` | constraints (with level balance) leave too few tasks, or none of the first starts could be built (a third of them, at least four; single starts that fail are only counted in the notes) | the message says which rule excludes what; relax it or use `frequency` bounds. If the request cannot be met, say so; do not drop a rule silently |
| `dce:search:notIdentified` | coefficients that no design can tell apart (the message names them and the combination that is the same in every alternative), or no start identified the model | drop one of the named coefficients or change the levels |
| `dce:search:exhaustive` | the problem is too large for `Method = 'exhaustive'` | use the default method |
| `dce:options:unknown`, `dce:options:value` | misspelt option, or a value it cannot take | see the options table in README.md |
| `dce:options:type`, `dce:options:pairs`, `dce:options:parallel` | options not given as name-value pairs; `Parallel` = `true` without the Parallel Computing Toolbox | complete the pairs; leave `Parallel` at `'auto'` |
| `dce:full:rows`, `dce:full:size`, `dce:orthogonal:rows`, `dce:orthogonal:type` | full factorial too large, or fewer tasks than rows; `MaxRows` too small; sequential design with different numbers of levels per alternative | the message gives the numbers |
| `dce:design:file` | design file (to evaluate, or to start from) not found | check the path |
| `dce:design:blocks` | missing or invalid block assignments | supply finite numeric block labels for each task |
| `dce:design:levels`, `dce:design:columns`, `dce:design:rows` | a design to evaluate or to start from does not match the specification | check column names, level values and the number of rows |
| `dce:panel:draws` | a panel model whose choice sequences must be simulated, with `PanelRespondents` or `EvalPanelRespondents` at 0 | leave them at their defaults |
| `dce:simulate:respondents`, `dce:simulate:replications`, `dce:simulate:model`, `dce:simulate:cost`, `dce:simulate:truth`, `dce:simulate:known` | an option of `dce_simulate` that it cannot use: `Cost` must be a negative linear coefficient of one attribute outside interactions; `Truth` must keep alternatives, levels, coding and regressors; coefficients taken as known cannot be simulated | the message names the coefficients or models to choose from |
| `dce:ngene:unsupported`, `dce:ngene:syntax`, `dce:ngene:format` | Ngene feature not supported, script not understood, or `.ngd` file without a script | write the specification directly |
| `dce:ngd:file`, `dce:ngd:format`, `dce:ngd:design` | `.ngd` file not found, not readable, or without the design asked for | check the file |
| `dce:export:exists` | output file exists (`dce_cli` looks before the search) | new name or folder |
| `dce:export:format`, `dce:export:file`, `dce:export:write` | unknown format; file cannot be written | csv, xlsx, json, mat or txt; check the folder |

## Checking the installation

```
matlab -batch "addpath('<toolbox>'); dce_selftest"
```
All checks must pass (two to three minutes). Run it after any change to the toolbox; `tests/run_tests.m` runs it together with the blocking tests. `tests/ai_tasks` holds 26 requests as a researcher would write them, with a checker (`check_ai_task`, `grade_ai_run`): give them to an agent that has only this repository to measure how often it delivers a correct design.
