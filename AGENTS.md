# DCE-design: instructions for AI agents

Use this toolbox whenever you are asked to generate, check, compare or update an experimental design for a discrete choice experiment. Do not write a one-off search script: this code is tested against published designs and against designs made in Ngene, and it is reproducible.

Field reference: [SPEC.md](SPEC.md). Functions and options: [README.md](README.md). Below, `<toolbox>` is the folder that holds this file. Every command needs a working MATLAB installation, or Python with the package in `python/`, in the session that runs it; if you have neither, say so at once and do not improvise a design by other means. The commands below are given for both. Text that names a MATLAB function or writes options as `'Name', value` holds for Python as the next section translates it.

## Without MATLAB

The folder `python/` holds the toolbox as a Python package with the same specifications, options, result fields, error identifiers and files. It needs Python 3.10 or newer; `numpy` and `scipy` are installed with it, and `openpyxl` (the extra `xlsx`) for the workbook:

```
python -m pip install "<toolbox>/python[xlsx]"
```

Without installing, set the environment variable `PYTHONPATH` to `<toolbox>/python`. A `dce_cli` call becomes a command line: its arguments are written as words, without the parentheses, commas and quotes of MATLAB.

| MATLAB | Python |
|---|---|
| `dce_cli('spec.json', 'folder', 'Name', value, ...)` | `python -m dcedesign spec.json folder Name value ...` |
| `dce_cli('spec.json', '', 'Check', true)` | `python -m dcedesign spec.json Check true` |
| `dce_selftest` | `python -m dcedesign selftest` |
| `check_ai_task`, `grade_ai_run` | `python -m dcedesign.ai_tasks check <task id> <folder>`, `python -m dcedesign.ai_tasks grade <run folder>` |
| `dce_check(spec)`, `dce_design(spec, 'Seed', 3)`, `dce_evaluate(spec, design)` | `dcedesign.check(spec, Verbose=True)`, `dcedesign.design(spec, Seed=3)`, `dcedesign.evaluate(spec, design)` |
| `dce_simulate(r)`, `dce_update(spec, estimates, oldDesign)` | `dcedesign.simulate(r)`, `dcedesign.update(spec, estimates, old_design)` |
| `dce_export(r, folder)`, `dce_report(r, file)`, `dce_advise(x)` | `dcedesign.export(r, folder)`, `dcedesign.report(r, file)`, `dcedesign.advise(x)` |
| `dce_full(spec)`, `dce_orthogonal(spec)`, `dce_block(X, B)` | `dcedesign.full(spec)`, `dcedesign.orthogonal(spec)`, `dcedesign.block(X, B)` |
| `dce_ngene(script, 'Emulate', true)`, `dce_readngd(file)` | `dcedesign.ngene(script, Emulate=True)`, `dcedesign.read_ngd(file)` |

In Python a specification is a dict or a file, and a result is a dict: `result.search` is `result["search"]`, `models(1)` is `result["models"][0]`. Numbers of models given as an option (`Model`) start at 1 in both.

What differs:

- **Files.** No `.mat` file is written: `files` has no `mat`, and a line `Note: No .mat file: ...` comes before the `saved to:` lines. Without `openpyxl` there is no workbook either, and `notes` says so.
- **Estimates of a pilot in a `.mat` file** (step 9) are refused when the file was saved with `-v7.3` or holds a MATLAB table (`dce:update:estimates`), or when the names are MATLAB strings (`dce:update:results`). The message says how to save them instead.
- **Serial.** `Parallel` is accepted, and the starts of the search and the replications of the simulation run one after another.
- **The same seed.** A multinomial logit with fixed priors gets, as a rule, the same choice tasks as in MATLAB; where two moves tie to the last digit the design can be another one of the same quality. The blocks are the package's own. Designs with Bayesian priors, with a panel model, and all simulated values rest on other random draws, so they differ from MATLAB's for the same seed.
- **Errors.** A call without an output folder is `dce:export:file`. An error of the package itself has an identifier that starts with `python:`. `dce:options:parallel` does not occur.

## From a description of the study to choice cards

1. **Collect what a design needs.** Take it from the request; ask only for what is missing and cannot be assumed, and write down every assumption.

   | Needed | If the request does not say |
   |---|---|
   | Alternatives on a card; a status quo or opt-out; labelled or not | two unlabelled alternatives; ask whether there is a status quo |
   | Attributes, their levels, and the levels of the status quo | ask: nothing can be assumed here |
   | Which attributes are numbers (linear) and which are categories (dummy or effects coded, and against which level) | cost, time, distance linear; qualitative levels dummy coded against the status-quo level or the lowest one |
   | The model that will be estimated | multinomial logit; if a mixed logit is planned, the multinomial logit and a panel mixed logit together, equal weights |
   | What the design must be good at | all coefficients (the D-error); willingness to pay or the smallest sample only if the request says so (step 3) |
   | Priors and where they come from | see step 2 |
   | Choice cards per respondent | 6 to 12; say what you chose |
   | Combinations that must not appear | none, except what step 3 adds |

   Rows and blocks follow from this: rows = a multiple of the number of levels of every attribute (the least common multiple gives exact level balance) and of the cards per respondent; blocks = rows / cards per respondent. `dce_check` says when the numbers do not fit and which ones would.

2. **Priors.** In this order of preference, and say which it was for every coefficient:
   - estimates of a pilot or an earlier wave: the update of step 9 writes them into the specification, with their standard errors or covariance matrix as a Bayesian prior. By hand: the estimate as the prior; with standard errors, a Bayesian prior `N(estimate, 1 to 2 standard errors)`;
   - estimates of a similar study, or a prior computed as `-WTP * costCoefficient` for a unit improvement in a linear model;
   - only the direction is known: a small prior with that sign, chosen so that the whole range of the attribute moves utility by a few tenths, or a Bayesian `U(0, value)` for a positive value or `U(value, 0)` for a negative one; mark it as chosen by judgement;
   - nothing is known: zero priors, or an orthogonal design (`type`), and say that the design is then not tuned to the study.

   A prior is **per unit of the attribute as it is coded in the specification**: a coefficient reported per 10 zloty or for prices in thousands must be converted. For a dummy coded attribute the priors are those of the non-base levels **in the order in which the levels are listed**. The prior of a lognormal coefficient is the mean of the underlying normal, i.e. the logarithm of the absolute median of the coefficient. For a negative lognormal, specify the negative sign separately.

3. **Write the specification** as JSON and save it next to where the design will live; it is the record of how the design was made. Keep to what was asked. A rule that the request does not state (for instance "a programme must improve on the status quo") costs efficiency: add it only when it is clearly meant, list it among the assumptions, and prefer the built-in forms (`dominance`, `maxProb`) to long `reject` lists.

   **Criterion.** Leave `criterion` at the D-error and do not switch it on your own: a request that asks how many respondents are needed, or that derives priors from a willingness to pay, is answered with the default design (`sampleSize` and `wtp` of the result). When the researcher wants the design itself made for the willingness to pay, use `"criterion": "c"`, or the weighted sum of `"d"` and `"c"` when the other coefficients matter too (the model listed twice in `models`, each entry with its own `criterion`); for the smallest sample, `"criterion": "s"`. Where that would fit the study but was not asked for, offer it. In a valuation study name the cost coefficient in any case, `"wtp": {"cost": "<cost coefficient>"}`: this changes no design, and the ratios are then reported for the coefficient that is meant. Report the D-error next to that of the default design, same seed: in tests it rose by 10.5 to 26.6%, by 1.7 to 7.8% for the weighted sum. Two traps: the C-error is in squared units of the cost attribute, so when the ratios differ in size (the advice says when by more than a factor of 10) add `"weights": "relative"` to `wtp`; and with Bayesian priors leave `stat` out for `"c"` and `"s"`, so that the median over the prior draws is used (their mean does not exist for a prior that reaches zero).

4. **Check before the search** and read the answer:
   ```
   matlab -batch "addpath('<toolbox>'); dce_cli('spec.json', '', 'Check', true)"
   python -m dcedesign spec.json Check true
   ```
   The `DCE_RESULT` line holds, for every model, `reading`: one sentence per coefficient that says what it multiplies, against which base level, its prior and what the prior does over the range of the attribute. Compare each sentence with the request. `wtp` of every model is the willingness to pay that the priors imply (with `costCoefficient`, the cost coefficient used): a value that cannot be right is a prior in the wrong unit. `warnings` lists what is probably an error: a prior that moves utility by more than 6 over its range (units), a positive cost coefficient (sign), coefficients that no design can tell apart (named, with the combination that is the same in every alternative), level frequencies that cannot be met. Resolve every warning or explain it. `dce_check('spec.json')` (in Python `dcedesign.check('spec.json', Verbose=True)`) prints the same for a person.

5. **Generate**:
   ```
   matlab -batch "addpath('<toolbox>'); dce_cli('spec.json', 'outputs/design_v1')"
   python -m dcedesign spec.json outputs/design_v1
   ```
   The last line printed starts with `DCE_RESULT ` followed by JSON: `ok`, `objective`, per model `criterion`, `stat` (the statistic over the prior draws that its values are: `fixed`, `mean` or `median`), `Derror`, `Serror` (with `SerrorAtPriorMeans`, `SerrorStat` and `weakest`), `Cerror` and `wtp` when a cost coefficient is known, and for a panel model `simulationSE` with `simulationSEInterval` (step 6), the checks, `warnings`, `sampleSize`, `seconds`, `notes`, `advice` and, under `files`, the full paths of the files written (`design`: `_design.csv`, `long`: `_long.csv`, `report`: `_report.txt`, `mat` (MATLAB only), `json`, `xlsx`). Before it, one line per file says where it was saved, in the form `<what> saved to: <full path>`; the last of these is `Results saved to: <full path of the .xlsx>`. On failure `ok` is false, `error` holds an identifier (see below) and MATLAB or Python exits with a non-zero status.

6. **Verify the design.**
   - `constraintsOK`, `frequenciesOK`, `duplicateTasks` 0, every model `identified`, `warnings` empty or explained.
   - `sampleSize`: respondents for an expected t-ratio of 1.96 on every coefficient of the criterion with a non-zero prior (replications of the design times the number of blocks, already multiplied; for a panel model with `panelUnit = 'design'` one replication is one respondent who answers every row, and nothing is multiplied), and the weakest coefficient. A coefficient whose prior has the mean zero is left out, also when its prior is Bayesian and its draws are not zero. It is an approximation: it holds only if the priors are right and the respondents are spread evenly over the blocks. Before recommending a sample size, simulate (below) and look at the power and at the share of replications that could be estimated.
   - `Serror` and `wtp` are in every result; report them whenever the sample size or the willingness to pay is the question. `Serror` counts replications of the design (`sampleSize.respondents` is `SerrorAtPriorMeans` times the blocks). `wtp` gives for every ratio `Value`, `SE` for one replication (divide by `sqrt(N)` for N replications) and `Replications` for a t-ratio of 1.96 on it. With Bayesian priors read `SerrorStat` and `CerrorStat` next to them: `Serror` and `Cerror` are medians over the prior draws, except for the criterion of a model whose `stat` was set to `mean`. `Cerror` is empty when no cost coefficient, or more than one, was found by its name (a note says which): name it in `wtp`.
   - Predicted shares in the report: is the share of the status quo plausible?
   - Simulation, when the sample size, the willingness to pay or wrong priors matter: add `'Simulate', true, 'Cost', '<cost coefficient>'` (and `'Respondents', n`) to the `dce_cli` call (in Python: `python -m dcedesign spec.json outputs/sim_v1 Simulate true Cost <cost coefficient> Respondents 300`), or run `dce_simulate` in MATLAB (`dcedesign.simulate` in Python). It lets simulated respondents answer the design, estimates the multinomial logit and reports bias, standard errors, power and the spread of the willingness to pay; `'Truth', 'otherSpec.json'` shows what happens when the true coefficients differ from the priors, `'Model'` names the model that generates the choices, `'Data', true` writes the simulated choices to `files.simulated`, and a `'Seed'` given in the call is also the seed of the simulation. When a mixed logit (`rp`, `rppanel`) will be estimated and its spreads or its sample size are the question, add `'Estimate', 'mxl'`: that model is then estimated, with rows for the means and for the spreads `sd(.)`. Read `simulation.converged` and `simulation.estimation.spreadAtZero` (a spread at zero in more than a few percent of the replications cannot be relied on with this sample). It takes from under a minute to more than ten (four random coefficients, 1500 respondents, 200 replications), and `'Cost'` then needs a fixed cost coefficient.
   - One run is enough. Small differences between seeds or runs are no reason to keep searching. For a panel model the reported criterion is simulated: `simulationSE` is the relative standard deviation of one evaluation of the model's `criterion` (the D-error unless another one was asked for), and `simulationSEInterval` says how well it is known (with the default of 2 repetitions only roughly; `dce_evaluate(spec, design, 'EvalNoiseReps', 9)` narrows it; in Python `python -m dcedesign spec.json outputs/noise_check Evaluate design.csv EvalNoiseReps 9`). When `simulationSE` is empty although `simulationSEEvaluations` has a number, one of these evaluations was not finite: read the warning and do not take the reported value for exact. Differences of that order between seeds say nothing. To rank two designs, evaluate both with the same `Seed` and the same numbers of draws: designs that differ in a few levels then share nearly all of the noise, designs with little in common much less (rank those with more draws or on the mean over several seeds). The advice says how many of the best starts ended within 1% of the best; where that matters, more rounds help more than other seeds or more starts. A multinomial logit with fixed priors gets 960 by default; `'Kicks', 3840` takes about four times as long, and what it gains beyond 960 was not measured. With a panel model more rounds gave no measurable gain.

7. **Report to the researcher**, in plain words: what was assumed; the `reading` of the priors; D-error of each model (over the prior draws, with the statistic that `stat` names: the mean, or the median for a model whose criterion is `c` or `s`; and at the prior means); predicted choice shares; level counts and block balance; the respondents needed; where it is the question, the willingness to pay that the priors imply with its standard errors for the recommended sample; the notes, warnings and advice; how the design compares with the one it replaces (step 8). **Always say where the files are**: give links to the files under `files` of `DCE_RESULT` (the same paths as on the `saved to:` lines), at least the workbook (`xlsx`: design, long format, models, choice shares, level counts, notes), the report (`report`) and the design (`design`). Quote numbers from these files or from the JSON, not from memory.

8. **Compare** with an existing design under the same specification:
   ```
   matlab -batch "addpath('<toolbox>'); dce_cli('spec.json', 'outputs/old_design_check', 'Evaluate', 'old_design.csv')"
   python -m dcedesign spec.json outputs/old_design_check Evaluate old_design.csv
   ```
   Designs are comparable only under the same priors, coding and parameters.

9. **Update a design after a pilot** with one command. Write the estimates into a JSON file as the estimation reported them (SPEC.md, "File with the estimates of a pilot"): `names`, `estimates` and `se` or, better, `covariance`, and `source` (which model, which sample). Do not convert anything by hand: where a name differs from the coefficient of the specification (step 4 lists them; dummy coded levels are `b_q[1]`, `b_q[2]`) or the unit or sign differs (cost in tens, minus cost), add a line to `map` with a `scale`. Then
   ```
   matlab -batch "addpath('<toolbox>'); dce_cli('pilot_spec.json', 'outputs/main_v1', 'Update', 'pilot_estimates.json', 'Start', 'pilot_design.csv')"
   python -m dcedesign pilot_spec.json outputs/main_v1 Update pilot_estimates.json Start pilot_design.csv
   ```
   - The estimates become Bayesian priors with their sampling distribution (`'SEMultiplier', 2` for wider priors, `'Priors', 'fixed'` for the estimates alone, `'Model'` with several models, by number when two models have one name); estimates that come without standard errors become fixed priors, so do not invent any. The old design is evaluated under them and is one start of the search. The files are those of the design to field: the new one, or the old cards when the search found nothing better (`update.oldDesignKept`); `files.spec` is the updated specification and `files.update` the summary for the researcher. The old cards are kept only with the blocks that the specification asks for: give the old design its `Block` column, otherwise it counts as one block, is only a start, and a note says so.
   - Names: an estimate goes to the coefficient of the same name; upper and lower case, spaces, underscores and brackets may differ, a minus sign and a decimal point may not (`b_q_1` is `b_q[1]`, never `b_q[-1]`; an estimate called `-cost` needs a `map` line with `scale` -1). Where the update stops with `dce:update:unknown` or `dce:update:missing`, add `map` lines; do not rename estimates by guessing.
   - A result of the package DCE (`.mat`) is refused when the estimation failed or cannot be used as it is (`dce:update:results`: not identified, no valid standard errors, not converged, robust standard errors, or a coefficient whose distribution differs between the estimation and the specification, such as a multinomial logit coefficient for a lognormal one). Report the message to the researcher. Do not work around it by typing the numbers into a struct unless the researcher decides that these estimates are to be used.
   - Report from `DCE_RESULT.update`: `coefficients` (prior before, estimate, standard error, new prior; check every row against the output of the estimation), `comparison` (`DerrorOld`, `DerrorNew`, the same at the estimates in `DerrorAtEstimatesOld`, `DerrorAtEstimatesNew`, `respondentsOld`, `respondentsNew`, and under `draws` `shareNewBetter`, the share of prior draws in which the new design has the lower D-error, `ratioMedian` and the median respondents needed) and `notes`.
   - An estimate less than one standard error from zero makes the respondents "at the estimates" meaningless: use the median over the draws (`shareNewFewerRespondents` is taken over the `nComparableRespondents` draws in which both designs have a number). A coefficient whose estimate is exactly zero is left out of the respondents needed altogether.
   - The dominance check ranks the levels by the priors. An estimate with the opposite sign of the old prior changes it, and a pilot design made with zero priors had no such check at all: the old cards then break the constraints of the updated specification, are not a start, and their D-error is not comparable with that of the new design (it can be lower, because a design that may show dominated alternatives has more to choose from). Report that; do not switch the rule off on your own.
   - A small gain is a result too: in the toolbox's own example the update was worth 1 to 1.5% of the D-error and, after a pilot of 30 respondents, made the design slightly worse in about one case in five. Say what the comparison shows, and that keeping the pilot design avoids mixing two designs in one data set.
   - If the main survey changes attributes, levels or the number of cards, pass the new specification, and leave `'Start'` out when the old cards no longer fit it.

Within MATLAB the same steps are `dce_check(spec)`, `r = dce_design(spec)`, `dce_evaluate(spec, design)`, `dce_simulate(r)`, `out = dce_update(spec, estimates, oldDesign)`, `files = dce_export(r, folder)`; within Python the functions of the same names in `dcedesign` (see [Without MATLAB](#without-matlab)). A result of the estimation package DCE (`Results.MNL`, `Results.MXL_d`) can be passed to `dce_update` as `estimates`, with a `'Map'` from its names to the coefficients. `dce_export` returns the full paths of the files it wrote and prints the same `saved to:` lines (`'Verbose', false` silences them); `[txt, file] = dce_report(r, file)` does so for a report written on its own. `spec.type` selects a full factorial (`'full'`) or an orthogonal design (`'orthogonal'`, `'orthogonal-sequential'`) instead of an efficient one.

## Mistakes that pass without an error

The toolbox warns about some of these; the others only a comparison of the `reading` with the request can find.

- A prior in the wrong unit (per 10 or 100 instead of per 1; prices in thousands). Warned only when the effect is extreme. When the design is then reported as not identified, a note and the advice name the task in which the utilities differ by how much.
- Priors of a dummy coded attribute attached to the wrong levels, or the wrong base level. The base is the first level listed unless `base` names another (in Ngene scripts: the last level).
- The wrong sign of a prior. Warned for cost-like names only.
- A lognormal prior given as the coefficient instead of the logarithm of its median.
- Bayesian priors requested but fixed numbers written, or the standard deviation taken as the standard error when two were asked for.
- Constants left out of the criterion (`constants = false`) without being asked: this is Ngene's default, not this toolbox's.
- A status-quo constant next to a dummy coded attribute whose base level only the status quo has: not identified (the toolbox stops and names the coefficients).
- Programmes that are no better than the status quo on any attribute (as a rule they only cost more). `dominance` compares only alternatives that are designed, so such tasks can be in the design; the advice counts them. Whether they belong in the survey is the researcher's decision, and excluding them costs efficiency (in one test 12% of the D-error): do not add the rule on your own. Report the number and offer the variant; if it is wanted, name the status quo in a list, `"dominance": ["a", "b", "sq"]` (it compares all pairs in both directions; for one direction only use `reject`).
- The number of respondents taken as the replications of the design without multiplying by the blocks: use `sampleSize.respondents`.
- `criterion` changed to `"c"` or `"s"` without being asked: the D-error is then a tenth to a quarter higher (step 3).
- A cost coefficient found by its name that is not the one meant, or none found (a note says so): name it in `wtp`. A C-error compared between designs with different ratios, weights or priors.
- Two panel designs ranked on evaluations with different seeds, or on a difference of the order of `simulationSE`.
- Pilot estimates typed into `priors` by hand in another unit or order than the specification's: use step 9 with a `map`. A unit error that makes an effect too small passes there too: compare "prior before" with the estimates.
- A design edited by hand, or fielded from another file than the one the toolbox wrote.

## Rules

- **Never edit a design by hand** (for example to remove a dominated pair). Add the rule to `reject` / `require` / `dominance` and regenerate. Hand edits are how fielded cards end up different from the analysed design.
- **Field the file the toolbox wrote.** Build survey cards from `<name>_long.csv` or the xlsx, and keep the `.json` beside them.
- **Reproduction.** Keep the input specification, any starting cards, command, seed, package and MATLAB (or Python, `numpy` and `scipy`) versions, and the draw method. Use a fixed number of starts and rounds for repeatable searches. A wall-clock limit can stop at different moves. Version 0.6.0 gives a multinomial logit with fixed priors 960 rounds instead of 240 and compares tasks exactly, so the same specification and seed can give another design than 0.4.0 did (`'Kicks', 240` is the earlier number); both are valid, so do not regenerate a fielded design for that reason.
- **Zero priors** switch off the dominance check for that attribute and make the design "utility neutral" for it. If only the direction is known, use a small prior with that sign.
- **Status quo**: give its levels in `fixed`; a status-quo constant goes into its utility. If programme alternatives must not take status-quo levels, restrict them with `altLevels`.
- **Constants** enter the criterion by default. For a Bayesian design use the mean or median over prior draws and check `models(m).stat`.
- **Level balance** is strict by default. Under strong constraints use `frequency` with `min`/`max` instead of switching balance off; otherwise linear attributes collapse to their extreme levels.
- **Search**: leave `Method` and `Schedule` at their defaults. With exact level frequencies the search exchanges levels within columns; where frequencies have room it also replaces whole tasks from the feasible candidates. `result.search` and the advice say what was used and why.
- **Panel mixed logit** (`rppanel`): supply the actual block assignments when evaluating cards. The default respondent answers one block. Final D-errors integrate the priors requested in the specification. The search uses a Laplace approximation of the panel information; the reported D-error comes from the panel model itself and is one simulated evaluation; `simulationSE` is the relative standard deviation of such an evaluation. Report `models(m).Derror` and its method. Compare designs with the same seed and the same integration settings.
- **Several models.** For default normalized searches, compare designs using the same `search.evaluationReference` values and model weights. The evaluation-draw score is `search.evaluatedScore`; `objective` is the weighted sum of raw criteria.
- **Long runs** (Bayesian priors with many starts, large designs): `'Parallel', true` runs the starts on a parallel pool with the same result (MATLAB only); `'MaxTime', seconds` returns the best design so far. `dce_cli` prints nothing while it works unless `'Verbose', 2` is given, which prints a line after each stage of the search (and the report) before the `saved to:` lines and `DCE_RESULT`.
- **Ngene files**: `dce_design('script.ngs')` works directly; `dce_readngd('file.ngd')` returns Ngene's design and its script. The translation uses this toolbox's conventions where Ngene's differ (constants in the criterion, Bayesian priors integrated, respondents answer one block, single-model reference scales) and lists each in `notes`; read them. To reproduce a value that Ngene reported, translate with `dce_ngene(script, 'Emulate', true)`. The toolbox reads Ngene scripts and does not write them. If a script is asked for, write it by hand (in Ngene the base level is the last one listed, and constants count only with `;con`) and check it: `dce_evaluate(dce_ngene('script.ngs'), design)` must give the same D-errors as `dce_evaluate(spec, design)`.
- **Do not overwrite deliverables**: `dce_export` refuses existing files; use a new `Name` or folder.

## Typical run times (one thread)

| Problem | Time |
|---|---|
| MNL, fixed priors, 18–36 rows | 25–135 s |
| MNL, fixed priors, 60 rows in 10 blocks, or 33 parameters | 5–6 min |
| Bayesian MNL (200 draws), 48 rows, 2–3 alternatives | 1–3.5 min |
| Panel mixed logit, 18–32 rows | 0.5–1 min |
| MNL + panel mixed logit, 20–36 rows in 3–5 blocks | 2.5–3.5 min |

These are default runs of version 0.6.0 for the 15 designs of the comparison with Ngene in README.md (seeds 1 to 3), on one thread of an Intel Xeon W-2245 that ran other searches at the same time. A multinomial logit with fixed priors takes 1.8 to 3.4 times as long as in version 0.4.0 with seed 1 (1.8 to 6.0 times over the three seeds, median 2.9, on a computer that was shared in both series), because it gets 960 rounds instead of 240; `'Kicks', 240` takes about a third of the time for a criterion 0.3 to 0.5% higher on average. The times of panel models include the two repetitions of the final evaluation (`'EvalNoiseReps', 0` avoids them). On top of these: `criterion` `'c'` 10 to 35%, `'s'` up to 50%, a weighted sum of two criteria about twice the time. An update after a pilot is one evaluation and one search with Bayesian priors.

These are times of MATLAB. The Python package, on one thread of a desktop computer that ran other programs, took 10 to 30 s for default searches on the C-error, the S-error and a weighted sum for four specifications (MATLAB, on two threads of slower cores, 22 to 53 s) and about 100 s for 60 rows in 10 blocks with a multinomial logit (MATLAB 99 s). See README.md, "Speed".

## Error identifiers

| Identifier | Meaning | What to do |
|---|---|---|
| `dce:spec:file`, `dce:spec:json` | specification file not found, or not valid JSON | check the path (relative paths start at the current folder of MATLAB or Python) and the JSON |
| `dce:spec:unknownField` | misspelt or unsupported field | fix the name (the message lists the known ones) |
| `dce:spec:<field>` | any other problem with one field (`alternatives`, `attributes`, `altLevels`, `fixed`, `base`, `models`, `weights`, `blocks`, `type`, ...), also a value of the wrong type (text where a number is expected, a list where a struct is); also from `dce_full` and `dce_orthogonal`, which check `blocks` before they build the design (`dce_orthogonal` also `rows`; a full factorial has as many rows as there are feasible tasks and does not read `rows`) | the message names the field and what it expects |
| `dce:spec:priors`, `dce:spec:random` | wrong number or form of priors | one entry per non-base level; see SPEC.md |
| `dce:spec:criterion`, `dce:spec:wtp` | `criterion` is not `'d'`, `'a'`, `'c'` or `'s'`, or `'s'` with zero priors only; `wtp` names a coefficient that the model does not have, the cost coefficient is not a linear coefficient of one attribute outside interactions with a negative prior, `weights` do not fit `parameters` (text: only `'relative'`, and no zero prior in a numerator), or `'c'` without a cost coefficient | the message says which; name the cost coefficient in `wtp.cost` and check the sign of its prior |
| `dce:spec:priorCovariance` | not `{names, matrix}`; a parameter that the model does not have, or one with a `N(...)` or `U(...)` prior of its own; a matrix of the wrong size, not symmetric or not positive semidefinite, also one with a variance of zero and a covariance in its row | name the parameters as step 4 lists them (`b_q[1]`, `sd(b_x)`); copy the whole matrix with enough digits |
| `dce:spec:utility` | utility string not understood | `par[.dummy] * attr * attr + ...` |
| `dce:spec:constraint` | expression refers to an unknown name or has bad syntax | use `alternative.attribute` and MATLAB operators (`==`, `~=`, `&`, `|`) |
| `dce:spec:rows` | too few rows for the parameters: rows x (alternatives - 1) observations; in a panel model the means need these, all parameters together the independent probabilities of the choice sequences (alternatives^tasks - 1 per block) | more rows, larger blocks or fewer parameters |
| `dce:spec:frequency` | level counts cannot be met | adjust `frequency` or `rows` |
| `dce:search:infeasible` | constraints (with level balance) leave too few tasks, none of the first starts could be built (a third of them, at least four; single starts that fail are only counted in the notes), or the level frequencies force a repeated task (the message names the column and the level) | the message says which rule excludes what; relax it or use `frequency` bounds; for a forced repeat, fewer rows, wider `frequency`, or `unique = false`. If the request cannot be met, say so; do not drop a rule silently |
| `dce:search:notIdentified` | coefficients that no design can tell apart (the message names them and the combination that is the same in every alternative; a dependency with whole-number weights of any size counts), or no start identified the model | drop one of the named coefficients or change the levels |
| `dce:search:exhaustive` | the problem is too large for `Method = 'exhaustive'` | use the default method |
| `dce:options:unknown`, `dce:options:value` | misspelt option, a value it cannot take, or an option in the wrong place (options of the simulation without `'Simulate', true`, options of the update without `'Update'`, `Update` together with `Evaluate` or `Check`, `Model` without `Update` or `Simulate`, `Model` next to `SimModel` without `Update`, `Tries`, `Orders` or `MaxRows` of `Inf` in an orthogonal design, `Inf` or a fraction for an option that is a count such as `Kicks`, `Restarts`, `Seed` or a number of draws or respondents, another number than 1 or 0 for `Data`, `Simulate` or `Check`) | see the options tables in README.md |
| `dce:options:type`, `dce:options:pairs`, `dce:options:parallel` | options not given as name-value pairs; `Parallel` = `true` without the Parallel Computing Toolbox | complete the pairs; leave `Parallel` at `'auto'` |
| `dce:full:rows`, `dce:full:size`, `dce:orthogonal:rows`, `dce:orthogonal:type` | full factorial too large, or fewer tasks than rows; `MaxRows` too small; sequential design with different numbers of levels per alternative (`dce:orthogonal:type`, also from the check mode) | the message gives the numbers |
| `dce:design:file` | design file (to evaluate, or to start from) not found | check the path |
| `dce:design:blocks` | missing or invalid block assignments | supply finite numeric block labels for each task |
| `dce:design:levels`, `dce:design:columns`, `dce:design:rows` | a design to evaluate or to start from does not match the specification | check column names, level values and the number of rows |
| `dce:panel:draws` | a panel model whose choice sequences must be simulated, with `PanelRespondents` or `EvalPanelRespondents` at 0 | leave them at their defaults |
| `dce:simulate:respondents`, `dce:simulate:replications`, `dce:simulate:model`, `dce:simulate:cost`, `dce:simulate:truth`, `dce:simulate:known` | an option of `dce_simulate` that it cannot use: `Cost` must be a negative linear coefficient of one attribute outside interactions, and with `'Estimate', 'mxl'` not random; `Truth` must keep alternatives, levels, coding and regressors; coefficients taken as known cannot be simulated; `Model` names a model that is not there, or a name that two models share | the message names the coefficients or models to choose from (give the number of a model whose name is not unique); with a random cost coefficient leave `Cost` out |
| `dce:simulate:estimate`, `dce:simulate:draws`, `dce:simulate:start`, `dce:simulate:parallel` | `Estimate`, `Draws` (a whole number of at least 16), `StartValues` or `Parallel` with a value it cannot take; `'mxl'` for a multinomial logit; `Draws` or `StartValues` without `'Estimate', 'mxl'` | `'Estimate', 'auto'` estimates whatever the model is |
| `dce:update:estimates`, `dce:update:se`, `dce:update:results` | the estimates cannot be read or used: file, fields or covariance matrix wrong (also a variance of zero with a covariance in its row); Bayesian or correlated priors without standard errors or a covariance matrix; a result of the package DCE in WTP space, with covariates or with correlated random coefficients, one that DCE marks as not identified, without valid standard errors or not converged, one without any standard error, one with robust standard errors (`RobustStd = 1`), or one whose coefficient has another kind of distribution than in the specification (levels against the logarithm of a lognormal coefficient) | the message says what; SPEC.md, "File with the estimates of a pilot"; `'Priors', 'fixed'` without standard errors. A refused result of DCE is a matter for the researcher (estimate again, or decide that the numbers are to be used and pass them as a struct) |
| `dce:update:missing`, `dce:update:unknown`, `dce:update:map`, `dce:update:model` | a coefficient without an estimate; an estimate that fits no coefficient, or two candidates for one name; a map that names something that does not exist, or a coefficient twice, a scale with the wrong sign for a lognormal coefficient of DCE, or different scales for a mean and its standard deviation; a model that is not in the specification (the message lists the names), or a name that two models share | rename, or add a `map` (a minus sign in a name is never matched away: give the `scale` -1); the number of the model; `'Partial', true` only when a coefficient is meant to keep its prior |
| `dce:update:unit` | an estimate moves utility by more than `MaxEffect` (20) over the range of its attribute | convert the unit with `scale` in the `map`; never by editing the estimate |
| `dce:update:type` | the specification asks for a full factorial or an orthogonal design | such designs do not depend on priors; evaluate them with `'Evaluate'` |
| `dce:ngene:unsupported`, `dce:ngene:syntax`, `dce:ngene:format` | Ngene feature not supported, script not understood (also a bracket that is not closed: `dce:ngene:syntax`, with the rule), or `.ngd` file without a script | write the specification directly; close the bracket |
| `dce:ngd:file`, `dce:ngd:format`, `dce:ngd:design` | `.ngd` file not found; not readable, or a column name twice (`dce:ngd:format`); the design asked for is not a whole number from 1 to the number of designs in the file (`dce:ngd:design`; the message says which designs it holds) | check the file |
| `dce:export:exists` | output file exists (`dce_cli` looks before the search) | new name or folder |
| `dce:export:format`, `dce:export:file`, `dce:export:write` | unknown format; file cannot be written | csv, xlsx, json, mat or txt; check the folder |
| `dce_block:names`, `dce_block:nan`, `dce_block:B`, `dce_block:evaluate`, `dce_block:sizes`, `dce_block:groups`, `dce_block:constant`, `dce_block:extremes`, `dce_block:info`, `dce_block:select`, `dce_block:options` | `dce_block` called on its own with an argument it cannot use (these identifiers have no `dce:` prefix): names that do not fit the columns, `NaN` in the design, more blocks than tasks, an existing blocking or block sizes that do not fit, groups or extreme columns that are no columns, a design without a column that varies, `Info` without `X` and `beta` of the right size, an unknown `Select`, `Restarts` or `Iterations` that are no whole numbers | the message names the argument; `dce_design` makes these calls itself, so they arise only when `dce_block` is used directly |

## Checking the installation

```
matlab -batch "addpath('<toolbox>'); dce_selftest"
python -m dcedesign selftest
```
All checks must pass (four to six minutes in MATLAB, about half a minute in Python). Run it after any change to the toolbox; `tests/run_tests.m` runs it together with the blocking tests (for the Python package: `python -m pytest` in the folder `python`). `tests/ai_tasks` holds 26 requests as a researcher would write them, with a checker (`check_ai_task`, `grade_ai_run`; in Python `python -m dcedesign.ai_tasks check` and `grade`): give them to an agent that has only this repository to measure how often it delivers a correct design.

One check compares four fixed searches with pinned results ("Four fixed searches return the designs of version 0.5.0, or designs as good"). A search follows the last digit of sums, so another processor or numerical library can lead it to another design of the same quality: the check then passes and its detail says "this can happen on another processor or numerical library". On a new computer that needs no action as long as the other `speed` checks pass. It fails only for a design more than 1% worse than the pinned one. The self-test of the Python package compares small searches with MATLAB's designs in the same way (up to 8% for a panel model); its detail then says "another design". The package was run only on Windows with Python 3.14 so far.

## If you change the search

This section is about the MATLAB code; for the Python package see `python/PLAN.md`.

- Run `bench_speed('Set', 'designs')` (in `tests/`) before and after the change and compare the tables: `isequal(T1.Levels, T2.Levels)`, `isequal(T1.Objective, T2.Objective)`, `isequal(T1.Evaluations, T2.Evaluations)`. A change that is meant to keep the designs must pass all three; the pinned check of the self-test also passes for a design that differs and is as good. A change that alters designs belongs in the changelog under "Results that change".
- A quick path may be used only where it is exact: today a model with criterion `'d'` that is not the Laplace surrogate of a panel model (`C.fast.crit{m}` of `dd_fastplan` is empty for every other model, which goes through `dd_crit` and `dd_critgrad`).
- Any value that decides a move (the criterion of a candidate, its bound, the sums of the information matrices) must come from the same floating-point operations in the same order: a sum taken in another order differs in the last bit, and with nearly tied moves that changes the design.
- Row keys (`C.hashW`, `C.mirrorW`, `dd_rowkeys`) may be compared for equality only (`==`, `~=`, `dd_iskey`). They can be complex numbers: never sort them, never use `ismember`, `unique`, `<` or `max` on them, and turn a column of keys with `.'`, not with `'`.
