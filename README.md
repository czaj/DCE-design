# DCE-design

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133465.svg)](https://doi.org/10.5281/zenodo.25133465)

Experimental designs for discrete choice experiments in MATLAB: generate a design, block it, evaluate it, compare it with an existing one.

The toolbox finds efficient designs: it minimises the D-error (or the A-error, the C-error of the willingness to pay or the S-error of the sample size) of a multinomial logit, a cross-sectional or a panel mixed logit model, or of a weighted combination of models and criteria, with fixed or Bayesian priors, under level-balance rules and constraints on the choice tasks. It also builds orthogonal and full factorial designs, reads Ngene scripts, simulates the survey on a design, updates a design after a pilot, and says what it notices about a specification and a design. Each design comes with its evaluation and checks. To reproduce the cards, keep the specification, starting design, seed, exact call and software versions. Use the same draw method and a fixed search budget in starts and passes. A wall-clock cutoff can stop a run at a different move.

**Who it is for.** DCE-design is a tool for power users: researchers who want to set the model, the priors, the constraints and the criterion themselves, to script and reproduce every step, and to hand the routine to an AI agent that works from [AGENTS.md](AGENTS.md). It has no graphical interface. The specification is a text file, the toolbox says how it reads it before it searches, and everything it assumed is written into the result.

## Getting started

Clone the public repository, change into it and run the bundled JSON example from a shell with MATLAB on the path.

```sh
git clone https://github.com/czaj/DCE-design.git
cd DCE-design
matlab -batch "dce_check('examples/pilot.json'); dce_cli('examples/pilot.json','outputs/pilot_v1')"
```

One line per file says where it was saved (`Design saved to: ...`, and last `Results saved to: ...` for the workbook), and the final `DCE_RESULT` line contains JSON, with the same full paths under `files`. The wide CSV records one row per task and the long CSV one per alternative. For a second run, choose a new output folder. To evaluate the exported cards under the same specification, run:

```sh
matlab -batch "dce_cli('examples/pilot.json','outputs/pilot_check','Evaluate','outputs/pilot_v1/pilot_design.csv')"
```

After a pilot, its estimates become the priors and the design is updated from the cards that were fielded. `examples/pilot_estimates.json` holds the estimates of a simulated pilot with their covariance matrix:

```sh
matlab -batch "dce_cli('examples/pilot.json','outputs/main_v1','Update','examples/pilot_estimates.json','Start','outputs/pilot_v1/pilot_design.csv')"
```

The folder then holds the design to field, `pilot_spec.json` (the specification with the new priors) and `pilot_update.txt` (the old design against the new one); see "Update after a pilot" under [What the toolbox does](#what-the-toolbox-does).

In MATLAB the specification is a struct:

```matlab
addpath('...\DCE-design')

spec.alternatives = {'a', 'b', 'sq'};
spec.rows   = 24;
spec.blocks = 3;
spec.attributes.quality = [0 1 2];
spec.attributes.access  = [0 1];
spec.attributes.cost    = [0 20 40 80 120];
spec.altLevels.a.cost = [20 40 80 120];
spec.altLevels.b.cost = [20 40 80 120];
spec.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);

u = 'b_q.dummy*quality + b_acc*access + b_cost*cost';
spec.model.utility.a  = u;
spec.model.utility.b  = u;
spec.model.utility.sq = ['asc_sq + ' u];
spec.model.priors.b_q    = {'N(0.35, 0.15)', 'N(0.60, 0.15)'};   % Bayesian priors, levels 1 and 2
spec.model.priors.b_acc  = 0.3;                                   % fixed prior
spec.model.priors.b_cost = -0.012;
spec.model.priors.asc_sq = 0.2;

dce_check(spec);                 % how the specification is read, and advice on it
r = dce_design(spec);            % search, block, evaluate, print a summary
dce_export(r, 'outputs');        % csv (wide and long), xlsx, json, mat, report
```

`examples/` has six runnable scripts: a basic design, a Bayesian design with a status quo and constraints, one design for a multinomial logit and a panel mixed logit, an Ngene script, full factorial, orthogonal and efficient designs side by side, and the update of a design after a pilot (`example_6_update_after_pilot.m`). [SPEC.md](SPEC.md) documents every field of the specification. [AGENTS.md](AGENTS.md) is a short guide for AI agents that run the toolbox from the command line.

## Functions

| Function | Purpose |
|---|---|
| `dce_check(spec)` | Validate a specification and print how it is read: every coefficient in one sentence (level, base level, prior, effect over the range of the attribute), with advice and warnings. |
| `dce_design(spec, ...)` | Search for an efficient design, assign blocks, evaluate. With `spec.type`, a full factorial or an orthogonal design. |
| `dce_evaluate(spec, design, ...)` | Evaluate an existing design (matrix, table, `.csv`, `.xlsx`, `.ngd`). |
| `dce_simulate(result, ...)` | Simulate the survey on a design: bias, standard errors and power of every coefficient for a number of respondents, and the spread of the willingness to pay. Estimates the multinomial logit or, with `'Estimate', 'mxl'`, the mixed logit of the specification (means and spreads). |
| `dce_update(spec, estimates, oldDesign, ...)` | Update a design after a pilot: the estimates become the priors (Bayesian, with their covariance matrix), the old design is evaluated under them, a new design is searched from the old cards, and the two are compared. |
| `dce_advise(spec or result)` | Remarks on a specification or a finished design. |
| `dce_full(spec, ...)` | Full factorial (all feasible choice tasks) or a random fraction. |
| `dce_orthogonal(spec, ...)` | Orthogonal design, simultaneous or sequential. |
| `dce_block(X, B, ...)` | Balanced blocking of any design (used by the functions above). |
| `dce_report(result)` | Text summary; `dce_report(result, file)` also saves it. |
| `dce_export(result, folder)` | Write the design and its evaluation to files; never overwrites. Returns the full paths and prints where each file was saved. |
| `dce_ngene(script)` | Translate an Ngene script into a specification. |
| `dce_readngd(file)` | Read a design saved by Ngene, with its script. |
| `dce_cli(specFile, folder, ...)` | One call for scripts and AI agents: JSON or `.ngs` in, files and one line of JSON out. `'Check', true` only checks the specification; `'Evaluate', designFile` evaluates a design; `'Simulate', true` adds the simulation; `'Update', estimatesFile, 'Start', oldDesignFile` updates a design after a pilot. See [Options of `dce_cli`](#options-of-dce_cli). |
| `dce_selftest` | Test suite. |

## What the toolbox does

**Models.** Multinomial logit (`mnl`), cross-sectional mixed logit (`rp`) and panel mixed logit (`rppanel`) with normal, lognormal, uniform or triangular coefficients. Generic and alternative-specific parameters, constants, linear, dummy and effects coding, interactions, scenario variables, alternatives with fixed levels (status quo) or zero utility (opt-out).

**Priors.** Fixed, or Bayesian (normal, uniform). The Bayesian criterion is the mean (or median) of the D-error over scrambled Sobol draws of the priors; the search uses 128 draws and the reported value 2048 (mixed logit models fewer: 64 for `rp` and 16 for `rppanel`, see `PanelBayesDraws`). Normal priors can be correlated: a model may hold the covariance matrix of some of its parameters (`priorCovariance`), which is what the estimates of a pilot come with.

**Criteria.** The default criterion is the D-error. `criterion = 'a'` minimises the A-error, `'c'` the C-error and `'s'` the S-error. The C-error is the sum of the variances of the willingness-to-pay ratios `-b / b_cost` for one replication of the design, by the delta method from the covariance matrix of the estimates; `wtp` names the cost coefficient and, if not all of them, the coefficients in the numerators and their weights. The S-error is the number of replications of the design that gives every parameter of the criterion with a non-zero prior a t-ratio of 1.96, that is the largest S-estimate; at the prior means and multiplied by the number of blocks it is `sampleSize.respondents`. A model can have a criterion of its own: the same model listed twice with `criterion = 'd'` and `criterion = 'c'` and `weights` gives a design for a weighted sum of both, each measured against its own optimum. Whatever the criterion, every result holds the S-error and, when a cost coefficient is declared or found by its name, the C-error and a table of the willingness to pay with its standard errors. [SPEC.md](SPEC.md#criteria) has the definitions and says what the ratios mean with dummy coding, interactions and random coefficients.

A design for the C-error or the S-error is less efficient for the other coefficients; the report shows the D-error next to them, so the price is visible. On four test specifications (multinomial logit, 24 rows) the C-error fell by 8.5 to 19.9% and the S-error by 13.3 to 28.8% when they were the criterion, and the D-error rose by 10.5 to 26.6%. The weighted sum with the D-error kept 60 to 98% of that gain for a D-error 1.7 to 7.8% above that of the design made for the D-error alone, in about twice the time. Two traps. The C-error is in squared units of the cost attribute, so a ratio with a large value dominates the sum: in a test with ratios of 125 and 0.15 the design for the C-error made the small ratio 58% less precise. `wtp.weights = 'relative'` weights every ratio by `1 / value^2` at the prior means, which makes the criterion the sum of the squared relative standard errors; both ratios then improved by 8%. And with Bayesian priors the means of the C-error and the S-error do not exist for a prior that reaches zero (a normal prior does): in a test the mean C-error of one design differed by a factor of 18 between three sets of 2048 draws, while its median moved by less than 2%. These two criteria are therefore summarised by the median over the prior draws, as the criterion of a model (unless its `stat` says `'mean'`) and as the values that every other model reports.

**Several models.** The search scales each active model by a reference design found in a single-model search. With a panel model, the first stage uses its surrogate and the final selection scores its reference design on the panel model. The reference values and evaluated search score are returned alongside the raw weighted sum.

**Constraints.** Any logical expression on the attributes of a task (`reject`, `require`); tasks with a dominated or identical alternative; repeated tasks, including mirror images (the same task with two interchangeable alternatives exchanged; tasks are compared exactly); exact, minimum and maximum level frequencies. All hold at the same time. If they cannot, the error says which rule excludes what.

**Blocks.** Every level in every block where the block size allows, the lowest and highest level of linear attributes (cost) in every block, then level balance (Bliemer, Hess, Collins & Amaris 2026). `dce_design` does not always take the best balanced blocks: among the blockings whose balance Psi is within one percentage point of the best one found, it takes the one whose D-error rises least when one block is left out (`dce_block` with `Info`, where `Select` is then `'info'`; `'Select', 'balance'` takes the best balance, as `dce_full` and `dce_orthogonal` do). The design's information without each block is reported.

**Panel mixed logit.** A respondent answers one block, so the panel information is computed per block: over all choice sequences of a block, or over simulated respondents when the sequences are too many to list. The probability of a sequence is an integral over the random coefficients, and the toolbox computes it separately for every sequence: by importance sampling around the coefficients that the sequence makes most likely, with control variates that leave only the departure from normality to be simulated, and with corrections for the bias of the simulation (`private/dd_panelis.m`). In the long-panel examples tested here, sharing a small set of prior draws across sequences underestimated D-error. The magnitude depends on the design and the draw count, as shown under [How it was checked](#how-it-was-checked). The search needs a criterion that can be updated when one task changes, so it works on a Laplace approximation of the panel information: a respondent whose answers would estimate his or her coefficients with covariance inv(H) contributes inv(inv(H) + T) to the information on the means, T being the variances of the coefficients in the population, and a corresponding term to the information on the spreads, averaged over draws of the coefficients (`private/dd_lapinfo.m`; the approximation is compared with others by Zhang, Mandal & Stufken 2017). It takes into account that the answers of one respondent are correlated, that respondents differ, and that the spreads are estimated too. The best designs are blocked, improved further by exchanges within blocks, which leave the level balance of every block untouched, and compared on the same approximation with eight times as many draws. The reported values always come from the panel model itself. `PanelSurrogate = 'mnl'` gives the search of version 0.3: the multinomial logit at the prior means, then a second stage on the simulated panel criterion.

**Search.** Each random feasible start is improved until no move helps. The best starts then go on: two random exchanges perturb the design, it is improved again, and the better of the two is kept (iterated local search). The four best designs get a quarter of the `Kicks` rounds, the two that are then best another quarter, and the best one the rest. Good local optima lie close to each other, so this gains much more than the same time spent on new starts. How many rounds are worth their time was measured under equal conditions: 122 pairs of design and seed on one Linux computer, every variant in the same process in random order, against 240 rounds, the default until version 0.5.0. For a multinomial logit with fixed priors, 480 rounds lowered the criterion by 0.16% on average for five designs of the comparison below (E, I, K, N, O; ten seeds; better in 31 of 50 runs, worse in 8) and by 0.15% for 16 other designs (three seeds; better in 27 of 48, worse in 7), with 1.8 times the evaluated moves and 1.8 to 1.9 times the time. 960 rounds lowered it by 0.27% (better in 36, worse in 4) and by 0.46% (better in 34, worse in 7), with 3.2 to 3.3 times the moves and 3.3 to 3.4 times the time. The gain is uneven. Its median with 960 rounds is 0.05% and 0.03%, and most of the mean comes from a few designs: for E the mean improvement on Ngene's design rose from 10.6% to 11.2% and that of the worst seed from 10.0% to 10.7%, for one design of 60 rows the mean rose from 10.8% to 15.0%. A single run with more rounds can also end worse, by up to 0.8% with 960 rounds. Since version 0.6.0 the default for a multinomial logit with fixed priors is 960 rounds; `'Kicks', 240` gives the earlier number in about a third of the time. For designs with a panel model more rounds gave no measurable gain (12 designs, two seeds: +0.08% with twice and -0.05% with four times the rounds, better in 7 and 11 of 24 runs, worse in 12 and 11), so their default stays at 60. The 24 rounds for Bayesian priors and `rp` models were not part of the measurement. Tried in the same measurement and not better, although they evaluated 1.2 to 1.5 times the moves: 48 starts instead of 12 (+0.00% and +0.09% for the two groups of multinomial-logit designs), and perturbations of three or five exchanges (-0.03% to +0.24%). `Schedule = 'adaptive'` shares the rounds in batches among the four best starts, drops the worst after every third batch down to two, and ends when two of these chains have reached the same objective and no longer improve (`result.search.schedule.agreed`), or goes on while the best chain still improves (`Extend`). With 240 rounds it was no better than the halving schedule (+0.04% and -0.05%). With twice and four times the rounds it was at least as good for its time on the 16 other designs (-0.44% at 2.2 times the time and -0.67% at 3.6 times, against -0.15% at 1.9 times and -0.46% at 3.4 times for the halving schedule) and about equal on the five (-0.17% at 2.0 times and -0.32% at 3.7 times, against -0.16% at 1.8 times and -0.27% at 3.3 times). It is not the default because the decision taken was between 480 and 960 rounds of the schedule in use; it stays an option. Starts run in parallel if a pool is open and give the same result either way. A start for which no random design meets the constraints together with the level frequencies is left out, and the notes count such starts. The information matrix is updated only from the rows that change, for all prior draws at once. The gradient of the criterion gives the first-order effect of all moves of a column in one matrix product; only the most promising moves are evaluated in full. For the D-error, the A-error, the C-error and the S-error that first-order value is a lower bound, so at the end of the search all moves that could still help are known, and they are evaluated too. The moves are chosen from the specification (`Method = 'auto'`):

- When every level frequency is fixed exactly, a design can only change by two tasks exchanging their levels in one column; all such exchanges are evaluated.
- Where level frequencies have room (bounds, no balance, or a number of rows that does not divide evenly), single levels can also change, and whole tasks are replaced by the best of the feasible candidate tasks (a modified Fedorov exchange). Replacing a whole task changes several attributes at once, which is what gets a search past constraints that tie attributes together.
- A problem small enough to list every design can be solved exactly with `Method = 'exhaustive'`.

Constraints are respected by every method. With Bayesian priors, moves are first ranked on a few draws and the best are confirmed on all. The result records which method was used and why.

**Other design types.** `dce_full` lists all feasible choice tasks or draws a random fraction. `dce_orthogonal` builds orthogonal arrays of strength 2 with mixed levels (the J2 algorithm of Xu 2002), for all alternatives at once or sequentially, with the blocks as one more orthogonal column where possible. Both are evaluated like any design, so an orthogonal and an efficient design can be compared under the same priors.

**Advice.** `dce_check`, `dce_design` and `dce_evaluate` report what the numbers of the problem imply (`dce_advise`): how many choice tasks and designs are possible and how long evaluating all of them would take, whether the rows and blocks allow level balance and which numbers would, the observations per parameter, priors that are all zero or leave a sign open, how much the constraints exclude, the weakest parameter and the sample size it asks for, tasks with a near-certain choice, whether the random starts agree, and a lower bound on the D-error of any design for the problem (from the optimal approximate design) with the design's efficiency against it.

**Checks of the specification.** Before any search `dce_check` (and `dce_cli` with `'Check', true`, as JSON) says in one sentence per coefficient how it is read: which level against which base level, the prior, and by how much the prior moves utility between the lowest and the highest value of the attribute. It warns when that is more than 6 (the usual sign of a prior in the wrong unit), when a cost coefficient is positive, and when coefficients cannot be told apart by any design: it names them and the combination of their regressors that is the same in every alternative, for example a status-quo constant next to a dummy coded attribute whose base level only the status quo has. Where all feasible tasks can be listed and the dependency is exact, `dce_design` stops with that message instead of searching in vain; a dependency found in a sample of the tasks, or only numerically, is a warning. Coefficients that are taken as known are left out of this check. Values of the wrong type in a JSON specification are errors that name the field.

**Simulation.** `dce_simulate` lets simulated respondents answer the design, estimates a multinomial logit on their choices and repeats this a few hundred times. It reports, for the chosen number of respondents, the share of replications that could be estimated and, among these, the bias of every coefficient, its standard error as simulated and as the design predicts, and the share in which it is significant. With `'Cost'` (a negative linear cost coefficient that is not part of an interaction) it reports the ratios of the coefficients to the cost coefficient across the simulated surveys. These are per unit of each regressor, so for effects coding and interactions read the notes of the result; they describe the estimates, not the distribution of individual willingness to pay. With `'Truth'` the choices come from other coefficients than the priors (alternatives, levels and coding must stay the same), which shows what a design made for wrong priors is still worth. The choices can also be drawn from a mixed logit and returned as data for estimation elsewhere; the power reported is then that of the multinomial logit, unless the mixed logit itself is estimated.

**Simulation with the mixed logit.** With `'Estimate', 'mxl'` (or `'auto'`) `dce_simulate` estimates in every replication the model that generated the choices: the cross-sectional (`rp`) or the panel (`rppanel`) mixed logit with the distributions of the specification, by maximum simulated likelihood. The table then has one row for every mean and one, `sd(.)`, for every spread, with the same columns: are the means and the spreads recovered, how precise are they with this many respondents, how often is each significant, and does the standard error that the design promises (the information matrix of `dce_evaluate`, here for the respondents of the simulation) agree with the spread of the estimates. The likelihood uses quasi-random draws that are the same in every iteration and replication (`'Draws'`). In a panel model the respondents of a block take turns over up to 8 sets of draws, so that the integration errors average out over respondents. The search starts at the true values, which is legitimate in a simulation and fastest; `'StartValues', 'mnl'` starts from the multinomial logit and gives the same estimates. The estimator is written in the toolbox and needs no Optimization Toolbox. A replication counts as estimated only when a maximum of the likelihood was found, and the standard errors come from the inverse of the observed Hessian. With `'Cost'` the willingness to pay is minus the ratio of the median of a coefficient to the cost coefficient, which must not be random. `'Parallel'` estimates the replications on a parallel pool; the results are the same up to rounding in the last digits.

What to expect from it: `out.estimation` reports what could not be estimated and why, in how many replications a spread came out at zero, and the effective number of draws per respondent; a note says when that is too small. With few respondents or weak heterogeneity the choices often show no heterogeneity at all: with spreads of 0.3 and 0.4 and 30 respondents every replication was estimated, but the two spreads came out at zero in 18% and 34% of them (1% and 10% with 120 respondents); such replications are kept. Weakly identified models lose replications: a cross-sectional mixed logit with four random coefficients and 400 respondents lost 3 of 40, and three of its spreads were at zero in 11% to 32%. It also takes time. One hundred replications of 300 respondents who answer 8 tasks, with two random coefficients of four or five, took 43 to 46 seconds on one core, against 0.4 seconds for the multinomial logit; 200 replications of 1200 respondents took 235 seconds, and of 1500 respondents with four random coefficients of five and 2000 draws 701 seconds.

**Update after a pilot.** `dce_update(spec, estimates, oldDesign)` takes the specification of the pilot, the estimates of the pilot and the cards that were fielded. It writes the estimates into the specification as priors, by default as a Bayesian prior with the sampling distribution of the estimates: normal around the estimates, with their covariance matrix where it is given (`priorCovariance`), otherwise independent with their standard errors. It then evaluates the old design under the new priors, searches a new design with the old cards as one of the starts, and compares the two: D-error, standard errors and respondents needed, at the estimates and over the prior draws, and the share of draws in which the new design has the lower D-error. If the search finds nothing better, the old cards are kept and the result says so. Estimates are matched to the coefficients by name; `'Map'` renames them and converts units (`{'b_cost', '-cost (10 EUR)', -0.1}`). An estimate that fits no coefficient, a coefficient without an estimate and an estimate in a unit that cannot be right are errors, not warnings. A result of the estimation package [DCE](https://github.com/czaj/DCE) can be passed as it is (`Results.MNL`, or `Results.MXL_d` for uncorrelated normal and lognormal coefficients, in preference space and without covariates), with a map from the names in `EstimOpt.NamesA` to the coefficients of the specification. [SPEC.md](SPEC.md#update-after-a-pilot) describes the file with the estimates and the result.

```matlab
est = struct('names', {{'b_q', 'b_access', 'b_cost', 'asc_sq'}}, ...
    'estimates', [0.58 0.21 -0.066 0.31], 'se', [0.11 0.16 0.012 0.19]);     % or 'covariance', V
out = dce_update('examples/pilot.json', est, 'outputs/pilot_v1/pilot_design.csv');
out.spec           % the updated specification; jsonencode(out.spec) is the file to keep
out.new.design     % the cards to field: the new ones, or the old ones (out.kept true) if nothing better was found
out.comparison     % old against new
```

What an update is worth depends on how far the pilot moves the priors and on how much room the design has. In the example of `examples/pilot.json` (12 cards, four coefficients, exact level balance) it is little; for the numbers above the search finds nothing better than the pilot design and keeps it. A design made for the true coefficients has a D-error 1.7% below that of a pilot design made from one start with rough priors. Over twenty simulated pilots the updated design gained, at the true coefficients, 1.0 to 1.2% (median) after a pilot of 30 respondents and 1.5% after one of 90; after the small pilot it was worse than the pilot design in three to five of the twenty cases, by at most 1.5%. Bayesian priors with the covariance matrix, independent Bayesian priors and fixed priors gave the same result within this noise, and the gain that `dce_update` predicted for one pilot said little about its gain at the true coefficients. The rules of the specification matter more than the priors there: the dominance check ranks the levels by the priors, so a pilot design made with zero priors, which has no such check, can have a lower D-error than any design that keeps the rule. With true coefficients 2.5 times as large, the updated design was worse than a zero-prior pilot design in 15 of 15 simulated pilots (by 1.2 to 1.8% at the median, at most 4.6%); with `dominance = false` it was better in 7 of the 8 that were run again. `dce_update` says when the old cards break the rules under the new priors; their D-error is then not comparable with that of the new design. A coefficient that is not significant in the pilot gets a prior that spans both signs, and the number of respondents computed at the estimates is then of little use: read the median over the draws, which `dce_update` reports next to it. Priors are worth more where the design has room: in variants of the example without level balance and without the dominance check, with true coefficients 2.5 and 4 times as large, a design made with zero or rough priors had a D-error 29% to 123% above that of a design made for the true coefficients. No pilots were simulated for these variants.

**Evaluation.** D-error and A-error at the prior means and over the prior draws (with the spread and the share of draws for which the model is not identified), the S-error and, when a cost coefficient is known, the C-error and the willingness-to-pay ratios with their standard errors, information and covariance matrices, standard errors and the number of design replications needed for t = 1.96 per parameter, the respondents that this means (`result.sampleSize`: replications times blocks, with the weakest parameter), predicted choice shares of every task, level counts, correlations, and all checks.

The criterion of a panel mixed logit is simulated, so the reported value moves with the seed. To show by how much, the finished design is evaluated `EvalNoiseReps` more times (2 by default) with independent draws, and `models(m).panelIntegration.se` is the relative standard deviation of one evaluation (with its 95% interval, `seInterval`; the report prints both). The reported values stay those of `Seed`. Differences of that order between two seeds say nothing. To compare designs, evaluate them with the same seed and the same numbers of draws: designs that differ in a few levels then share nearly all of this noise (for designs one exchange apart, 4 to 14% of the noise of a comparison on independent seeds remained); designs with little in common share much less (46 to 87% remained), and ranking them needs more draws or the mean over several seeds. With two repetitions the figure is rough: its 95% interval reaches from 0.52 to 6.3 times the estimate, and where respondents are simulated even that interval is too narrow (see [How it was checked](#how-it-was-checked)). The repetitions cost time; see `EvalNoiseReps` in the options below.

## Options of `dce_design`

Given as name-value pairs or in `spec.search`.

| Option | Default | Meaning |
|---|---|---|
| `Seed` | 1 | fixes the starts and all draws |
| `Restarts` | 12; 4 for costly problems | random starts (costly: Bayesian priors, `rp` models, `rppanel` models searched with the Laplace surrogate, which is the default, or with the `rp` surrogate, 25 or more parameters, rows × columns of 600 or more) |
| `Kicks` | 960 for multinomial logit with fixed priors; 60 with a panel model; 24 with Bayesian priors or `rp` models | perturb-and-reoptimise rounds that the best start gets; the four best starts share them as described under Search. A stage ends early when half of its rounds in a row (at least 15) bring no gain. The default for a multinomial logit with fixed priors was 240 until version 0.5.0; 960 rounds take 3.3 to 3.4 times as long and lowered the criterion by 0.3 to 0.5% on average (see Search) |
| `Schedule`, `Extend` | `'halving'`, 2 | `'adaptive'`: rounds in batches until two chains agree (see Search); with it, how many times the search may go on by `Kicks` rounds while the best chain still improves |
| `Method` | `'auto'` | `'swap'`, `'rowexchange'`, `'both'` or `'exhaustive'`; see Search above and SPEC.md |
| `CandidateMax`, `ExhaustiveMax` | 3000, 2e6 | candidate tasks for row exchange; largest number of designs an exhaustive search will evaluate |
| `KickSize`, `MaxPasses`, `Tol` | 2, 200, 1e-9 | random exchanges per perturbation; most passes of one local search; relative improvement that counts |
| `MaxTime` | Inf | seconds; after that every start ends with the pass it is in (a start that has not begun still makes one pass), and the best design so far is blocked, evaluated and returned (the result says so). The call therefore takes longer than `MaxTime` |
| `Parallel` | `'auto'` | `'auto'` uses an open parallel pool, `true` opens one, `false` never (a pool needs the Parallel Computing Toolbox; without it the starts run one after another) |
| `Start` | none | starting design: level values, a table, a result, or a file |
| `BayesDraws`, `EvalBayesDraws` | 128, 2048 | prior draws in the search and for the reported values |
| `RandomDraws`, `EvalRandomDraws` | 128, 1000 | random-coefficient draws of cross-sectional mixed logit models (`rp`) |
| `DrawType` | `'sobol'` | `'sobol'` (scrambled Sobol points) or `'halton'` (randomised Halton points) for the prior and random-coefficient draws |
| `ScreenDraws`, `ScreenTop`, `FullCheck` | 8, 4, false | 4 x `ScreenTop` moves of a column are evaluated in full; at the end of the search all moves that could help (with prior draws at most 64 x `ScreenTop`, ranked on `ScreenDraws` draws, unless `FullCheck` is true) |
| `PanelSurrogate` | `'laplace'` | how a panel model enters the search: Laplace approximation of its information, `'mnl'` (multinomial logit at the prior means) or `'rp'` (cross-sectional mixed logit) |
| `LaplaceDraws` | 32 | coefficient draws of the Laplace approximation in the search; the best designs are compared with eight times as many |
| `PanelPolish` | 0; 3 with other surrogates | passes of an additional stage on the simulated panel criterion itself |
| `PanelDraws`, `EvalPanelDraws` | 32, 128 | panel models: draws per choice sequence in the `PanelPolish` stage and for the reported values |
| `PanelExactMax` | 5000 | panel models: a respondent's choice sequences are all listed when there are at most this many, otherwise simulated |
| `PanelRespondents`, `EvalPanelRespondents` | 500, 8000 | panel models, when a respondent's choice sequences are more than `PanelExactMax` and are simulated: respondents on which the `PanelPolish` stage screens moves, and respondents from which the values are reported. In the designs we checked, the simulation noise of the D-error (standard deviation) was 0.7-1.8% with 2000 respondents and 0.3-1.0% with 8000, so small differences between two panel designs need more respondents or several seeds. `EvalNoiseReps` estimates this noise for every design |
| `PanelBayesDraws` | 16 | panel models: prior draws for the reported values (cross-sectional mixed logit models use four times as many; both at most `EvalBayesDraws`) |
| `EvalNoiseReps` | 2 | panel models: repetitions of the final evaluation with independent draws, from which the noise of the reported criterion is estimated (`panelIntegration.se`, `simulationSE`). Each costs one more evaluation of the panel models: with 2, default design runs of the panel test specifications took 4 to 19% longer where the choice sequences are listed, 29 to 53% longer for a small design with 8000 simulated respondents and 18 to 24% longer with Bayesian priors. With 2 the 95% interval of the figure reaches from 0.52 to 6.3 times the estimate, with 4 from 0.60 to 2.9, with 9 from 0.69 to 1.8; for a sharper figure of a finished design call `dce_evaluate(spec, design, 'EvalNoiseReps', 9)`. 0 switches the repetitions off. Also an option of `dce_evaluate`, `dce_full` and `dce_orthogonal` |
| `PanelIntegration` | `'importance'` | `'prior'` is the usual simulation, with `EvalRandomDraws` draws shared by all sequences |
| `Normalize` | on with several models | scale each model by its single-model reference design |
| `Candidates` | 3 | best distinct designs that are fully evaluated before one is chosen |
| `Block`, `BlockRestarts` | true, 30 | blocking |
| `Checkpoint` | none | file stem in an existing folder; the result of every start is saved |
| `Verbose` | 1 | 0 silent, 1 summary, 2 progress |

## Options of `dce_simulate`

Name-value pairs after the result (or after the specification and the design).

| Option | Default | Meaning |
|---|---|---|
| `Respondents` | what the design needs | respondents per replication. Default: `sampleSize.respondents`, the number for an expected t-ratio of 1.96 on every criterion parameter with a non-zero prior (the largest over the models, at least 100 and at most 100000). A respondent answers one block (every row in a panel model with `panelUnit = 'design'`) |
| `Replications` | 300 | simulated surveys |
| `Model` | 1 | the model of the specification that generates the choices, by name or number. A cross-sectional mixed logit draws new coefficients for every choice, a panel mixed logit one set per respondent |
| `Truth` | none | a second specification with the same alternatives, levels, coding and coefficients, whose priors are the true values. The choices come from it; the design stays the one made for the first specification |
| `Cost` | none | name of the cost coefficient: negative, linear, of one attribute and outside interactions (with `'mxl'` also not random). The willingness to pay `-b / b_cost` of the other coefficients is then reported |
| `Seed` | 1 | fixes the simulated choices and, with `'mxl'`, the draws of the likelihood |
| `Data` | false | true: `out.data` holds the choices of the first replication in long format, for estimation in other software |
| `Estimate` | `'mnl'` | model estimated on the simulated choices: `'mnl'`, `'mxl'` (the mixed logit of the specification, by maximum simulated likelihood) or `'auto'` (`'mxl'` for an `rp` or `rppanel` model) |
| `Draws` | 500 per random coefficient, at least 1000 | with `'mxl'`: quasi-random draws per respondent (cross-sectional model: per choice), at least 16 |
| `StartValues` | `'truth'` | with `'mxl'`: `'truth'` or `'mnl'` (multinomial logit estimates, spreads half the coefficients) |
| `Parallel` | `'auto'` | with `'mxl'`: `'auto'` uses an open parallel pool, `true` opens one, `false` never |
| `Verbose` | 1 | 1 prints the tables, 0 is silent |

## Options of `dce_update`

Name-value pairs after the old design. All other options are passed to `dce_design` and `dce_evaluate` (`Seed`, `Restarts`, `Kicks`, `MaxTime`, `EvalBayesDraws`, ...); `Start` is not one of them, because the search starts from the old design.

| Option | Default | Meaning |
|---|---|---|
| `Model` | 1 | the model of the specification that the estimates belong to, by name or number, or a list of them; the others keep their priors |
| `Priors` | `'bayesian'` with standard errors or a covariance matrix, else `'fixed'` | `'bayesian'`: normal priors around the estimates; `'fixed'`: the estimates as fixed priors (the comparison over draws still uses the distribution of the estimates) |
| `SEMultiplier` | 1 | the standard deviations of the priors are the standard errors times this number; 1 is the sampling distribution of the estimates, 2 allows for a main survey that differs from the pilot |
| `Correlated` | true with a covariance matrix | false: independent priors with the standard errors, also when the covariance matrix is given |
| `Map` | none | `{coefficient, estimate, scale}` in rows, or a list of structs (JSON objects) with these fields, or a `.json` file with one: which estimate a coefficient takes, and a multiplier for another unit or sign. For a lognormal coefficient `log(abs(scale))` is added to the mean of its logarithm |
| `Partial` | false | true: coefficients without an estimate keep their priors, and estimates that fit no coefficient are left out; both are listed in `out.notes` |
| `MaxEffect` | 20 | largest change of utility over the range of an attribute that an estimate may imply; more is the error `dce:update:unit`. `Inf` switches the check off |
| `Field` | the only model, or `MNL` | for results of the package DCE: the field that holds the model, e.g. `'MXL_d'` |
| `Search` | true | false: no new design; the priors are updated and the old design is evaluated |
| `Blocks` | none | blocks of the old design when it has no variable `Block` |
| `Verbose` | 1 | 0 silent, 1 summary, 2 also the progress of the search |

## Options of `dce_cli`

`dce_cli(specFile, folder, Name, Value, ...)`. Options that are not listed here are passed to `dce_design` or `dce_evaluate` (`Restarts`, `Kicks`, `MaxTime`, `Blocks`, ...).

| Option | Default | Meaning |
|---|---|---|
| `Check` | false | true: only check the specification and print how it is read as JSON (see `dce_check`); nothing is searched or written, and the folder can be `''`. Not together with other options |
| `Evaluate` | none | a design file (`.csv`, `.xlsx` or `.ngd`): evaluate it instead of searching |
| `Update` | none | the file with the estimates of a pilot (`.json`, `.csv`, `.xlsx` or `.mat`): update the design as `dce_update` does. The old design is given in `Start`. Two more files are written, `<name>_spec.json` and `<name>_update.txt`, and `DCE_RESULT` has the field `update`. Not together with `Evaluate` |
| `Priors`, `SEMultiplier`, `Correlated`, `Map`, `Partial`, `MaxEffect`, `Field`, `Search` | as in `dce_update` | with `Update` only |
| `Model` | the first model | with `Update`: the model that the estimates belong to (as in `dce_update`). With `Simulate` and no `Update`: the model that generates the choices (name or number, as in `dce_simulate`). Without either it is an error |
| `Start` | none | starting design of the search; with `Update` the old design |
| `Simulate` | false | true: also simulate the survey on the design with `dce_simulate`; the result is under `simulation` in `DCE_RESULT` |
| `Respondents`, `Replications`, `Cost`, `Estimate`, `Draws`, `StartValues` | as in `dce_simulate` | with `Simulate` only |
| `Truth` | none | with `Simulate`: the file of a second specification whose priors are the true values (as in `dce_simulate`) |
| `Data` | false | with `Simulate`: true writes the choices of the first replication in long format to `<name>_simulated.csv` (`files.simulated` of `DCE_RESULT`; an existing file is `dce:export:exists` before the search) |
| `SimModel` | the first model | with `Simulate`: the model that generates the choices, for a call that also has `Update` (where `Model` is the model of the update). `Model` and `SimModel` together without `Update` are an error |
| `Seed` | 1 | passed to `dce_design` or `dce_evaluate`; given in the call, it is also the seed of the simulation (a seed in `search` of the specification is the design's only, and the simulation then uses 1) |
| `Parallel` | `'auto'` | for the search and, with `'Estimate', 'mxl'`, for the simulation |
| `Name`, `Overwrite` | the name of the specification, false | stem of the file names; true replaces existing files (otherwise they are the error `dce:export:exists` before the search starts) |
| `Verbose` | 0 | 1 also prints the report, 2 also a line after each stage of the search; `DCE_RESULT` stays the last line |

## How it was checked

`dce_selftest` (four to six minutes) must pass after any change; `tests/run_tests.m` runs it together with the blocking tests (`matlab -batch "run('tests/run_tests.m')"` from the repository folder):

- **Published designs.** The four designs of Bliemer, Rose & Chorus (2017) give their D-errors (0.304, 0.076, 0.057, 0.064) and their numbers of tasks with a dominated alternative (8, 5, 2, 0 of 8). Three designs from Hole's `dcreate` give their D-efficiencies to ten digits, with linear and dummy coding. The design of Zwerina, Huber & Kuhfeld gives 27^(−1/2) under effects coding.
- **Information matrices.** For the multinomial logit, the cross-sectional and the panel mixed logit (normal, lognormal, uniform and triangular coefficients), the information matrix equals minus the numerical second derivative of the expected log-likelihood (relative error below 2e-6). The panel information from simulated respondents agrees with the one from all choice sequences.
- **Panel information.** The integration over the random coefficients was checked against plain simulation with so many draws that it has converged. For a design with 18 tasks per respondent and six normal coefficients, the scores of 200 choice sequences from 12.6 million draws give a D-error of 6.01. Importance sampling gives 6.06 and 6.08 with 128 draws per sequence and 6.01 and 6.00 with 1,024 (two seeds each). Plain simulation with one set of draws for all sequences gives 1.9–2.0 with 250 draws, 3.2–3.4 with 1,000, 4.6–4.7 with 4,000, 5.6–5.8 with 16,000 and 5.8–6.0 with 64,000: it approaches the same value from below, and with the few hundred or thousand draws that are usual it reports a D-error that is far too low. In three of our designs with shorter sequences, 1,000 such draws understated the D-error by 1% (4 tasks per respondent), 9% (8 tasks) and 14% (12 tasks). The self-test repeats the comparison on a design of 6 tasks with normal, lognormal, uniform and triangular coefficients (4.867 against 4.856 from 131,072 draws) and on one of 16 tasks (1.2880 with 32 draws per sequence, 1.2882 with 512, 1.2873 from plain simulation with 65,536 draws, 1.199 with 250).
- **MNL standard errors.** Choices are simulated and the multinomial logit is re-estimated 300 times. The spread of the estimates matches the predicted standard errors (ratios 0.97–1.06).
- **Panel mixed logit standard errors.** An independent check fits 600 synthetic samples of 1,500 respondents, with five choices per person and a normally distributed coefficient. The ratios of the empirical standard deviations to the toolbox predictions were 1.002 for the constant, 1.027 for the mean and 0.965 for the spread. To reproduce this optional check, run `python tests/validate_panel_se.py` with MATLAB, NumPy and SciPy available.
- **Checks of the specification and simulation.** The self-test checks unit and sign diagnostics, aliases, and a fixed MNL with 600 respondents in 200 replications. It requires each empirical-to-predicted standard deviation ratio to lie between 0.80 and 1.25, and empirical coverage to differ from 95% by less than six percentage points. Check the convergence rate before interpreting the simulation.
- **Mixed logit in the simulation.** The simulated log-likelihood equals a direct computation respondent by respondent, and its analytic gradient the numerical derivative (relative error below 1e-7; four distributions, panel and cross-section). On simulated surveys the estimates centre on the true values, and their standard deviations match the standard errors predicted from the toolbox's information matrix. For the design of `tests/validate_panel_se.py` (five binary choices per person, one normal coefficient, 1,500 respondents) the ratios of the two over 3,000 surveys are 0.994 for the constant, 0.993 for the mean and 0.997 for the spread. For a panel of 8 tasks in each of 3 blocks they are 0.94 to 1.05 with two normal coefficients of four (1,200 respondents) and 0.93 to 1.08 with four random coefficients of five, normal, uniform, triangular and lognormal (1,500 respondents); for a cross-sectional mixed logit 0.92 to 1.05 (9,000 respondents). These are 200 surveys each, so a ratio has a sampling error of 0.05; the 95% intervals cover the truth in 93% to 97% of the surveys, and the mean standard error from the observed Hessian is within 2% of the predicted one for every parameter but one, the spread of a uniform coefficient (3.9% above). Small samples are another matter: see "Simulation with the mixed logit" above for spreads estimated at zero and replications that could not be estimated.
- **Noise of a simulated panel D-error.** In ten cases (choice sequences listed or simulated respondents, 2,000 and 8,000 of them, wide spreads, a lognormal coefficient, Bayesian priors, one block listed four times) the figure from repetitions of the evaluation was compared with the standard deviation of `dce_evaluate` over 60 seeds: its 95% interval contained that standard deviation in 95% of the groups of three evaluations (the default), 92% of the groups of five and 95% of the groups of ten. The interval assumes roughly normal evaluations: with 8,000 simulated respondents their tails were heavier and it covered in 84% of 76 groups. Sixty evaluations on the seeds that the repetitions use had the same spread as sixty on the seeds 1 to 60. The standard deviation over 60 seeds was 0.05 to 0.25% of the D-error where the choice sequences are listed, and in a design of 24 tasks in two blocks 1.3% with 2,000 simulated respondents and 0.5% with 8,000. Where all sequences are listed, the evaluation uses up to 2,048 draws per set: in an example with 16 sequences per block the relative range of the D-error across six row orders fell from 1.2% to 0.2%.
- **C-error and S-error.** The C-error equals the delta method computed with numerical derivatives of the ratios (relative difference below 1e-8; below 1e-7 for a panel mixed logit with a lognormal cost coefficient, over means and spreads), and the S-error the largest S-estimate. Their gradients equal numerical derivatives, and the first-order value that prunes moves was never above the criterion on 150 random pairs of designs and about 1,900 single exchanges in each of four configurations. On a problem with 58,905 designs the search finds the optimum of the exhaustive method for both criteria. Nothing was compared with values from Ngene: its manual gives no formula for the C-error.
- **Search.** On two problems small enough to enumerate (46,656 and 25,344 designs) the default search finds the global optimum. Constraints, level frequencies, duplicates, reproducibility and the running objective are checked on generated designs.
- **Quick paths and speed of the search.** The search has quick paths for what it does most often: a table of all choice tasks for small problems, and versions of the D-error and its gradient without the overhead of the general functions. `dce_selftest` checks on every computer that they return the numbers of the general functions bit for bit and that the local search makes the same moves with and without them, and it compares four fixed searches with the designs that version 0.5.0 returned before the quick paths existed (a design that differs but is as good passes with a remark, because another processor or numerical library can round a sum differently). `tests/bench_speed.m` times seven specifications with fixed starts and rounds (`bench_speed()`), and runs 28 quick searches through every branch of the search (`bench_speed('Set', 'designs')`); run the latter before and after any change of the search and compare the `Levels`, `Objective` and `Evaluations` columns of the two tables. How much faster version 0.6.0 is depends on the problem. On the timing set (one performance core of an Intel Core i9-13900KS, one thread) the search for a multinomial logit with fixed priors took about half the time (1.8 to 2.3 times faster), with Bayesian priors it was 1.3 times and with a panel mixed logit 1.2 times faster, and whole runs gained less (1.5 times for 60 rows in 10 blocks, nothing measurable for panel models). On five specifications of real studies under Ngene's conventions (E, I, K, N and O of the comparison below; 960 rounds, the old and the new loop in turn in one process with the same seed, on the same computer) the whole run was 1.19 to 1.98 times faster (K 1.19, E 1.35, I 1.41, O 1.89, N 1.98), with the same objective and the same number of evaluated moves. The same comparison on a Linux computer (Intel Xeon W-2245) gave 1.22 to 2.02 (K 1.22, E and I 1.48, O 1.84, N 2.02), and on a third computer 1.4 for the two largest such designs (J, 60 rows in 10 blocks, and M, 33 parameters). "Twice as fast" therefore holds for some problems, not in general.
- **Correlated priors and the update after a pilot.** Prior draws with a covariance matrix have it (largest error 0.0002 of the product of the standard deviations with 8,192 Sobol points), and a diagonal matrix gives the draws and the D-error of independent normal priors bit for bit. In the comparison of `dce_update` the mean of the D-errors of the prior draws equals the reported Bayesian D-error. Priors read from a result of the package DCE (its multinomial logit on a simulated pilot, cost entered as minus cost in tens) agree with an independent Newton estimate to 3.8e-6 standard errors. What an update is worth was measured on simulated pilots (see "Update after a pilot" above); the value of the covariance matrix for the design did not show there.
- **Orthogonal arrays.** The construction finds L8, L9, L12 (2^11), L16 (4^5), L18 (2 × 3^7) and L36 (3^4 × 2^2). It is a search, and it does not find every array that exists: with the default 20 tries it missed, for example, 27 and 36 rows with eight or thirteen three-level columns, 32 rows with 31 two-level or nine four-level columns, 49 rows with eight seven-level columns and 64 rows with eight four-level columns. `dce_orthogonal` then tries the next sizes up to `MaxRows` (by default four times the smallest number of rows that the levels allow, so only one size when `rows` is already that large) and, if none works, returns the most nearly orthogonal array and says in the result that the design is not orthogonal.
- **Ngene.** The script and design printed in Bliemer et al. (2026) give the same D-error through the translator as through a native specification. Two Bayesian designs that Ngene saved together with their scripts evaluate here to D-errors 0.0937 and 0.1433; Ngene had reported 0.0936 and 0.1433.

## Compared with designs made in Ngene

An `.ngd` file holds a design together with the script that produced it. For 15 such files from 14 of our studies (2015–2026) the script was translated with Ngene's own conventions (`'Emulate', true`: constants outside the criterion, Bayesian priors as the script says, a panel respondent answers every row, the script's weights), Ngene's design was evaluated, and a new design was generated for the same specification with the default settings of version 0.6.0, without a parallel pool. Both designs are judged on the criterion that Ngene was asked to minimise, as this toolbox computes it; for several models that is the weighted sum the script specified. `tests/bench_ngene_designs.m` repeats this for any list of files.

| Design | Rows / blocks | Models | Ngene's design | New design | Change | Seconds |
|---|---|---|---|---|---|---|
| A | 48 / 4 | Bayesian MNL | 0.1433 | 0.1385 | −3.3% | 53 |
| B | 48 / 4 | Bayesian MNL | 0.09366 | 0.08614 | −8.0% | 191 |
| C | 32 / 4 | Bayesian MNL + panel MXL | 2.567 | 2.177 | −15.2% | 198 |
| D | 20 / 5 | MNL + panel MXL | 2.659 | 2.250 | −15.4% | 145 |
| E | 18 / 1 | MNL | 0.01019 | 0.00903 | −11.4% | 23 |
| F | 36 / 3 | 2 MNL + 2 panel MXL | 6.095 | 5.758 | −5.5% | 178 |
| G | 18 / 1 | panel MXL | 5.899 | 5.364 | −9.1% | 40 |
| H | 36 / 3 | MNL + panel MXL | 2.022 | 1.798 | −11.1% | 181 |
| I | 24 / 2 | MNL | 0.6139 | 0.5561 | −9.4% | 25 |
| J | 60 / 10 | MNL | 0.06169 | 0.06100 | −1.1% | 362 |
| K | 32 / 4 | MNL | 0.2641 | 0.2604 | −1.4% | 111 |
| L | 32 / 2 | panel MXL | 5.738 | 5.529 | −3.7% | 46 |
| M | 36 / 1 | MNL (33 parameters) | 0.7544 | 0.7330 | −2.8% | 337 |
| N | 36 / 4 | MNL | 0.395655 | 0.394959 | −0.18% | 35 |
| O | 36 / 3 | MNL | 0.1321 | 0.1255 | −5.0% | 52 |

The new design has a lower criterion in all 15 cases, and again in all 15 with seeds 2 and 3. The median reduction is 5.5% (5.1% and 5.2% with the other seeds) and the largest is 15.4% (15.6% with both other seeds). Generation took 23–362 seconds with a median of 111 seconds (24–332 with a median of 127, and 24–340 with a median of 133, for the other seeds), on one thread of an Intel Xeon W-2245 that ran other searches at the same time. The new designs keep every rule of the scripts and the level counts that Ngene aims at, also where `;cond` rules tie attributes together (see [SPEC.md](SPEC.md)). Six archived designs (A, B, E, I, K, M) depart from these counts themselves. For E and K, where the levels are off by one task, a search held to exactly the counts of Ngene's design gave the same picture with version 0.4.0 (reductions of 9.0–11.0% and 1.4% over three seeds). The other nine archived designs meet the counts, and the median reduction for them is 5.5%.

The criterion of the six designs with a panel model (C, D, F, G, H, L) depends on simulated respondents. The table gives its mean over four samples of 8,000 respondents that the search did not use; the standard error of the change is at most 0.3 percentage points. In the default sample of version 0.3.0 (2,000 respondents) the change for L is only −0.7%: there the simulation noise is as large as the differences between good designs.

Version 0.4.0 gave a multinomial logit with fixed priors 240 rounds. For the eight designs with Bayesian priors or a panel model, and for I, it gave the same values as 0.6.0, to six digits, at all three seeds. For the other six multinomial-logit designs it gave, with seed 1, 0.00909 for E (−10.9%), 0.1266 for O (−4.2%), 0.395178 for N (−0.12%), and values 0.03 to 0.05% above the present ones for J, K and M; its median reduction was the same. More rounds do not help in every run: with seed 2 the design K of 0.6.0 is 0.03% worse than that of 0.4.0. The runs of 0.4.0 took 12–239 seconds with a median of 49 (seed 1). The seven multinomial-logit designs with fixed priors now take 1.8 to 3.4 times as long (23 to 362 seconds against 12 to 115), which is what 960 rounds cost after the gain of the faster search loop. The times of the other eight designs are 0.8 to 2.0 times those of 0.4.0 (B 239 to 191 seconds, G 20 to 40): their search is the same, designs with a panel model get two more evaluations at the end (`EvalNoiseReps`), and the computer ran other searches in both series.

Version 0.3.0 gave lower values in 13 of the 15 cases. Its design N was 0.02% and its design L 4.4% worse than Ngene's, for two reasons that the search of version 0.4.0 removes. It spent its time on new random starts instead of developing the best ones, and it searched for panel models on the multinomial logit at the prior means, which in design L hardly follows the panel criterion. Its results for E and K were also too favourable, because the translated `;cond` rules left their level counts more room than Ngene's had.

With version 0.4.0 we then repeated the comparison for the 216 other `.ngd` files in our archive, from about 20 studies; the numbers of this paragraph are those of 0.4.0 and were not computed again. Many are successive versions of one design, and some of these files served to find errors in earlier drafts of version 0.4.0, so they are not an independent sample. The new design is better in 198 cases, whichever draws are used for the evaluation, and equal to Ngene's within 0.02% in 14. In two Bayesian designs the sign of the difference depends on the prior draws. One design is worse: its random coefficients have such wide spreads that the panel criterion does not settle even with 8,000 respondents. For one script, with a cost prior that makes nearly all choices certain, the toolbox finds no design that identifies all parameters. The median reduction is 2.4%; it is 12% for the 69 designs with a panel model and 0.8% for the others, which include all 14 ties.

Archived Ngene output sheets also permitted a direct check of the reported D-errors. Nine MNL values matched the toolbox to six decimal places on identical cards and priors. Four of these designs also had identical block assignments and a panel mixed logit output. On those four, the toolbox's panel D-errors (importance sampling, 512 draws per sequence, 2,000 respondents, seed 1) ranged from 5.71% below to 5.04% above the archived Ngene values. Plain prior sampling in MATLAB with the original scripts' small draw counts gave substantially different numbers from the native output.

With the toolbox's own conventions (constants in the criterion, a respondent answers one block), the D-errors of the panel models are, per block:

| Design | Ngene's design | Version 0.3.0 | Versions 0.4.0 and 0.6.0 |
|---|---|---|---|
| C (4 blocks of 8) | 6.386 | 5.047 | 5.028 |
| H (3 blocks of 12) | 3.749 | 3.075 | 2.946 |
| D (5 blocks of 4) | 1.257 | 1.245 | 1.155 |

Version 0.6.0 returns the designs of 0.4.0 for these three specifications, with the same criteria to all digits shown. These designs were optimised for the weighted sum of the script's models, not for the panel model alone. Ngene's were made for the criterion of the first table, in which a respondent answers all rows, so this second table shows what the block convention is worth; it is not a comparison of the two programs.

### Time to the same D-error on one computer

We reran three fixed-prior MNL studies (J, K and O above) on the same Intel Core i9-13900KS. We chose cases where DCE-design had matched or improved on the archived score under the study constraints. Both programs used the same study specification, included the status quo constant in the criterion and generated their own starting designs. Ngene Desktop 1.4.0.24011 ran the original swap settings once per study for one hour. DCE-design 0.2.1 ran in MATLAB R2026b on one thread.

| Design | Best Ngene D-error in 1 h (target) | Ngene time to target | DCE-design time to target | Best DCE-design D-error in 1 h | Reduction after 1 h |
|---|---:|---:|---:|---:|---:|
| J | 0.061585 | 23 min 23 s | 3.182 s | 0.061127 | 0.74% |
| K | 0.274326 | 30 min 47 s | 0.417 s | 0.260009 | 5.22% |
| O | 0.130702 | 55 min 02 s | 2.514 s | 0.127911 | 2.14% |

Time to target runs from the start of computation to the first design at or below the target, using Ngene's six displayed decimal places. DCE-design times are medians over seeds 1, 2 and 3. The full default calls, including final evaluation and blocking, took 54, 33 and 36 seconds respectively (medians). For the one-hour comparison, DCE-design continued with independent starts and kept the best design found within 3,600 seconds. An independent MNL calculation reproduced the scores of all nine first qualifying designs from MATLAB and all three of its one-hour designs. A default call of version 0.4.0 gives lower D-errors than these one-hour runs: 0.061022 (J), 0.259643 (K) and 0.126569 (O), in 80, 35 and 15 seconds. The level counts of two attributes of K, tied by `;cond` rules, had more room in these runs than in Ngene's (0.5 to 1.5 times the balanced count); with the counts of the first table the default call gives 0.260551, still 5.0% below Ngene's target.

## Two designs from a project-specific Python search

A separate comparison used two archived Bayesian MNL designs produced with a Python swap search, each with 48 tasks and four blocks. The original Python code reproduced both sets of cards exactly. Both tools started from the earlier survey and used the same prior distributions and task constraints. The final designs were scored in MATLAB and independently in Python using 8,192 fresh Sobol draws in each implementation.

| Alternatives | Python D-error | DCE-design D-error | Python search | DCE-design generation |
|---|---:|---:|---:|---:|
| 2 | 0.144006 | 0.143970 | 139 s | 64 s |
| 3 | 0.079201 | 0.078627 | 135 s | 130 s |

For two alternatives both searches retained exactly the same marginal level counts. D-error fell by 0.025% and the Python run took 2.18 times as long. For three alternatives Python retained the original counts in each programme column, while MATLAB could vary each count between the counts in the two original columns. The 0.73% gain includes that difference in design freedom. Times are individual desktop runs. MATLAB includes blocking and final evaluation, while the Python time covers its optimization loop.

## Conventions

- D-error = det(Ω)^(1/K): Ω is the covariance matrix for one respondent who answers every row (with blocks: one respondent per block, which is the same number of choices), K the number of parameters in the criterion. More rows give a lower D-error. D-errors are comparable only for the same model, coding and priors.
- Bayesian D-error = mean over prior draws of the D-error (as in Ngene and idefix; JMP uses the expected log-determinant instead).
- C-error = sum over the ratios of `var(-b_k / b_cost)` for one replication of the design (delta method), in squared units of the cost attribute per unit of each regressor; with `wtp.weights = 'relative'` every variance is divided by the squared value of its ratio at the prior means. For random coefficients the ratios are those of the middle of the distributions (means; the median of a lognormal coefficient). C-errors are comparable only for the same ratios, weights and priors.
- S-error = the largest S-estimate `(1.96 * se / |prior|)^2` among the parameters of the criterion with a non-zero prior, spreads of random coefficients included. It counts replications of the design; multiply by the number of blocks for respondents.
- Bayesian C-error and S-error = median over the prior draws of the value of each draw (Ngene reports the largest of the mean S-estimates of the parameters).
- The base level of a dummy or effects coded attribute is the first level listed, unless `spec.base` names another. In translated Ngene scripts it is the last level, as in Ngene.
- Constants are part of the criterion unless `spec.constants = false` (or they are listed in `spec.exclude`). Ngene leaves them out unless `;con` is given.
- The default final Bayesian criterion integrates over the priors. A fixed-statistic evaluation uses their means. Panel refinement screens exchanges at the panel prior means and validates the selected design on the requested criterion.
- In panel models a respondent answers one block. Ngene assumes that a respondent answers every row.
- Translated Ngene scripts follow the toolbox on the last three points and say so in the notes; `dce_ngene(script, 'Emulate', true)` follows Ngene, to reproduce a value Ngene reported.

[FEATURES.md](FEATURES.md) compares the toolbox feature by feature with Ngene and other software and lists what is not implemented.

## Blocking on its own

```matlab
[y, out] = dce_block(D, 3, 'Names', names, 'Extremes', [2 6]);     % D: S-by-K level values
[~, o]   = dce_block(D, 3, 'Evaluate', existingBlockColumn);       % score an existing blocking
```

`dce_block` works on any design matrix. Its criterion is the within-block coefficient of variation of level frequencies, reported as Psi in % (100 = every block is a miniature replicate of the design). It first minimises the number of levels absent from a block, can require the lowest and highest level of chosen columns in every block, and, given priors, reports each block's share of the information and the D-error without that block. `test_dce_block.m` reproduces the published example and checks the search against exhaustive enumeration.

## Files

| Path | Content |
|---|---|
| `dce_*.m` | public functions |
| `private/` | the engine (`dd_*.m`) |
| `examples/` | runnable examples (`example_1_basic.m` to `example_6_update_after_pilot.m`), and `pilot.json` with `pilot_estimates.json` for the commands of Getting started |
| `tests/` | `run_tests.m` (all tests), `bench_speed.m` (timing set of the search, and a set of searches to check that a change leaves the designs as they were), `bench_ngene_designs.m` (compare with designs saved by Ngene), `validate_panel_se.py` (optional check of panel standard errors; needs Python) |
| `test_dce_block.m` | tests and worked example of `dce_block` (the published hotel design); run by `tests/run_tests.m` |
| `SPEC.md`, `AGENTS.md`, `FEATURES.md` | specification reference, guide for AI agents, feature comparison |
| `tests/ai_tasks/` | 26 requests as a researcher would write them, each with a gold specification, and a checker for what an AI agent delivers (`tasks.json`, `check_ai_task.m`, `grade_ai_run.m`, `make_ai_refs.m`) |
| `CITATION.cff`, `LICENSE` | how to cite; licence (CC BY 4.0) |

Requires MATLAB R2022a or later (paged matrix functions) and the Statistics and Machine Learning Toolbox for Sobol draws (Halton draws are used without it). The Parallel Computing Toolbox is optional.

## Citing

If you use the toolbox, please cite it:

> Czajkowski, M. (2026). *DCE-design: experimental designs for discrete choice experiments in MATLAB* (version 0.4.0). Zenodo. https://doi.org/10.5281/zenodo.25133465

The DOI covers all versions and resolves to the latest one; the DOI of each release is listed on its Zenodo page. Source code: https://github.com/czaj/DCE-design. Record the version, seed, specification, command, starting cards (if supplied) and draw method. The methods it builds on are listed in [FEATURES.md](FEATURES.md); the blocking criterion is that of Bliemer, Hess, Collins & Amaris (2026) and the orthogonal arrays are found with the algorithm of Xu (2002).

### Method-specific citations

For panel mixed-logit designs, cite Bliemer & Rose (2010), *Construction of experimental designs for mixed logit models allowing for correlation across choice observations*. For Bayesian efficiency approximations, cite Bliemer, Rose & Hess (2008). For mixed-level orthogonal arrays, cite Xu (2002). For the non-orthogonal blocking criterion, cite Bliemer, Hess, Collins & Amaris (2026). Full references and the scope of each algorithm are in [Methods and sources](FEATURES.md).

#
The codes are published under a Creative Commons Attribution 4.0 License. This means that you are free to use, share, or modify these codes for any purpose, even commercially. See the citation guidance in this README for the software and the methods you used.

The codes come with no warranty. We test them against published results and against other software, as described above, but errors may remain; if you find one, or have a suggestion, please let us know. Related packages: [DCE](https://github.com/czaj/DCE) (estimation of discrete choice models), [CDM](https://github.com/czaj/CDM) (count data models) and [Tools](https://github.com/czaj/Tools).
