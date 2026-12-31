# DCE-design

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133465.svg)](https://doi.org/10.5281/zenodo.25133465)

Experimental designs for discrete choice experiments in MATLAB: generate a design, block it, evaluate it, compare it with an existing one.

The toolbox finds efficient designs: it minimises the D-error (or A-error) of a multinomial logit, a cross-sectional or a panel mixed logit model, or of a weighted combination of models, with fixed or Bayesian priors, under level-balance rules and constraints on the choice tasks. It also builds orthogonal and full factorial designs, reads Ngene scripts, and says what it notices about a specification and a design. Each design comes with its evaluation and checks. To reproduce the cards, keep the specification, starting design, seed, exact call and software versions. Use the same draw method and a fixed search budget in starts and passes. A wall-clock cutoff can stop a run at a different move.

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

`examples/` has five runnable scripts: a basic design, a Bayesian design with a status quo and constraints, one design for a multinomial logit and a panel mixed logit, an Ngene script, and full factorial, orthogonal and efficient designs side by side. [SPEC.md](SPEC.md) documents every field of the specification. [AGENTS.md](AGENTS.md) is a short guide for AI agents that run the toolbox from the command line.

## Functions

| Function | Purpose |
|---|---|
| `dce_check(spec)` | Validate a specification and print how it is read: every coefficient in one sentence (level, base level, prior, effect over the range of the attribute), with advice and warnings. |
| `dce_design(spec, ...)` | Search for an efficient design, assign blocks, evaluate. With `spec.type`, a full factorial or an orthogonal design. |
| `dce_evaluate(spec, design, ...)` | Evaluate an existing design (matrix, table, `.csv`, `.xlsx`, `.ngd`). |
| `dce_simulate(result, ...)` | Simulate the survey on a design: bias, standard errors and power of every coefficient for a number of respondents, and the spread of the willingness to pay. |
| `dce_advise(spec or result)` | Remarks on a specification or a finished design. |
| `dce_full(spec, ...)` | Full factorial (all feasible choice tasks) or a random fraction. |
| `dce_orthogonal(spec, ...)` | Orthogonal design, simultaneous or sequential. |
| `dce_block(X, B, ...)` | Balanced blocking of any design (used by the functions above). |
| `dce_report(result)` | Text summary; `dce_report(result, file)` also saves it. |
| `dce_export(result, folder)` | Write the design and its evaluation to files; never overwrites. Returns the full paths and prints where each file was saved. |
| `dce_ngene(script)` | Translate an Ngene script into a specification. |
| `dce_readngd(file)` | Read a design saved by Ngene, with its script. |
| `dce_cli(specFile, folder)` | One call for scripts and AI agents: JSON or `.ngs` in, files and one line of JSON out. `'Check', true` only checks the specification; `'Simulate', true` adds the simulation. |
| `dce_selftest` | Test suite. |

## What the toolbox does

**Models.** Multinomial logit (`mnl`), cross-sectional mixed logit (`rp`) and panel mixed logit (`rppanel`) with normal, lognormal, uniform or triangular coefficients. Generic and alternative-specific parameters, constants, linear, dummy and effects coding, interactions, scenario variables, alternatives with fixed levels (status quo) or zero utility (opt-out).

**Priors.** Fixed, or Bayesian (normal, uniform). The Bayesian criterion is the mean (or median) of the D-error over scrambled Sobol draws of the priors; the search uses 128 draws and the reported value 2048 (mixed logit models fewer: 64 for `rp` and 16 for `rppanel`, see `PanelBayesDraws`).

**Several models.** The search scales each active model by a reference design found in a single-model search. With a panel model, the first stage uses its surrogate and the final selection scores its reference design on the panel model. The reference values and evaluated search score are returned alongside the raw weighted sum.

**Constraints.** Any logical expression on the attributes of a task (`reject`, `require`); tasks with a dominated or identical alternative; repeated tasks, including mirror images; exact, minimum and maximum level frequencies. All hold at the same time. If they cannot, the error says which rule excludes what.

**Blocks.** Every level in every block where the block size allows, the lowest and highest level of linear attributes (cost) in every block, then the best level balance (Bliemer, Hess, Collins & Amaris 2026); the design's information without each block is reported.

**Panel mixed logit.** A respondent answers one block, so the panel information is computed per block: over all choice sequences of a block, or over simulated respondents when the sequences are too many to list. The probability of a sequence is an integral over the random coefficients, and the toolbox computes it separately for every sequence: by importance sampling around the coefficients that the sequence makes most likely, with control variates that leave only the departure from normality to be simulated, and with corrections for the bias of the simulation (`private/dd_panelis.m`). In the long-panel examples tested here, sharing a small set of prior draws across sequences underestimated D-error. The magnitude depends on the design and the draw count, as shown under [How it was checked](#how-it-was-checked). The search needs a criterion that can be updated when one task changes, so it works on a Laplace approximation of the panel information: a respondent whose answers would estimate his or her coefficients with covariance inv(H) contributes inv(inv(H) + T) to the information on the means, T being the variances of the coefficients in the population, and a corresponding term to the information on the spreads, averaged over draws of the coefficients (`private/dd_lapinfo.m`; the approximation is compared with others by Zhang, Mandal & Stufken 2017). It takes into account that the answers of one respondent are correlated, that respondents differ, and that the spreads are estimated too. The best designs are blocked, improved further by exchanges within blocks, which leave the level balance of every block untouched, and compared on the same approximation with eight times as many draws. The reported values always come from the panel model itself. `PanelSurrogate = 'mnl'` gives the search of version 0.3: the multinomial logit at the prior means, then a second stage on the simulated panel criterion.

**Search.** Each random feasible start is improved until no move helps. The best starts then go on: two random exchanges perturb the design, it is improved again, and the better of the two is kept (iterated local search). The four best designs get a quarter of the `Kicks` rounds, the two that are then best another quarter, and the best one the rest. Good local optima lie close to each other, so this gains much more than the same time spent on new starts. More rounds help where the search has not converged: on the smallest design of the comparison below (E, 18 rows), `Kicks` of 960 instead of 240 raised the mean improvement on Ngene's design over ten seeds from 10.6% to 11.2% and that of the worst seed from 10.0% to 10.7%; on 16 other multinomial-logit designs 480 rounds improved 13 and worsened none (by 0.15 percentage points on average, with 1.9 times the evaluated moves at the median). Tried on five designs and ten seeds and not better, although they evaluated a fifth to two fifths more moves: 48 starts instead of 12, and perturbations of three or five exchanges. `Schedule = 'adaptive'` shares the rounds in batches among the four best starts, drops the worst after every third batch down to two, and ends when two of these chains have reached the same objective and no longer improve (`result.search.schedule.agreed`), or goes on while the best chain still improves (`Extend`). In the comparisons, made with an earlier version of this option and without equal budgets, it gave designs of similar quality (on 28 other designs +0.04 percentage points for the 16 multinomial-logit designs and -0.05 for the 12 with a panel model, with 1.2 and 1.0 times the evaluated moves at the median), so it is an option and not the default. Starts run in parallel if a pool is open and give the same result either way. A start for which no random design meets the constraints together with the level frequencies is left out, and the notes count such starts. The information matrix is updated only from the rows that change, for all prior draws at once. The gradient of the criterion gives the first-order effect of all moves of a column in one matrix product; only the most promising moves are evaluated in full. For the D-error and the A-error that first-order value is a lower bound, so at the end of the search all moves that could still help are known, and they are evaluated too. The moves are chosen from the specification (`Method = 'auto'`):

- When every level frequency is fixed exactly, a design can only change by two tasks exchanging their levels in one column; all such exchanges are evaluated.
- Where level frequencies have room (bounds, no balance, or a number of rows that does not divide evenly), single levels can also change, and whole tasks are replaced by the best of the feasible candidate tasks (a modified Fedorov exchange). Replacing a whole task changes several attributes at once, which is what gets a search past constraints that tie attributes together.
- A problem small enough to list every design can be solved exactly with `Method = 'exhaustive'`.

Constraints are respected by every method. With Bayesian priors, moves are first ranked on a few draws and the best are confirmed on all. The result records which method was used and why.

**Other design types.** `dce_full` lists all feasible choice tasks or draws a random fraction. `dce_orthogonal` builds orthogonal arrays of strength 2 with mixed levels (the J2 algorithm of Xu 2002), for all alternatives at once or sequentially, with the blocks as one more orthogonal column where possible. Both are evaluated like any design, so an orthogonal and an efficient design can be compared under the same priors.

**Advice.** `dce_check`, `dce_design` and `dce_evaluate` report what the numbers of the problem imply (`dce_advise`): how many choice tasks and designs are possible and how long evaluating all of them would take, whether the rows and blocks allow level balance and which numbers would, the observations per parameter, priors that are all zero or leave a sign open, how much the constraints exclude, the weakest parameter and the sample size it asks for, tasks with a near-certain choice, whether the random starts agree, and a lower bound on the D-error of any design for the problem (from the optimal approximate design) with the design's efficiency against it.

**Checks of the specification.** Before any search `dce_check` (and `dce_cli` with `'Check', true`, as JSON) says in one sentence per coefficient how it is read: which level against which base level, the prior, and by how much the prior moves utility between the lowest and the highest value of the attribute. It warns when that is more than 6 (the usual sign of a prior in the wrong unit), when a cost coefficient is positive, and when coefficients cannot be told apart by any design: it names them and the combination of their regressors that is the same in every alternative, for example a status-quo constant next to a dummy coded attribute whose base level only the status quo has. Where all feasible tasks can be listed and the dependency is exact, `dce_design` stops with that message instead of searching in vain; a dependency found in a sample of the tasks, or only numerically, is a warning. Coefficients that are taken as known are left out of this check. Values of the wrong type in a JSON specification are errors that name the field.

**Simulation.** `dce_simulate` lets simulated respondents answer the design, estimates a multinomial logit on their choices and repeats this a few hundred times. It reports, for the chosen number of respondents, the share of replications that could be estimated and, among these, the bias of every coefficient, its standard error as simulated and as the design predicts, and the share in which it is significant. With `'Cost'` (a negative linear cost coefficient that is not part of an interaction) it reports the ratios of the coefficients to the cost coefficient across the simulated surveys. These are per unit of each regressor, so for effects coding and interactions read the notes of the result; they describe the estimates, not the distribution of individual willingness to pay. With `'Truth'` the choices come from other coefficients than the priors (alternatives, levels and coding must stay the same), which shows what a design made for wrong priors is still worth. The choices can also be drawn from a mixed logit and returned as data for estimation elsewhere; the power reported is then that of the multinomial logit.

**Evaluation.** D-error and A-error at the prior means and over the prior draws (with the spread and the share of draws for which the model is not identified), information and covariance matrices, standard errors and the number of design replications needed for t = 1.96 per parameter, the respondents that this means (`result.sampleSize`: replications times blocks, with the weakest parameter), predicted choice shares of every task, level counts, correlations, and all checks. For importance sampling, `models(m).panelIntegration.se` is a relative noise diagnostic for D-error at the prior means. Compare close alternatives over paired evaluation seeds.

## Options of `dce_design`

Given as name-value pairs or in `spec.search`.

| Option | Default | Meaning |
|---|---|---|
| `Seed` | 1 | fixes the starts and all draws |
| `Restarts` | 12; 4 for costly problems | random starts (costly: Bayesian priors, `rp` models, 25 or more parameters, rows × columns of 600 or more) |
| `Kicks` | 240; 60 with a panel model; 24 with Bayesian priors or `rp` models | perturb-and-reoptimise rounds that the best start gets; the four best starts share them as described under Search. A stage ends early when half of its rounds in a row (at least 15) bring no gain. More rounds give better small designs at more time |
| `Schedule`, `Extend` | `'halving'`, 2 | `'adaptive'`: rounds in batches until two chains agree (see Search); with it, how many times the search may go on by `Kicks` rounds while the best chain still improves |
| `Method` | `'auto'` | `'swap'`, `'rowexchange'`, `'both'` or `'exhaustive'`; see Search above and SPEC.md |
| `CandidateMax`, `ExhaustiveMax` | 3000, 2e6 | candidate tasks for row exchange; largest number of designs an exhaustive search will evaluate |
| `KickSize`, `MaxPasses`, `Tol` | 2, 200, 1e-9 | random exchanges per perturbation; most passes of one local search; relative improvement that counts |
| `MaxTime` | Inf | seconds; after that every start ends with the pass it is in (a start that has not begun still makes one pass), and the best design so far is blocked, evaluated and returned (the result says so). The call therefore takes longer than `MaxTime` |
| `Parallel` | `'auto'` | `'auto'` uses an open parallel pool, `true` opens one, `false` never (a pool needs the Parallel Computing Toolbox; without it the starts run one after another) |
| `Start` | — | starting design: level values, a table, a result, or a file |
| `BayesDraws`, `EvalBayesDraws` | 128, 2048 | prior draws in the search and for the reported values |
| `RandomDraws`, `EvalRandomDraws` | 128, 1000 | random-coefficient draws of cross-sectional mixed logit models (`rp`) |
| `DrawType` | `'sobol'` | `'sobol'` (scrambled Sobol points) or `'halton'` (randomised Halton points) for the prior and random-coefficient draws |
| `ScreenDraws`, `ScreenTop`, `FullCheck` | 8, 4, false | 4 x `ScreenTop` moves of a column are evaluated in full; at the end of the search all moves that could help (with prior draws at most 64 x `ScreenTop`, ranked on `ScreenDraws` draws, unless `FullCheck` is true) |
| `PanelSurrogate` | `'laplace'` | how a panel model enters the search: Laplace approximation of its information, `'mnl'` (multinomial logit at the prior means) or `'rp'` (cross-sectional mixed logit) |
| `LaplaceDraws` | 32 | coefficient draws of the Laplace approximation in the search; the best designs are compared with eight times as many |
| `PanelPolish` | 0; 3 with other surrogates | passes of an additional stage on the simulated panel criterion itself |
| `PanelDraws`, `EvalPanelDraws` | 32, 128 | panel models: draws per choice sequence in the `PanelPolish` stage and for the reported values |
| `PanelExactMax` | 5000 | panel models: a respondent's choice sequences are all listed when there are at most this many, otherwise simulated |
| `PanelRespondents`, `EvalPanelRespondents` | 500, 8000 | panel models, when a respondent's choice sequences are more than `PanelExactMax` and are simulated: respondents on which the `PanelPolish` stage screens moves, and respondents from which the values are reported. In the designs we checked, the simulation noise of the D-error (standard deviation) was 0.7-1.8% with 2000 respondents and 0.3-1.0% with 8000, so small differences between two panel designs need more respondents or several seeds |
| `PanelBayesDraws` | 16 | panel models: prior draws for the reported values (cross-sectional mixed logit models use four times as many; both at most `EvalBayesDraws`) |
| `PanelIntegration` | `'importance'` | `'prior'` is the usual simulation, with `EvalRandomDraws` draws shared by all sequences |
| `Normalize` | on with several models | scale each model by its single-model reference design |
| `Candidates` | 3 | best distinct designs that are fully evaluated before one is chosen |
| `Block`, `BlockRestarts` | true, 30 | blocking |
| `Checkpoint` | — | file stem in an existing folder; the result of every start is saved |
| `Verbose` | 1 | 0 silent, 1 summary, 2 progress |

## How it was checked

`dce_selftest` (two to three minutes) must pass after any change; `tests/run_tests.m` runs it together with the blocking tests (`matlab -batch "run('tests/run_tests.m')"` from the repository folder):

- **Published designs.** The four designs of Bliemer, Rose & Chorus (2017) give their D-errors (0.304, 0.076, 0.057, 0.064) and their numbers of tasks with a dominated alternative (8, 5, 2, 0 of 8). Three designs from Hole's `dcreate` give their D-efficiencies to ten digits, with linear and dummy coding. The design of Zwerina, Huber & Kuhfeld gives 27^(−1/2) under effects coding.
- **Information matrices.** For the multinomial logit, the cross-sectional and the panel mixed logit (normal, lognormal, uniform and triangular coefficients), the information matrix equals minus the numerical second derivative of the expected log-likelihood (relative error below 2e-6). The panel information from simulated respondents agrees with the one from all choice sequences.
- **Panel information.** The integration over the random coefficients was checked against plain simulation with so many draws that it has converged. For a design with 18 tasks per respondent and six normal coefficients, the scores of 200 choice sequences from 12.6 million draws give a D-error of 6.01. Importance sampling gives 6.06 and 6.08 with 128 draws per sequence and 6.01 and 6.00 with 1,024 (two seeds each). Plain simulation with one set of draws for all sequences gives 1.9–2.0 with 250 draws, 3.2–3.4 with 1,000, 4.6–4.7 with 4,000, 5.6–5.8 with 16,000 and 5.8–6.0 with 64,000: it approaches the same value from below, and with the few hundred or thousand draws that are usual it reports a D-error that is far too low. In three of our designs with shorter sequences, 1,000 such draws understated the D-error by 1% (4 tasks per respondent), 9% (8 tasks) and 14% (12 tasks). The self-test repeats the comparison on a design of 6 tasks with normal, lognormal, uniform and triangular coefficients (4.867 against 4.856 from 131,072 draws) and on one of 16 tasks (1.2880 with 32 draws per sequence, 1.2882 with 512, 1.2873 from plain simulation with 65,536 draws, 1.199 with 250).
- **MNL standard errors.** Choices are simulated and the multinomial logit is re-estimated 300 times. The spread of the estimates matches the predicted standard errors (ratios 0.97–1.06).
- **Panel mixed logit standard errors.** An independent check fits 600 synthetic samples of 1,500 respondents, with five choices per person and a normally distributed coefficient. The ratios of the empirical standard deviations to the toolbox predictions were 1.002 for the constant, 1.027 for the mean and 0.965 for the spread. To reproduce this optional check, run `python tests/validate_panel_se.py` with MATLAB, NumPy and SciPy available.
- **Checks of the specification and simulation.** The self-test checks unit and sign diagnostics, aliases, and a fixed MNL with 600 respondents in 200 replications. It requires each empirical-to-predicted standard deviation ratio to lie between 0.80 and 1.25, and empirical coverage to differ from 95% by less than six percentage points. Check the convergence rate before interpreting the simulation.
- **Panel simulation diagnostic.** On one 12-task example the relative diagnostic at the prior means was about 1.5% with 2,000 simulated respondents and 0.7% with 8,000. Empirical relative standard deviations were 1.1% over six seeds and 0.4% over four. The diagnostic can miss variation in sequence weights and dependence from shared draws. For a different example with 16 sequences per block, the relative range across six row orders fell from 1.2% to 0.2%. Check close comparisons with paired evaluation seeds.
- **Search.** On two problems small enough to enumerate (46,656 and 25,344 designs) the default search finds the global optimum. Constraints, level frequencies, duplicates, reproducibility and the running objective are checked on generated designs.
- **Orthogonal arrays.** The construction finds L8, L9, L12 (2^11), L16 (4^5), L18 (2 × 3^7) and L36 (3^4 × 2^2). It is a search, and it does not find every array that exists: with the default 20 tries it missed, for example, 27 and 36 rows with eight or thirteen three-level columns, 32 rows with 31 two-level or nine four-level columns, 49 rows with eight seven-level columns and 64 rows with eight four-level columns. `dce_orthogonal` then tries the next sizes up to `MaxRows` (by default four times the smallest number of rows that the levels allow, so only one size when `rows` is already that large) and, if none works, returns the most nearly orthogonal array and says in the result that the design is not orthogonal.
- **Ngene.** The script and design printed in Bliemer et al. (2026) give the same D-error through the translator as through a native specification. Two Bayesian designs that Ngene saved together with their scripts evaluate here to D-errors 0.0937 and 0.1433; Ngene had reported 0.0936 and 0.1433.

## Compared with designs made in Ngene

An `.ngd` file holds a design together with the script that produced it. For 15 such files from 14 of our studies (2015–2026) the script was translated with Ngene's own conventions (`'Emulate', true`: constants outside the criterion, Bayesian priors as the script says, a panel respondent answers every row, the script's weights), Ngene's design was evaluated, and a new design was generated for the same specification with the default settings, without a parallel pool. Both designs are judged on the criterion that Ngene was asked to minimise, as this toolbox computes it; for several models that is the weighted sum the script specified. `tests/bench_ngene_designs.m` repeats this for any list of files.

| Design | Rows / blocks | Models | Ngene's design | New design | Change | Seconds |
|---|---|---|---|---|---|---|
| A | 48 / 4 | Bayesian MNL | 0.1433 | 0.1385 | −3.3% | 49 |
| B | 48 / 4 | Bayesian MNL | 0.09366 | 0.08615 | −8.0% | 239 |
| C | 32 / 4 | Bayesian MNL + panel MXL | 2.567 | 2.177 | −15.2% | 195 |
| D | 20 / 5 | MNL + panel MXL | 2.659 | 2.250 | −15.4% | 132 |
| E | 18 / 1 | MNL | 0.01019 | 0.00909 | −10.9% | 12 |
| F | 36 / 3 | 2 MNL + 2 panel MXL | 6.095 | 5.758 | −5.5% | 133 |
| G | 18 / 1 | panel MXL | 5.899 | 5.364 | −9.1% | 20 |
| H | 36 / 3 | MNL + panel MXL | 2.022 | 1.798 | −11.1% | 196 |
| I | 24 / 2 | MNL | 0.6139 | 0.5561 | −9.4% | 12 |
| J | 60 / 10 | MNL | 0.06169 | 0.06102 | −1.1% | 107 |
| K | 32 / 4 | MNL | 0.2641 | 0.2606 | −1.4% | 39 |
| L | 32 / 2 | panel MXL | 5.738 | 5.529 | −3.7% | 25 |
| M | 36 / 1 | MNL (33 parameters) | 0.7544 | 0.7332 | −2.8% | 115 |
| N | 36 / 4 | MNL | 0.395655 | 0.395178 | −0.12% | 19 |
| O | 36 / 3 | MNL | 0.1321 | 0.1266 | −4.2% | 18 |

The new design has a lower criterion in all 15 cases, and again in all 15 with seeds 2 and 3. The median reduction is 5.5% (5.1% and 5.2% with the other seeds) and the largest is 15.4%. Generation took 12–239 seconds with a median of 49 seconds, on one thread of an Intel Xeon W-2245 that ran other searches at the same time. The new designs keep every rule of the scripts and the level counts that Ngene aims at, also where `;cond` rules tie attributes together (see [SPEC.md](SPEC.md)). Six archived designs (A, B, E, I, K, M) depart from these counts themselves. For E and K, where the levels are off by one task, a search held to exactly the counts of Ngene's design gave the same picture (reductions of 9.0–11.0% and 1.4% over three seeds). The other nine archived designs meet the counts, and the median reduction for them is 5.5%.

The criterion of the six designs with a panel model (C, D, F, G, H, L) depends on simulated respondents. The table gives its mean over four samples of 8,000 respondents that the search did not use; the standard error of the change is at most 0.3 percentage points. In the default sample of version 0.3.0 (2,000 respondents) the change for L is only −0.7%: there the simulation noise is as large as the differences between good designs.

Version 0.3.0 gave lower values in 13 of the 15 cases. Its design N was 0.02% and its design L 4.4% worse than Ngene's, for two reasons that the search of version 0.4.0 removes. It spent its time on new random starts instead of developing the best ones, and it searched for panel models on the multinomial logit at the prior means, which in design L hardly follows the panel criterion. Its results for E and K were also too favourable, because the translated `;cond` rules left their level counts more room than Ngene's had.

We then repeated the comparison for the 216 other `.ngd` files in our archive, from about 20 studies. Many are successive versions of one design, and some of these files served to find errors in earlier drafts of version 0.4.0, so they are not an independent sample. The new design is better in 198 cases, whichever draws are used for the evaluation, and equal to Ngene's within 0.02% in 14. In two Bayesian designs the sign of the difference depends on the prior draws. One design is worse: its random coefficients have such wide spreads that the panel criterion does not settle even with 8,000 respondents. For one script, with a cost prior that makes nearly all choices certain, the toolbox finds no design that identifies all parameters. The median reduction is 2.4%; it is 12% for the 69 designs with a panel model and 0.8% for the others, which include all 14 ties.

Archived Ngene output sheets also permitted a direct check of the reported D-errors. Nine MNL values matched the toolbox to six decimal places on identical cards and priors. Four of these designs also had identical block assignments and a panel mixed logit output. On those four, the toolbox's panel D-errors (importance sampling, 512 draws per sequence, 2,000 respondents, seed 1) ranged from 5.71% below to 5.04% above the archived Ngene values. Plain prior sampling in MATLAB with the original scripts' small draw counts gave substantially different numbers from the native output.

With the toolbox's own conventions (constants in the criterion, a respondent answers one block), the D-errors of the panel models are, per block:

| Design | Ngene's design | Version 0.3.0 | Version 0.4.0 |
|---|---|---|---|
| C (4 blocks of 8) | 6.386 | 5.047 | 5.028 |
| H (3 blocks of 12) | 3.749 | 3.075 | 2.946 |
| D (5 blocks of 4) | 1.257 | 1.245 | 1.155 |

These designs were optimised for the weighted sum of the script's models, not for the panel model alone. Ngene's were made for the criterion of the first table, in which a respondent answers all rows, so this second table shows what the block convention is worth; it is not a comparison of the two programs.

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
| `examples/` | runnable examples |
| `tests/` | `run_tests.m` (all tests), `bench_ngene_designs.m` (compare with designs saved by Ngene), `validate_panel_se.py` (optional check of panel standard errors; needs Python) |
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
