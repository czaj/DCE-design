# Changelog

## 0.6.0 (not released; branch next, 2026-12-31)

Results that change for the same specification and seed: **no design, no D-error and no
A-error**. A specification that uses none of the new fields gives the designs and the
values of 0.5.0; each feature below was compared with the code before it, bit for bit
(eleven searches for the criteria, eleven results for the noise figure, seven result sets
for the correlated priors, nine calls of `dce_simulate`). What does change for an existing
specification:

- **`models(m).panelIntegration.se`, and `simulationSE` in `DCE_RESULT`,** hold another
  figure: the noise of the reported panel criterion, measured by repeating the evaluation
  (see below), in place of the delta-method diagnostic of 0.5.0.
- **Runs with a panel mixed logit take longer**, by two repetitions of the final
  evaluation: default design runs of the panel test specifications took 4 to 19% longer
  where the choice sequences are listed, 29 to 53% longer for a small design with 8000
  simulated respondents and 18 to 24% longer with Bayesian priors (on one or two threads).
  `dce_evaluate` of a panel model takes about three times as long (one evaluation and two
  repetitions). `EvalNoiseReps = 0` switches the repetitions off.
- **Reports, workbooks and `DCE_RESULT` have more lines and fields** (S-error, C-error,
  willingness to pay, simulation noise), and the result of a specification without a
  recognisable cost coefficient has one more note.

New:

- **C-error and S-error as criteria.** `criterion = 'c'` minimises the C-error: the sum of
  the variances of the willingness-to-pay ratios `-b / b_cost` for one replication of the
  design, by the delta method. `criterion = 's'` minimises the S-error: the number of
  replications of the design that gives every parameter of the criterion with a non-zero
  prior a t-ratio of 1.96 (the largest S-estimate). Both work with Bayesian priors, with
  parameters that are known or nuisance, with all three model types and the surrogates of
  a panel model, and with every search method. Both are convex in the information matrix,
  so the search prunes moves with the same lower bound as for the D-error.
  What they cost: on four test specifications (multinomial logit, 24 rows, seed 1) the
  C-error fell by 8.5 to 19.9% and the S-error by 13.3 to 28.8% when they were the
  criterion, and the D-error rose by 10.5 to 26.6%. Each also pays for the other: the
  design for the C-error had an S-error 18% and 34% above that of the design for the
  D-error in two of the four specifications (8.6% and 4.8% below it in the other two), and
  the design for the S-error a C-error 5 to 16% above it. The search on the C-error
  evaluates two to four times as many moves as the search on the D-error, because the
  bound prunes fewer, and took 10 to 35% longer; the search on the S-error took up to 50%
  longer. The S-error is a maximum, so several designs share nearly the same S-error with
  different D-errors. For a panel model both are searched on the Laplace approximation and
  reported from the simulated panel information; one panel specification was tried.
- **`wtp`** (in the specification, or in one model): the cost coefficient, and optionally
  the coefficients in the numerators and their weights. Without it the cost coefficient is
  the only linear coefficient with a cost-like name (cost, price, fee, tax, ...) and a
  negative prior. The unweighted C-error is in squared units of the cost attribute and is
  not free of units: a ratio with a large value dominates the sum. In a test with ratios
  of 125 and 0.15 the design for it raised the relative standard error of the small ratio
  by 58%. `wtp.weights = 'relative'` weights every ratio by `1 / value^2`, with its value
  at the prior means: the C-error is then the sum of the squared relative standard errors
  of the ratios. In the same test both ratios improved by 8%, for a D-error 13.1% above
  that of the design for the D-error (26.6% unweighted) and an S-error of 117 against 52.
  The advice suggests `'relative'` when the criterion is `'c'`, no weights are given and
  the ratios differ by more than a factor of 10 in absolute size.
- **Bayesian priors: the median for these two criteria.** The variance of a ratio grows as
  `1 / b_cost^4` and the sample size as `1 / b^2` near zero, so their means over a prior
  whose density is positive at zero (a normal prior) do not exist. A model whose criterion
  is `'c'` or `'s'` is therefore summarised by the median over the prior draws unless its
  `stat` says otherwise, and a note says so; an explicit `stat = 'mean'` is used, with a
  note and, when the mean rests on the largest 1% of the draws, a warning in the advice.
  For models with criterion `'d'` or `'a'` nothing changes, and the S-error and C-error
  that they report are medians over the prior draws whatever `stat` is. In a test with a
  cost coefficient `N(-0.011, 0.004)` the mean C-error of one design was 2.0e10, 1.1e9 and
  1.4e10 for three sets of 2048 draws (medians 14,108, 14,246 and 14,355) and its mean
  S-error 34,841, 2,186,000 and 108,870 (medians 54.0, 54.5 and 54.8). The design made for
  the mean C-error had a median C-error 41% above that of the design for the D-error, and
  the design made for the mean S-error a D-error 28% above it; the designs made for the
  medians had a median C-error 13% and a median S-error 11% below it, for D-errors 8.6%
  and 10.2% above.
- **A criterion per model** (`model.criterion`). The same model listed twice in `models`
  with two criteria gives a weighted sum of them, each scaled by its own optimum like any
  two models (`weights`, `search.evaluationReference`). In the four test specifications
  the sum of the D-error and the C-error or S-error with equal weights kept 60 to 98% of
  the gain in that criterion for a D-error 1.7 to 7.8% above that of the design for the
  D-error alone. It takes about twice as long (two reference searches, two evaluations of
  the model for every move), and the report and the workbook show the model twice.
- **The S-error and the willingness to pay are always reported**, whatever the criterion
  of the search: `models(m).Serror` with `Sweakest`, and, when a cost coefficient is
  known, `models(m).Cerror` and the table `models(m).wtp` (ratio, value at the prior
  means, standard error for one replication, replications for t = 1.96 on the ratio,
  standard error with the replications of the S-error). With Bayesian priors `SerrorFixed`
  and `CerrorFixed` hold the values at the prior means, `SerrorStat` and `CerrorStat` the
  statistic over the draws. They are in the report, in `DCE_RESULT`, in the exported JSON
  and in the workbook (columns `Serror`, `Cerror`, `SerrorAtPriorMeans` and
  `CerrorAtPriorMeans` of the sheet Models, new sheet WTP). `dce_check` shows the
  criterion and the willingness to pay that the priors imply. When no cost coefficient is
  found, or more than one, a note says so. `result.criterion` is `'d+c'` and the like when
  the models have criteria of their own.
- **Ngene scripts** with `;eff = (mnl,s)`, `(mnl,s(2.58))`, `(mnl,wtp(name))` and `;wtp =
  name(a, b / cost)` or `name(* / cost)` are translated, also weighted sums of measures of
  one model such as `;eff = 50*(mnl,d) + (mnl,s)` (mixing measures in one `;eff` was an
  error). A `;wtp` that no measure uses is ignored as before. Nothing was compared with
  values from Ngene: its manual gives no formula for the C-error, and its Bayesian S-error
  is the largest of the mean S-estimates, not the median used here.
- **Noise of a simulated panel criterion, measured by repeating the evaluation.** The
  criterion of a panel mixed logit is simulated, so it moves with the seed. After the
  final evaluation `dce_design` and `dce_evaluate` (also `dce_full` and `dce_orthogonal`)
  repeat the evaluation of the finished design `EvalNoiseReps` times (default 2) with
  independent draws: the same computation and numbers of draws with the seeds `Seed + k *
  1000003`, so that a repetition is exactly what `dce_evaluate` returns for that seed.
  `models(m).panelIntegration.se` is the standard deviation of these evaluations (the
  reported one included) relative to their mean: the noise of one evaluation of the
  criterion of the model as it is reported, also when the priors are Bayesian. `seFixed`
  is the same at the prior means, `seInterval` and `seFixedInterval` are the 95% intervals
  that the number of evaluations allows (0.52 to 6.3 times the figure with the default,
  0.60 to 2.9 with 4 repetitions, 0.69 to 1.8 with 9), `repetitions` holds the values. The
  report has a line "Simulation noise", `DCE_RESULT` has `simulationSE`,
  `simulationSEInterval`, `simulationSEAtPriorMeans` and `simulationSEEvaluations`, and
  above 1% the advice warns and says what to do. The reported values stay those of `Seed`.
  What it is worth: with the default of two repetitions the figure is rough (it is below
  half the true value in about one run of five). Checked against the standard deviation of
  `dce_evaluate` over 60 seeds in ten cases, the interval contained it in 95% of 200
  groups of three evaluations (92% of 120 groups of five, 95% of 60 groups of ten). The
  interval assumes roughly normal evaluations: in the case with 8000 simulated
  respondents, whose evaluations have heavier tails, it covered in 84% of 76 groups, so it
  is too narrow there.
- **Comparing panel designs on the same seed.** Two designs evaluated with the same seed
  share this noise only if they are close: for designs that differ in one exchange of two
  levels, 4 to 14% of the noise of a comparison on independent seeds remained; for
  unrelated designs 46 to 87%. Rank unrelated designs with more draws or on the mean over
  several seeds.
- **`dce_simulate(..., 'Estimate', 'mxl')`**: the simulated surveys can be analysed with
  the mixed logit that generated the choices, cross-sectional (`rp`) or panel (`rppanel`),
  with normal, lognormal, uniform and triangular coefficients. Every replication is
  estimated by maximum simulated likelihood (analytic gradient, BFGS and Newton steps
  written in the toolbox, no Optimization Toolbox; quasi-random draws that stay fixed,
  `'Draws'`; starting values at the truth or, with `'StartValues', 'mnl'`, at the
  multinomial logit). The tables keep their columns: truth, mean estimate, bias, empirical
  standard deviation, mean standard error (inverse of the observed Hessian), predicted
  standard error (information matrix of the same model, as `dce_evaluate` computes it),
  power and coverage, now for the means and the spreads `sd(.)`. With `'Cost'` and a fixed
  cost coefficient the willingness to pay is the median (for normal, uniform and
  triangular coefficients also the mean) in the population; a random cost coefficient is
  an error. `out.estimation` says what was done: draws, starting values, why replications
  were not estimated, how often a spread came out at zero, the effective number of draws,
  and the estimates and standard errors of every replication. `'Estimate', 'auto'` takes
  the type of the model. `'Parallel'` estimates the replications on a parallel pool. The
  default stays `'mnl'`: results of existing calls do not change.
  What to expect: one hundred replications of 300 respondents who answer 8 tasks, with two
  random coefficients, took 46 seconds on one core (the multinomial logit on the same
  choices 0.4 seconds); 200 replications of 1200 respondents 235 seconds, and of 1500
  respondents with four random coefficients and 2000 draws 701 seconds. In small samples
  spreads come out at zero: with spreads of 0.3 and 0.4 and 30 respondents in 18% and 34%
  of the replications (1% and 10% with 120 respondents). Weakly identified models lose
  replications: a cross-sectional mixed logit with four random coefficients and 400
  respondents lost 3 of 40, and three of its spreads were at zero in 11% to 32%.
- **`dce_cli(..., 'Simulate', true, 'Estimate', 'mxl')`** passes `Estimate`, `Draws` and
  `StartValues` to the simulation; `simulation.estimated` in `DCE_RESULT` says which model
  was estimated (`"mnl"` or `"mxl"`), and `simulation.estimation` holds the draws, the
  failures and the spreads at zero.
- **Correlated Bayesian priors: `model.priorCovariance`.** A model may hold the covariance
  matrix of some of its parameters, `"priorCovariance": {"names": ["b_q[1]", "b_q[2]",
  "b_cost"], "matrix": [[...], ...]}`. These parameters then have a multivariate normal
  prior around their entries in `priors` (a spread `sd(name)` around its entry in
  `random`). The draws are the quasi-random normal points that independent priors use,
  multiplied by the Cholesky factor of the matrix, so a diagonal matrix gives the draws
  and the D-error of independent `N(mean, sd)` priors bit for bit. The matrix must be
  symmetric and positive semidefinite; one that is indefinite by a rounding error
  (smallest eigenvalue of its correlation matrix between -1e-6 and 0) is replaced by the
  nearest valid one with the same variances, and a note says so. `dce_check` shows the
  standard deviations in the table of coefficients and returns the correlations in
  `models{m}.priorCorrelation`.
- **`dce_update(spec, estimates, oldDesign)`: update of a design after a pilot.** The
  estimates of the pilot (a struct, a `.json`, `.csv` or `.xlsx` file, a table, or a
  result of the estimation package DCE) become the priors of the specification: by default
  a Bayesian prior with the sampling distribution of the estimates (with their covariance
  matrix a correlated prior, with standard errors independent normals; `'SEMultiplier'`
  widens them, `'Priors', 'fixed'` uses the estimates alone). The old design is evaluated
  under the new priors, a new design is searched with the old cards as one of the starts,
  and the old cards are kept when the search finds nothing better. The comparison gives
  D-error, standard errors and respondents needed for both designs, at the estimates and
  over the prior draws, with the share of draws in which the new design has the lower
  D-error. Estimates are matched to the coefficients by name (`'Map'` for other names and
  for other units); a name that fits nothing, a coefficient without an estimate and an
  estimate that moves utility by more than 20 over the range of its attribute are errors
  (`dce:update:*`).
  What an update was worth in the worked example (`examples/pilot.json`: 12 cards, four
  coefficients, exact level balance): little. A design made for the true coefficients has
  a D-error 1.7% below that of a pilot design made from one start with rough priors (0.5%
  below one made by the default search). Over twenty simulated pilots the updated design
  gained, at the true coefficients, 1.0 to 1.2% (median) after a pilot of 30 respondents
  and 1.5% after one of 90; after the small pilot it was worse than the pilot design in
  three to five of the twenty cases, by at most 1.5%. Correlated, independent and fixed
  priors gave the same result within this noise, the gain that `dce_update` predicted for
  one pilot was not correlated with the gain at the true coefficients (correlations
  between -0.58 and 0.20 over the pilots), and from a pilot design made with zero priors
  the updated designs needed 3 to 11% more respondents for the weakest coefficient
  although their D-error was lower. After a zero-prior pilot an update can be worse
  because of the dominance rule: such a design had no dominance check, so under the new
  priors it holds dominated alternatives, is not used as a start, and can have a lower
  D-error than any design that keeps the rule. With true coefficients 2.5 times as large
  the updated design was worse than the zero-prior pilot design in 15 of 15 simulated
  pilots (median 1.2 to 1.8%, at most 4.6%); with `dominance = false` it was better in 7
  of the 8 that were run again. `dce_update` says when the old cards break the rules.
  Where level frequencies are free and preferences strong, a design made for the true
  coefficients is worth more: in variants of the example without level balance and
  dominance check, a design made with zero or rough priors had a D-error 29% to 123% above
  that of a design made for the true coefficients (no pilots were simulated there).
- **`dce_cli(spec, folder, 'Update', estimatesFile, 'Start', oldDesignFile)`** does the
  same from the command line. It writes the files of the design to field (the new one, or
  the old cards when they were kept), `<name>_spec.json` (the updated specification) and
  `<name>_update.txt` (the summary), and `DCE_RESULT` has the field `update` with the
  priors before and after and the comparison.
- New example `examples/example_6_update_after_pilot.m` with
  `examples/pilot_estimates.json`. New internal functions: `dd_critvec`, `dd_wtp`,
  `dd_costnames` (criteria), `dd_evalnoise` (noise), `dd_mxlsetup`, `dd_mxlloglik`,
  `dd_mxlfit` (simulated log-likelihood of the mixed logit with its gradient, and the
  estimator). Self-test sections 8 to 11.
- Documentation: `README.md` lists the options of `dce_simulate`, `dce_update` and
  `dce_cli`; `SPEC.md` has the criteria, correlated priors, the file with the estimates of
  a pilot and the results of `dce_simulate` and `dce_update`; `AGENTS.md` has the choice
  of the criterion, the willingness to pay, the noise figure, the simulation with the
  mixed logit, the update after a pilot as step 9 and the new error identifiers.

Removed:

- The delta-method figure that 0.5.0 put into `panelIntegration.se`. Against the spread
  over 60 seeds it was 0.4 to 1.2 times the true figure where the choice sequences are
  listed (it left out the noise of the sequence weights, and it halved when one block was
  listed four times, although the relative noise is then the same), 1.1 to 1.4 times where
  respondents are simulated, and for a Bayesian value it described the wrong quantity
  (0.15 and 0.74 times its noise in two cases).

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
