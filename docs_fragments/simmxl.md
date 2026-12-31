# Work stream `simmxl`: the mixed logit estimated in `dce_simulate`

Text for the documentation files. Numbers are from the runs described in the report of this stream.

## CHANGELOG

Under "New":

- **`dce_simulate(..., 'Estimate', 'mxl')`**: the simulated surveys can be analysed with the
  mixed logit that generated the choices, cross-sectional (`rp`) or panel (`rppanel`),
  with normal, lognormal, uniform and triangular coefficients. Every replication is
  estimated by maximum simulated likelihood (analytic gradient, BFGS and Newton steps
  written in the toolbox, no Optimization Toolbox; quasi-random draws that stay fixed,
  `'Draws'`; starting values at the truth or, with `'StartValues', 'mnl'`, at the
  multinomial logit). The tables keep their columns: truth, mean estimate, bias,
  empirical standard deviation, mean standard error (inverse of the observed Hessian),
  predicted standard error (information matrix of the same model, as `dce_evaluate`
  computes it), power and coverage, now for the means and the spreads `sd(.)`. With
  `'Cost'` and a fixed cost coefficient the willingness to pay is the median (for
  normal, uniform and triangular coefficients also the mean) in the population.
  `out.estimation` says what was done: draws, starting values, why replications were
  not estimated, how often a spread came out at zero, the effective number of draws,
  and the estimates and standard errors of every replication. `'Estimate', 'auto'`
  takes the type of the model. `'Parallel'` estimates the replications on a parallel
  pool. The default stays `'mnl'`: results of existing calls do not change.
- **`dce_cli(..., 'Simulate', true, 'Estimate', 'mxl')`** passes `Estimate`, `Draws` and
  `StartValues` to the simulation; `simulation.estimated` in `DCE_RESULT` says which
  model was estimated (`"mnl"` or `"mxl"`), and `simulation.estimation` holds the draws,
  the failures and the spreads at zero.
- New internal functions `dd_mxlsetup`, `dd_mxlloglik`, `dd_mxlfit` (simulated
  log-likelihood of the cross-sectional and the panel mixed logit with its gradient,
  and the estimator).

## README

### Functions table (replaces the row of `dce_simulate`)

| `dce_simulate(result, ...)` | Simulate the survey on a design: bias, standard errors and power of every coefficient for a number of respondents, and the spread of the willingness to pay. Estimates the multinomial logit or, with `'Estimate', 'mxl'`, the mixed logit of the specification (means and spreads). |

In the row of `dce_cli`: "`'Simulate', true` adds the simulation (`'Estimate', 'mxl'` for the mixed logit itself)".

### Paragraph (after the paragraph "Simulation." in "What the toolbox does"; its last sentence, "The choices can also be drawn from a mixed logit and returned as data for estimation elsewhere; the power reported is then that of the multinomial logit.", becomes "The choices can also be drawn from a mixed logit; the power reported is then that of the multinomial logit unless the mixed logit itself is estimated (next paragraph).")

**Simulation with the mixed logit estimated.** With `'Estimate', 'mxl'` (or `'auto'`) `dce_simulate` estimates in every replication the model that generated the choices: the cross-sectional (`rp`) or the panel (`rppanel`) mixed logit with the distributions of the specification, by maximum simulated likelihood. The table then has one row for every mean and one, `sd(.)`, for every spread, with the same columns: are the means and the spreads recovered, how precise are they with this many respondents, how often is each significant, and does the standard error that the design promises (the information matrix of `dce_evaluate`, here for the respondents of the simulation) agree with the spread of the estimates. The likelihood uses quasi-random draws that are the same in every iteration and replication (`'Draws'`, by default 500 for every random coefficient and at least 1000). In a panel model the respondents of a block take turns over up to 8 sets of draws, so that the integration errors average out over respondents. The search starts at the true values, which is legitimate in a simulation and fastest; `'StartValues', 'mnl'` starts from the multinomial logit and gives the same estimates. A replication counts as estimated only when a maximum was found: a negligible Newton step with the observed Hessian, which must be positive definite; the standard errors come from its inverse. `out.estimation` reports what could not be estimated and why, in how many replications a spread came out at zero (with few respondents or weak heterogeneity the choices often show none; such replications are kept), and the effective number of draws per respondent; a note says when that is too small. With `'Cost'` the willingness to pay is minus the ratio of the median of a coefficient to the cost coefficient, which must not be random. `'Parallel'` estimates the replications on a parallel pool; the results are the same up to rounding in the last digits. One hundred replications of 300 respondents who answer 8 tasks, with two random coefficients of four or five, take under a minute on one core.

### Options of `dce_simulate` (if the README gets such a table; otherwise the help text of the function has them)

| Option | Default | Meaning |
|---|---|---|
| `Estimate` | `'mnl'` | model estimated on the simulated choices: `'mnl'`, `'mxl'` (the mixed logit of the specification, by maximum simulated likelihood) or `'auto'` (`'mxl'` for an `rp` or `rppanel` model) |
| `Draws` | 500 per random coefficient, at least 1000 | with `'mxl'`: quasi-random draws per respondent (cross-sectional model: per choice), fixed by `Seed` |
| `StartValues` | `'truth'` | with `'mxl'`: `'truth'` or `'mnl'` (multinomial logit estimates, spreads half the coefficients) |
| `Parallel` | `'auto'` | with `'mxl'`: `'auto'` uses an open parallel pool, `true` opens one, `false` never |

### How it was checked (new bullet)

- **Mixed logit in the simulation.** The simulated log-likelihood equals a direct computation respondent by respondent, and its analytic gradient the numerical derivative (relative error below 1e-7; four distributions, panel and cross-section). On simulated surveys the estimates centre on the true values, and their standard deviations match the standard errors predicted from the toolbox's information matrix. For the design of `tests/validate_panel_se.py` (five binary choices per person, one normal coefficient, 1,500 respondents) the ratios of the two over 3,000 surveys are 0.994 for the constant, 0.993 for the mean and 0.997 for the spread (the Python check, with 600 surveys, gave 1.002, 1.027 and 0.965). For a panel of 8 tasks in each of 3 blocks they are 0.94 to 1.05 with two normal coefficients of four (1,200 respondents) and 0.93 to 1.08 with four random coefficients of five, normal, uniform, triangular and lognormal (1,500 respondents); for a cross-sectional mixed logit 0.92 to 1.05 (9,000 respondents). These are 200 surveys each, so a ratio has a sampling error of 0.05; the 95% intervals cover the truth in 93% to 97% of the surveys, and the mean standard error from the observed Hessian is within 2% of the predicted one for every parameter but one, the spread of a uniform coefficient (3.9% above). With few respondents and weak heterogeneity the result says so: with spreads of 0.3 and 0.4 and 30 respondents, every replication was estimated, but the two spreads came out at zero in 18% and 34% of them (1% and 10% with 120 respondents).

## SPEC

New section after "Results" (the result of `dce_simulate` is not in SPEC.md yet):

### Result of `dce_simulate`

| Field | Content |
|---|---|
| `model`, `respondents`, `respondentsPerBlock`, `replications`, `seed` | what was simulated |
| `estimated` | `'mnl'` or `'mxl'`: the model estimated on the simulated choices |
| `converged`, `successfulFits` | share and number of replications that were estimated. For `'mxl'`: a maximum of the simulated likelihood with a negligible Newton step and a positive definite observed Hessian |
| `parameters` | table, one row per parameter: `Truth`, `MeanEstimate`, `BiasPct`, `EmpiricalSD`, `MeanSE`, `PredictedSE`, `Power`, `Coverage`. For `'mnl'` the rows are the coefficients. For `'mxl'` they are the means and then the spreads `sd(.)` in absolute value, as in `models(m).parameters` of a design; for a lognormal coefficient the mean and the spread of the underlying normal. `PredictedSE` is `models(m).se` for the respondents of the simulation (per block), at the true values |
| `wtp`, `costNotNegative` | with `Cost`: for every other attribute coefficient minus its ratio to the cost coefficient (`Truth`, `Median`, `Q05`, `Q95`, `HalfRangePct` over the replications). For `'mxl'` the ratio uses the median of the coefficient (`sign*exp(mean)` for a lognormal one), and the cost coefficient must not be random |
| `estimation` | only for `'mxl'`: `method`, `draws`, `drawSets`, `drawType`, `startValues`, `parallelWorkers`, `seconds`, `evaluations` (of the likelihood per replication), `effectiveDraws` (mean over respondents of the draws that carry the probability of their choices; below about 200 the estimates are imprecise and a note says so), `failures` (number of replications not estimated, by reason: `iterations`, `linesearch`, `hessian`, `diverged`, `start`), `spreadAtZero` (table: share of the estimated replications in which the spread is below 0.01 in units of utility at the largest level of the attribute), `predictedFrom`, `estimates` and `standardErrors` (parameters by replications, `NaN` where not estimated) |
| `notes`, `data` | what the numbers mean; with `Data` the choices of the first replication in long format |

## AGENTS

In step 6 ("Verify the design"), the item on the simulation gets one more sentence:

- If the model that will be estimated is a mixed logit (`rp` or `rppanel` in the specification), add `'Estimate', 'mxl'`: the simulation then estimates that model by maximum simulated likelihood and reports bias, standard errors, power and coverage for the means and for the spreads `sd(.)`. Read `simulation.converged` (share of replications estimated), `simulation.estimation.spreadAtZero` (a spread that comes out at zero in more than a few percent of the replications cannot be relied on with this sample) and the notes. It takes from under a minute (two random coefficients, 300 respondents, 100 replications) to ten minutes and more (four or five random coefficients with more than a thousand respondents and 200 replications). `'Cost'` then needs a fixed cost coefficient.

Error identifiers (the row of `dce:simulate:*` gets these):

| `dce:simulate:estimate`, `dce:simulate:draws`, `dce:simulate:start`, `dce:simulate:parallel` | `Estimate` is not `'mnl'`, `'mxl'` or `'auto'`, or `'mxl'` was asked for a multinomial logit, or `Draws` or `StartValues` were given without `'Estimate', 'mxl'`; `Draws` is not a whole number of at least 16; `StartValues` is not `'truth'` or `'mnl'`; `Parallel` is not `'auto'`, `true` or `false` | use `'auto'` to estimate whatever the model is; see the help of `dce_simulate` |

`dce:simulate:cost` now also means: with `'Estimate', 'mxl'` the cost coefficient is random (the ratio of two random coefficients is not a willingness to pay). Leave `Cost` out or keep the cost coefficient fixed.

## FEATURES

Row "Simulation": add "also with the mixed logit itself estimated by maximum simulated likelihood (means and spreads, cross-sectional and panel)".
