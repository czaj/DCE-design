# Criteria for willingness to pay (C-error) and sample size (S-error)

Text for the documentation, written beside the feature (work stream `crit`).

## CHANGELOG

New:

- **C-error and S-error as criteria.** `criterion = 'c'` minimises the C-error: the sum of
  the variances of the willingness-to-pay ratios `-b / b_cost` for one replication of the
  design, by the delta method. `criterion = 's'` minimises the S-error: the number of
  replications of the design that gives every parameter of the criterion with a non-zero
  prior a t-ratio of 1.96 (the largest S-estimate). Both work with Bayesian priors (the
  median over the prior draws by default, see below), with parameters that are known or
  nuisance, with all three
  model types and with the Laplace surrogate of a panel model, and with every search method.
  Both are convex in the information matrix, so the search prunes moves with the same lower
  bound as for the D-error.
- **`wtp`** (in the specification, or in one model): the cost coefficient, and optionally
  the coefficients in the numerators and their weights. Without it the cost coefficient is
  the only linear coefficient with a cost-like name (cost, price, fee, tax, ...) and a
  negative prior. `wtp.weights = 'relative'` weights every ratio by `1 / value^2`, with its
  value at the prior means: the C-error is then the sum of the squared relative standard
  errors of the ratios and no longer depends on their units. The advice suggests it when
  the criterion is `'c'`, no weights are given and the ratios differ by more than a factor
  of 10 in absolute size.
- **Bayesian priors: the median for these two criteria.** The variance of a ratio grows as
  `1 / b_cost^4` and the sample size as `1 / b^2` near zero, so their means over a prior
  whose density is positive at zero (a normal prior) do not exist. A model whose criterion
  is `'c'` or `'s'` is therefore summarised by the median over the prior draws unless its
  `stat` says otherwise, and a note says so; an explicit `stat = 'mean'` is used, with a
  note and, when the mean rests on the largest 1% of the draws, a warning in the advice.
  For models with criterion `'d'` or `'a'` nothing changes, and the S-error and C-error that
  they report are medians over the prior draws whatever `stat` is.
- **A criterion per model** (`model.criterion`). The same model listed twice in `models`
  with two criteria gives a weighted sum of them, each scaled by its own optimum like any
  two models (`weights`, `search.evaluationReference`).
- **The S-error and the willingness to pay are always reported**, whatever the criterion of
  the search: `models(m).Serror` with `Sweakest`, and, when a cost coefficient is known,
  `models(m).Cerror` and the table `models(m).wtp` (ratio, value at the prior means,
  standard error for one replication, replications for t = 1.96 on the ratio, standard
  error with the replications of the S-error). They are in the report, in `DCE_RESULT`, in
  the exported JSON and in the workbook (columns `Serror` and `Cerror` of the sheet Models,
  new sheet WTP). `dce_check` shows the criterion and the willingness to pay that the priors
  imply. When no cost coefficient is found, or more than one, a note says so.
- **Ngene scripts** with `;eff = (mnl,s)`, `(mnl,s(2.58))`, `(mnl,wtp(name))` and
  `;wtp = name(a, b / cost)` or `name(* / cost)` are translated, also weighted sums of
  measures of one model such as `;eff = 50*(mnl,d) + (mnl,s)`. A `;wtp` that no measure
  uses is ignored as before.

Results for existing specifications and seeds do not change. Reports get new lines (S-error,
C-error, willingness to pay), results new fields, and specifications without a recognisable
cost coefficient one more note. `result.criterion` is `'d+c'` and the like when the models
have criteria of their own.

## README

Paragraph for "What the toolbox does" (after **Priors** or **Several models**):

**Criteria.** The default criterion is the D-error. `criterion = 'a'` minimises the A-error,
`'c'` the C-error and `'s'` the S-error. The C-error is the sum of the variances of the
willingness-to-pay ratios `-b / b_cost` for one replication of the design, by the delta
method from the covariance matrix of the estimates; `wtp` names the cost coefficient and,
if not all of them, the coefficients and their weights (`weights = 'relative'` when the
ratios differ in size: the sum of their squared relative standard errors). The S-error is
the number of
replications of the design that gives every parameter of the criterion with a non-zero
prior a t-ratio of 1.96, that is the largest S-estimate; multiplied by the number of blocks
it is `sampleSize.respondents`. A model can have a criterion of its own: the same model
listed twice with `criterion = 'd'` and `criterion = 'c'` and `weights` gives a design for a
weighted sum of both, each measured against its own optimum. Whatever the criterion, every
result holds the S-error and, when a cost coefficient is declared or found by its name, the
C-error and a table of the willingness to pay with its standard errors. A design for the
C-error or the S-error is less efficient for the other coefficients; the report shows the
D-error next to them, so the price is visible. On four test specifications (multinomial
logit, 24 rows) the C-error fell by 9 to 20% and the S-error by 13 to 29% when they were the
criterion, and the D-error rose by 11 to 27%. The weighted sum with the D-error kept 60 to
98% of that gain for a D-error 2 to 8% above the D-optimal design, in about twice the time.

Rows for the conventions list ("Conventions" near the end of README):

- C-error = sum over the ratios of `var(-b_k / b_cost)` for one replication of the design
  (delta method), in squared units of the cost attribute per unit of each regressor. It is
  not free of units: ratios with large values dominate the sum. With
  `wtp.weights = 'relative'` every variance is divided by the squared value of its ratio at
  the prior means, which makes it the sum of squared relative standard errors. For random
  coefficients the ratios are those of the middle of the distributions (means; the median
  of a lognormal coefficient).
- S-error = the largest S-estimate `(1.96 * se / |prior|)^2` among the parameters of the
  criterion with a non-zero prior, spreads of random coefficients included.
- With Bayesian priors the S-error and the C-error are computed for every prior draw and
  summarised by the median, as the criterion of a model (unless its `stat` is `'mean'`) and
  as the values that every other model reports. Their means do not exist for a prior whose
  density is positive at zero. Ngene reports the largest of the mean S-estimates of the
  parameters instead.

No new options. No new public functions. New internal files: `private/dd_critvec.m` (the
terms of the two criteria), `private/dd_wtp.m` (the ratios of a model),
`private/dd_costnames.m` (the words that mark a cost).

## SPEC

Rows for the table of fields (replace the row `criterion`, add `wtp`):

| Field | Required | Meaning |
|---|---|---|
| `criterion` | no | `'d'` (D-error, default), `'a'` (A-error), `'c'` (C-error: variances of the willingness to pay, needs a cost coefficient, see `wtp`) or `'s'` (S-error: sample size). A model can have its own (`model.criterion`). |
| `wtp` | no | Willingness to pay: the name of the cost coefficient (`"wtp": "b_cost"`), or a struct with `cost` (required), `parameters` (names of the coefficients in the numerators; the name of a dummy or effects coded coefficient stands for all its levels, `b_q[2]` for one) and `weights` (one number per entry of `parameters`, default 1; or `'relative'`: every ratio weighted by `1 / value^2` at the prior means, with or without `parameters`). Default numerators: every coefficient of the criterion except the cost coefficient, the constants and coefficients that also multiply the cost attribute. A model can have its own (`model.wtp`). Without `wtp` the cost coefficient is found by its name, see below. |

Section for "Models" (after "Several models"):

### Criteria: D-error, A-error, C-error (willingness to pay), S-error (sample size)

`criterion` sets what the search minimises, for all models or, as `model.criterion`, for one.

**C-error.** The k-th ratio is `WTP_k = -b_k / b_cost`. With `Omega` the covariance matrix
of the estimates for one replication of the design and `g_k` the gradient of the ratio
(`-1 / b_cost` for `b_k`, `b_k / b_cost^2` for `b_cost`), its variance is
`g_k' * Omega * g_k`, and the C-error is the sum of these variances with the weights of
`wtp`. The cost coefficient must be the linear coefficient of one attribute, outside
interactions, with a negative prior; anything else is an error (`dce:spec:wtp`).

```json
"criterion": "c",
"wtp": {"cost": "b_cost", "parameters": ["b_quality", "b_access"], "weights": [1, 2]}
```

- *Dummy and effects coding.* Every non-base level has its own ratio: the willingness to
  pay for that level instead of the base level (dummy), or relative to the mean of the
  levels (effects).
- *Interactions.* The ratio of a main effect is the willingness to pay where the
  interacting variable is zero, the ratio of an interaction coefficient the change of it.
  A coefficient that also multiplies the cost attribute (`b_pp*price*purpose`) is left out
  of the default numerators and a note says so; the cost coefficient itself must not be
  part of an interaction.
- *Random coefficients.* The ratios are those of the middle of the distributions: means,
  and for a lognormal coefficient its median `sign*exp(m)` (the derivative is then taken
  with respect to `m`, the parameter that is estimated). The spreads are estimated with
  the means and so affect the variances, but they have no ratios of their own. These are
  not moments of the distribution of the willingness to pay between respondents.
- *Known and nuisance parameters* (`exclude`, `excludeMode`). A known parameter has no
  variance. A nuisance parameter is not a numerator by default; the covariance matrix is
  that of all estimated parameters.
- *Units and `weights = 'relative'`.* The C-error is in squared units of the cost attribute
  and is not free of units: a ratio with a large value dominates the sum, and the design
  that minimises it can make the small ratios less precise (in a test with ratios of 125
  and 0.15 the standard error of the small one rose by 58%). `"weights": "relative"` is the
  recommendation when the ratios differ in size: every ratio is weighted by `1 / value^2`,
  with its value at the prior means, so that the criterion is the sum of the squared
  relative standard errors of the ratios (in the same test both improved by 8%). The
  weights are computed once from the prior means and are the same for every prior draw, so
  the criterion stays one weighted sum of variances; the numerators need non-zero priors.
  The default is unweighted. When the criterion is `'c'`, no weights are given and the
  ratios at the prior means differ by more than a factor of 10 in absolute size, the advice
  suggests `'relative'`.

**S-error.** `(1.96 * se_k / |prior_k|)^2` is the number of replications of the design
that gives parameter k a t-ratio of 1.96 (its S-estimate). The S-error is the largest of
them among the parameters of the criterion with a non-zero prior, means and spreads of
random coefficients alike (for a lognormal coefficient the parameter is the mean of the
logarithm). Multiply by the number of blocks for respondents (`sampleSize`). A model whose
criterion parameters all have zero priors cannot be optimised for it (`dce:spec:criterion`).

**Bayesian priors.** As for the D-error, the criterion is computed for every prior draw,
with the ratios and t-ratios of that draw. The variance of a ratio grows as `1 / b_cost^4`
as the cost coefficient of a draw approaches zero, and the sample size as `1 / b^2` as any
coefficient does. Nothing is truncated. For a prior whose density is positive at zero (a
normal prior always is) the means of these quantities do not exist, and in a sample of
draws they rest on the few nearest zero and differ from one set of draws to the next.
Therefore:

- A model whose criterion is `'c'` or `'s'` is summarised by the **median** over the prior
  draws when its `stat` is not given, and a note says so. (For `'d'` and `'a'` the default
  stays the mean.)
- `stat = 'mean'` given explicitly is used. A note recommends the median, and when the
  largest 1% of the draws make up more than a fifth of the mean, the advice has a warning.
- The S-error and the C-error that a model with criterion `'d'` or `'a'` reports
  (`models(m).Serror`, `Cerror`, the report, `DCE_RESULT`, the workbook) are medians over
  the prior draws whatever its `stat` is, with the values at the prior means next to them
  (`SerrorFixed`, `CerrorFixed`). `models(m).SerrorStat` and `CerrorStat` say which
  statistic a value is, and `models(m).bayes.Serror` and `bayes.Cerror` hold mean, median
  and quantiles.

In a test with a cost coefficient `N(-0.011, 0.004)` the mean C-error of one design was
2.0e10, 1.1e9 and 1.4e10 for three sets of 2048 draws and its median 14 108, 14 246 and
14 355; the design made for the mean had a median C-error 41% above that of the D-optimal
design, the design made for the median one 13% below it. (Ngene's Bayesian S-error is the
largest of the mean S-estimates of the parameters; here it is the median over the draws of
the largest S-estimate of each draw.)

**Weighted sums of criteria.** List the model twice:

```matlab
mD = model;   mD.name = 'D';
mW = model;   mW.name = 'WTP';   mW.criterion = 'c';
spec.models  = {mD, mW};
spec.weights = [1 1];
```

Each entry is scaled by the best value found for it alone
(`search.evaluationReference`), so the weights mean relative importance, as for two
different models. With `Normalize = false` the weights multiply the raw values, as in
Ngene's `;eff = 50*(mnl,d) + (mnl,s)`. The models are evaluated twice, which costs time.

**The cost coefficient without `wtp`.** Results always hold the willingness to pay when a
cost coefficient is known. Without `wtp` it is the only coefficient that is linear,
multiplies one attribute outside interactions, has a negative prior, and has a cost-like
word in its name or in the name of its attribute (cost, price, fee, tax, fare, rent, bill,
payment, toll, bid, and the Polish koszt, cena, oplata, podatek, czynsz). When there is
none or more than one, `Cerror` is empty and a note says why.

Rows for the table of results (replace the row `models(m)` by adding to it, add the rest):

| Field | Content |
|---|---|
| `criterion` | the criterion of the search: `'d'`, `'a'`, `'c'` or `'s'`; several joined by `+` (`'d+c'`) when the models have criteria of their own |
| `models(m).criterionName`, `.criterion` | the criterion of this model and its value |
| `models(m).Serror`, `.SerrorFixed`, `.SerrorStat`, `.Sweakest` | S-error over the prior draws and at the prior means, in replications of the design; the statistic over the draws (`'fixed'` without Bayesian priors; `'median'`, or the `stat` of the model where the S-error is its criterion); the parameter with the largest S-estimate at the prior means. `NaN` when no parameter of the criterion has a non-zero prior |
| `models(m).Cerror`, `.CerrorFixed`, `.CerrorStat`, `.costCoefficient` | the same for the C-error, and the cost coefficient used; `Cerror` is empty when no cost coefficient is known |
| `models(m).wtp` | table, one row per ratio, at the prior means: `Ratio`, `Parameter`, `Value`, `SE` (one replication of the design), `tRatio`, `Replications` (for a t-ratio of 1.96 on the ratio), `SEatSerror` (the standard error with the replications of the S-error at the prior means: `SE / sqrt(SerrorFixed)`), `Weight` (1, the numbers given, or `1 / Value^2` for `'relative'`) |
| `models(m).bayes.Serror`, `.bayes.Cerror` | Bayesian priors: `mean`, `median`, `q05`, `q95` over the prior draws and `topShare`, the part of the mean that the largest 1% of the draws make up |

Standard errors of the ratios fall with the square root of the number of replications:
with N replications of the design (N times the blocks in respondents) they are
`SE / sqrt(N)`.

Rows for the Ngene table ("Ngene scripts"):

| Ngene | Here |
|---|---|
| `;eff = (mnl,s)` | `criterion = 's'`. `s(2.58)` asks for another t-ratio: the design is the same and the sample sizes are those reported times `(2.58/1.96)^2`; a note says so |
| `(mnl,s)` or `(mnl,wtp(name))` with Bayesian priors and no statistic | the median over the prior draws (for `d` and `a`: the mean); the prior means with `'Emulate', true`, as in Ngene |
| `;eff = (mnl,wtp(name))` with `;wtp = name(a, b / cost)` or `name(* / cost)` | `criterion = 'c'` and `wtp` with `cost`, and `parameters` unless `*` |
| `;eff = 50*(mnl,d) + (mnl,s)` | two entries of the model (`MNL-d`, `MNL-s`) with criteria of their own; weights as for several models (equal on the scaled criteria; raw with `'Emulate', true`) |
| `;wtp` that no measure of `;eff` uses | ignored, with a note (as before) |

The Ngene manual (edition of 29 July 2025, sections 1.7 and 5.1.2) defines the S-error as
the largest S-estimate over all parameters and names the measure `wtp` "C-error regarding
willingness-to-pay", with a reference to Scarpa and Rose (2008); it gives no formula for
the C-error. The definition here is the sum of the delta-method variances of the ratios.

## AGENTS

For step 5 (what `DCE_RESULT` holds): per model also `criterion`, `Serror` and
`SerrorAtPriorMeans` (replications of the design for t = 1.96 on every coefficient;
`sampleSize.respondents` is the value at the prior means times the blocks), `weakest`, and,
when a cost coefficient is known, `Cerror`, `CerrorAtPriorMeans`, `costCoefficient` and
`wtp` (for every ratio `Value`, `SE` for one replication, `Replications` for t = 1.96 on
the ratio, `SEatSerror`). With Bayesian priors `Serror` and `Cerror` are medians over the
prior draws (`SerrorStat`, `CerrorStat` say so), unless one of them is the criterion of the
model and its `stat` was set to `'mean'`; such a mean can be astronomically large because
of a few draws near zero, and the advice then has a warning.

For step 3 (writing the specification), a new paragraph:

- **Which criterion.** Leave `criterion` at the D-error unless the request says what the
  study is for. If its purpose is the willingness to pay (a valuation study: "we need the
  WTP for ..."), declare `"wtp": {"cost": "<cost coefficient>"}` in any case, so that the
  result reports the ratios and their standard errors, and offer `criterion = 'c'`, or the
  weighted sum of `'d'` and `'c'` (the model listed twice) when the other coefficients
  matter too. If the question is the smallest sample, offer `criterion = 's'`. Say what it
  costs: report the D-error of the design next to that of the D-optimal design for the
  same specification and seed. Do not switch the criterion on your own.
- With Bayesian priors and `criterion = 'c'` or `'s'`, leave `stat` out: the median over the
  prior draws is then used (a note says so). Do not set `"stat": "mean"` for these criteria.
- For `criterion = 'c'` with ratios of different size (the reading of `dce_check` shows
  them; the advice says when they are more than a factor of 10 apart), use
  `"wtp": {"cost": "...", "weights": "relative"}` and say so.

For step 7 (report to the researcher): the willingness to pay that the priors imply
(`dce_check`, field `wtp` of every model, is the place to catch a prior in the wrong unit:
a WTP of 2000 EUR for a playground is a sign of it), the standard errors of the ratios for
the recommended number of respondents (`SE / sqrt(replications)`), and the S-error.

Mistakes that pass without an error (add):

- A cost coefficient found by its name that is not the one meant, or none found (a note
  says "no C-error and no willingness to pay are reported, because ..."). Name it in `wtp`.
- The C-error compared between designs with different ratios, weights or priors: it is in
  squared units of the cost attribute and depends on all three.

Error identifiers (add to the table):

| Identifier | Meaning | What to do |
|---|---|---|
| `dce:spec:wtp` | `wtp` names a coefficient that the model does not have; the cost coefficient is dummy or effects coded, a constant, part of an interaction, or its prior is not negative; numeric `weights` without `parameters` or of another length, or text other than `'relative'`; `'relative'` with a zero prior in a numerator; `criterion = 'c'` without a cost coefficient | the message says which; name the linear cost coefficient in `wtp.cost` and check the sign of its prior |
| `dce:spec:criterion` | `criterion` is not `'d'`, `'a'`, `'c'` or `'s'`; `'s'` for a model whose criterion parameters all have zero priors | fix the name; give priors |

## FEATURES

Row "Criterion" of the comparison with Ngene:

| **Criterion** | D, A, B, S, C (WTP), imbalance, combinations | D, A, C (WTP) or S as the objective, per model; weighted sums of criteria of one model through two entries, each on its own scale. S-error, C-error, the willingness to pay with its standard errors, utility balance and choice shares are always reported. No B-error and no imbalance term as objectives (level balance is a constraint here). |

In the list of what is not implemented, remove "C-error (WTP) and the number of respondents
(S-estimate) as objectives, and weighted sums of criteria; the WTP is reported by
`dce_simulate` only".
