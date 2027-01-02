# Design specification

A specification is a MATLAB struct (in Python a dict) or a JSON file with the same fields. `dce_check(spec)` validates it and prints how it is read (`dce_cli(file, '', 'Check', true)` gives the same as JSON); `dce_design(spec)` searches for the design; `dce_evaluate(spec, design)` evaluates an existing one; `dce_update(spec, estimates, design)` writes the estimates of a pilot into it as priors and updates the design (see [Update after a pilot](#update-after-a-pilot)). An Ngene script can be used instead (see [Ngene scripts](#ngene-scripts)).

This reference holds for MATLAB and for the Python package. It uses the names of the MATLAB functions; the Python functions have the same names without `dce_` and take the options as keyword arguments (`dcedesign.design(spec, Seed=3)`), see the [README](README.md#without-matlab-the-python-package). Where Python differs, the text says so.

Unknown fields are errors, so a typo cannot be ignored silently. The checker also validates field types. Use JSON numbers for numeric levels and booleans for flags. Inspect the decoded specification before searching.

## Minimal example

```matlab
spec.name         = 'water_main';
spec.alternatives = {'sq', 'a', 'b'};
spec.rows         = 24;
spec.blocks       = 3;

spec.attributes.quality = [0 1 2];           % level values, in any order
spec.attributes.access  = [0 1];
spec.attributes.cost    = [0 20 40 80 120];

spec.altLevels.a.cost = [20 40 80 120];      % the programmes never cost 0
spec.altLevels.b.cost = [20 40 80 120];
spec.fixed.sq = struct('quality', 0, 'access', 0, 'cost', 0);   % status quo

u = 'b_q.dummy*quality + b_acc*access + b_cost*cost';
spec.model.type       = 'mnl';
spec.model.utility.sq = ['asc_sq + ' u];
spec.model.utility.a  = u;
spec.model.utility.b  = u;
spec.model.priors.asc_sq = 'N(0.2, 0.25)';
spec.model.priors.b_q    = {'N(0.35, 0.15)', 'N(0.60, 0.15)'};   % levels 1 and 2; base 0
spec.model.priors.b_acc  = 0.3;
spec.model.priors.b_cost = 'N(-0.012, 0.004)';

spec.reject = {'a.quality == 0 & a.access == 0', 'b.quality == 0 & b.access == 0'};
```

The same as JSON:

```json
{
  "name": "water_main",
  "alternatives": ["sq", "a", "b"],
  "rows": 24,
  "blocks": 3,
  "attributes": {"quality": [0, 1, 2], "access": [0, 1], "cost": [0, 20, 40, 80, 120]},
  "altLevels": {"a": {"cost": [20, 40, 80, 120]}, "b": {"cost": [20, 40, 80, 120]}},
  "fixed": {"sq": {"quality": 0, "access": 0, "cost": 0}},
  "model": {
    "type": "mnl",
    "utility": {
      "sq": "asc_sq + b_q.dummy*quality + b_acc*access + b_cost*cost",
      "a": "b_q.dummy*quality + b_acc*access + b_cost*cost",
      "b": "b_q.dummy*quality + b_acc*access + b_cost*cost"
    },
    "priors": {"asc_sq": "N(0.2, 0.25)", "b_q": ["N(0.35, 0.15)", "N(0.60, 0.15)"], "b_acc": 0.3, "b_cost": "N(-0.012, 0.004)"}
  },
  "reject": ["a.quality == 0 & a.access == 0", "b.quality == 0 & b.access == 0"]
}
```

## Fields

| Field | Required | Meaning |
|---|---|---|
| `name` | no | Used in reports and file names. |
| `type` | no | `'efficient'` (default), `'full'` (all feasible choice tasks; with `rows`, a random fraction of that size), `'orthogonal'` or `'orthogonal-sequential'`. See [Other design types](#other-design-types). |
| `alternatives` | yes | Names of the alternatives (valid identifiers). |
| `rows` | yes | Number of choice tasks in the design. Not needed for `type = 'full'`; a lower bound for orthogonal designs. |
| `blocks` | no | Number of blocks; each respondent answers one. Default 1. |
| `attributes` | yes | `name -> vector of levels` (numbers). An attribute with one level is a constant. A level of a range such as `0.1:0.1:0.5` is read as the decimal it stands for (0.3, not 0.30000000000000004), so that constraints on it hold. |
| `altLevels` | no | `alternative -> attribute -> levels`, when an alternative uses other levels than `attributes`. For a dummy or effects coded attribute they must be among the levels in `attributes` (the coefficients belong to those). An attribute with one level in `attributes` varies in the alternatives that `altLevels` gives levels of their own. |
| `fixed` | no | `alternative -> attribute -> value`: the attribute is constant in that alternative (status quo, opt-out). |
| `scenario` | no | Attributes that describe the choice context: one design column shared by all alternatives. |
| `base` | no | `attribute -> level`: base level for dummy and effects coding. Default: the **first** level listed. |
| `labels` | no | `attribute -> list of labels`, one per level; used in the exported labelled sheet. |
| `model` / `models` | yes | One model, or a list of models to average over (see below). |
| `weights` | no | One weight per model. Default 1 each. |
| `criterion` | no | `'d'` (D-error, default), `'a'` (A-error), `'c'` (C-error: variances of the willingness to pay, needs a cost coefficient, see `wtp`) or `'s'` (S-error: sample size). A model can have its own (`model.criterion`). See [Criteria](#criteria). |
| `wtp` | no | Willingness to pay: the name of the cost coefficient (`"wtp": "b_cost"`), or a struct with `cost` (required), `parameters` (names of the coefficients in the numerators; the name of a dummy or effects coded coefficient stands for all its levels, `b_q[2]` for one) and `weights` (one number per entry of `parameters`, default 1; or `'relative'`: every ratio weighted by `1 / value^2` at the prior means, with or without `parameters`). Default numerators: every coefficient of the criterion except the cost coefficient, the constants and coefficients that also multiply the cost attribute. A model can have its own (`model.wtp`). Without `wtp` the cost coefficient is found by its name. See [Criteria](#criteria). |
| `constants` | no | `true` (default): constants (parameters that multiply no attribute, such as a status-quo constant) are part of the criterion. `false`: they stay in the model but are left out of the criterion. With several models this is decided model by model: a name that is a constant in one model and the coefficient of an attribute in another is left out of the first only (`exclude` names parameters in every model). |
| `exclude` | no | Other parameters left out of the criterion (they are still in the model). |
| `excludeMode` | no | `'nuisance'` (default): excluded parameters are estimated, the criterion uses the covariance block of the others. `'known'`: they are treated as known, so they have no standard error, and the standard errors and sample sizes of the others are smaller than when they are estimated. |
| `reject` | no | Expressions; a task is infeasible if any is true. |
| `require` | no | Expressions; a task is infeasible unless all are true. |
| `dominance` | no | `'auto'` (default), `true`, `false`, or a list of alternatives, which may include a status quo. See [Dominance](#dominance-identical-alternatives-repeated-tasks). |
| `maxProb` | no | Reject tasks in which one alternative's choice probability exceeds this. The probability is that of the first model, computed as a multinomial logit at the prior means of its coefficients. For a mixed logit this is as a rule more extreme than the reported `maxProbability`, which averages over the random coefficients; the wider the spreads, the larger the difference. |
| `balance` | no | `'strict'` (default): every level of a column appears equally often (as equally as the number of rows allows). `'none'`: no restriction. |
| `frequency` | no | `attribute -> struct` with `exact`, or `min` and/or `max` (one number, or one per level): overrides `balance` for that attribute. A struct under the name of an alternative, `"price": {"altB": {"exact": [4, 6, 8]}}`, holds for that alternative only. |
| `unique` | no | `true` (default): no choice task may be repeated. Tasks are compared exactly. |
| `mirror` | no | `true` (default): a task that equals another after exchanging two interchangeable alternatives counts as a repeat. The interchangeable pairs are those that the dominance check compares and that have the same levels, designed and fixed, so with `dominance = false` no mirror images are detected; with three or more such alternatives only exchanges of two of them are detected, not rotations. |
| `panelUnit` | no | `'block'` (default): in panel models a respondent answers one block. `'design'`: every row (Ngene's convention). |
| `start` | no | Starting design: a table, a matrix of level values, a result struct, or a `.csv` / `.xlsx` / `.ngd` file. |
| `search` | no | Options of `dce_design` (see README), e.g. `{"Seed": 3, "Restarts": 8}`. |
| `notes` | no | Free text carried into the result. |
| `source` | no | The file a specification was read from. The toolbox sets it; leave it out. Like `search` and `notes` it is not part of `specHash`. |

## Models

```matlab
spec.model.name    = 'MNL';          % optional
spec.model.type    = 'mnl';          % 'mnl', 'rp' (cross-sectional mixed logit), 'rppanel' (panel mixed logit)
spec.model.utility = struct(...);    % alternative -> utility string
spec.model.priors  = struct(...);    % parameter -> prior
spec.model.random  = struct(...);    % parameter -> distribution (rp, rppanel)
spec.model.stat    = 'mean';         % how Bayesian prior draws are summarised: 'mean', 'median', 'fixed'
                                     % (default 'mean'; 'median' for a model with criterion 'c' or 's')
spec.model.priorCovariance = struct('names', {{...}}, 'matrix', V);   % optional: correlated normal prior
spec.model.criterion = 'c';          % optional: a criterion of its own (default: spec.criterion)
spec.model.wtp     = 'b_cost';       % optional: willingness to pay of this model (default: spec.wtp)
```

### Utility strings

A utility is a sum of terms `parameter[.coding] * attribute * attribute ...`.

- A parameter with no attribute is a constant: `asc_sq`.
- The same parameter name in several alternatives makes it generic; different names make it alternative-specific.
- `.dummy` or `.effects` after the parameter codes the **first** attribute of the term: one coefficient per non-base level, named `par[level]`. Write the suffix wherever the parameter appears.
- More than one attribute is an interaction: `b_x*price*purpose`. With `.dummy`, the first attribute is coded and the others multiply it.
- A quadratic term is `b_q2*price*price`.
- Negative effects are written as negative priors; there is no minus sign in a utility string.
- An alternative with no utility (omitted or `''`) has utility zero.
- A prior may be written inline, `b_cost[-0.02]*cost` or `b_q.dummy[0.3|0.6]*quality`, instead of in `priors`.

### Priors

| Form | Meaning |
|---|---|
| `0.3` | fixed prior |
| `'N(0.3, 0.1)'` or `'normal(0.3, 0.1)'` | Bayesian prior, normal with mean 0.3 and standard deviation 0.1 |
| `'U(0.1, 0.5)'` or `'uniform(0.1, 0.5)'` | Bayesian prior, uniform |
| `[0.3 0.6]`, `{'N(0.3,0.1)', 0.6}`, `'0.3|0.6'` | one entry per non-base level of a dummy or effects coded attribute, **in the order of the levels as listed** |

A parameter without a prior gets 0, and the result says so. A design optimised with zero priors treats the attribute as irrelevant to choice; a dominance check cannot rank its levels. (Not so for a lognormal random coefficient: its prior is the mean of the underlying normal, and 0 stands for a coefficient of ± 1.)

`dce_check` prints the table coefficient / level / base / prior and, below it, one sentence per coefficient (the field `reading` of its output): what the coefficient multiplies, against which base level, its prior and by how much the prior moves utility between the lowest and the highest value of the attribute. Read it once for every new specification: a prior attached to the wrong level or given in the wrong unit is the most common error in design work. A prior that moves utility by more than 6 over the range of its attribute and a positive prior of a coefficient with a cost-like name (cost, price, fee, tax, ...) are warnings. A prior is per unit of the attribute as its levels are written in the specification. When a cost coefficient is known (see [Criteria](#criteria)), `dce_check` also shows the willingness to pay that the priors imply, the field `wtp` of every model: a ratio that cannot be right is a sign of a prior in the wrong unit.

### Correlated priors (`priorCovariance`)

Estimates of a pilot are correlated: the coefficients of two levels of one attribute share the base level, a constant moves with the cost coefficient. `priorCovariance` gives the model a multivariate normal prior with these correlations. `dce_update` writes this field from the covariance matrix of the estimates of a pilot (see [Update after a pilot](#update-after-a-pilot)).

```json
"priors": {"b_q": [0.41, 0.72], "b_acc": 0.22, "b_cost": -0.036, "asc_sq": 0.31},
"priorCovariance": {
  "names":  ["b_q[1]", "b_q[2]", "b_cost"],
  "matrix": [[0.0121, 0.0090, -0.00014],
             [0.0090, 0.0188, -0.00011],
             [-0.00014, -0.00011, 0.000017]]
}
```

- `names` lists parameters of the model as `dce_check` names them: `par` for a linear coefficient or a constant, `par[level]` for a level of a dummy or effects coded attribute, `sd(par)` for the spread of a random coefficient. `matrix` is their covariance matrix, rows and columns in the order of `names`.
- The means of the prior are the entries of `priors` (for a spread, of `random`), which must be plain numbers for the parameters named: a parameter has one prior distribution, and `N(...)` or `U(...)` next to an entry of the matrix is an error. Parameters that are not named keep their own priors, fixed or Bayesian, and are independent of the rest.
- The matrix must be symmetric and positive semidefinite (`dce:spec:priorCovariance` otherwise; the test is made on the correlations, so the units of the attributes do not matter). The test is made on the whole matrix as it was given: a parameter with variance zero must have a row and a column of zeros, and a covariance there that is not zero is an error. A matrix that is indefinite only by rounding, for instance one copied with few digits (smallest eigenvalue of the correlation matrix between -1e-6 and -1e-12), is replaced by a valid matrix next to it: the negative eigenvalues of the correlation matrix are set to zero and the diagonal is scaled back, so the variances stay (this is not the nearest such matrix in a strict sense; at this size of the defect the difference does not matter). A note in the result says so. A parameter with variance zero stays fixed.
- The draws are the quasi-random standard normal points that independent normal priors use, multiplied by the Cholesky factor of the matrix (parameters in the order of the model). A diagonal matrix therefore gives exactly the draws, and the D-error, of independent priors `N(mean, sd)`. Everything else is as for other Bayesian priors: `stat`, the numbers of draws, `models(m).bayes`.
- The prior of a lognormal coefficient is that of the mean of its logarithm, as in `priors`. The draw of a spread is kept above zero, as for an independent prior on a spread; a matrix that puts a spread within two standard deviations of zero describes a model that is barely identified there.
- `dce_check` prints the standard deviations as `N(mean, sd)` in the column `Prior`, says in the reading of each coefficient that its prior is correlated, and returns the correlation matrix in `models{m}.priorCorrelation` (`names`, `matrix`).

In the one example where it was measured (the update after a pilot, 12 cards with exact level balance), a correlated prior gave the same design quality as independent priors with the same standard deviations; where the correlations change a design was not looked for.

### Random coefficients (`rp`, `rppanel`)

`random` lists the random coefficients; the others stay fixed.

| Form | Coefficient |
|---|---|
| `'normal(0.4)'` | mean (from `priors`) + 0.4 × standard normal |
| `'lognormal(0.5)'`, `'-lognormal(0.5)'` | ± exp(m + 0.5 × standard normal), where the prior m is the mean of the underlying normal |
| `'uniform(0.3)'` | mean ± 0.3, uniform |
| `'triangular(0.3)'` | mean ± 0.3, symmetric triangular |
| `'normal(U(0.2, 0.6))'` | Bayesian prior on the spread. Keep it above zero: a draw at or below zero is a model without heterogeneity, in which the spread is not identified, and one such draw makes the mean D-error infinite. `N(0.5, 0.25)` puts 2% there; `U(0, 1)` is fine |
| `'fixed'` | not random (useful for single levels of a coded attribute) |

The model's parameters are the means and the spreads; the D-error covers both. Where one value of a coefficient is needed (the ranking of levels in the dominance check, `maxProb`, the search for a panel model with `PanelSurrogate = 'mnl'`, the information used in blocking), a lognormal coefficient enters with its value at the prior mean m, ± exp(m), which is its median. (Its mean, ± exp(m + s²/2), is not used: with a wide spread it lies far in the tail.)

**Panel mixed logit and blocks.** In an `rppanel` model the choices of one respondent share that respondent's coefficients, so the information depends on which tasks one person answers. With `blocks > 1` a respondent answers one block, and the information of the design is the sum over blocks of the information of one respondent per block (`panelUnit = 'block'`, the default). The information of a block is a sum over all possible choice sequences when their number is at most `PanelExactMax`, otherwise an average over simulated respondents (`PanelRespondents` in the search, `EvalPanelRespondents` for the reported values). The integral over the random coefficients is computed for each sequence by importance sampling around the mode of that sequence (`PanelDraws`, `EvalPanelDraws` draws per sequence). `PanelIntegration = 'prior'` uses the same `EvalRandomDraws` draws for all sequences instead; the documented long-panel test cases gave lower D-errors with small samples of shared draws. `dce_design` searches on a Laplace approximation of this information (`PanelSurrogate = 'laplace'`), which can be updated task by task and has no simulation noise. In stage 1 every block is approximated by the average block. The best designs (`Candidates`) are then blocked, improved by exchanges within blocks, every block with its own tasks, and compared on the approximation with eight times as many coefficient draws. The reported values come from the panel model itself, on simulated respondents that played no part in the search. With `PanelSurrogate = 'mnl'` (multinomial logit at the prior means) or `'rp'`, and whenever `PanelPolish` is above 0, a further stage uses the simulated panel criterion at the prior means: an exchange found on `PanelRespondents` respondents is confirmed on up to four times as many others before it is applied, and the stage's design is kept only if it is also better on a validation sample. The reported value is one evaluation with the draws of `Seed`. How much one evaluation moves with the seed is estimated by repeating it (`EvalNoiseReps`, default 2) and reported as `models(m).panelIntegration.se` (see [Results](#results)). Compare two designs with the same seed and the same numbers of draws.

### Several models

```matlab
m1 = struct('name', 'MNL', 'type', 'mnl',     'utility', U, 'priors', P1);
m2 = struct('name', 'MXL', 'type', 'rppanel', 'utility', U, 'priors', P2, 'random', R2);
spec.models  = {m1, m2};
spec.weights = [1 1];
```

For multiple active models, the default search divides each criterion by the corresponding single-model reference. Stage 1 uses surrogate references. Candidate selection, the panel stages and validation use the same per-model scales stored in `search.evaluationReference`. To compare an existing design, apply those same scales to its evaluated model criteria: `sum(w(active).*criterion(active)./scale(active))`. With `Normalize=false`, each scale is one.

### Criteria

`criterion` sets what the search minimises, for all models or, as `model.criterion`, for one: the D-error (`'d'`, default), the A-error (`'a'`), the C-error of the willingness to pay (`'c'`) or the S-error of the sample size (`'s'`). Whatever it is, every result holds the D-error, the A-error, the S-error and, when a cost coefficient is known, the C-error and the willingness-to-pay ratios (see [Results](#results)).

**C-error.** The k-th ratio is `WTP_k = -b_k / b_cost`. With `Omega` the covariance matrix of the estimates for one replication of the design and `g_k` the gradient of the ratio (`-1 / b_cost` for `b_k`, `b_k / b_cost^2` for `b_cost`), its variance is `g_k' * Omega * g_k`, and the C-error is the sum of these variances with the weights of `wtp`. The cost coefficient must be the linear coefficient of one attribute, outside interactions, with a negative prior; anything else is an error (`dce:spec:wtp`).

```json
"criterion": "c",
"wtp": {"cost": "b_cost", "parameters": ["b_q", "b_acc"], "weights": [1, 2]}
```

- *Dummy and effects coding.* Every non-base level has its own ratio: the willingness to pay for that level instead of the base level (dummy), or relative to the mean of the levels (effects).
- *Interactions.* The ratio of a main effect is the willingness to pay where the interacting variable is zero, the ratio of an interaction coefficient the change of it. A coefficient that also multiplies the cost attribute (`b_pp*price*purpose`) is left out of the default numerators and a note says so; the cost coefficient itself must not be part of an interaction.
- *Random coefficients.* The ratios are those of the middle of the distributions: means, and for a lognormal coefficient its median `sign*exp(m)` (the derivative is then taken with respect to `m`, the parameter that is estimated). The spreads are estimated with the means and so affect the variances, but they have no ratios of their own. These are not moments of the distribution of the willingness to pay between respondents.
- *Known and nuisance parameters* (`exclude`, `excludeMode`). A known parameter has no variance. A nuisance parameter is not a numerator by default; the covariance matrix is that of all estimated parameters.
- *Units and `weights = 'relative'`.* The C-error is in squared units of the cost attribute and is not free of units: a ratio with a large value dominates the sum, and the design that minimises it can make the small ratios less precise (in a test with ratios of 125 and 0.15 the standard error of the small one rose by 58%). `"weights": "relative"` is the recommendation when the ratios differ in size: every ratio is weighted by `1 / value^2`, with its value at the prior means, so that the criterion is the sum of the squared relative standard errors of the ratios (in the same test both improved by 8%, for a D-error 13.1% above that of the design made for the D-error, instead of 26.6%). The weights are computed once from the prior means and are the same for every prior draw, so the criterion stays one weighted sum of variances; the numerators need non-zero priors. The default is unweighted. When the criterion is `'c'`, no weights are given and the ratios at the prior means differ by more than a factor of 10 in absolute size, the advice suggests `'relative'`.

**S-error.** `(1.96 * se_k / |prior_k|)^2` is the number of replications of the design that gives parameter k a t-ratio of 1.96 (its S-estimate). The S-error is the largest of them among the parameters of the criterion with a non-zero prior, means and spreads of random coefficients alike (for a lognormal coefficient the parameter is the mean of the logarithm). What counts is the mean of the prior: a parameter with a Bayesian prior around zero, such as `N(0, 1)`, is left out although its draws are not zero. Multiply by the number of blocks for respondents (`sampleSize`; not for a panel model with `panelUnit = 'design'`, where one replication is one respondent). A model whose criterion parameters all have zero priors cannot be optimised for it (`dce:spec:criterion`). The S-error is a maximum: several designs can share nearly the same S-error with different D-errors, and a weighted sum with the D-error chooses among them.

**What they cost.** A design for the C-error or the S-error is less efficient for the other coefficients: in tests the D-error rose by 10.5 to 26.6% (the README has the measurements), and the design for one of the two was in some cases worse on the other than the design made for the D-error (an S-error up to 34% and a C-error up to 16% above it). Compare `models(m).Derror` with that of the design for the default criterion before deciding.

**Bayesian priors.** As for the D-error, the criterion is computed for every prior draw, with the ratios and t-ratios of that draw. The variance of a ratio grows as `1 / b_cost^4` as the cost coefficient of a draw approaches zero, and the sample size as `1 / b^2` as any coefficient does. Nothing is truncated. When the prior of such a coefficient (the cost coefficient for the C-error, any coefficient of the criterion for the S-error) has a positive density at zero, as a normal prior always has, the means of these quantities do not exist, and in a sample of draws they rest on the few nearest zero and differ from one set of draws to the next. (With a fixed cost coefficient and Bayesian priors on the numerators only, the mean of the C-error exists; the default is the median all the same.) Therefore:

- A model whose criterion is `'c'` or `'s'` is summarised by the **median** over the prior draws when its `stat` is not given, and a note says so. (For `'d'` and `'a'` the default stays the mean.) `stat` belongs to the model, so the D-error and the A-error that such a model reports are medians too; `models(m).stat` says which statistic was used.
- `stat = 'mean'` given explicitly is used. A note recommends the median, and when the largest 1% of the draws make up more than a fifth of the mean, the advice has a warning.
- The S-error and the C-error that a model with criterion `'d'` or `'a'` reports (`models(m).Serror`, `Cerror`, the report, `DCE_RESULT`, the workbook) are medians over the prior draws whatever its `stat` is, with the values at the prior means next to them (`SerrorFixed`, `CerrorFixed`). `models(m).SerrorStat` and `CerrorStat` say which statistic a value is, and `models(m).bayes.Serror` and `bayes.Cerror` hold mean, median and quantiles.
- `sampleSize` stays the value at the prior means (`SerrorFixed` times the blocks), not the median.
- What the search minimises for a median (of any criterion) is a stand-in: the geometric mean of the middle half of the sorted values over its prior draws, which is close to the median and much harder to fit to one sample of draws. The value that is reported, and that decides among the best designs of the search, is the median over the evaluation draws. The two can rank designs differently (the values 1, 1, 1, 1, 81, 81, 81, 81 have a median of 41 and a stand-in of 9; eight values of 20 have 20 for both), so the design returned is not a proven minimum of the reported median, also not with `Method = 'exhaustive'`, which lists every design but compares them on the stand-in.

In a test with a cost coefficient `N(-0.011, 0.004)` the mean C-error of one design was 2.0e10, 1.1e9 and 1.4e10 for three sets of 2048 draws and its median 14,108, 14,246 and 14,355; the design made for the mean had a median C-error 41% above that of the design made for the D-error, the design made for the median one 13% below it. (Ngene's Bayesian S-error is the largest of the mean S-estimates of the parameters; here it is the median over the draws of the largest S-estimate of each draw.)

**Weighted sums of criteria.** List the model twice:

```matlab
mD = model;   mD.name = 'D';
mW = model;   mW.name = 'WTP';   mW.criterion = 'c';
spec.models  = {mD, mW};
spec.weights = [1 1];
```

Each entry is scaled by the best value found for it alone (`search.evaluationReference`), so the weights mean relative importance, as for two different models; the score of the design on these scales is `search.evaluatedScore`. `objective` remains the weighted sum of the raw values, which for criteria of different kinds is dominated by the larger one. With `Normalize = false` the weights multiply the raw values, as in Ngene's `;eff = 50*(mnl,d) + (mnl,s)`. The models are evaluated twice, which about doubles the time, and the report and the workbook show the model twice.

**The cost coefficient without `wtp`.** Results always hold the willingness to pay when a cost coefficient is known. Without `wtp` it is the only coefficient that is linear, multiplies one attribute outside interactions, has a negative prior, and has a cost-like word in its name or in the name of its attribute (cost, price, fee, tax, fare, rent, bill, payment, toll, bid, and the Polish koszt, cena, oplata, podatek, czynsz). When there is none or more than one, `Cerror` is empty and a note says why. A coefficient found by its name may not be the one meant: name it in `wtp`.

## Constraints

Expressions use MATLAB operators (`& | ~ == ~= < <= > >= + - * /`), also in Python, and refer to attributes as `alternative.attribute` (scenario variables by name alone). Fixed levels can be referred to in the same way. Every operator works task by task, also `*` and `/` between two attributes (`a.cost / a.size > 20`; `.*` and `./` mean the same). Two comparisons in a row (`20 <= a.cost <= 40`) are an error; write `20 <= a.cost & a.cost <= 40`.

```matlab
spec.reject  = {'a.cost > 0 & a.quality == 0 & a.access == 0', ...     % a costly programme must improve something
                'a.quality >= b.quality & a.access >= b.access & a.cost <= b.cost'};
spec.require = {'abs(a.cost - b.cost) <= 80'};
```

Sums and differences of decimal levels carry rounding errors: `0.4 - 0.3` is slightly more than `0.1`, so `abs(a.fee - b.fee) > 0.1` is also true for the pair 0.3 and 0.4. Leave room for that (`> 0.15`), or use whole numbers as levels.

Constraints and level frequencies are both hard. If they cannot be met together, `dce_design` stops with an error that says which rule excludes how many tasks, and how many distinct feasible tasks exist. Under tight constraints a random start may fail to find a design that meets them; such starts are left out and counted in the notes. It is an error only if none of the first third of the starts (at least four) succeeds. A valid starting design (`start`) is always used.

`dce_evaluate` checks observed counts against the supplied frequency rules, even if an existing design violates them. For a blocked panel, pass the actual block column or `Blocks` vector. Block labels that are all the same are no blocking: the specification of the result then has no `blocks` (unless it said `blocks = 1` itself), so a design without blocks that is exported and evaluated again from its file keeps its `specHash`.

### Dominance, identical alternatives, repeated tasks

With `dominance = 'auto'`, alternatives with the same utility structure and the same attributes are compared: a task is excluded if one of them is at least as good on every attribute and better on one, or if two are identical. An attribute that is fixed (in `fixed`, or by having one level) counts like the others: two alternatives with different fixed levels are never identical, and one is dominated only if it is no better on that attribute either. With a list of alternatives (labelled ones, say), an attribute may also vary in one and be fixed in the other, or be there in only one of the two. An attribute that an alternative does not have adds nothing to its utility: it counts as the level 0, or the base level with dummy coding. So a bus that is slower and dearer than the car is dominated whatever its waiting time (negative prior), while the car is not dominated by a faster and cheaper bus that has one. Alternatives without any attribute that varies in the design, such as a status quo with fixed levels, are not compared with the others unless they are named in a list: `"dominance": ["a", "b", "sq"]` also excludes a task in which a programme is no better than the status quo on any attribute and worse on one (as a rule it only costs more). The status quo is compared at its `fixed` levels, also where its utility function holds a constant only; such a level is valued with the coefficients of the other alternative. The constant of the status quo is not part of that comparison. The list is symmetric and excludes identical profiles too. It can remove a programme that dominates the status quo. To impose only a one-way rule, use `reject`. With default dominance, advice counts tasks in either direction and identical profiles against a fully specified fixed alternative. The ranking of levels comes from the prior means of the first model (main effects only). An attribute with zero priors cannot be ranked; tasks that differ on it are never treated as dominated. To state only a direction, use a small prior with the right sign.

## Search methods

`dce_design` chooses the method from the level-frequency rules (`Method = 'auto'`), and `result.search.method` with `methodReason` says what it chose.

| Method | Moves | Used by `'auto'` when |
|---|---|---|
| `'swap'` | Two tasks exchange their levels in one column; where frequency bounds leave room, one task changes a level. | Every level frequency is fixed exactly (strict balance with a number of rows that divides evenly, or `frequency.exact`). Nothing else can change such a design without breaking the frequencies. |
| `'both'` | The moves of `'swap'`, in turn with row exchange: a whole task is replaced by the best task from the feasible candidates (a modified Fedorov exchange). | Some level frequency has room (`balance = 'none'`, `frequency` with `min`/`max`, or a number of rows that does not divide evenly). Row exchange changes several attributes of a task at once, which matters when constraints tie attributes together. |
| `'rowexchange'` | Row exchange only. | Never chosen automatically. |
| `'exhaustive'` | Every set of `rows` feasible tasks that keeps the level frequencies is evaluated (distinct tasks, unless `unique = false`). | Never chosen automatically; `dce_advise` says when a problem is small enough (at most `ExhaustiveMax` designs, 2 million by default). Exhaustiveness applies to the enumerated stage-1 criterion and its search draws. A panel surrogate, the stand-in for a median over prior draws (see Bayesian priors under the criteria) or a fresh evaluation sample can give a different ranking. |

Constraints (`reject`, `require`, dominance, no repeated tasks) are respected by every method: a move that would break one is not considered. The candidates for row exchange are all feasible tasks when there are at most `CandidateMax` (3000), otherwise a random sample of that size.

With Bayesian priors, moves are first ranked on a few prior draws and the best are confirmed on all draws. Panel mixed logit models are searched in two stages (see [Models](#models)).

## Other design types

```matlab
spec.type = 'full';                    r = dce_design(spec);      % or dce_full(spec)
spec.type = 'orthogonal';              r = dce_design(spec);      % or dce_orthogonal(spec)
spec.type = 'orthogonal-sequential';   r = dce_design(spec);      % or dce_orthogonal(spec, 'Type', 'sequential')
```

**Full factorial.** All combinations of the levels of all design columns, without the tasks that break the constraints and without repeats of a task with interchangeable alternatives exchanged. With `rows`, `dce_design` and `dce_cli` draw a random fraction of that size; `dce_full` called directly does not read `rows` and takes the size as `dce_full(spec, 'Rows', n)`. `dce_full(spec, 'Constraints', false)` returns the raw full factorial.

**Orthogonal.** The design columns form an orthogonal array of strength 2: every level equally often, every pair of levels of two columns equally often, so all columns are uncorrelated. Priors are not used. *Simultaneous* puts all columns of all alternatives in one array; *sequential* builds an array for one alternative and gives the others the same array in another row order (orthogonal within alternatives only, with far fewer rows). An array needs a number of rows that is a multiple of Li·Lj for every pair of columns; `rows` is raised to the first such number for which an array is found, and the result says so. With `blocks`, the block is tried as one more column of the array, which balances every block perfectly. Orthogonal designs cannot respect constraints on tasks in general; `result.checks` lists the tasks that break them.

All three types return the same result structure as an efficient design, evaluated under the priors of the specification, so their D-errors can be compared directly. `dce_full` and `dce_orthogonal` check `rows` and `blocks` before they build the design (`rows`, where it is given, must be a whole number of at least 2), and `'Block', false` leaves the tasks in one block although `blocks` is above 1. `Tries`, `Orders` and `MaxRows` of `dce_orthogonal` must be finite. `dce_check` and the check mode of `dce_cli` refuse a sequential orthogonal design that cannot be built (`dce:orthogonal:type`).

## Results

`dce_design` and `dce_evaluate` return one struct (in Python a dict with the same names, where `models` is a list, tables are dicts of columns and the level indices in `levels` start at 0); the main fields:

| Field | Content |
|---|---|
| `design` | table: `Task`, `Block`, one variable per design column (`alt_attribute`), level values, sorted by block (`dce_evaluate` keeps the rows in the order given and numbers the blocks 1 to B in the order of their labels) |
| `columns`, `levels`, `blocks` | column names, level indices, block of each row |
| `criterion` | the criterion of the search: `'d'`, `'a'`, `'c'` or `'s'`; several joined by `+` (`'d+c'`) when the models have criteria of their own |
| `objective` | weighted sum of the raw model criteria, for both generation and evaluation |
| `search.evaluatedScore`, `search.evaluationReference` | search score on reporting draws and its per-model scales (efficient designs) |
| `models(m)` | `Derror`, `Aerror` (over the prior draws), `DerrorFixed`, `AerrorFixed` (at the prior means), `stat` (the statistic over the prior draws), `bayes` (mean, median, quantiles, share of draws not identified), `parameters`, `prior`, `inCriterion`, `information`, `avc`, `se`, `tRatio`, `Sestimate` (all for one replication of the design), `identified`, `method` |
| `models(m).criterionName`, `.criterion` | the criterion of this model and its value |
| `models(m).Serror`, `.SerrorFixed`, `.SerrorStat`, `.Sweakest` | S-error over the prior draws and at the prior means, in replications of the design; the statistic over the draws (`'fixed'` without Bayesian priors; `'median'`, or the `stat` of the model where the S-error is its criterion); the parameter with the largest S-estimate at the prior means. `NaN` when no parameter of the criterion has a non-zero prior |
| `models(m).Cerror`, `.CerrorFixed`, `.CerrorStat`, `.costCoefficient` | the same for the C-error, and the cost coefficient used; `Cerror` is empty when no cost coefficient is known |
| `models(m).wtp` | table, one row per ratio, at the prior means: `Ratio`, `Parameter`, `Value`, `SE` (one replication of the design), `tRatio`, `Replications` (for a t-ratio of 1.96 on the ratio), `SEatSerror` (the standard error with the replications of the S-error at the prior means: `SE / sqrt(SerrorFixed)`), `Weight` (1, the numbers given, or `1 / Value^2` for `'relative'`). With N replications of the design (N times the blocks in respondents) the standard error of a ratio is `SE / sqrt(N)` |
| `models(m).bayes.Serror`, `.bayes.Cerror` | Bayesian priors: `mean`, `median`, `q05`, `q95` over the prior draws and `topShare`, the part of the mean that the largest 1% of the draws make up |
| `models(m).panelIntegration` | panel models: how the information was integrated (`integration`, `tasks`, `ess`, `noise`, `pooled`, and `drawsPerSetByBlock`, the actual draw count per draw set and block under importance sampling) and how much the reported criterion moves with the seed: `se`, the relative standard deviation of one evaluation of `models(m).criterion` (the Bayesian value when the priors are Bayesian), `seInterval` (its 95% interval), `seFixed` and `seFixedInterval` (the same at the prior means), `seMethod` (`'repetitions'`, or `'none'` when `EvalNoiseReps` is 0 or the criterion is not finite) and `repetitions`. When a repetition is not finite although the reported value is (with its draws the design does not identify the model), `se` and `seInterval` are `NaN` and the advice has a warning: the figure is not computed from the other repetitions. `repetitions` holds: `count` (repetitions), `evaluations` (repetitions + 1), `df`, `factor95` (the interval is the figure times these two numbers), `seeds`, the values of `criterion`, `criterionFixed`, `Derror`, `DerrorFixed`, `Aerror`, `AerrorFixed` in every evaluation (the reported one first), `relSD` (their relative standard deviations) and `seconds`. The mean of `repetitions.criterion` is a more exact value of the criterion than the reported one (its noise is `se` divided by the square root of `evaluations`). With the default of 2 repetitions the interval is wide (0.52 to 6.3 times `se`), and where respondents are simulated it was too narrow (it covered the true figure in 84% of 76 cases instead of 95%) |
| `probabilities`, `meanShare`, `utilityBalance` | predicted choice shares at the prior means of model 1 |
| `levelCounts`, `correlations` | per design column |
| `checks` | `constraintsOK`, `violations` (task, rule), `duplicateTasks`, `frequenciesOK`, `identified` |
| `sampleSize` | per model: `replications` of the design for a t-ratio of 1.96 on every parameter of the criterion with a non-zero prior (the S-error at the prior means), `respondents` (replications times blocks; not multiplied for a panel model with `panelUnit = 'design'`), `tasksPerRespondent` and the `weakest` parameter. It holds only if the priors are right; `dce_simulate` checks it by simulation |
| `mxlCheck` | would the design also serve a panel mixed logit? See [Mixed logit check](#mixed-logit-check). `[]` when it was not made |
| `blocking` | block balance Psi, absent levels, extremes, leave-one-block-out D-error |
| `search` | options, the method used and why, starts, time, objective of every start, candidates considered, `schedule` (how the rounds were shared: batches, rounds, `agreed`, true when two chains ended at the same objective, and `seconds`, the time of the main search in all its stages, without the reference searches of several models, blocking and evaluation; `search.seconds` is the time of the whole of `dce_design`); for full and orthogonal designs how the design was constructed |
| `advice` | remarks on the specification and the design, each with a topic, a level (`info`, `suggestion`, `warning`) and a text (see `dce_advise`) |
| `notes` | assumptions and warnings. Among them: a panel model without random coefficients gets the note that `PanelIntegration` has no effect; a model that the design does not identify gets, where it applies, the note that names the task in which the utilities of the alternatives differ by more than 36 at the prior means, as a rule a prior in the wrong unit (the advice has the same sentence); in MATLAB, a specification whose design columns do not fit into an exact key of a task gets the note that a task is then recognised by two hash values and not by an exact number, so that the search leaves out a move with a probability of about 1e-15 per pair of tasks (it never admits a repeated task). The key holds the columns, each as a whole and in their order, in two numbers below 2^51: fifty columns of four levels, thirty of ten or fourteen of a hundred levels fit, fifteen columns of a hundred levels do not, although two numbers could hold about 5e30 tasks |
| `spec`, `specHash`, `seed`, `toolbox` | design specification and provenance; retain any starting file, command-line overrides and the draw method |
| `evaluationOptions` | the settings of the integration behind the reported values, also where they were options of the call: `DrawType`, `EvalRandomDraws`, `EvalPanelDraws`, `EvalPanelRespondents`, `PanelIntegration`, `PanelExactMax`. `dce_simulate` uses them, with `seed`, to predict the standard errors of the result it is given |

Conventions: the D-error is `det(Omega)^(1/K)` where `Omega` is the covariance matrix for **one respondent who answers every row** (or, with blocks, one respondent per block) and `K` the number of parameters in the criterion. With Bayesian priors it is the mean (or median) of the D-errors over the prior draws. S-estimates count replications of the whole design; multiply by the number of blocks to get respondents. The exception is a panel model with `panelUnit = 'design'`: one replication is then one respondent who answers every row, so the S-estimates count such respondents. They say nothing about respondents who answer one block each, because panel information does not add up over tasks; evaluate the design with `panelUnit = 'block'` for that.

The workbook that `dce_export` writes has the sheets Design, Long, Labels (with `labels`), Models (one row per parameter; the columns `Derror`, `Aerror`, `Serror`, `Cerror`, `SerrorAtPriorMeans` and `CerrorAtPriorMeans` repeat the values of the model), WTP (the table `models(m).wtp`, when a cost coefficient is known), MixedLogitCheck (the table `mxlCheck.coefficients`, when the check was made; its summary is on the sheet Notes), Probabilities, LevelCounts and Notes. The noise of a panel criterion is in the report, in the `.json` and `.mat` files (Python writes no `.mat` file) and in `DCE_RESULT`, not in the workbook.

### Mixed logit check

`result.mxlCheck` is filled in by `dce_design`, `dce_evaluate`, `dce_full`, `dce_orthogonal` and (in `old` and `new`) `dce_update` when all models of the specification are multinomial logits. It is empty with `'MxlCheck', 'off'`, for a specification that has a mixed logit of its own, when no coefficient would be random, and when a respondent would answer more than 100 tasks. The model is the first one of the specification as a panel mixed logit at the prior means: every coefficient that multiplies an attribute (main effects and interactions) normal, constants fixed, coefficients taken as known (`excludeMode = 'known'`) fixed; a respondent answers what `panelUnit` says.

| Field | Content |
|---|---|
| `model`, `spreadRule` | the multinomial logit it was made from; `[Rel Abs]` of `MxlSpread` |
| `coefficients` | table: `Parameter`, `PriorMean`, `Range` (largest minus smallest value of the regressor as it is coded, over the levels of the alternatives that have the coefficient, fixed levels included: 1 for a dummy coded level, 2 for an effects coded one), `Spread`, `Rule` (`'relative'`: `Rel * abs(prior mean)`; `'minimum'`: `Abs / range`; `'constant'` and `'known'`: no spread), `RespondentsMean`, `RespondentsSpread` (for a t-ratio of 1.96; `NaN` for a prior of zero) |
| `priorMeansOnly` | true when the specification has Bayesian priors: they enter with their means and are not integrated |
| `identified`, `notIdentified`, `reason` | whether the design identifies the model; the parameters on which it has no usable information; why no design of this size could (too few choice sequences), otherwise `''` |
| `Derror` | D-error of the mixed logit (means and spreads) |
| `respondentsMeans`, `weakestMean` | respondents for a t-ratio of 1.96 on every mean of the criterion with a non-zero prior, and the weakest |
| `respondentsSpreads`, `weakestSpread` | the same for every spread |
| `respondentsMnl`, `ratioToMnl` | respondents that the multinomial logit needs, and `respondentsSpreads` divided by it |
| `tasksPerRespondent` | tasks that one respondent answers |
| `evaluation` | `respondents` simulated, `blocksListed` (blocks of which all choice sequences were listed), `drawsPerSet` (draws for a sequence in each of two sets) |
| `guard` | with `'MxlCheck', 'guard'` in `dce_design`: `designsChecked`, `passed`, `changedDesign`, `loss` (relative increase of the search score), `notIdentifiedByBest`; otherwise `[]` |
| `seconds` | time of the check |

The respondents are counted as in `sampleSize`. The points of the integration are fixed (multiples of the square roots of the prime numbers, modulo one), so the numbers depend only on the design and its blocks, not on `Seed`. A model counts as identified when its information matrix is positive definite and every combination of parameters has more than three times the information that the simulation error amounts to; where that fails, the evaluation is repeated with 4 and 16 times as many draws first.

### Result of `dce_simulate`

| Field | Content |
|---|---|
| `model`, `respondents`, `respondentsPerBlock`, `replications`, `seed` | what was simulated |
| `estimated` | `'mnl'` or `'mxl'`: the model estimated on the simulated choices |
| `converged`, `successfulFits` | share and number of replications that were estimated. For `'mxl'`: a maximum of the simulated likelihood with a negligible Newton step and a positive definite observed Hessian |
| `parameters` | table, one row per parameter: `Truth`, `MeanEstimate`, `BiasPct`, `EmpiricalSD`, `MeanSE`, `PredictedSE`, `Power`, `Coverage`. For `'mnl'` the rows are the coefficients; when the choices come from a mixed logit, `BiasPct`, `PredictedSE` and `Coverage` are then empty (`NaN`) and `Power` is the rejection rate of the multinomial logit. For `'mxl'` the rows are the means and then the spreads `sd(.)` in absolute value, as in `models(m).parameters` of a design; for a lognormal coefficient the mean and the spread of the underlying normal. `PredictedSE` is `models(m).se` for the respondents of the simulation (per block), at the true values, computed with the seed and the integration settings of the result that was passed (`evaluationOptions`; for a specification and a design, with the defaults). `MeanSE` comes from the inverse of the observed Hessian at the estimates of every replication. The estimation can end at either sign of a spread, which is the same model; with a finite set of draws the simulated likelihood at the two signs differs slightly, and the standard error is that of the estimate found. The power of a spread is a guide only: zero is the edge of the parameter space |
| `wtp`, `costNotNegative` | with `Cost`: for every other attribute coefficient minus its ratio to the cost coefficient (`Truth`, `Median`, `Q05`, `Q95`, `HalfRangePct` over the replications), and the share of replications in which the cost coefficient was not negative. For `'mxl'` the ratio uses the median of the coefficient (`sign*exp(mean)` for a lognormal one), and the cost coefficient must not be random |
| `estimation` | only for `'mxl'`: `method`, `draws`, `drawSets`, `drawType`, `startValues`, `parallelWorkers`, `seconds`, `evaluations` (of the likelihood per replication), `effectiveDraws` (mean over respondents of the draws that carry the probability of their choices; below about 200 the estimates are imprecise and a note says so), `failures` (number of replications not estimated, by reason: `iterations`, `linesearch`, `hessian`, `diverged`, `start`), `spreadAtZero` (table: share of the estimated replications in which the spread is below 0.01 in units of utility at the largest level of the attribute; such replications are kept), `predictedFrom`, `estimates` and `standardErrors` (parameters by replications, in Python replications by parameters; `NaN` where not estimated). In Python `parallelWorkers` is always 0 |
| `notes`, `data` | what the numbers mean; with `Data` the choices of the first replication in long format |

`dce_cli(..., 'Simulate', true)` puts these fields under `simulation` in `DCE_RESULT`, without `respondentsPerBlock` and `data` and, of `estimation`, without `estimates`, `standardErrors`, `seconds`, `evaluations`, `parallelWorkers` and `predictedFrom`. With `'Data', true` it writes the choices of the first replication to `<name>_simulated.csv` and names the file in `files.simulated`.

## Update after a pilot

`out = dce_update(spec, estimates, oldDesign, ...)` and `dce_cli(specFile, folder, 'Update', estimatesFile, 'Start', oldDesignFile)` write the estimates of a pilot into the specification as priors, evaluate the old design under them, search a new design with the old cards as one of the starts, and compare the two. The options are in the README. `spec` is the specification of the pilot, or a new one if the main survey changes attributes, levels or the number of cards. A specification with `type` `'full'` or `'orthogonal'` is an error (`dce:update:type`): such designs do not depend on priors.

How the priors are written: with a covariance matrix, numbers in `priors` and the matrix (times `SEMultiplier` squared) in `priorCovariance`; with standard errors only, or `'Correlated', false`, `N(estimate, sd)` in `priors`; with `'Priors', 'fixed'`, the estimates as numbers. An estimate without a standard error gets a fixed prior, and a note says so. A prior written inside a utility string moves to `priors`. A line in `notes` records the source of the estimates and the kind of prior. In a mixed logit, spreads without an estimate keep the values of the specification, with a note (estimates of a multinomial logit for a mixed logit specification are the common case); the estimate of a spread enters with its absolute value. With `'Partial', true` the parameters without an estimate keep their priors as they are: those of a correlated prior (`priorCovariance`) keep their covariances among themselves, and their covariances with the parameters that are updated become zero, because the estimates say nothing about them (a note says so).

Blocks: the old cards are evaluated with their own blocks (a variable `Block`, or `'Blocks'`; one block without them), and the new design has the blocks of the specification. The old cards can only be kept with these blocks: when the old design has other block sizes, it is a start of the search, the new design is returned also when its criterion is no lower, and a note says so. To keep the old cards then, give them the blocks that are asked for.

### File with the estimates of a pilot

```json
{
  "source": "pilot of May 2027, 120 respondents, multinomial logit",
  "names": ["b_q[1]", "b_q[2]", "b_acc", "-cost (10 EUR)", "asc_sq"],
  "estimates": [0.41, 0.72, 0.22, 0.36, 0.31],
  "se": [0.11, 0.137, 0.09, 0.041, 0.21],
  "map": [{"coefficient": "b_cost", "estimate": "-cost (10 EUR)", "scale": -0.1}]
}
```

| Field | Required | Meaning |
|---|---|---|
| `names` | yes | names of the estimates. An estimate belongs to the coefficient of the same name. Equal names are matched first, then names that differ in upper and lower case, then names that differ in spaces, underscores and brackets (`b_q_1` is `b_q[1]`). A minus sign and a decimal point always count: `b_q_1` is not `b_q[-1]`, and `-cost` is not `cost` (it needs a `map` with `scale` -1). Two candidates for one name are the error `dce:update:unknown`; other names need `map` |
| `estimates` | yes | their values, per unit of the attribute as the model that produced them coded it |
| `se` | one of the two, for Bayesian priors | standard errors (`null` where there is none: that coefficient gets a fixed prior) |
| `covariance` | | covariance matrix of the estimates, a list of rows in the order of `names`; gives a correlated prior. An estimate with variance zero has a row and a column of zeros (a covariance there is the error `dce:update:estimates`) and gets a fixed prior |
| `coefficients` | instead of `names`, `estimates` and `se` | a list of objects `{"name": ..., "estimate": ..., "se": ...}` |
| `map` | no | list of `{"coefficient": ..., "estimate": ..., "scale": ...}`: the coefficient of the specification is `scale` times the estimate (`scale` 1 if left out). For a lognormal coefficient `log(abs(scale))` is added to the mean of its logarithm |
| `model` | no | the model of the specification that the estimates belong to (name or number; default 1) |
| `source`, `respondents`, `notes` | no | where the estimates come from; `source` goes into the notes of the updated specification |

Other fields are errors (`dce:update:estimates`). A `.csv` or `.xlsx` file works too: a column of names (`name`, `parameter` or `coefficient`), a column of values (`estimate`, `coef` or `value`) and, optionally, a column of standard errors (`se`). In MATLAB the estimates can also be a struct with the same fields, a table, or a result of the estimation package [DCE](https://github.com/czaj/DCE) (`Results.MNL`, or `Results.MXL_d` for uncorrelated normal and lognormal coefficients, in preference space and without covariates; anything else is the error `dce:update:results`), also saved in a `.mat` file. In Python they can be a dict, a table with columns (a pandas DataFrame, for instance) or a `.mat` file saved with `-v7` or `-v6`; a file saved with `-v7.3`, a MATLAB table in a `.mat` file (both `dce:update:estimates`) and names stored as MATLAB strings (`dce:update:results`) are refused. Its estimates are named by `EstimOpt.NamesA`, so a `'Map'` says which coefficient each one is.

A result of DCE must be usable and must mean what the specification means; otherwise the update stops with `dce:update:results` (or `dce:update:map`) and says what to do:

- The covariance of the estimates is `ihess`, the inverse of the observed Hessian. A result estimated with `RobustStd = 1` holds the robust (sandwich) covariance there and is refused: estimate with `RobustStd = 0`, or pass the estimates with the covariance that is meant as a struct.
- A result that DCE marks as not identified (`diagnostics.Identified` false), without valid standard errors (`HessDiagnostics.ValidInference` false) or not converged (`diagnostics.MaxNewtonStepSE` above 0.1, where DCE itself warns), and a result without any standard error, are refused: a failed estimation must not become priors, least of all fixed ones. A single coefficient without a standard error (one held fixed in the estimation) still gets a fixed prior, with a note.
- DCE says what every parameter is. A coefficient in levels (of a multinomial logit, or a fixed or normal coefficient) can only become a coefficient that is not lognormal, and the mean and the standard deviation of the logarithm of a lognormal coefficient only those of a lognormal coefficient of the specification: an estimate of -0.02 in levels, written into a negative lognormal coefficient, would be a median coefficient of -exp(-0.02) = -0.98. For another distribution convert the estimates and their covariance matrix and pass them as a struct.
- A lognormal coefficient of DCE is positive. For a negative lognormal coefficient of the specification (`'-lognormal(...)'`) the attribute entered the estimation with a minus sign, and the `scale` in the map must be negative; for a positive one it must be positive.
- The mean of a normal coefficient and its standard deviation come from one model in one unit: their scales in the map must be equal in absolute size.

Estimates given as a struct, a table or a file are taken as they are: for a lognormal coefficient the estimate must be the mean of the logarithm, and the standard errors are those the user means.

Three checks stop an update before anything is searched: a coefficient of the model without an estimate (`dce:update:missing`), an estimate that fits no coefficient (`dce:update:unknown`; `'Partial', true` allows both), and an estimate that moves utility by more than `MaxEffect` (20) between the lowest and the highest value of its attribute (`dce:update:unit`), which as a rule is an estimate in another unit than the levels. A unit error that makes an effect too small cannot be told from a weak attribute and passes; a note names the coefficients that changed sign or by more than a factor of 10 against the prior they replace.

### Result of `dce_update`

| Field | Content |
|---|---|
| `spec` | the updated specification; `jsonencode(out.spec)` (in Python `json.dumps(out["spec"])`) is the file to keep (`dce_cli` writes it as `<name>_spec.json`) |
| `name`, `models`, `priors`, `correlated`, `seMultiplier`, `estimates` | the name of the design, the models that were updated, the kind of prior (`'bayesian'` or `'fixed'`), whether it is correlated, the multiplier, and the estimates as they were read |
| `coefficients` | table, one row per parameter of the updated models: `Model`, `Parameter`, `PriorBefore`, `EstimateName`, `Estimate`, `SE`, `Scale`, `PriorMean`, `PriorSD`, `NewPrior` |
| `old`, `new` | the old design evaluated under the new priors, and the design to field (results as in [Results](#results)). `new` is `old` when the old cards were kept, and empty with `'Search', false` |
| `kept`, `searched`, `startUsed` | `kept`: the search found nothing better than the old cards, which are returned (`searched` then holds what the search found). They are kept only when their block sizes are those of the new design, which has the blocks of the specification. `startUsed`: the old cards were one of the starts. They are not when they have another number of rows or break the constraints of the specification under the new priors, and not with `Method = 'exhaustive'`, which lists all designs |
| `comparison` | per model (`model`, `type`, `updated`, `parameters`, `priorMeans`): `DerrorOld`, `DerrorNew` (as reported), `DerrorAtEstimatesOld`, `DerrorAtEstimatesNew`, `seOld`, `seNew` (one replication of the design), `respondentsOld`, `respondentsNew`, `weakestOld`, `weakestNew`, and `draws`, over the draws of the prior: `n`, `DerrorMeanOld`, `DerrorMeanNew`, `shareNewBetter` (share of draws in which the new design has the lower D-error), `ratioMedian`, `ratioQ05`, `ratioQ95` (D-error new / old), `seMeanOld`, `seMeanNew`, `respondentsMedianOld`, `respondentsMedianNew`, `shareNewFewerRespondents` and `nComparableRespondents`, the number of draws in which both designs have a number of respondents and over which that share is taken (a draw at which a design does not identify the model has none). A ratio is `Inf` where only the new design fails, and the quantiles can then be `Inf`. With `'Priors', 'fixed'` the draws still come from the distribution of the estimates. Two models with one name are told apart by their position; `'Model'` then needs the number |
| `notes`, `text` | remarks, and the printed summary (`dce_cli` writes it as `<name>_update.txt`) |

Three things to know when reading the comparison. The dominance check ranks the levels by the priors, so new priors can make old cards inadmissible, and a pilot design made with zero priors had no such check: the old cards then break the constraints, are not a start, and their D-error is not comparable with that of the new design (a note says so). Where an estimate is less than one standard error from zero, read the medians over the draws, not the values at the estimates. And a lower D-error does not mean fewer respondents for the weakest coefficient; the comparison gives both. The README says what updates were worth in tests. `dce_update` compares D-errors also when the criterion of the specification is another one; which design is kept is decided on the criterion of the specification.

`dce_cli` puts `models`, `priors`, `correlated`, `seMultiplier`, `coefficients`, `comparison` and `notes` under `update` in `DCE_RESULT`, with `oldDesignUsedAsStart` (`startUsed`) and `oldDesignKept` (`kept`). The other fields of `DCE_RESULT` describe the design to field, and `files.spec` and `files.update` are the two extra files.

## Ngene scripts

`dce_ngene(script)` translates an Ngene script; `dce_design('file.ngs')` and `dce_evaluate('file.ngs', design)` do so implicitly. Names are matched without regard to case, as in Ngene.

Taken over as written:

| Ngene | Here |
|---|---|
| base level = last level listed | `base` set to that level |
| `*` after an alternative | `dominance` lists those alternatives. One whose utility has no attribute (a status quo with a constant only) is left out, with a note: Ngene compares nothing there, while an alternative in a `dominance` list of this toolbox is compared on every attribute of the others |
| `;cond: if(a, b)` | `reject: (a) & ~(b)` |
| `;reject`, `;require` | `reject`, `require` |
| `x[1,2,3](4,4,4)`, `(2-6,2-6)` | `frequency` |
| `x[x]` in every later utility that uses `x` | `scenario` (an alternative that uses `x` without the copy is an error: Ngene would let it vary there on its own) |
| an attribute with one level, e.g. `cost_sq[0]` | a constant |
| `;start = file` | `start` |
| `;eff = (mnl,s)` | `criterion = 's'`. `s(2.58)` asks for another t-ratio: the design is the same and the sample sizes are those reported times `(2.58/1.96)^2`; a note says so |
| `;eff = (mnl,wtp(name))` with `;wtp = name(a, b / cost)` or `name(* / cost)` | `criterion = 'c'` and `wtp` with `cost`, and `parameters` unless `*` |
| `;eff = 50*(mnl,d) + (mnl,s)` | two entries of the model (`MNL-d`, `MNL-s`) with criteria of their own; their weights as for several models (table below) |
| `;wtp` that no measure of `;eff` uses | ignored, with a note |

Where Ngene's conventions differ from the toolbox, the translation uses the toolbox's and writes a note for each case. `dce_ngene(script, 'Emulate', true)` keeps Ngene's instead, which is how a value reported by Ngene is reproduced.

| | Ngene | Default translation | `'Emulate', true` |
|---|---|---|---|
| Constants | left out of the efficiency measure unless `;con` | part of the criterion | `constants = false` |
| Bayesian priors | used at their means unless `;eff` says `mean` or `median`; a script with `(n,…)` priors and `;eff = (mnl,d)` is therefore not optimised over the prior distribution | D-error averaged over the prior distribution; for the measures `s` and `wtp(name)` the median over it (see [Criteria](#criteria)) | `stat = 'fixed'` |
| Panel mixed logit | a respondent answers every row | a respondent answers one block | `panelUnit = 'design'` |
| Several models, or several measures of one model | the weights of `;eff` multiply raw values | single-model reference scales, equal weights | raw weights, `Normalize = false`; the factor of `s(2.58)` goes into the weight of that term |

In both modes:

- The prior of a parameter is the one given where the parameter appears first, as in Ngene. A different prior in a later utility function is not used, and a note names both.
- `and` and `or` in a constraint are evaluated from left to right, as in Ngene ("compound comparisons are evaluated strictly from left to right"): `A or B and C` means `(A | B) & C`. In a constraint of this toolbox `&` binds tighter than `|`, as in MATLAB; the translation adds the parentheses.
- An attribute that a `;cond` restricts to some of its levels (`if(a.x = 1, a.z = [0,1])`) cannot stay exactly balanced. By default its level counts may vary between half and one and a half times the balanced count. With `'Emulate', true` the attributes that such rules tie together get, in the alternatives that the rules name, the level counts that follow when the allowed combinations of their levels occur equally often. This is how Ngene balances them: of 114 archived Ngene designs with such rules, 62 have exactly these counts and another 19 differ by one task.With three levels each, `if(a.x = 1, a.z = 1)` and `if(a.x = 2, a.z < 3)`, the levels of `x` occur 3, 6 and 9 times in 18 rows and those of `z` 9, 6 and 3 times.
- The numbers of draws in `;bdraws` and `;rdraws` set the search draws, between 128 and 256; the reported values always use the toolbox's evaluation draws. `;rep` sets the simulated respondents for the reported values of panel models, at least 8000.
- The search settings of `;alg` are not used, except a `stop = total(...)` time limit.
- The Ngene manual (edition of 29 July 2025, sections 1.7 and 5.1.2) defines the S-error as the largest S-estimate over all parameters and names the measure `wtp` "C-error regarding willingness-to-pay", with a reference to Scarpa and Rose (2008); it gives no formula for the C-error. The definition here is the sum of the delta-method variances of the ratios. With Bayesian priors Ngene's S-error is the largest of the mean S-estimates of the parameters, here it is the median over the draws of the largest S-estimate of each draw. No value of these two measures was compared with Ngene's.

- `;fact` gives `type = 'full'` (with `;rows = n`, a random fraction), `;orth = sim` gives `type = 'orthogonal'`, `;orth = seq` gives `type = 'orthogonal-sequential'`.

Unsupported features (error components, `;fisher`, `;orth = ood`, pivot and covariate modifiers, continuous levels, sign-only priors) raise an error that names them. So does an attribute that is used but never given levels, and a bracket that is not closed or closed in the wrong order (`dce:ngene:syntax`, with the text of the rule or property): nothing is then translated. Five archived files contained a misspelt attribute name in this position.
