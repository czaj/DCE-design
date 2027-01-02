# Porting notes: prior and random draws, Bayesian criteria, mixed logit information

Area covered: `private/dd_draws.m`, `dd_betas.m`, `dd_beta0.m`, `dd_rowinfo.m`, `dd_designinfo.m`,
`dd_panelinfo.m`, `dd_panelis.m`, `dd_panelpolish.m`, `dd_lapinfo.m`, `dd_lapdesign.m`,
`dd_searchmodel.m`, `dd_measures.m`, `dd_crit.m`, `dd_logdet.m`, `dd_critgrad.m` and
`tests/validate_panel_se.py`. Every file was read in full. Context was taken from `dd_compile.m`
(function `compileModel`), `dd_parseprior.m`, `dd_X.m`, `dd_options.m`, `dce_design.m`, `SPEC.md`
and `dce_selftest.m`.

Line numbers are written `file:line` and refer to the MATLAB sources at commit `10249d7`.
Shapes are written in MATLAB order (`P-by-R`) when the MATLAB code is described and in numpy order
(`[R, P]`) when the Python side is described. Symbols used throughout:

| Symbol | Meaning |
|---|---|
| `J` | alternatives per task |
| `S` | rows (tasks) of the design, `C.S` |
| `T` | tasks answered by one respondent (the size of a block), only inside the panel functions |
| `P` | coefficients of the utility function (`Mm.P`) |
| `Pr` | random coefficients (`Mm.Pr = numel(Mm.ridx)`) |
| `Pt` | parameters of the model: `P` means and `Pr` spreads (`Mm.Pt = P + Pr`), means first |
| `R` | prior (Bayesian, "outer") draws, `d.R` |
| `Rr` | random-coefficient ("inner") draws, the columns of `d.eta` |
| `n` | number of tasks, candidate designs, or choice sequences, depending on the function |

Distribution codes (`dd_parseprior.m:11-13`): priors `bdist`, `sdist`: 0 fixed, 1 normal
(`a` = mean, `b` = standard deviation), 2 uniform (`a` = lower, `b` = upper bound). Random
coefficients `rdist`: 0 not random, 1 normal, 2 lognormal, 3 uniform, 4 triangular. `b0` and `s0`
are the prior means (for a uniform prior the midpoint, `dd_parseprior.m:108`). All of `b0, bdist,
ba, bb, rdist, rsign, s0, sdist, sa, sb` are `P-by-1`; the spread vectors are zero outside
`ridx` (`dd_compile.m:723-754`). `ridx` is a row vector of indices into `1..P`, ascending.

---

## 1. Overview

### 1.1 Which function computes what

| Model type (`Mm.type`) | Information of one task | Information of a design | Criterion |
|---|---|---|---|
| `mnl` | `dd_rowinfo`, closed form, `P-by-P` per task and prior draw | `dd_designinfo`: sum over tasks | `dd_crit` |
| `rp` (cross-sectional mixed logit) | `dd_rowinfo`, simulated choice probabilities, `Pt-by-Pt` | `dd_designinfo`: sum over tasks | `dd_crit` |
| `rppanel` (panel mixed logit) | none: information does not add up over tasks | `dd_designinfo`: sum over blocks of `dd_panelinfo` (one respondent per block) | `dd_crit` |
| `rppanel` inside the search, `PanelSurrogate = 'laplace'` (default) | `dd_rowinfo` in its `mnl` branch at draws of the coefficients | sum over tasks, then `dd_lapinfo` (called inside `dd_crit`), or `dd_lapdesign` block by block | `dd_crit` (detects `Mm.lap`) |
| `rppanel` inside the search, `PanelSurrogate = 'mnl'` or `'rp'` | as `mnl` at the prior means, or as `rp` | sum over tasks | `dd_crit` |

`dd_panelinfo` has four code paths, the product of two choices:

* which choice sequences: all `J^T` of them (`exact`, when `J^T <= PanelExactMax`) or the
  sequences of simulated respondents (`simulated`);
* how the coefficients are integrated out: importance sampling around the mode of each
  sequence (`dd_panelis`, when `d.zIS` is not empty, the default) or the same draws `d.Beta{r}`
  for every sequence (`PanelIntegration = 'prior'`).

`dd_searchmodel` builds the copy of the compiled specification that the search uses (surrogates
of panel models, `median` replaced by `midmean`). `dd_panelpolish` is a local search (exchanges
within blocks) on the panel criterion or on its Laplace approximation. `dd_critgrad` is the
derivative of the criterion with respect to the information matrix, used by the search to rank
and prune moves and by `dd_designinfo` for the simulation-noise diagnostic. `dd_measures` is the
full evaluation of a finished design (the numbers that are reported).

### 1.2 Fixed and Bayesian priors, `stat`

* A model is Bayesian (`Mm.isBayes`) when a mean has `bdist > 0` or a spread of a random
  coefficient has `sdist > 0` (`dd_compile.m:790`).
* `Mm.stat` is `'mean'` (default), `'median'` or `'fixed'` in the compiled specification; it is
  forced to `'fixed'` when the model is not Bayesian (`dd_compile.m:791-798`).
* `'fixed'`: `dd_draws` returns one "draw", the prior means: `R = 1`, `B = b0`,
  `Sg = s0(ridx)` (`dd_draws.m:35-37`). The Bayesian distributions are then ignored.
* Otherwise `dd_draws` returns `R` draws of the prior, and every information function returns one
  matrix per draw (4th MATLAB dimension). `dd_crit` reduces the per-draw criteria to one number:
  mean, median, or `midmean` (`dd_crit.m:57-64`).
* `'midmean'` never comes from a specification. `dd_searchmodel` replaces `'median'` by it in the
  search copy (`dd_searchmodel.m:16-23`): the geometric mean of the middle half of the per-draw
  criteria, a smooth stand-in for the median.
* `dd_measures` always reports values at the prior means as well (`DerrorFixed`, `information`,
  `avc`, `se`, ...), computed with a copy `Cf` in which every model has `stat = 'fixed'`
  (`dd_measures.m:11-16`).

### 1.3 Search draws and evaluation draws

All draws come from `dd_draws(C, nBayes, nRand, seed, method, nSim, nIS)`. The callers:

| Purpose | Call site | `nBayes` | `nRand` | `seed` | `nSim` | `nIS` |
|---|---|---|---|---|---|---|
| search (stage 1) | `dce_design.m:144`, on the search copy `Cs` | `BayesDraws` (128); for a Laplace surrogate capped at `PanelBayesDraws` (16) inside `dd_draws` | `RandomDraws` (128) | `Seed` | 0 | 0 |
| larger prior sample for Bayesian `mnl` models | `dce_design.m:277`, `:283` | `max(1024, 4*BayesDraws)`, or four times that | 1 | `Seed + 5437` | 0 | 0 |
| Laplace comparison of candidates and exchanges within blocks | `dce_design.m:360-364` | `BayesDraws` | `RandomDraws` | `Seed + 7331`, with `LaplaceDraws` multiplied by 8 | 0 | 0 |
| panel stage on the panel criterion itself | `dd_panelpolish.m:42` | `BayesDraws` (panel models are set to `stat = 'fixed'` first) | `RandomDraws` | `Seed` | `PanelRespondents` (500) | `PanelDraws` (32) if `PanelIntegration = 'importance'`, else 0 |
| confirmation sample of the panel stage | `dd_panelpolish.m:93` | same | same | `Seed + 4409` | `min(EvalPanelRespondents, 4*PanelRespondents)` | same |
| reported values at the prior means (`DRf`) | `dd_measures.m:16` | 1 (all models `fixed`) | `EvalRandomDraws` (1000) | `o.Seed + 1` | `EvalPanelRespondents` (8000) | `EvalPanelDraws` (128) if `'importance'`, else 0 |
| reported values over the prior (`DRe`) | `dd_measures.m:30` | `EvalBayesDraws` (2048); `rppanel`: at most `PanelBayesDraws` (16); `rp`: at most `4*PanelBayesDraws` | `EvalRandomDraws` | `o.Seed + 1` | see 1.4 | same as `DRf` |

`dce_design` calls `dd_measures` with two option sets: `o` for the reported values, and `oV` for
choices among candidate designs (`oV.Seed = o.Seed + 7331`, `oV.EvalPanelRespondents =
min(o.EvalPanelRespondents, 2000)`, and after the larger-prior-sample step `oV.EvalBayesDraws =
max(o.EvalBayesDraws, 8192)`; `dce_design.m:200-205`, `:301`). So the design is never chosen on
the sample that gives the reported numbers.

### 1.4 How `dd_measures` calls the others

1. `Cf` = `C` with every `stat = 'fixed'`. `nIS = EvalPanelDraws` if `PanelIntegration` is
   `'importance'`, else 0 (`dd_measures.m:11-15`).
2. `DRf = dd_draws(Cf, 1, EvalRandomDraws, Seed + 1, DrawType, EvalPanelRespondents, nIS)`.
3. Prior draws per model `nB(m)`: `EvalBayesDraws`, capped at `PanelBayesDraws` for `rppanel` and
   at `4*PanelBayesDraws` for `rp` (`dd_measures.m:18-25`).
4. Simulated respondents for the Bayesian pass: `nSim = EvalPanelRespondents`; if any model is
   `rppanel` with `nB(m) > 1`, `nSim = max(min(nSim, 2000), ceil(nSim / PanelBayesDraws))`
   (`dd_measures.m:26-29`). The same respondents are used for every prior draw.
5. `DRe = dd_draws(C, nB, EvalRandomDraws, Seed + 1, DrawType, nSim, nIS)`. Same seed as `DRf`,
   so `DRe(m).eta` equals `DRf(m).eta`.
6. `DRf(m).fill = DRe(m).fill = true` for every model (`dd_measures.m:31-34`). `fill` lets
   `dd_panelinfo` raise the number of importance draws per sequence when a block has few
   sequences (section 3.6).
7. Per model: `dd_designinfo(Cf, m, D, y, DRf(m), o)` gives the information at the prior means,
   the method text and the panel diagnostics `pdg`. From it: D-error, A-error, covariance,
   standard errors, t-ratios, S-estimates.
8. If the model's own `stat` is not `'fixed'`: `rsub = 1:DRe(m).R` (for `rppanel`
   `1:min(DRe(m).R, PanelBayesDraws)`, which changes nothing because `nB` was capped already),
   `Ie = dd_designinfo(C, m, D, y, DRe(m), o, rsub)`, then `dd_crit(Ie, Mm, 'd')` and `'a'` give
   the reported `Derror`, `Aerror` and the per-draw values for `bayes`.
9. `rsub` is the list of prior draws to evaluate. Inside `dd_designinfo` it subsets the draws
   for `mnl` and `rp` models and is the loop range for `rppanel` models.

### 1.5 Call graph

```
dd_measures -> dd_draws (twice) -> dd_betas, dd_beta0
            -> dd_designinfo -> dd_X
                             -> dd_rowinfo                      (mnl, rp)
                             -> dd_panelinfo -> dd_betas        (rppanel)
                                             -> dd_panelis      (importance sampling)
                             -> dd_logdet, dd_critgrad, dd_crit (pooled fallback, noise diagnostic)
            -> dd_crit -> dd_logdet, [dd_lapinfo when Mm.lap is set]
dce_design  -> dd_searchmodel, then dd_draws, then the search (dd_rowinfo, dd_crit, dd_critgrad)
            -> dd_lapdesign -> dd_rowinfo, dd_lapinfo
            -> dd_panelpolish -> dd_draws, dd_rowinfo, dd_panelinfo or dd_lapdesign, dd_crit
```

None of the files in this area appends to `C.notes`. Their diagnostics travel in the outputs
(`models(m).method`, `.panelIntegration`, `.bayes`, `.identified`) and are turned into text by
`dd_advice.m:231-248`, `:272-278` and `dce_report.m:51-55` (another area).

---

## 2. The draws structure `d = DR(m)`

`[DR, C] = dd_draws(C, nBayes, nRand, seed, method, nSim, nIS)` returns a `1-by-M` struct array
with one element per model, and a copy of `C` in which the Laplace surrogates have received
`lap.nOut` and `lap.t` (`dd_draws.m:61-62`).

### 2.1 Fields

| Field | MATLAB shape | Content | Present for |
|---|---|---|---|
| `R` | scalar | number of columns of `B`: prior draws; 1 when the priors are fixed or `stat = 'fixed'`. For a Laplace surrogate: prior draws times coefficient draws | all |
| `B` | `P-by-R` | coefficients for each prior draw. `mnl`: the coefficients. `rp`, `rppanel`: the means of the coefficients (for a lognormal one: the mean of the underlying normal). Surrogates: see below | all |
| `Sg` | `Pr-by-R` | spreads of the random coefficients for each prior draw, rows in the order of `ridx`. `[]` for a Laplace surrogate. `0-by-R` or `0-by-1` when `Pr = 0` | all |
| `Beta` | `1-by-R` cell, each `P-by-Rr` | individual coefficients for prior draw `r` and every column of `eta` | `rp`, `rppanel`; `{}` otherwise |
| `dmu` | `1-by-R` cell, each `P-by-Rr` | derivative of `Beta` with respect to the mean of the same coefficient | same |
| `dsig` | `1-by-R` cell, each `Pr-by-Rr` | derivative of the random coefficients with respect to their spreads | same |
| `eta` | `Pr-by-Rr` | standardised random-coefficient draws, `Rr = nRand` | `rp`, `rppanel`; `[]` otherwise |
| `etaSim` | `Pr-by-nSim` | standardised coefficients of the simulated respondents | `rppanel` with `nSim > 0`; `[]` otherwise |
| `uSim` | `nSim-by-S` | uniform numbers that decide the simulated choices, one column per design row | same |
| `zIS` | `Pr-by-2^17-by-2` | two pools of independent standard normal numbers for `dd_panelis` | `rppanel` with `nIS > 0`; `[]` otherwise |
| `nIS` | scalar | draws per choice sequence and per pool: `max(8, 2*floor(nIS/4))`, half of the option value (`dd_draws.m:93`); 0 when unused | all |
| `fill` | logical | `false` from `dd_draws`; `dd_measures` sets it to `true` | all |

There are no other fields (`dd_draws.m:29`, `:35-36`). The header comment of `dd_draws.m` does not
mention `eta` and `fill`.

What `B` holds for the two surrogates of a panel model made by `dd_searchmodel`:

* Laplace surrogate (`Mm.lap` not empty, `Mm.type = 'mnl'`): `B` is `P-by-(nOut*nInner)`,
  coefficient vectors of individual respondents, `nOut = ` prior draws, `nInner =
  2*ceil(LaplaceDraws/2)`. Column `c` (1-based) belongs to prior draw `mod(c-1, nOut) + 1` and to
  coefficient draw `floor((c-1)/nOut) + 1`: the prior draw varies fastest (`dd_draws.m:56-70`).
  `R = nOut*nInner`, `Sg = []`.
* `mnl` surrogate with a lognormal coefficient (`Mm.type = 'mnl'`, `any(Mm.rdist == 2)`,
  `Mm.lap` empty): the rows of `B` that belong to lognormal coefficients hold
  `rsign*exp(prior draw)`, the coefficient itself (its median), not the mean of the underlying
  normal (`dd_draws.m:71-76`, `dd_beta0`).

### 2.2 Generation, step by step

For model number `m` (1-based) and the argument `seed`, five independent streams are used. Each is
seeded on its own, so the order of the calls does not matter.

| Stream | Seed | Generator | Shape drawn | Becomes |
|---|---|---|---|---|
| prior | `seed + 7919*m` | `uniformPoints` | `R-by-nd` | `B`, `Sg` |
| coefficients | `seed + 104729*m + 1` | `uniformPoints` | `nRand-by-Pr` (Laplace surrogate: `ceil(nIn/2)-by-Pr`) | `eta` |
| respondents | `seed + 15485863*m + 2` | `uniformPoints` | `nSim-by-Pr` | `etaSim` |
| choices | `mod(seed + 32452843*m + 3, 2^32 - 1)` | `RandStream('mt19937ar')`, `rand(rs, nSim, C.S)` | `nSim-by-S` | `uSim` |
| importance pools | `mod(seed + 49979687*m + 4, 2^32 - 1)` | `RandStream('mt19937ar')`, `randn(rz, Pr, 2^17, 2)` | `Pr-by-131072-by-2` | `zIS` |

Algorithm (`dd_draws.m:30-97`):

1. `ib = find(bdist > 0)`: coefficients with a Bayesian mean. `is = ridx(sdist(ridx) > 0)`:
   random coefficients with a Bayesian spread (indices into `1..P`). `nd = numel(ib) + numel(is)`.
2. Default: `R = 1`, `B = b0`, `Sg = s0(ridx)`.
3. If `nd > 0` and `stat` is not `'fixed'`: `R = nBayes(m)` (a scalar `nBayes` is repeated for
   all models, `:26-28`); for a Laplace surrogate `R = min(R, lap.nOutMax)` (`:39-41`).
   `u = uniformPoints(R, nd, seed + 7919*m, method)`. Column `i` of `u` gives the mean
   `ib(i)`; column `numel(ib) + i` gives the spread `is(i)`. So the dimensions of the point
   set are: Bayesian means in ascending coefficient order, then Bayesian spreads in ascending
   order.
   * `B(ib(i), :) = fromPrior(u(:, i)', bdist, ba, bb)`.
   * `Sg(is(i), :) = max(fromPrior(...sdist, sa, sb), 1e-8 * s0(is(i)))`: a spread never goes
     below `1e-8` times its prior mean (`:50`).
   * All other entries keep `b0` and `s0`. `d.Sg = Sg(ridx, :)`.
4. Laplace surrogate (`:56-70`): `eta = standardise(uniformPoints(ceil(nIn/2), Pr, seed +
   104729*m + 1, method))`, then `eta = [eta, -eta]` (antithetic pairs). `lap.nOut = R`,
   `lap.t = Sg .* lap.c` (`Pr-by-nOut`). For every prior draw `r`,
   `dd_betas(Mm, B(:, r), Sg(:, r), eta)` gives `P-by-nInner` coefficient vectors; they are
   stored in a `P-by-nOut-by-nInner` array and reshaped to `P-by-(nOut*nInner)`.
5. Else, `mnl` with a lognormal mark: `B = dd_beta0(Mm, B)`.
6. `rp` and `rppanel` (`:77-95`): `eta = standardise(uniformPoints(nRand, Pr, seed + 104729*m +
   1, method))`; `[Beta{r}, dmu{r}, dsig{r}] = dd_betas(Mm, B(:, r), Sg(:, r), eta)` for every
   `r`. The same `eta` serves all prior draws.
7. `rppanel` and `nSim > 0`: `etaSim` and `uSim` as in the table.
8. `rppanel` and `nIS > 0`: `zIS` as in the table, `d.nIS = max(8, 2*floor(nIS/4))`.

### 2.3 `uniformPoints(n, d, seed, method)` (`dd_draws.m:128-150`)

Returns `n-by-d` numbers in `(0, 1)`.

* `rs = RandStream('mt19937ar', 'Seed', mod(seed, 2^32 - 1))`. Note the modulus `2^32 - 1`.
* `d == 0`: returns `zeros(n, 0)`.
* Sobol branch, taken when `strcmpi(method, 'sobol')`, `sobolset` exists, the Statistics Toolbox
  licence is available and `d <= 1111`: `rs` is made the global stream (the previous one is
  restored afterwards, `:136-140`), `p = scramble(sobolset(d), 'MatousekAffineOwen')`,
  `u = net(p, n)`. `sobolset(d)` has `Skip = 0` and `Leap = 0`, so these are the first `n`
  points of the scrambled sequence. The scramble takes its random numbers from the global
  stream, that is from `rs`; how many it takes is internal to MATLAB.
* Halton branch, in every other case (also for `method = 'sobol'` without the toolbox or with
  `d > 1111`): `pr` = the first `d` primes (`primes(max(20, ceil(d*(log(d+1)+3)*1.3)))`, then
  `pr(1:d)`), and for `j = 1..d` in this order
  `u(:, j) = mod(radicalInverse((1:n)', pr(j)) + rand(rs), 1)`. That is the plain Halton
  sequence, indices `1..n` (the point 0 is skipped), no leap, no digit scrambling, with one
  uniform random shift per dimension (shift modulo 1).
* `radicalInverse(i, base)` (`:152-160`): `h = 0; f = 1/base; while any(i > 0): h = h +
  f*mod(i, base); i = floor(i/base); f = f/base`.
* Finally `u = min(max(u, 1e-10), 1 - 1e-10)` (`:149`).

`dd_options.m:88-96` lower-cases `DrawType`, accepts `'sobol'` and `'halton'` only, and rewrites
`'sobol'` to `'halton'` when the toolbox is missing, so the options stored with a result say what
was used. `DrawType` affects the prior draws, `eta`, the Laplace coefficient draws and `etaSim`.
`uSim` and `zIS` are always pseudo-random.

### 2.4 From uniform points to the distributions

There is no call to `norminv`. The normal quantile is always computed from `erfcinv`, which is
part of base MATLAB; the only toolbox-dependent step is the point set (2.3).

Prior distributions, `fromPrior(u, dist, a, b)` (`dd_draws.m:120-126`):

```
normal  (dist == 1):  x = a - b*sqrt(2)*erfcinv(2*u)      (= a + b * Phi^-1(u))
uniform (otherwise):  x = a + (b - a)*u
```

Standardised random-coefficient draws, `standardise(u, Mm)` (`dd_draws.m:100-118`), row `i` for
the random coefficient `ridx(i)` from column `i` of `u`:

```
normal, lognormal (1, 2):  eta = -sqrt(2)*erfcinv(2*u)            standard normal
uniform (3):               eta = 2*u - 1                           uniform on (-1, 1)
triangular (4):            eta = sqrt(2*u) - 1          if u < 0.5
                           eta = 1 - sqrt(2*(1 - u))    otherwise  symmetric triangular on (-1, 1)
```

The coefficient follows in `dd_betas`: `mean + spread*eta`, or `rsign*exp(mean + spread*eta)` for
a lognormal one. The spread of a uniform or triangular coefficient is therefore its half-range.

Antithetic draws exist in two places only: the coefficient draws of the Laplace surrogate
(`[eta, -eta]`, `dd_draws.m:60`) and the draws around the mode inside `dd_panelis` (section 3.7).
`eta`, `etaSim` and the prior draws are not antithetic.

### 2.5 Exchange format between MATLAB and Python

For reference tests MATLAB exports `DR(m)` and Python builds a `Draws` object from it. Advice:

* Export every array as a pair `shape` (the MATLAB `size`) and `data` (`A(:)'`, column-major),
  and write numbers with 17 significant digits. This avoids two properties of `jsonencode`:
  it writes a `P-by-1` and a `1-by-P` array as the same flat list and a `1-by-1` array as a
  bare number, and it writes `NaN`, `Inf` and `-Inf` all as `null`. In Python:
  `np.asarray(data).reshape(shape, order='F')`, then the transposition below. A MAT-file read with `scipy.io.loadmat` is an equally good container and
  is better for the pools.
* Transpositions to the Python layout:

  | MATLAB | Python |
  |---|---|
  | `B(P, R)` | `B[R, P]` = `B.T` |
  | `Sg(Pr, R)` | `Sg[R, Pr]` |
  | `eta(Pr, Rr)`, `etaSim(Pr, nSim)` | `eta[Rr, Pr]`, `etaSim[nSim, Pr]` |
  | `uSim(nSim, S)` | `uSim[nSim, S]` (unchanged) |
  | `zIS(Pr, M, 2)` | `zIS[2, M, Pr]` = `np.transpose(z, (2, 1, 0))` |
  | `Beta{r}(P, Rr)`, `dmu{r}`, `dsig{r}(Pr, Rr)` | `Beta[R, Rr, P]`, `dmu[R, Rr, P]`, `dsig[R, Rr, Pr]` |
  | `lap.t(Pr, nOut)` | `lap.t[nOut, Pr]` |

  The Laplace `B(P, nOut*nInner)` becomes `B[nOut*nInner, P]` by a plain transpose; the row
  index is then `r + nOut*k` (0-based prior draw `r`, coefficient draw `k`), which is what
  `dd_lapinfo` assumes.
* `Beta`, `dmu`, `dsig` need not be exported: they are a deterministic function of `B`, `Sg`,
  `eta` (`dd_betas`). Export them once for a small case to test `betas`.
* The pools `zIS` are large (`2 * 131072 * Pr` numbers). For reference cases build the draws
  struct by hand in MATLAB with a small pool (for example `randn(rs, Pr, 4096, 2)`): both
  `dd_panelinfo` and `dd_panelis` take the pool size from `size(zIS, 2)`.
* For the Laplace surrogate export `C.model(m).lap` (`units, c, t, nOut, nIn, nOutMax`) from the
  second output of `dd_draws`, together with `B`.

### 2.6 Python's own generator

For production the Python package draws its own numbers. What must be preserved, and what need
not be:

* Preserve: the structure (fields, shapes), the transformations of 2.4, the clipping to
  `[1e-10, 1 - 1e-10]`, the floor `1e-8*s0` of a drawn spread, the antithetic pairs of the
  Laplace draws, the dimension order of the prior point set, `nIS = max(8, 2*floor(nIS/4))`,
  two pools (`2^17` points each in MATLAB; in production the size is free, see section 7,
  item 2), and full determinism given `(seed, model number, stream)`.
* The draws of a model must not depend on the other models (in MATLAB they depend on `m` only
  through the seed).
* The pools `zIS` and `uSim` must be pseudo-random and independent. Do not use a
  quasi-random set for `zIS`: the noise correction of `dd_panelis` relies on two independent
  sets, and the antithetic pairs are formed there.
* Suggested streams: `np.random.Generator(np.random.PCG64(np.random.SeedSequence([seed, m + 1,
  k])))` with `k = 1` prior, `2` coefficients, `3` respondents, `4` choices, `5` pools, where
  `seed` is the integer that MATLAB passes (`Seed`, `Seed + 1`, `Seed + 7331`, ...), so the
  seed offsets of the callers keep their meaning.
* Sobol points: `scipy.stats.qmc.Sobol(d, scramble=True, seed=gen).random(n)` (SciPy names
  the keyword `rng` in recent versions). SciPy warns when `n` is not a power of two
  (`EvalRandomDraws = 1000`, `PanelRespondents = 500`, `EvalPanelRespondents = 8000`); filter
  that warning. `d = 0` must return an `[n, 0]` array without calling SciPy.
* Halton points: `scipy.stats.qmc.Halton(d, scramble=True, seed=gen).random(n)`.
* `Phi^-1(u)`: `scipy.special.ndtri(u)` or `-sqrt(2)*scipy.special.erfcinv(2*u)`.

The Python numbers will differ from MATLAB's, so every result that depends on draws is only
statistically equivalent unless the MATLAB draws are imported (section 6).

Optional exact replication of parts of the MATLAB generator (to be confirmed on the first
export, not relied on blindly): `RandStream('mt19937ar', 'Seed', s)` with `rand` is the standard
Mersenne Twister with 53-bit output, the same as `numpy.random.RandomState(s).random_sample`,
for `s > 0` (MATLAB treats the seed 0 as 5489). MATLAB fills matrices column by column, so
`rand(rs, nSim, S)` should equal `RandomState(s).random_sample((S, nSim)).T`. With that, the
whole Halton branch (shifts and radical inverse, written with the same floating-point loop) and
`uSim` can be reproduced. `randn` (ziggurat) and the Sobol scramble cannot.

---

## 3. File by file

Unless a subsection says otherwise, a function reads no option, uses no random numbers, raises
no error and writes no note. The only error raised in this whole area is `dce:panel:draws`
(section 3.6).

### 3.1 `dd_draws.m`

Purpose: all random inputs of the information functions, for every model at once.

Signature: `[DR, C] = dd_draws(C, nBayes, nRand, seed, method, nSim, nIS)`.

| Input | Meaning | Default |
|---|---|---|
| `C` | compiled specification (or the search copy from `dd_searchmodel`) | |
| `nBayes` | prior draws, scalar or one per model | |
| `nRand` | random-coefficient draws `Rr` | |
| `seed` | non-negative integer | |
| `method` | `'sobol'` or `'halton'` | `'sobol'` when missing or empty (`:17-19`) |
| `nSim` | simulated respondents (panel models) | 0 (`:20-22`) |
| `nIS` | importance draws per choice sequence, both pools together | 0 (`:23-25`) |

Outputs: `DR` (section 2) and `C` with `C.model(m).lap.nOut` and `.lap.t` set for Laplace
surrogates. A model's `lap.t` belongs to the draws it was made with: `dce_design` keeps the pairs
`(Cs, DR)` and `(CL, DRL)` together, and the port must do the same.

Fields of the model that are read: `bdist, ba, bb, b0, sdist, sa, sb, s0, ridx, rdist, rsign, P,
Pr, stat, type, lap` and `C.M`, `C.S`. Options: none directly; the callers pass the option values
listed in 1.3. Random numbers: section 2.2. The algorithm is section 2.2 to 2.4.

Details worth keeping:

* `rp` or `rppanel` with `Pr = 0` (every entry of `random` is `'fixed'`) works: `eta` is
  `0-by-nRand`, every column of `Beta{r}` equals the means. `zIS` is then empty
  (`0-by-131072-by-2`), so `dd_panelinfo` silently takes the `'prior'` path.
* Memory: `Beta`, `dmu`, `dsig` are stored for every prior draw (`R * Rr * (2P + Pr)` numbers).

### 3.2 `dd_betas.m`

Purpose: individual coefficients of a mixed logit and their derivatives with respect to the
parameters.

Signature: `[Beta, dmu, dsig] = dd_betas(Mm, mu, sg, eta)`; `mu` `P-by-1` means, `sg` `Pr-by-1`
spreads (order of `ridx`), `eta` `Pr-by-Rr`. Outputs `Beta` `P-by-Rr`, `dmu` `P-by-Rr`
(`dBeta_p/dmean_p`), `dsig` `Pr-by-Rr` (`dBeta_ridx(i)/dspread_i`).

```
not random (p not in ridx):        Beta_p = mu_p                      dmu_p = 1
normal, uniform, triangular:       Beta_p = mu_p + sg_i*eta_i         dmu_p = 1   dsig_i = eta_i
lognormal (rdist(p) == 2):         e = rsign_p*exp(mu_p + sg_i*eta_i)
                                   Beta_p = e                         dmu_p = e   dsig_i = e*eta_i
```

(`dd_betas.m:9-24`.) Reads `Mm.P, Mm.Pr, Mm.ridx, Mm.rdist, Mm.rsign`. `Rr = size(eta, 2)`, also
when `Pr = 0`. It is called with the search surrogate too, whose `type` is `'mnl'` but whose
`ridx` and `rdist` are those of the panel model (`dd_draws.m:66`).

### 3.3 `dd_beta0.m`

Purpose: one representative coefficient vector. `b = dd_beta0(Mm)` returns `b0` with the rows of
lognormal coefficients replaced by `rsign*exp(b0)` (the median of the coefficient).
`b = dd_beta0(Mm, B)` does the same to every column of `B` (`P-by-R`) (`dd_beta0.m:19-25`).
Used in this area by `dd_draws.m:75`; elsewhere by the dominance ranking, `maxProb`, blocking
and `dce_simulate`.

### 3.4 `dd_rowinfo.m`

Purpose: Fisher information that one respondent contributes by answering each of `n` tasks, for
every prior draw.

Signature: `I = dd_rowinfo(Mm, X, d)`. `X` is `J-by-P-by-n` (from `dd_X`); `d` is a draws struct;
for the `mnl` branch only `d.R` and `d.B` are read, so callers also pass
`struct('R', 1, 'B', b)`. Output `I`: `Pt-by-Pt-by-n-by-R` (`P-by-P-by-n-by-R` in the `mnl`
branch, also for a Laplace surrogate whose `Pt` is larger).

`mnl` branch (`:16-29`), for task `s` and prior draw `r` with `b = d.B(:, r)`:

```
V_j = x_j' b,  p_j = exp(V_j - max V) / sum_k exp(V_k - max V),  xbar = sum_j p_j x_j
Z_j = sqrt(p_j) * (x_j - xbar)            (row j of a J-by-P matrix)
I   = Z' Z = sum_j p_j (x_j - xbar)(x_j - xbar)'
```

If the model marks lognormal coefficients (`ln = Mm.rdist == 2`, only possible for the two
surrogates), column `k` of `Z` is multiplied by `g_k = d.B(k, r)` for `k` in `ln` and by 1
otherwise (`:23-28`). The information is then that of the mean of the underlying normal, because
`dV/dm = b*x`.

`rp` branch (`:31-43`), for prior draw `r`, with `Beta = d.Beta{r}` and draws `q = 1..Rr`:

```
p_j(q)   = logit probability at Beta(:, q)
G0_jk(q) = p_j(q) * (x_jk - xbar_k(q))                        d p_j / d beta_k
Gm_jk    = mean_q G0_jk(q) * dmu_k(q)                         J-by-P
Gs_ji    = mean_q G0_j,ridx(i)(q) * dsig_i(q)                 J-by-Pr
Pbar_j   = mean_q p_j(q)
Z        = [Gm, Gs] ./ sqrt(Pbar)                             J-by-Pt
I        = Z' Z = sum_j g_j g_j' / Pbar_j
```

The `rppanel` type also takes this branch (it is the "additive surrogate" of the comment at
`:11`); the real panel information is in `dd_panelinfo`.

If `J < 2` the result is set to zero (`:45-47`). There is no guard against `Pbar_j = 0`.

numpy sketch (`X[n, J, P]`, `B[R, P]`, result `[n, R, P, P]`):

```
V = np.einsum('njp,rp->nrj', X, B); V -= V.max(-1, keepdims=True)
p = np.exp(V); p /= p.sum(-1, keepdims=True)
xbar = np.einsum('nrj,njp->nrp', p, X)
Z = np.sqrt(p)[..., None] * (X[:, None] - xbar[:, :, None])      # [n, R, J, P]
I = Z.swapaxes(-1, -2) @ Z
```

The intermediate arrays have `n*R*J*P` (mnl) or `n*Rr*J*P` (rp) elements; the MATLAB callers
chunk over tasks (`dd_designinfo.m:28-32`).

### 3.5 `dd_designinfo.m`

Purpose: information of a whole design for one model, one matrix per prior draw; for a panel
model also the diagnostics of the integration.

Signature: `[It, how, pdg] = dd_designinfo(C, m, D, y, d, o, rsub)`.

| Input | Meaning |
|---|---|
| `C`, `m` | compiled specification and model number |
| `D` | `S-by-K` level indices |
| `y` | block of each row (`S-by-1`), or `[]` |
| `d` | `DR(m)` |
| `o` | options; only `o.PanelExactMax` (default 5000) is read |
| `rsub` | optional list of prior draws; default `1:d.R` (`:18-20`) |

Outputs: `It` `Pt-by-Pt-by-1-by-numel(rsub)`; `how` text; `pdg` struct (`[]` unless `rppanel`).

`mnl` and `rp` (`:22-37`): if `numel(rsub) < d.R` the draws are subset with `subDraws`
(`B`, `Sg`, and the cells `Beta`, `dmu`, `dsig`; `:136-145`; the same helper is duplicated in
`dd_candidates.m:69-78`). `It` is the sum of `dd_rowinfo` over tasks, computed in chunks of
`max(1, floor(2e7/(d.R*Pt^2)))` tasks. `how = 'analytical'` for `mnl`,
`'simulated probabilities'` for `rp`. For a Laplace surrogate the result is the summed
multinomial-logit information `P-by-P-by-1-by-R`; `dd_crit` applies `dd_lapinfo` to it.

`rppanel` (`:38-90`):

1. Groups of rows that one respondent answers: with `C.panelUnit == 'block'` and `y` not empty,
   one group per value of `unique(y)` in ascending order, each `find(y == b)` (rows ascending);
   otherwise one group with all rows (`:38-42`). The order of the rows inside a group is the
   order of the tasks in `dd_panelinfo`, which fixes the numbering of the choice sequences and
   with it the importance draws each sequence gets.
2. For every `i` (prior draw `rsub(i)`) and group `g`:
   `[Ib, meth, dg] = dd_panelinfo(Mm, X(:, :, groups{g}), d, rsub(i), o.PanelExactMax)`;
   `It(:, :, 1, i) += Ib`. With importance sampling (`dg` not empty) also collect `dg.ess`,
   `dg.noise`, `Ipool(:, :, i) += dg.pooled`, and for `i == 1` only `perSet(g) = dg.draws` and
   the parts `{S, wy, exact}` of every block (`:51-65`).
3. Pooled fallback (`:66-71`): if importance sampling was used and
   `dd_logdet(It(:, :, 1, i), Mm.xs)` is not finite while `dd_logdet(Ipool(:, :, i), Mm.xs)`
   is, then `It(:, :, 1, i) = Ipool(:, :, i)` and `pooled = true`. The flag is not reset for
   later draws.
4. `pdg = struct('integration', 'prior', 'tasks', <largest group size>, 'ess', NaN, 'noise',
   NaN, 'pooled', false, 'se', NaN)`. With importance sampling: `integration = 'importance'`,
   `drawsPerSetByBlock = perSet` (a field that exists only in this case), `ess = mean(ess)`
   (over blocks and prior draws), `noise = max(noise)`, `pooled`, and, if there are parts and
   no draw was pooled, `se = simulationError(It(:, :, 1, 1), Mm, parts)` (`:73-83`). The `se`
   always describes the first prior draw in `rsub`.
5. `how` (`:84-90`): `'exact over choice sequences'` if every call was exact;
   `sprintf('%d simulated respondents', size(d.etaSim, 2))` if every call was simulated;
   otherwise `sprintf('exact or %d simulated respondents, by block', size(d.etaSim, 2))`.
   The self-test compares these strings (`dce_selftest.m:471`, `:479`).

`simulationError(I, Mm, parts)` (`:93-134`): a heuristic relative standard error of the D-error
at the first prior draw.

```
G = dd_critgrad(I, Mm, 'd')        Pt-by-Pt, derivative of the D-error with respect to I
D = dd_crit(I, Mm, 'd')
if G is empty or D is not finite: se = NaN
for every block b, with SA = S(:, :, 1), SB = S(:, :, 2) (Pt-by-n scores from the two pools):
    all sequences listed (exact):
        t_y = ((SA_y + SB_y)/2)' G (SA_y - SB_y)
        v  += sum_y wy_y^2 * t_y^2
    simulated respondents:
        cb_i = SA_i' G SB_i                      1-by-n, respondent i
        c = cb for the first such block, c = c + cb for later ones with the same n
            (different n: v += var(cb)/numel(cb); cannot happen, see section 7)
if c is not empty: v += var(c)/numel(c)          var with the n - 1 divisor
se = sqrt(v) / D
```

The comment at `:94-104` gives the reasoning: for listed sequences only the integral over the
coefficients is simulated, and the two pools differ by that error; for simulated respondents
the D-error is, to first order, a mean over respondents (the same respondents answer every
block, so their contributions are added over blocks before the variance is taken). It leaves out
the noise in the sequence weights and the dependence from reused pool points.

### 3.6 `dd_panelinfo.m`

Purpose: expected Fisher information of one respondent of a panel mixed logit who answers the
`T` tasks in `X`:

```
I = E_y[ s(y) s(y)' ],   s(y) = d log L(y) / d theta,   L(y) = E_beta[ prod_t p_t,y_t(beta) ]
```

Signature: `[I, method, dg] = dd_panelinfo(Mm, X, d, r, exactMax)`. `X` `J-by-P-by-T`; `d` draws;
`r` index of the prior draw (a column of `d.B`, `d.Sg`, an element of `d.Beta`); `exactMax` =
`PanelExactMax`. Outputs: `I` `Pt-by-Pt`; `method` `'exact'` or `'simulated'`; `dg` diagnostics
(importance sampling only, otherwise `[]`).

Choice sequences `Y` (`n-by-T`, values `1..J`):

* Exact, when `J^T <= exactMax` (`:23-31`): `n = J^T`, and for `idx = 0..n-1`
  `Y(idx+1, t) = mod(floor(idx / J^(t-1)), J) + 1`. The first task varies fastest: sequence
  number `idx` is the base-`J` number whose least significant digit is the choice in task 1.
* Simulated (`:32-45`): if `d.etaSim` is empty, error `dce:panel:draws` with the message
  `Simulated respondents are required for this panel evaluation (set PanelRespondents and
  EvalPanelRespondents > 0).` Otherwise `n = nSim`; `BetaS = dd_betas(Mm, d.B(:, r), d.Sg(:, r),
  d.etaSim)`; logit probabilities of every task for every respondent; cumulative sums over the
  alternatives; `Y(i, t) = 1 + #{ j < J : uSim(i, t) > cum_j(i, t) }` (strict inequality).
  Only the first `T` columns of `uSim` are used, whatever the block (`:43`), and the same
  respondents (`etaSim`) answer every block and every prior draw.

Importance sampling (`:47-59`), when `d.zIS` exists and is not empty:

```
nIS = d.nIS
if exact and d.fill is true:
    nIS = max(nIS, min(2048, 2*floor(size(d.zIS, 2) / n / 2)))
[I, dg, Sc] = dd_panelis(Mm, X, d.B(:, r), d.Sg(:, r), Y, exact, d.zIS, nIS, 0.8)
dg.S = Sc;  dg.exact = exact;  dg.draws = nIS
```

With `fill` and few sequences the whole pool is shared out (up to 2048 points per sequence and
pool), never less than what was asked for (`dce_selftest.m:1450-1452` checks that).

Same draws for all sequences, `'prior'` (`:61-97`), with `Beta = d.Beta{r}` (`P-by-Rr`):

```
p_tj(q)   logit probabilities at Beta(:, q);  lp = log(max(p, realmin))
Bsum_k(q) = sum_t sum_j p_tj(q) x_tjk                       P-by-Rr
for sequence y:
    W_q(y) = exp( sum_t lp_t,y_t(q) )                       probability of y given draw q
    A_k(y) = sum_t x_t,y_t,k                                attributes of the chosen alternatives
    L(y)   = mean_q W_q(y)
    dL/dmean_k   = (1/Rr) sum_q W_q(y) (A_k(y) - Bsum_k(q)) dmu_k(q)
    dL/dspread_i = (1/Rr) sum_q W_q(y) (A_ridx(i)(y) - Bsum_ridx(i)(q)) dsig_i(q)
exact:      I = sum_y dL(y) dL(y)' / L(y)
simulated:  I = (1/n) sum_i s_i s_i',  s_i = dL(y_i) / L(y_i)
```

Sequences are processed in chunks of `max(1, floor(4e6/Rr))` (`:76`). In matrix form
(`:86-90`): `W` is `nc-by-Rr`, `dLm = (A .* (W*dmu') - W*(dmu .* Bsum)') / Rr`,
`dLs = (A(:, ridx) .* (W*dsig') - W*(dsig .* Bsum(ridx, :))') / Rr`.

With the exact sequences this is the exact information of the simulated model (the model in
which the population is the `Rr` draws); the self-test confirms it against a numerical Hessian
to `1e-4` (`dce_selftest.m:146-151`). With more than a few tasks per respondent the plain
simulation overstates the information unless `Rr` is very large (`dce_selftest.m:174-192`),
which is why importance sampling is the default.

### 3.7 `dd_panelis.m`

Purpose: the information of one respondent of a panel mixed logit, with the integral over the
coefficients computed separately for every choice sequence by importance sampling around the
mode of that sequence, with control variates, antithetic pairs, a jackknife for the ratio bias
and a noise correction from two independent sets of draws.

Signature: `[I, dg, S] = dd_panelis(Mm, X, mu, sg, Y, allSequences, Z, Rh, share)`.

| Input | Shape | Meaning |
|---|---|---|
| `X` | `J-by-P-by-T` | tasks of the respondent |
| `mu`, `sg` | `P-by-1`, `Pr-by-1` | means and spreads (one prior draw) |
| `Y` | `n-by-T` | choice sequences, values `1..J` |
| `allSequences` | logical | true: `Y` lists every sequence, weights are their probabilities; false: `n` simulated respondents, equal weights |
| `Z` | `Pr-by-M-by-2` | two pools of standard normal numbers |
| `Rh` | scalar | draws per sequence and pool |
| `share` | scalar | share drawn around the mode; the only caller passes 0.8 |

Outputs: `I` `Pt-by-Pt` (symmetric, not necessarily positive definite); `dg` with `ess`
(scalar), `noise` (scalar), `pooled` (`Pt-by-Pt` matrix), `wy` (`1-by-n`); `S`
`Pt-by-n-by-2`, the scores of the sequences from the two pools.

Setup (`:57-79`):

```
JT = J*T;  X2 = JT-by-P, row (t-1)*J + j holds x of alternative j in task t   (j fastest)
Xr = X2(:, ridx);  fix = the coefficients not in ridx;  v0 = X2(:, fix) * mu(fix)
rd = rdist(ridx);  rsg = rsign(ridx);  mur = mu(ridx)
sg = max(sg, 1e-8 * s0(ridx))
Rh = max(8, 2*floor(Rh/2))
R1 = max(4, 4*floor(min(Rh - 2, round(share*Rh)) / 4))     draws around the mode (multiple of 4)
R0 = Rh - R1                                               draws from the standard normal (even, >= 2)
h1 = [1 .. R1/4,  R1/2 + (1 .. R1/4),  R1 + (1 .. R0/2)]    one half of the draws, pairs kept together
h2 = the other draws
a1 = R1/Rh;  a0 = 1 - a1
```

Examples: `Rh = 8`: `R1 = 4, R0 = 4`; `Rh = 16`: `12, 4`; `Rh = 64`: `48, 16`; `Rh = 2048`:
`1636, 412`.

The coefficients are functions of a standard normal vector `z` (`zmap`, `:204-241`), one row per
random coefficient:

```
normal:      b = mur + sg*z                      db/dz = sg                         eta = z
lognormal:   b = rsg*exp(mur + sg*z)             db/dz = b*sg                       eta = z
uniform:     eta = erf(z/sqrt(2))                b = mur + sg*eta   db/dz = sg*2*phi(z)
triangular:  u = Phi(z) = 0.5*erfc(-z/sqrt(2)),  uc = 1 - Phi(z) = 0.5*erfc(z/sqrt(2))
             z <  0: eta = sqrt(2u) - 1,         deta/du = 1/sqrt(2*max(u, realmin))
             z >= 0: eta = 1 - sqrt(2uc),        deta/du = 1/sqrt(2*max(uc, realmin))
             b = mur + sg*eta                    db/dz = sg * deta/du * phi(z)
phi(z) = exp(-z^2/2)/sqrt(2*pi)
```

`probs` (`:243-252`): for coefficient vectors `b` (one column each), utilities
`v0 + Xr*b`, logit probabilities `p` of every alternative of every task (`JT-by-m`) and the
log-probability of the sequence `lw = sum(Ych .* log(max(p, realmin)))`, `Ych` being the
`JT-by-m` indicator of the chosen alternatives.

The sequences are processed in chunks of `max(1, floor(3e6/(JT*Rh)))` (`:84`). For a chunk of
`nc` sequences:

Step 1, mode of the density of `z` given the sequence, `f(z) = lw(z) - z'z/2`, by damped Newton
steps (`:92-122`):

```
z = 0
repeat at most 15 times:
    g = (db/dz) .* (Xr' (Ych - p)) - z                                     Pr-by-nc
    H = D * [ sum_t Xr_t' (diag(p_t) - p_t p_t') Xr_t ] * D + I_Pr,  D = diag(db/dz)   (gnhess, :254-265)
    step = H \ g
    t = 1 for every sequence
    for h = 1..8:
        zn = z + t .* step;  fn = f(zn);  ok = fn >= f - 1e-10
        if all ok: stop;  else halve t for the sequences that are not ok
    moved = max over the ok sequences and coefficients of |t .* step|
    the ok sequences move to zn (z, db/dz, eta, p, f updated); the others stay
    stop when moved < 1e-5
```

`H` leaves out the term with the second derivative of `b(z)`: it is exact for normal
coefficients and positive definite always. Both stopping tests look at the whole chunk: every
sequence of a chunk takes Newton steps until the slowest one has converged. A sequence whose
eight trial steps all fail does not move in that iteration.

Step 2, quantities at the mode `m` (`:124-138`):

```
g0  = X2' (Ych - p)                                    P-by-nc    d log prod p / d beta
Hpr = sum_t X_t' (diag(p_t) - p_t p_t') Xr_t           P-by-Pr    minus d g / d beta_random
H   = D * Hpr(ridx, :) * D + I_Pr,   H = Lc Lc'  (pchol, lower triangular),  ld = log det H
Ci  = inv(Lc'),   Vz = Ci Ci' = inv(H)                 Laplace covariance of z
BV  = (-Hpr * D) * Vz                                  P-by-Pr    (d g / d z) * Vz
```

`pchol` (`:267-291`) is an ordinary Cholesky factorisation vectorised over pages, with every
pivot floored at `1e-12` before the square root; the floor never acts because `H >= I`.

Step 3, the draws (`:140-151`). Sequence number `i` (1-based position in `Y`, counted over all
chunks) uses the pool columns `mod((i-1)*Rh + (0..Rh-1), M) + 1` of both pools, `M =
size(Z, 2)`; the pool wraps around when `n*Rh > M`. For pool `k = 1, 2`, with `E` the
`Pr-by-Rh` points of the sequence:

```
EL = [E(:, 1:R1/2), -E(:, 1:R1/2)]           antithetic pairs; the points R1/2+1 .. R1 are not used
zL = m + Ci * EL                             R1 draws from N(m, Vz)
z0 = E(:, R1+1 : Rh)                         R0 draws from N(0, I)
zz = [zL, z0]
quad = (z - m)' H (z - m)                    = sum(EL.^2) for zL,  = |Lc' (z0 - m)|^2 for z0
tq = ld/2 - quad/2 + z'z/2                   log( N(z; m, Vz) / N(z; 0, I) )
```

Step 4, the integrand `A` (`Pt-by-Rh` per sequence) (`:152-172`). At each draw: `b(z)`, `p`,
`lw`, `G = X2' (Ych - p)` (`P`), `dU = (db/dz)(z) .* G(ridx) - z` (`Pr`; this is `u - z` with
`u = d lw / dz`), `c = Vz * dU`.

```
every coefficient k = 1..P:              A_k = G_k + (BV * dU)_k
random coefficient i, normal or lognormal (p = ridx(i)); these overwrite A_p:
    A_p     = (z_i + c_i) / sg_i
    A_(P+i) = (z_i^2 + Vz_ii + (z_i + m_i) c_i - 1) / sg_i
random coefficient i, uniform or triangular (A_p keeps the general form):
    A_(P+i) = eta_i(z) * G_p + ((db_i/dz_i)(m) / sg_i) * g0_p * c_i + eta_i(m) * (A_p - G_p)
```

Without the terms in `c` these are the plain score integrands (`g_k` for a mean, `z_i/sg_i` for
the mean and `(z_i^2 - 1)/sg_i` for the spread of a normal coefficient, `eta_i g_p` for the
spread of a uniform or triangular one). The terms in `c` are control variates with posterior
expectation zero (integration by parts, `:30-38`): they make the integrand constant when the
density of `z` given the sequence is exactly normal.

Step 5, weights and the score of the sequence (`:173-185`):

```
lwt = lw - log(a1*exp(tq) + a0)              computed as lw - tm - log(a1*exp(tq - tm) + a0*exp(-tm)), tm = max(tq, 0)
mx = max over the draws of lwt;  w = exp(lwt - mx);  sw = sum(w)
g1 = sum over h1 of A .* w;  g2 = sum over h2 of A .* w;  sw1 = sum over h1 of w
s  = 2*(g1 + g2)/sw - 0.5*(g1/sw1 + g2/(sw - sw1))          jackknife over the two halves
S(:, i, k) = s
Lh(k, i)   = exp(mx) * sw / Rh                              estimate of L(y_i)
essSum    += (sw^2 / sum(w.^2)) / Rh                         effective share of the draws
```

The proposal is the mixture `a1*N(m, Vz) + a0*N(0, I)`; the second component keeps the weights
bounded.

Step 6, after all chunks (`:189-201`):

```
wy = mean over the two pools of Lh, normalised to sum 1      (allSequences)
wy = 1/n                                                     (simulated respondents)
I  = sum_y wy_y * SA_y SB_y',  then I = (I + I')/2           noise-corrected estimate
Sm = (SA + SB)/2;  Ip = sum_y wy_y * Sm_y Sm_y'              pooled estimate
dg.ess    = essSum / (2n)
dg.noise  = (trace(Ip) - trace(I)) / max(trace(I), realmin)
dg.pooled = Ip
dg.wy     = wy
```

Why two pools: the errors of `SA_y` and `SB_y` are independent, so the expectation of
`SA_y SB_y'` is `s_y s_y'` without the variance of the simulation noise, which an outer product
of one estimate with itself would contain. `Ip - I = (1/4) sum_y wy_y (SA_y - SB_y)(SA_y -
SB_y)'`, so `noise >= 0` whenever `trace(I) > 0`. `I` is a difference and can have a negative
eigenvalue, mainly for a single block whose information is singular by itself; callers sum the
blocks first and fall back on `Ip` (section 3.5, step 3).

numpy shapes: `X2[T*J, P]` is `X.reshape(T*J, P)` of `X[T, J, P]` (same row order); chunk arrays
`z[nc, Pr]`, `Ych[nc, T*J]`, `H[nc, Pr, Pr]`, draws `E[nc, Rh, Pr]` taken as
`zIS[k][cols]` with `cols[i, d] = (i*Rh + d) % M` for the 0-based sequence number `i`,
`A[nc, Rh, Pt]`, `S[2, n, Pt]`. Index sets 0-based: `h1 = [0, R1/4) + [R1/2, R1/2 + R1/4) +
[R1, R1 + R0/2)`.

### 3.8 `dd_panelpolish.m`

Purpose: improve a blocked design by exchanging the levels of two tasks of the same block in
one column, on an objective that contains the panel information per respondent, either the
panel criterion itself at the prior means or its Laplace approximation.

Signature: `[D, st] = dd_panelpolish(C, D, y, o, scale, Cs, DRs)`.

| Input | Meaning |
|---|---|
| `C` | compiled specification (the real models) |
| `D`, `y` | design (`S-by-K` level indices) and the block of each row |
| `o` | options |
| `scale` | one positive number per model; the objective is `sum over active m of w(m)*f(m)/scale(m)` |
| `Cs`, `DRs` | optional: Laplace search copy and its draws (`dd_searchmodel`, `dd_draws`). Given: Laplace mode |

Outputs: the improved `D`, and `st` with `passes, moves, evaluations, before, after` (criteria of
all models, `1-by-M`, on the sample that decides), `timedOut`, `confirmed`.

Options read: `BayesDraws, RandomDraws, Seed, DrawType, PanelRespondents, PanelDraws,
PanelIntegration, EvalPanelRespondents, PanelExactMax, PanelPolish, MaxPasses, deadline`
(`deadline = now + MaxTime`, `dd_options.m:148`).

Algorithm:

1. `act = find(C.w > 0)`. `Cp = C` with `stat = 'fixed'` for every active `rppanel` model
   (`:27-36`). Laplace mode: `Cp = Cs`, `DR = DRs`. Otherwise
   `DR = dd_draws(Cp, BayesDraws, RandomDraws, Seed, DrawType, PanelRespondents, PanelDraws *
   (PanelIntegration is 'importance'))` (`:37-44`).
2. `blocks = unique(y)`, `rowsOf{b}`. Respondent groups: the blocks when `panelUnit = 'block'`,
   else one group with all rows (`:45-58`). Exchanges are always within blocks.
3. Start values (`:60-81`). Panel models: `Ig{m}(:, :, g, :) = groupInfo(m, X of group g)`,
   `It{m} = sum over g`. Other models: `Is{m} = dd_rowinfo(...)` per task, `It{m} = sum`.
   `f(m) = critOf(m, It{m})`, `obj = sum(w .* f ./ scale)` over the active models.
   * `groupInfo` (`:232-239`): Laplace mode `dd_lapdesign(Cp.model(m), Xg, DR(m),
     {1:size(Xg, 3)})`; otherwise `dd_panelinfo(Cp.model(m), Xg, DR(m), 1, PanelExactMax)`
     (prior draw 1, that is the prior means).
   * `critOf` (`:241-245`): `dd_crit(I, Mc, C.criterion)` with `Mc = Cp.model(m)` and
     `Mc.lap = []`, because `I` already is the information of means and spreads.
4. Confirmation sample (`:83-107`): `nConfirm = min(EvalPanelRespondents, 4*PanelRespondents)`;
   `confirm` is true when not in Laplace mode, there is a panel model, `nConfirm >
   PanelRespondents`, and some group has `J^(tasks) > PanelExactMax` (its sequences are
   simulated). Then `DRc = dd_draws(..., Seed + 4409, ..., nConfirm, ...)` and the panel
   criteria `fc(m)` are computed on it; for the other models `fc = f`.
5. `st.before = st.after = fc'`. If any active `f` or `fc` is not finite, return the design
   unchanged (`:108-111`).
6. `rs = RandStream('mrg32k3a', 'Seed', o.Seed)`, `rs.Substream = 9001` (`:112-113`).
   `maxPass = PanelPolish`, or `MaxPasses` in Laplace mode (`:115-118`).
7. For each pass: for each block in `randperm(rs, number of blocks)`, skipping blocks with
   fewer than two rows; pairs `(i1, i2)` from `find(triu(true(nb), 1))`; for each column `k` in
   `randperm(rs, K)`; for each pair in `randperm(rs, number of pairs)` (`:119-131`):
   * skip if the two rows have the same level in column `k`;
   * `Dn` = `D` with the two levels exchanged; skip if `dd_rowok(C, Dn([s1 s2], :))` fails for
     either row or `dd_dups(C, Dn)` finds a repeated task (`:133-141`);
   * for each active model whose utility uses column `k` (`Mm.colTerms{k}` not empty):
     recompute `X` of the two rows; panel model: recompute the information of the group of
     `s1` and `Itn = It - Ig(:, :, g, :) + new`; other model: `Itn = It - Is(s1) - Is(s2) +
     sum(new)`; `fn(m) = critOf(m, Itn)` (`:142-163`);
   * `st.evaluations += 1`; `objn = sum(w .* fn ./ scale)`; reject unless
     `objn < obj*(1 - 1e-9)` (`:164-168`);
   * with `confirm`: recompute the panel models on `DRc` the same way (`dd_crit` directly),
     `st.evaluations += 1`, reject unless `objcn < objc*(1 - 1e-9)` (`:169-191`);
   * accept: update `D`, `X`, `Ig` or `Is`, `It`, the confirmation copies, `f`, `obj`, `fc`,
     `objc`; `st.moves += 1` (`:192-214`).
   After each column: if `posixtime(datetime('now')) > o.deadline`, set `timedOut` and leave
   (`:216-223`). A pass that accepts nothing ends the search (`:225-228`).
8. `st.after = fc'`.

The move keeps the level counts of every column in the whole design and inside every block. The
first improving move is applied at once (no best-of-neighbourhood). The acceptance tolerance
`1e-9` is a constant, not `o.Tol`. Random numbers: only the three `randperm` calls of step 7,
plus the draws of steps 1 and 4.

### 3.9 `dd_lapinfo.m`

Purpose: approximate information of a panel mixed logit (means and spreads) from summed
multinomial-logit informations at draws of the coefficients. It is a smooth function of sums over
tasks, so the search can update it task by task, and it has no simulation noise beyond the fixed
coefficient draws.

Signature: `[I, W, K, t, ct] = dd_lapinfo(H, Mm)`. `H` is `P-by-P-by-n-by-R`: for `n` designs
the multinomial-logit information of all tasks, summed, at the `R` coefficient vectors of
`d.B` (section 2.1). `Mm.lap` holds `units`, `c` (`Pr-by-1`), `t` (`Pr-by-nOut`), `nOut`, `nIn`,
`nOutMax`. Output `I`: `Pt-by-Pt-by-n-by-nOut`, information from one replication of the design.
For `dd_critgrad` (requested with more than two outputs, one design): `W` `P-by-P-by-(n*R)`,
`K` `P-by-P-by-R`, `t`, and `ct = c .* t`.

Mathematics. A respondent with coefficients `b` who answers tasks with information `Hb` is
treated as an estimate of `b` with covariance `inv(Hb)`. In the population this estimate has
covariance `inv(Hb) + Tm`, where `Tm` is diagonal with the variances of the random coefficients
(`t_i^2`, zero for the others), `t_i = c_i * spread_i`, `c = 1` for normal and lognormal (the
underlying normal), `1/sqrt(3)` uniform, `1/sqrt(6)` triangular (`dd_searchmodel.m:33`). Then

```
W            = inv(inv(Hb) + Tm) = Hb - Hb(:, ri) t inv(I + t Hb(ri, ri) t) t Hb(ri, :)     (t = diag(t))
means        : W
spreads i, l : 2 * ct_i * ct_l * W(ri(i), ri(l))^2,   ct_i = c_i * t_i = c_i^2 * spread_i
means x spreads : 0
```

(the spread block is the normal-theory information `0.5*trace(W dS_i W dS_l)` with
`dS_i = d Tm / d spread_i = 2*ct_i` on the diagonal element `i`). With `units` = number of
blocks, every respondent answers one block and `Hb` is the design's information divided by
`units`; the result is multiplied by `units` again.

Algorithm (`:29-61`):

1. `out = mod(0:R-1, nOut) + 1`: the prior draw of every column of `H` (prior draw fastest).
   If `mod(R, nOut) ~= 0` (a subset of the draws, used when moves are screened), `nOut = 1`:
   one average over everything. `out` keeps the mapping made with the original `lap.nOut`, so
   a subset must be a prefix `1:k` of the columns.
2. `H = H / units`.
3. Build for every page the `(Pr+P)`-square matrix with blocks
   `[I + t H(ri, ri) t, . ; H(:, ri) t, H]` (the upper right block is left at zero and is never
   read), eliminate the first `Pr` rows and columns by symmetric elimination without pivoting
   (pivots are at least 1), and take the lower right block: `W` (`:42-56`).
4. Assemble `I` per page: `I(1:P, 1:P) = W`, `I(P+1:end, P+1:end) = 2 * (ct ct') .* W(ri, ri).^2`
   with the `ct` of the page's prior draw (`:57-60`).
5. `I = units * mean over the coefficient draws`: reshape the pages to
   `n-by-nOut-by-(R/nOut)` and average the last dimension (`:61`).
6. Optional (`:62-69`): `K(:, :, r) = inv(I_P + TT .* H(:, :, 1, r))`, `TT` the `P-by-1` vector
   of variances (`t^2` at `ri`, 0 elsewhere); `TT .* H` scales the rows, so `K = inv(I + Tm Hb)`.
   Only the first design is used. Then `W = Hb K` and `dW = K' dHb K`.

numpy (`H[n, R, P, P]`, `t[nOut, Pr]`): `tR = t[np.arange(R) % nOut0]`;
`Cm = Hs[..., :, ri] * tR[None, :, None, :]`; `M = eye(Pr) + tR[None, :, :, None] *
Hs[..., ri][..., ri, :] * tR[None, :, None, :]`; `W = Hs - Cm @ np.linalg.solve(M,
Cm.swapaxes(-1, -2))`; then `I.reshape(n, R // nOut, nOut, Pt, Pt).mean(axis=1) * units`
(coefficient draw is the slow index of the `R` axis).

### 3.10 `dd_lapdesign.m`

Purpose: Laplace approximation for a blocked design in which every block enters with its own
tasks (the search treats every block as the average block).

Signature: `I = dd_lapdesign(Mm, X, d, groups)`; `Mm`, `d` a Laplace surrogate and its draws,
`X` `J-by-P-by-S`, `groups` a cell array of row lists. Output `Pt-by-Pt-by-1-by-nOut`.

```
Mm.lap.units = 1
Is = dd_rowinfo(Mm, X, d)                                   P-by-P-by-S-by-R
I  = sum over groups g of dd_lapinfo(sum(Is(:, :, groups{g}, :), 3), Mm)
```

(`:12-17`). Callers set `Mm.lap = []` before passing `I` to `dd_crit`, otherwise `dd_crit` would
apply `dd_lapinfo` a second time (`dce_design.m:594`, `dd_panelpolish.m:243`,
`dce_selftest.m:497`).

### 3.11 `dd_searchmodel.m`

Purpose: the copy of the compiled specification used inside the search, whose models all have
information that adds up over tasks.

Signature: `Cs = dd_searchmodel(C, o)`. Options read: `PanelSurrogate` (`'laplace'` default,
`'mnl'`, `'rp'`), `LaplaceDraws` (32), `PanelBayesDraws` (16).

For every model (`:14-59`):

1. `stat == 'median'` becomes `'midmean'` (all model types).
2. Not `rppanel`: nothing else changes.
3. `rppanel`, `'laplace'`: `type = 'mnl'`; `units = C.B` if `C.panelUnit == 'block'` and
   `C.B > 1`, else 1; `lap = struct('units', units, 'c', c(rdist(ridx)) as a column, 't', [],
   'nOut', 1, 'nIn', LaplaceDraws, 'nOutMax', PanelBayesDraws)` with
   `c = [1 1 1/sqrt(3) 1/sqrt(6)]`. Everything else stays that of the panel model: `Pt = P +
   Pr`, `eff`, `xs`, `ridx`, `rdist`, `sdist`, `thNames`, `stat`. `lap.t` and `lap.nOut` are
   filled by `dd_draws`.
4. `rppanel`, `'rp'`: only `type = 'rp'`.
5. `rppanel`, `'mnl'` (`:38-56`): `type = 'mnl'`; `eff = eff(1:P)`, and if none is left
   `eff(:) = true`; `Peff = nnz(eff)`; `Pt = P`; `thNames = parNames`; `thBase = parBase`;
   `ridx = zeros(1, 0)`; `Pr = 0`; `rdist(rdist ~= 2) = 0` (lognormal marks stay, for `dd_draws`
   and `dd_rowinfo`); `sdist(:) = 0`; `xs = xs(1:P)`; `isBayes = any(bdist > 0)`; if not
   Bayesian any more, `stat = 'fixed'`. `s0` is left as it was (not used).

### 3.12 `dd_measures.m`

Purpose: the full evaluation of a design: per model the information, criteria, covariance,
standard errors and Bayesian summary; then predicted choice shares, design properties and
checks.

Signature: `out = dd_measures(C, D, y, o)`; `D` `S-by-K` level indices, `y` blocks or `[]`.
Options read: `EvalPanelDraws, PanelIntegration, EvalRandomDraws, Seed, DrawType,
EvalPanelRespondents, EvalBayesDraws, PanelBayesDraws`, and `PanelExactMax` through
`dd_designinfo`. Random numbers: the two `dd_draws` calls of section 1.4.

Per model (`:36-114`), the fields of `out.models(m)`:

| Field | Content |
|---|---|
| `name`, `type` | from the model |
| `parameters` | `thNames(:)`, `Pt` names |
| `prior` | `[b0; s0(ridx)]` |
| `inCriterion` | `eff(:)` |
| `panelIntegration` | `pdg` of the evaluation at the prior means (`[]` unless `rppanel`) |
| `information` | `Pt-by-Pt` at the prior means, one replication of the design |
| `method` | `how` of the evaluation at the prior means |
| `DerrorFixed`, `AerrorFixed` | `dd_crit(If, Mf, 'd' / 'a')`, `Mf` = the model with `stat = 'fixed'` |
| `avc`, `se`, `tRatio`, `Sestimate` | see below |
| `identified` | `isfinite(ld)` |
| `stat` | the model's own `stat` |
| `Derror`, `Aerror` | the fixed values when `stat = 'fixed'`, otherwise over the prior draws |
| `bayes` | `[]` or the summary below |
| `criterion` | `Derror` or `Aerror` according to `C.criterion` |

Covariance at the prior means (`:52-79`): `est` = all parameters, or `eff` when
`exMode = 'known'` (known parameters have no standard error). `Ie = If(est, est)`,
`xs = Mf.xs(est)`, `ld = dd_logdet(Ie, xs)`. If `ld` is finite: `Om = inv(Ie)` when
`rcond(Ie) > eps`, otherwise `unit = xs*xs'`, `Om = inv(Ie ./ unit) ./ unit`.
`avc(est, est) = Om` (NaN elsewhere), `se(est) = sqrt(max(diag(Om), 0))`,
`tRatio = abs(prior) ./ se`, `Sestimate = (1.96*se ./ abs(prior)).^2`, set to NaN where
`prior == 0`. If `ld` is not finite all four are NaN.

Over the prior draws (`:81-100`), when `stat` is not `'fixed'`: `Ie = dd_designinfo(C, m, D, y,
DRe(m), o, rsub)`, `[fd, frd] = dd_crit(Ie, Mm, 'd')`, `fa = dd_crit(Ie, Mm, 'a')`;
`Derror = fd`, `Aerror = fa` (mean or median over the draws, as `stat` says; one unidentified
draw makes the mean infinite). With `fin` = the finite elements of `frd`:

```
bayes = struct('draws', numel(rsub), 'mean', mean(frd), 'median', median(frd), 'sd', std(fin),
               'min', min(frd), 'max', max(frd), 'q05', quant(fin, 0.05), 'q95', quant(fin, 0.95),
               'shareNotIdentified', mean(~isfinite(frd)))
```

All of it describes the D-error. `quant(x, p)` (`:168-177`): sort, `h = (n-1)*p + 1`, linear
interpolation between `x(floor(h))` and `x(min(n, floor(h)+1))`; NaN for an empty `x`. This is
numpy's default `np.quantile`.

`out.objective = sum over models with w(m) > 0 of w(m)*criterion(m)` (`:106-108`, `:115`).

Choice probabilities (`:117-133`), model 1 only: coefficients `b0` for `mnl`, otherwise the
columns of `DRf(1).Beta{1}`; logit probabilities averaged over the columns;
`probabilities` `S-by-J`; `utilityBalance = 100*mean(prod(P*J, 2))`; `maxProbability` (largest
per task); `meanShare` (mean over tasks).

Design properties (`:135-152`): `levelCounts` (`max(L)-by-K`, NaN below the last level of a
column), `values` (`S-by-K` level values, `C.LV{k}(D(:, k))`), `correlations`
(`corrcoef(values)`, or all NaN when a column is constant).

Checks (`:154-165`): `constraintsOK`, `violations` (`[task, rule]` rows from `dd_rowok`),
`violationRules` (five fixed texts), `duplicateTasks`, `frequenciesOK` (counts within `C.lo`,
`C.hi`), `identified` (all models). These rely on `dd_rowok` and `dd_dups` of another area.

### 3.13 `dd_crit.m`

Purpose: D-error or A-error from stacks of information matrices, summarised over prior draws.

Signature: `[f, fr] = dd_crit(It, Mm, crit)`; `It` `Pt-by-Pt-by-n-by-R` (or the summed
multinomial-logit information when `Mm.lap` is set), `crit` `'d'` or `'a'`. Outputs `f`
`n-by-1`, `fr` `n-by-R` (one value per design and prior draw; `Inf` when not identified).

1. If `Mm.lap` is not empty: `It = dd_lapinfo(It, Mm)` (`:13-15`).
2. `eff = Mm.eff`, `xs = Mm.xs`, `Pe = Mm.Peff`. If some parameters are excluded and
   `exMode == 'known'`: drop their rows and columns from `It` and `xs` (`:22-26`).
3. `'d'` (`:29-37`): `ld = dd_logdet(It, xs)`. With nuisance parameters (excluded, `exMode =
   'nuisance'`): `ldn = dd_logdet(It(~eff, ~eff), xs(~eff))`; where both are finite `ld = ld -
   ldn`, otherwise `ld = -Inf`. `fr = exp(-ld/Pe)`. This is `det(Omega_ee)^(1/Pe)`, `Omega_ee`
   the block of `inv(I)` for the parameters of the criterion.
4. `'a'` (`:38-55`): `ld = dd_logdet(It, xs)`; `fr = Inf`; for the pages with finite `ld`,
   `Om = pageinv(It)` and `fr = (sum of Om(i, i) over i in eff) / Pe`.
5. Summary (`:57-64`): `'median'`: `median(fr, 2)`; `'midmean'`: `lf = sort(log(fr), 2)`,
   `f = exp(mean(lf(:, floor(R/4)+1 : ceil(3*R/4)), 2))`; anything else (`'mean'`, `'fixed'`):
   `mean(fr, 2)`.

### 3.14 `dd_logdet.m`

Purpose: log-determinants of a stack of symmetric matrices, `-Inf` for a page that is not
positive definite to working precision, with a singularity test that does not depend on the
units of the attributes.

Signature: `ld = dd_logdet(A, s)`; `A` `P-by-P-by-(anything)`; `s` optional `P-by-1` sizes of
the regressors (`Mm.xs`). Output: the size of `A` without its first two dimensions (a column
for a single page dimension, `:48-52`).

Algorithm (`:18-47`), per page:

```
scale = max_j |A(j, j)|                  (of the matrix as given)
tol   = 1e-12 * scale                    (the same for every pivot)
with s:  s2 = s.^2;  scaleS = max_j |A(j, j)| / s2(j)
         tol_j = max( min(tol, 1e-12 * scaleS * s2(j)), 1e-25 * s2(j) )     (one per pivot j)
for j = 1..P:
    d = A(j, j)
    bad = bad or not (d > tol_j)          (NaN counts as bad)
    if bad: d = 1
    ld += log(d)
    A(j+1:P, j+1:P) -= v v' / d,  v = A(j+1:P, j)       (no pivoting, lower triangle only)
ld = -Inf if bad
```

The pivot `d` is the `j`-th pivot of an LDL' elimination, so `ld = log det A` for a positive
definite page. `xs` (`dd_compile.m:808-824`) is the largest absolute regressor behind each
parameter (times the mean of the coefficient for a lognormal one), repeated for the spreads.

### 3.15 `dd_critgrad.m`

Purpose: derivative of the criterion of one design with respect to its information matrices.

Signature: `[G, exact] = dd_critgrad(It, Mm, crit)`. `It` `P-by-P-by-1-by-R` (what `dd_crit`
takes; one design). `G` is `P-by-P-by-R` (three dimensions): a change `dI` of the information
changes the criterion by `sum(G .* dI, 'all')` to first order. `G = []` when some draw is not
identified. `exact = true` when the first-order value is also a lower bound of the new criterion
(D-error and A-error are convex in `I`): not a Laplace surrogate and `stat` neither `'median'`
nor `'midmean'` (`:16-17`).

Algorithm:

1. Laplace surrogate: `[I, W, K, t, ct] = dd_lapinfo(It, Mm)`; otherwise `I = It`.
   `known` exclusions: keep only `keep = find(eff)` (`:25-33`).
2. `lds = dd_logdet(I, xs(keep))`; return `[]` if any is not finite (`:38-41`).
3. For every draw `r` (`:42-65`): `Om = inv(A)` computed on the matrix scaled to unit diagonal
   (`d = 1./sqrt(diag(A))`, `Om = d .* inv(A .* (d*d')) .* d'`), symmetrised.
   * `'d'`: with nuisance parameters `ld -= logdet(A_nn)` (return `[]` if not finite) and
     `Om(~eff, ~eff) -= inv(A_nn)` (same scaling). `fr = exp(-ld/Pe)`,
     `Gk = -(fr/Pe) * Om`.
   * `'a'`: `fr = trace(Om(eff, eff))/Pe`, `Gk = -(Om(:, eff) * Om(eff, :))/Pe`.
4. Weights of the draws (`:66-79`): `'median'` with `R > 1`: equal weights on the draws whose
   `fr` has rank `max(1, ceil(0.35R))` to `min(R, ceil(0.65R))`; `'midmean'`: for the draws of
   rank `floor(R/4)+1` to `ceil(3R/4)`, `wt = GM / (count * fr)` with `GM` their geometric mean
   (the exact gradient of the midmean); otherwise `1/R`. Ranks come from a stable ascending
   sort.
5. Not a surrogate: `G(keep, keep, r) = wt(r) * Gk(:, :, r)`, zero elsewhere (`:80-85`).
6. Laplace surrogate, chain rule through `dd_lapinfo` (`:86-102`), for every column `r` of the
   input (`R0` columns, prior draw `o = mod(r-1, R) + 1`, `nIn = R0/R`):

```
g = full gradient (Pt-by-Pt) for prior draw o
Q = g(1:P, 1:P)
Q(ri, ri) += 4 * (ct_o ct_o') .* W(ri, ri, r) .* g(P+1:end, P+1:end)
G(:, :, r) = K(:, :, r) * Q * K(:, :, r)' / nIn
```

The units cancel (`I = units * mean`, `Hb = It/units`).

### 3.16 `tests/validate_panel_se.py`

An optional end-to-end check, run by hand (needs MATLAB on the path). Model: two alternatives,
five tasks per respondent with `x = -2..2` in alternative `a` and a fixed `sq`; utility
`asc + b_x*x`; `b_x` normal with mean 0.45 and standard deviation 0.9; `asc = 0.2`.

1. Python computes the exact information of one respondent over the 32 choice sequences with
   42-node Gauss-Hermite quadrature (`law`, `:26-39`).
2. MATLAB evaluates the same design with `dce_evaluate(..., 'EvalPanelDraws', 2048, 'Seed',
   29)` and writes `e.models.information`; the relative Frobenius distance to the quadrature
   result must be below 0.025 (`:52-59`).
3. 600 samples of 1500 respondents are drawn from the exact sequence probabilities and fitted
   by maximum likelihood; the empirical standard deviations must be within 13% of the standard
   errors predicted from the MATLAB information (`:60-82`).

The function `law` is a ready-made, MATLAB-free reference for a Python unit test of the panel
information with one random coefficient.

---

## 4. MATLAB behaviours to watch in these files

### 4.1 Page functions

| MATLAB | Where | numpy with the pages in front |
|---|---|---|
| `pagemtimes(X, reshape(B, P, 1, 1, R))`: `J-by-P-by-n` times `P-by-1-by-1-by-R`, the page dimensions expand to `n-by-R` | `dd_rowinfo.m:18`, `:34`; `dd_panelinfo.m:39`, `:66`; `dd_measures.m:125` | `np.einsum('njp,rp->nrj', X, B)` |
| `pagemtimes(Z, 'transpose', Z, 'none')` = `Z'Z` per page | `dd_rowinfo.m:29`, `:42`; `dd_panelis.m:129`, `:264` | `Z.swapaxes(-1, -2) @ Z` |
| `pagemtimes(v, 'none', v, 'transpose')` = `v v'` per page | `dd_logdet.m:44`, `dd_lapinfo.m:54`, `dd_panelis.m:135` | `v @ v.swapaxes(-1, -2)` |
| `pagemldivide(H, g)` | `dd_panelis.m:100`, `:134` | `np.linalg.solve(H, g)` |
| `pageinv(A)` | `dd_crit.m:44` | `np.linalg.inv(A)` |
| `pagetranspose(A)` | `dd_panelis.m:131`, `:133`, `:264`, `:287`; `dd_lapinfo.m:60` | `A.swapaxes(-1, -2)` |

With the Python layout (`I[n, R, Pt, Pt]`, `X[n, J, P]`) the matrix dimensions are the last two,
which is what `@`, `np.linalg.solve`, `inv` and `cholesky` expect.

### 4.2 Implicit expansion

Almost every line relies on it. The cases where a wrong axis would not raise an error in numpy:

* `V - max(V, [], 1)` and `p ./ sum(p, 1)`: over alternatives (dimension 1 in MATLAB, the `J`
  axis in numpy).
* `Z .* reshape(g, 1, P, 1, R)` (`dd_rowinfo.m:27`): columns of `Z` by coefficient, pages by
  prior draw.
* `G0 .* reshape(d.dmu{r}, 1, P, 1, Rr)` and the `dsig` analogue (`dd_rowinfo.m:39-40`).
* `[Gm, Gs] ./ sqrt(mean(p, 4))` (`dd_rowinfo.m:41`): a `J-by-1-by-n` divisor for a
  `J-by-Pt-by-n` array.
* `TT .* H(:, :, 1, r)` (`dd_lapinfo.m:67`): a column times a matrix scales the rows.
* `C(ri, :, :, :) .* T` with `T` `Pr-by-1-by-1-by-R` (`dd_lapinfo.m:46`): rows;
  `H(:, ri, :, :) .* reshape(T, 1, Pr, 1, R)` (`:44`): columns.
* `Hpr(ridx, :, :) .* dz .* pagetranspose(dz)` (`dd_panelis.m:131`): `dz` is `1-by-Pr-by-nc`,
  so columns, then rows.
* `(SA .* wy) * SB.'` (`dd_panelis.m:197`): `wy` is `1-by-n` and weights the columns
  (sequences).
* `d .* inv(A .* (d*d')) .* d'` (`dd_critgrad.m:46`): rows and columns.
* `A .* (W*dmu')` (`dd_panelinfo.m:88`): same shapes, element by element (not a matrix
  product).

### 4.3 Column-major reshapes

* `dd_draws.m:64-68`: `P-by-nOut-by-nInner` to `P-by-(nOut*nInner)`: prior draw fastest. In
  numpy build `[nInner, nOut, P]` and reshape to `[nInner*nOut, P]`.
* `dd_lapinfo.m:50`, `:59`, `:61`: pages `n-by-R` flattened with the design fastest, then
  split into `n-by-nOut-by-nIn`. In numpy never flatten `n` and `R` together; split the `R`
  axis as `(nIn, nOut)` (section 3.9).
* `dd_panelis.m:63`: rows of `X2` are `(t-1)*J + j`; `:89`: linear index
  `(t-1)*J + y + JT*(c-1)` into `Ych` (`JT-by-nc`); `:138`: every column of `Ych` repeated `Rh`
  times, draw fastest; `:141`, `:143`: pool columns per sequence, draw fastest; `:152`:
  `zz` `Pr-by-Rh-by-nc` to `Pr-by-(Rh*nc)`.
* `dd_panelis.m:247`: `reshape(v0 + Xr*b, J, T*m)`: one column per task and coefficient vector.
* `dd_panelinfo.m:43-44`: `uSim(:, 1:T)'` to `1-by-1-by-T-by-n`, and the result back to
  `n-by-T`.
* `dd_panelinfo.m:70-71`: `lp` `J-by-T-by-Rr`; `Bsum` `P-by-Rr`.
* `dd_measures.m:129`: `reshape(p, J, S)'` gives `S-by-J`.
* `dd_logdet.m:21`, `:48-52`: any trailing dimensions are flattened and restored.

### 4.4 1-based indexing

`ridx`, `ib`, `is`, `rsub`, `r`, `out`, `keep`, `groups`, `h1`, `h2`, `cols`, the alternatives in
`Y` and the model number `m` in the seed formulas are all 1-based. In Python: `Y` holds
`0..J-1`; `out = np.arange(R) % nOut`; sequence number `i` is 0-based in
`cols = (i*Rh + arange(Rh)) % M`; the midmean window `floor(R/4)+1 : ceil(3R/4)` is the slice
`[R//4 : ceil(3R/4)]`; the median window of `dd_critgrad` is
`[max(1, ceil(0.35R)) - 1 : min(R, ceil(0.65R))]`; `quant` uses `h = (n-1)*p` on 0-based
positions. If the seed formulas are ever reproduced, use the model number `m + 1`.

### 4.5 Enumeration and ordering

* Choice sequences: task 1 varies fastest (`dd_panelinfo.m:28-31`; the same in
  `dce_selftest.m:1638-1643`). `itertools.product` varies the last position fastest, so it
  gives a different order (the reference script `validate_panel_se.py:21` uses it, which is
  harmless there).
* `unique(y(:))'` is sorted ascending; `find(y == b)` ascending (`dd_designinfo.m:39`,
  `dd_panelpolish.m:47-48`).
* `setdiff(1:P, ridx)`, `setdiff(1:Rh, h1)` are sorted.
* `find(triu(true(nb), 1))` lists the pairs column by column: (1,2), (1,3), (2,3), (1,4), ...
  (`dd_panelpolish.m:127`); `np.triu_indices` lists them row by row.
* `[~, ord] = sort(fr)` is stable (ties keep their index order); use
  `np.argsort(fr, kind='stable')` (`dd_critgrad.m:68`, `:73`). `Inf` sorts last.
* `sort(log(fr), 2)` (`dd_crit.m:60`): `log(Inf) = Inf`, so an unidentified draw inside the
  middle half makes the midmean infinite.

### 4.6 Statistics functions

* `median(fr, 2)` (`dd_crit.m:58`, `dd_measures.m:97`): mean of the two middle values for an even
  count; `np.median` agrees.
* `quant` is the toolbox's own function (not MATLAB's `quantile`), equal to `np.quantile` with
  the default linear method.
* `std(fin)` (`dd_measures.m:98`), `std(Vl, 0, 1)` (`:147`) and `var(c)` (`dd_designinfo.m:126`,
  `:131`) divide by `n - 1`. For one element MATLAB returns 0; numpy with `ddof=1` returns NaN
  with a warning. For an empty input MATLAB returns NaN.
* `mean(~isfinite(frd))` is a share of logicals.
* `corrcoef(Vl)`: variables in columns; `np.corrcoef(Vl, rowvar=False)`.

### 4.7 Constants and numerical guards

* `eps` = 2.22e-16 and `rcond` only in `dd_measures.m:60`. `rcond` is the LAPACK estimate of the
  reciprocal 1-norm condition number. In Python use `scipy.linalg.lapack.dgecon` after
  `dgetrf`, or `1/np.linalg.cond(Ie, 1)`; both branches give the same covariance up to
  rounding, so the exact threshold matters only for nearly singular matrices.
* `realmin` = 2.2251e-308 = `np.finfo(float).tiny` (`dd_panelinfo.m:70`, `dd_panelis.m:201`,
  `:233`, `:235`, `:251`).
* Fixed tolerances: `1e-10` clipping of uniforms; `1e-8*s0` floor of spreads
  (`dd_draws.m:50`, `dd_panelis.m:70`); `1e-12` and `1e-25*s^2` in `dd_logdet`; `1e-12` pivot
  floor in `pchol`; `1e-10` and `1e-5` in the Newton search; `1e-9` in `dd_panelpolish`.
* `round` (`dd_panelis.m:73`) rounds halves away from zero; Python's `round` rounds halves to
  even. Use `floor(x + 0.5)`. With `share = 0.8` no half occurs.
* `inv` is used explicitly (`dd_measures.m:61`, `:64`; `dd_critgrad.m:46`, `:57`;
  `dd_lapinfo.m:67`).

### 4.8 Non-finite values and warnings

MATLAB computes `x/0`, `log(0)`, `exp(Inf)` silently; numpy raises warnings unless wrapped in
`np.errstate`. Places where `Inf` or `-Inf` are regular values: `ld = -Inf` and
`fr = exp(-ld/Pe) = Inf` for unidentified draws (`dd_logdet.m:47`, `dd_crit.m:35-37`); `mean`
and `median` over draws that contain `Inf`; `isfinite` tests in `dd_designinfo.m:68`,
`dd_panelpolish.m:109`, `dd_measures.m:59`. `~(d > tol)` in `dd_logdet.m:39` is written so that
NaN counts as a failed pivot; `d <= tol` would not.

### 4.9 Argument-dependent behaviour

* `dd_lapinfo` computes `K` only when more than two outputs are requested (`nargout > 2`).
* `dd_draws` defaults by `nargin` (section 3.1); `dd_designinfo` by `nargin < 7 ||
  isempty(rsub)`; `dd_panelpolish` switches to Laplace mode by `nargin > 5 && ~isempty(Cs)`;
  `dd_beta0` by `nargin < 2`.
* `dd_panelinfo.m:47-49` tests `isfield(d, 'zIS')` and `isfield(d, 'fill')` because some callers
  pass hand-made structs; a dataclass with defaults replaces these tests.
* `dd_crit.m:65-67` returns `f(1)` for a two-dimensional input, which changes nothing.
* `pdg.drawsPerSetByBlock` exists only when importance sampling was used.

### 4.10 Summation order and chunking

Chunks (`dd_designinfo.m:28`, `dd_panelinfo.m:76`, `dd_panelis.m:84`) only bound memory and
change results at rounding level, with one exception: the Newton iteration of `dd_panelis`
stops per chunk (section 3.7, step 1), so its results depend on the chunk size at about the
level of the tolerance of the mode. To match MATLAB to `1e-10`, use the same chunk size and the
same chunk-wide stopping tests.

---

## 5. Proposed Python API

Function names are the MATLAB names without `dd_`. Arrays follow the package layout: pages in
front, draws before coefficients.

```python
# dcedesign/draws.py
FloatArray = numpy.typing.NDArray[np.float64]
IntArray = numpy.typing.NDArray[np.int64]

@dataclass
class Draws:
    R: int                                   # rows of B
    B: FloatArray                            # [R, P]
    Sg: FloatArray | None                    # [R, Pr]; None for a Laplace surrogate
    Beta: FloatArray | None = None           # [R, Rr, P]   (MATLAB: 1-by-R cell of P-by-Rr)
    dmu: FloatArray | None = None            # [R, Rr, P]
    dsig: FloatArray | None = None           # [R, Rr, Pr]
    eta: FloatArray | None = None            # [Rr, Pr]
    etaSim: FloatArray | None = None         # [nSim, Pr]
    uSim: FloatArray | None = None           # [nSim, S]
    zIS: FloatArray | None = None            # [2, M, Pr]
    nIS: int = 0                             # draws per sequence and pool
    fill: bool = False

def draws(C: Compiled, nBayes: int | Sequence[int], nRand: int, seed: int,
          method: str = "sobol", nSim: int = 0, nIS: int = 0) -> tuple[list[Draws], Compiled]: ...
def uniform_points(n: int, d: int, rng: np.random.Generator, method: str) -> FloatArray: ...   # [n, d]
def standardise(u: FloatArray, model: Model) -> FloatArray: ...                                 # [n, Pr]
def from_prior(u: FloatArray, dist: int, a: float, b: float) -> FloatArray: ...
def sub_draws(d: Draws, rsub: Sequence[int]) -> Draws: ...                                      # 0-based rsub
def draws_from_matlab(obj: Mapping[str, Any], model: Model) -> Draws: ...                       # section 2.5

# dcedesign/betas.py
def betas(model: Model, mu: FloatArray, sg: FloatArray, eta: FloatArray
          ) -> tuple[FloatArray, FloatArray, FloatArray]: ...       # Beta[Rr, P], dmu[Rr, P], dsig[Rr, Pr]
def beta0(model: Model, B: FloatArray | None = None) -> FloatArray: ...   # [P] or [R, P]

# dcedesign/info.py
@dataclass
class PanelDiag:                              # MATLAB pdg
    integration: str                          # 'importance' or 'prior'
    tasks: int
    ess: float = math.nan
    noise: float = math.nan
    pooled: bool = False
    se: float = math.nan
    drawsPerSetByBlock: FloatArray | None = None

def rowinfo(model: Model, X: FloatArray, d: Draws) -> FloatArray: ...          # X[n, J, P] -> [n, R, Pt, Pt]
def designinfo(C: Compiled, m: int, D: IntArray, y: IntArray | None, d: Draws, o: Options,
               rsub: Sequence[int] | None = None
               ) -> tuple[FloatArray, str, PanelDiag | None]: ...               # It[1, len(rsub), Pt, Pt]

# dcedesign/panel.py
@dataclass
class ISDiag:                                 # MATLAB dg
    ess: float
    noise: float
    pooled_info: FloatArray                   # [Pt, Pt]   (MATLAB field name: pooled)
    wy: FloatArray                            # [n]
    S: FloatArray | None = None               # [2, n, Pt] (added by panelinfo)
    exact: bool = False
    draws: int = 0

def all_sequences(J: int, T: int) -> IntArray: ...                              # [J**T, T], 0-based, task 0 fastest
def simulated_sequences(model: Model, X: FloatArray, mu: FloatArray, sg: FloatArray,
                        etaSim: FloatArray, uSim: FloatArray) -> IntArray: ...  # [nSim, T]
def panelinfo(model: Model, X: FloatArray, d: Draws, r: int, exactMax: float
              ) -> tuple[FloatArray, str, ISDiag | None]: ...                   # X[T, J, P] -> I[Pt, Pt]
def panelis(model: Model, X: FloatArray, mu: FloatArray, sg: FloatArray, Y: IntArray,
            allSequences: bool, Z: FloatArray, Rh: int, share: float = 0.8
            ) -> tuple[FloatArray, ISDiag, FloatArray]: ...                     # I, dg, S[2, n, Pt]

# dcedesign/panelpolish.py
@dataclass
class PolishStats:
    passes: int; moves: int; evaluations: int
    before: FloatArray; after: FloatArray     # [M]
    timedOut: bool; confirmed: bool

def panelpolish(C: Compiled, D: IntArray, y: IntArray, o: Options, scale: FloatArray,
                Cs: Compiled | None = None, DRs: list[Draws] | None = None,
                *, order: MoveOrder | None = None) -> tuple[IntArray, PolishStats]: ...

# dcedesign/laplace.py
@dataclass
class Lap:                                    # MATLAB Mm.lap
    units: int
    c: FloatArray                             # [Pr]
    t: FloatArray | None                      # [nOut, Pr], set by draws()
    nOut: int
    nIn: int
    nOutMax: int

def lapinfo(H: FloatArray, model: Model, grad: bool = False): ...
    # H[n, R, P, P] -> I[n, nOut, Pt, Pt]; with grad=True also W[R, P, P], K[R, P, P], t, ct (n must be 1)
def lapdesign(model: Model, X: FloatArray, d: Draws, groups: Sequence[IntArray]) -> FloatArray: ...   # [1, nOut, Pt, Pt]

# dcedesign/searchmodel.py
def searchmodel(C: Compiled, o: Options) -> Compiled: ...

# dcedesign/crit.py
def logdet(A: FloatArray, s: FloatArray | None = None) -> FloatArray: ...       # A[..., P, P] -> [...]
def crit(It: FloatArray, model: Model, crit: str) -> tuple[FloatArray, FloatArray]: ...   # f[n], fr[n, R]
def critgrad(It: FloatArray, model: Model, crit: str) -> tuple[FloatArray | None, bool]: ...  # G[R, P, P]

# dcedesign/measures.py
def measures(C: Compiled, D: IntArray, y: IntArray | None, o: Options) -> Measures: ...
def quant(x: FloatArray, p: float) -> float: ...
```

Remarks:

* `Beta`, `dmu`, `dsig` as one array each instead of a list per prior draw: all elements have
  the same shape, and `sub_draws` becomes plain indexing.
* `draws` returns the updated copy of the compiled specification, as MATLAB does, because the
  convention keeps `lap.t` and `lap.nOut` in the model. They are properties of a set of draws;
  keep each `(Compiled, list[Draws])` pair together.
* `ISDiag.pooled_info` and `PanelDiag.pooled` have the same field name `pooled` in MATLAB but
  are a matrix and a flag. `PanelDiag.se` (relative simulation error of the D-error) is not
  related to `models(m).se` (standard errors of the parameters).
* `panelpolish(order=...)`: a hook that supplies the three permutations of every loop (blocks,
  columns, pairs) so that a test can replay MATLAB's visiting order; by default it draws them
  from a `Generator` seeded with `o.Seed` and a stream number of its own.
* `Measures` and its per-model record mirror the fields listed in section 3.12; `bayes` is a
  small dataclass or `None`.
* Errors: the only one is `raise DceError('panel:draws', 'Simulated respondents are required for
  this panel evaluation (set PanelRespondents and EvalPanelRespondents > 0).')` in `panelinfo`.
* `rsub`, `r`, `m`, `groups`, `ridx` and the entries of `Y` are 0-based. Block labels `y` are
  arbitrary integers; only their sorted distinct values matter.

---

## 6. Identical given the same draws, or statistically equivalent

"Identical" below means a relative difference of at most `1e-10` (Frobenius norm for matrices)
when Python is fed what MATLAB used. Rounding differences between linear-algebra libraries are
of order `1e-15` to `1e-13` in these computations.

| Function | With MATLAB's inputs | What MATLAB must export | Remarks |
|---|---|---|---|
| `betas`, `beta0` | identical | `mu`, `sg`, `eta` | pure arithmetic |
| `draws` | not reproducible | the whole `DR(m)` (section 2.5) | Sobol scramble and `randn` are MATLAB internals. Python's own draws: test structure, determinism, moments (as `dce_selftest.m:251-258`) |
| `rowinfo` | identical | `X` (or `D` and the model), `d.B`, or `B`, `Sg`, `eta` | |
| `designinfo`, `mnl` and `rp` | identical | same | |
| `panelinfo`, `'prior'`, exact | identical | `B`, `Sg`, `eta` | |
| `panelinfo`, `'prior'`, simulated | identical | plus `etaSim`, `uSim` | the sequences follow from them; export `Y` as well to locate a mismatch |
| `panelis`, `panelinfo` with importance sampling | identical with the same pool, chunk size and Newton rules | `zIS` (a small pool), `nIS`, `fill`, `Y` | threshold decisions (`moved < 1e-5`, `fn >= f - 1e-10`) could flip on a rounding difference; improbable, but if a case disagrees at `1e-8`, look there first |
| `designinfo`, `rppanel` | identical | all of the above and `y` | includes `how` and every field of `pdg` |
| `lapinfo`, `lapdesign` | identical | Laplace `d.B`, `lap.t`, `lap.nOut`, `lap.c`, `lap.units` | |
| `searchmodel` | identical | nothing | compare the fields of the models |
| `logdet`, `crit` | identical | `It`, the model | port the elimination of `dd_logdet` literally so that the singularity decisions agree |
| `critgrad` | identical | `It`, the model | explicit inverses: expect `1e-11` for well-conditioned cases |
| `measures` | identical | `DRf` and `DRe` (inject them instead of calling `draws`) | |
| `panelpolish` | identical final design only if the visiting order is replayed; otherwise equivalent | the permutations drawn from `mrg32k3a`, substream 9001, in order; or single moves | compare `critOf` before and after given exchanges, and properties: objective never rises, level counts per block unchanged |

To make `measures`, `panelpolish` and the search testable with imported draws, the Python
functions that call `draws` internally should accept ready-made draws (an optional argument or
an injectable factory).

With Python's own draws every simulated quantity is only statistically equivalent. Suitable
tolerances are those of the self-test: `'prior'` against a numerical Hessian with the same draws
`1e-4`; importance sampling against plain simulation with very many draws 2% (exact
sequences) and 5 to 8% (simulated respondents); two seeds within a few times
`panelIntegration.se`.

How these notes were checked: MATLAB was not run. The algorithm of section 3.7 was written in
numpy from these notes alone and compared with tensor Gauss-Hermite quadrature of the same
models (two and three alternatives, four and five tasks, all sequences; one and two random
coefficients; normal, lognormal with either sign, uniform and triangular, in mixed pairs). The
relative error of the information fell from about 1.5% at 64 draws per pool to about 0.2% at
4096, without a systematic sign in the D-error. The formulas of section 3.9 agreed with
`inv(inv(H) + T)` to `1e-15`, and the chain rule of section 3.15 with a numerical derivative
to `1e-10`. No output was compared with MATLAB; that is what the reference cases below are for.

### 6.1 Reference cases to dump from MATLAB

Small specifications already in `dce_selftest.m` are enough. For each case dump the compiled
model fields used here, `X = dd_X(Mm, D)`, the inputs listed and the outputs listed.

| Case | Specification | Inputs to export | Outputs to dump |
|---|---|---|---|
| A. MNL, fixed priors | `hotel()` of the self-test (`dce_selftest.m:1655-1682`), 18 rows, 7 coefficients with an interaction | none | `dd_rowinfo` (all tasks), `dd_designinfo`, `dd_logdet`, `dd_crit` `'d'` and `'a'`; the same with one parameter excluded, `nuisance` and `known` (`:194-204`) |
| B. Bayesian MNL | case A with a normal and a uniform prior (`:247-250`), 8 prior draws | `d.B` | `It` (8 pages), `[f, fr]` for `stat` mean, median, midmean, criteria d and a; `dd_critgrad` for each; `bayes` of `dd_measures` |
| C. `rp`, four distributions | `spM` (`:122-136`), 6 rows, 3 alternatives, 16 draws | `B`, `Sg`, `eta` | `Beta`, `dmu`, `dsig`; `dd_rowinfo`; `dd_crit` |
| D. `rppanel`, `'prior'` | case C with `type = 'rppanel'` (`:146-148`) | as C, plus `etaSim`, `uSim` for 50 respondents | exact (`exactMax = 1e6`, 729 sequences): `I`; simulated (`exactMax = 1`): `Y`, `I` |
| E. `rppanel`, importance sampling | case D with a hand-made pool of 4096 points per set. (1) All 6 rows, exact (729 sequences), `nIS = 8`, `fill = false`: 5832 points are needed, so the pool wraps. (2) The first 3 rows, exact (27 sequences), `nIS = 8`, `fill = true`: the draws rise to `2*floor(4096/27/2) = 150`. (3) All 6 rows, 50 simulated respondents, `nIS = 16` | `zIS`, `nIS`, `fill`, and for (3) `etaSim`, `uSim` | `I`, `dg.ess`, `dg.noise`, `dg.pooled`, `dg.wy`, `dg.S`, `dg.draws` |
| F. blocks | `spP`, model 2 (`:452-464`), 12 rows in 2 blocks, 3 normal coefficients | draws as E, `y` | `dd_designinfo`: `It`, `how`, all of `pdg` including `se`; the same with `panelUnit = 'design'` and a small `PanelExactMax` (simulated) |
| G. Bayesian panel | case F with a normal prior on a mean and a uniform prior on a spread, 3 prior draws | `DRf`, `DRe` | the whole output of `dd_measures` |
| H. Laplace surrogate | case F through `dd_searchmodel` (`'laplace'`, `LaplaceDraws = 8`, `PanelBayesDraws = 2`) and `dd_draws`, with the priors of case G | `d.B`, `lap` | summed `dd_rowinfo`; `[I, W, K, t, ct] = dd_lapinfo`; `dd_crit`; `dd_critgrad`; `dd_lapdesign` for the two blocks; `dd_lapinfo` on the first 3 columns (the subset rule) |
| I. `mnl` surrogate with a lognormal coefficient | `spLc` (`:567-586`) | none | the model after `dd_searchmodel(..., 'PanelSurrogate', 'mnl')`; `d.B`; `dd_rowinfo` |
| J. `dd_logdet` edge cases | zero matrix; a 2-by-2 matrix with one attribute in units of 1e9, with and without `s`; a nearly singular matrix | the matrices | `ld` |
| K. `dd_measures` | cases A, C, F | `DRf` (and `DRe`) | every field of `out` |
| L. `dd_panelpolish` | case F, not in Laplace mode, and in Laplace mode with case H | draws, a list of exchanges `(s1, s2, k)` | criteria of the models before and after each exchange |
| M. no MATLAB | `validate_panel_se.py` | none | Python's panel information against the quadrature of `law` |

Case E is the most valuable one: it pins the mode search, the control variates, the jackknife
halves, the pool indexing and the weights of the sequences.

### 6.2 What `dce_selftest.m` already checks in this area

| Lines | Check |
|---|---|
| 113-119 | MNL information equals minus the numerical Hessian of the expected log-likelihood (two points) |
| 138-144 | cross-sectional mixed logit, four distributions, against a numerical Hessian with the same `eta` (`1e-4`) |
| 146-151 | panel information, `'prior'`, exact over sequences, against a numerical Hessian (`1e-4`) |
| 152-156 | 4000 simulated respondents within 8% of the exact D-error |
| 157-162 | a panel of one task per respondent equals the cross-sectional information (`1e-10`) |
| 163-173 | importance sampling (128 draws) against plain simulation with 131072 draws: 2%, `noise < 0.05`; simulated respondents 6% |
| 174-192 | 16 tasks per respondent: 32 and 512 draws agree within 3%; plain simulation with 250 draws understates the D-error, with 65536 it is within 2% |
| 193-204 | D-error with nuisance and with known parameters; A-error |
| 205-209 | batched log-determinant; zero matrix gives `-Inf` |
| 210-244 | units of an attribute do not decide identification (MNL and panel); an unidentified regressor in large units is detected |
| 246-266 | prior draws: moments of normal and uniform draws, same seed gives the same draws, Bayesian D-error equals the mean over the draws |
| 387-399 | `dd_critgrad` against numerical derivatives, and as a lower bound |
| 418-427 | gradient of the midmean |
| 451-480 | panel stage (`PanelSurrogate = 'mnl'`, `PanelPolish = 3`): method text, criteria not worse, level counts per block kept; `panelUnit = 'design'` |
| 481-512 | Laplace approximation orders random designs like the panel criterion (correlation above 0.9); its gradient; search with it |
| 533-535 | singular information with singular nuisance block gives an infinite D-error |
| 567-586 | `mnl` surrogate with a lognormal coefficient against a numerical Hessian |
| 1015-1032 | three binary choices identify a panel model with four parameters |
| 1172-1182 | panel model with a single coefficient: importance sampling against `'prior'` with 32768 draws |
| 1444-1474 | `fill` never lowers the requested draws; D-error stable over row orders; the noise diagnostic `se` has the right scale |

There is no test of the Halton branch, of `stat = 'median'` in `dd_measures`, of the pooled
fallback, or of a Bayesian panel model.

---

## 7. Surprises, likely bugs, dead code, things not to copy blindly

Results that depend on implementation details:

1. `dd_panelis.m:107-121`, `:84`: the Newton search stops per chunk, and the chunk size depends
   on `J*T*Rh`. The mode found for a sequence therefore depends on which other sequences share
   its chunk (they keep it iterating). The estimator is valid either way, but numbers change in
   the last digits of the tolerance. Per-sequence stopping would be cleaner; it breaks `1e-10`
   agreement with MATLAB. Decide once, and keep the MATLAB rule at least as a test mode.
2. `dd_panelis.m:141`: the pool wraps around when `n*Rh > 2^17`. With 8000 simulated respondents
   and 64 draws per pool, respondents `i` and `i + 2048` use the same points. The dependence is
   not in the noise diagnostic (`dd_designinfo.m:98` says so). A Python pool could grow with
   `n*Rh` in production; reference tests need the wrap.
3. `dd_designinfo.m:39`, `dd_panelinfo.m:28-31`: the numbering of the sequences, and with it the
   importance draws each sequence gets, follows the order of the rows inside a block. The
   reported panel D-error changes with the row order within simulation noise
   (`dce_selftest.m:1459-1461` bounds it at 0.4%).
4. `dd_panelinfo.m:43`: every block uses columns `1..T` of `uSim` and the same `etaSim`; the
   simulated respondents are common to all blocks and prior draws. Intended (common random
   numbers), and `simulationError` adds their contributions over blocks for this reason.

Naming and semantics:

5. `nIS` has three meanings: the option (`PanelDraws`, `EvalPanelDraws`) counts both pools;
   `d.nIS = max(8, 2*floor(nIS/4))` is per pool (`dd_draws.m:93`); `dd_panelinfo.m:52` may raise
   it. Of the `Rh` points a sequence takes from a pool, `R1/2` are discarded (replaced by
   antithetic copies, `dd_panelis.m:145`): with `Rh = 64` only 40 are used.
6. `dg.pooled` is a matrix (`dd_panelis.m:201`), `pdg.pooled` a flag (`dd_designinfo.m:73`,
   `:79`). `pdg.se` is unrelated to `models.se`.
7. `dd_designinfo.m:60-63`, `:80-82`: `pdg.se` is computed for the first prior draw only and is
   NaN as soon as any prior draw used the pooled fallback; `pooled` is never reset inside the
   loop over prior draws. `pdg.ess` is a mean over blocks and prior draws, `pdg.noise` a
   maximum.
8. `dd_measures.m:97-99`: in `bayes`, `mean`, `median`, `min`, `max` use all draws (so they can
   be infinite), while `sd`, `q05`, `q95` use the finite draws only.
9. `dd_measures.m:52-79`: `identified`, `avc`, `se`, `tRatio`, `Sestimate` are always at the
   prior means, also for a Bayesian model. For a lognormal coefficient the "prior" in the
   t-ratio is the mean of the underlying normal, which can be zero or negative.
10. `dd_measures.m:118-133`: the predicted shares use model 1 only.

Latent bugs and inconsistencies (none changes current results):

11. `dd_lapinfo.m:34-37` against `dd_critgrad.m:93`: when `R` is not a multiple of `lap.nOut`,
    `dd_lapinfo` keeps the mapping of columns to prior draws made with the original `nOut`,
    while `dd_critgrad` rebuilds it with the reduced one and would take `ct(:, 1)` for every
    column. `dd_critgrad` is only called with all draws (`dd_localsearch.m:139`,
    `dd_rowexchange.m:192`), so this does not happen. The subset rule itself is only right for a
    prefix of the columns.
12. `dd_measures.m:27`: the number of simulated respondents of the Bayesian pass is reduced
    whenever a panel model is present, also when that model has fixed priors and the pass is
    never run for it. `DRe` is generated in every call, used or not (for a panel model that
    means a second pool of `2 * 2^17 * Pr` normal numbers and all `Beta` arrays). A port can
    skip `DRe` for models with `stat = 'fixed'` without changing any result.
13. `dd_options.m:81-84`: `PanelRespondents` and `EvalPanelRespondents` are not checked to be
    integers although the message says so; `dd_draws` would fail later inside `net` or `rand`.
14. `rp` or `rppanel` with every `random` entry `'fixed'` (`Pr = 0`): `zIS` is empty, so the
    panel information silently uses the `'prior'` path, and with more than four tasks per
    respondent the advice then warns about `PanelIntegration = 'prior'` (`dd_advice.m:240`).
15. `dd_draws.m:135`: with more than 1111 dimensions the Sobol request silently becomes Halton
    (not reachable in practice). The header comment omits the fields `eta` and `fill`.
16. `dd_crit.m:38-55`: the A-error inverts with `pageinv` in the original units, while the
    identification test before it is unit-aware. With attributes in very different units the
    D-error is safe and the A-error can lose precision. `dd_measures.m:60-65` has a fallback
    for its own inverse; `dd_crit` has none.
17. `dd_panelinfo.m:86-96`: `L(y)` can underflow to zero for very long simulated sequences
    under `'prior'` integration, giving NaN scores. `dd_rowinfo.m:41` has no guard against a
    simulated probability of zero.

Dead code and leftovers:

18. `dd_designinfo.m:125-126`: the branch for blocks with a different number of simulated
    respondents cannot be reached (every simulated block has `nSim` respondents).
19. `dd_panelis.m`: the output `dm` of `zmap` is never used (`:94`, `:104`, `:152`); `b` is not
    updated after a Newton step and not used again; after the eighth trial step `t` is halved
    once more without effect (`:111`); the pivot floor of `pchol` (`:280`) cannot act.
20. `dd_critgrad.m:21`, `:87`: `t` and `L` are unused. `dd_crit.m:65-67` is a no-op.
21. `dd_lapinfo.m:42-49`: the upper right block of the bordered matrix is never filled (only
    the lower triangle is used); the local names `T` and `C` are not the task count and the
    compiled specification. `K` is computed for the first design only.
22. `subDraws` exists twice (`dd_designinfo.m:136-145`, `dd_candidates.m:69-78`).

Behaviour that is deliberate but easy to get wrong:

23. `dd_draws.m:50` and `SPEC.md:141`: a prior on a spread that reaches zero or below is clipped
    to `1e-8*s0`; such a draw is a model without heterogeneity, its spread is not identified,
    and one such draw makes the mean D-error infinite.
24. `dd_draws.m:39-41`, `:59-60`: a Laplace surrogate uses at most `PanelBayesDraws` prior
    draws whatever `BayesDraws` is, and `2*ceil(LaplaceDraws/2)` coefficient draws.
25. `dd_searchmodel.m:16-23`: `median` is replaced by `midmean` for every model in the search,
    not only for panel models. `dd_critgrad.m:66-71` still has a `median` branch (weights on the
    35% to 65% ranks), which is not the gradient of the median.
26. `dd_searchmodel.m:40-43`: in the `mnl` surrogate, if the criterion contained only spreads,
    all means enter it.
27. `dd_rowinfo.m:23-28`: in the `mnl` branch a model with lognormal marks gets information for
    the mean of the underlying normal. This applies to the Laplace surrogate as well, where
    `d.B` holds individual coefficients.
28. `dd_panelpolish.m`: the acceptance tolerance is the constant `1e-9`, not `o.Tol` (`:166`,
    `:188`); the time limit is checked after a whole column (`:216`); informations are updated
    incrementally and never recomputed, so rounding accumulates over moves; outside Laplace
    mode panel models are evaluated at their prior means even when their priors are Bayesian
    (`:32-36`); exchanges stay within blocks also with `panelUnit = 'design'`.
29. `dd_logdet.m:39-44`: the tolerance comes from the diagonal of the matrix as given, the
    elimination reads the lower triangle only, and once a pivot fails the rest of the page is
    computed with pivots of 1 and discarded. `np.linalg.slogdet` or `cholesky` would agree on
    clearly positive definite matrices and disagree on borderline ones.
30. `dd_designinfo.m:28`: the chunk size uses `Pt`, also for a Laplace surrogate whose task
    information is only `P-by-P`. Harmless.

Not worked out from the sources: the exact output of MATLAB's scrambled Sobol generator and of
`randn`, which are internal to MATLAB; and whether `RandStream('mt19937ar')` with `rand`
matches `numpy.random.RandomState` bit for bit (expected, see section 2.6, but not verified
here because MATLAB was not run).
