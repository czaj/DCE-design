# Features: this toolbox, Ngene and other design software

Version 0.6.1, 2027-01-02. Ngene is software of ChoiceMetrics; this toolbox is independent of it and of the other packages named here. Sources: the Ngene 1.4 manual and Ngene Online syntax reference; the documentation of idefix 1.1.0, spdesign 0.0.8, cbcTools 0.7.1, the SAS `%ChoicEff` / `%MktBlock` macros, Stata `dcreate`, JMP Choice Design, Sawtooth CBC, choicedesign (Python) and DCEDesignSA; and the papers listed at the end.

## Compared with Ngene 1.4

| Area | Ngene 1.4 | DCE-design 0.6 |
|---|---|---|
| **Models** | `mnl`, `rp`, `rppanel`, error components (`ec`, `ecpanel`, `rpec`, `rpecpanel`), random regret | `mnl`, `rp`, `rppanel`. No error components, no random regret. |
| **Random coefficients** | normal, uniform | normal, lognormal (either sign), uniform, triangular |
| **Panel mixed logit** | optimised on a simulated sample of `;rep` respondents who are assumed to answer every row; slow (the manual mentions hours or days for complex designs) | a respondent answers one block (or every row, `panelUnit='design'`); information over all choice sequences of a block, or over simulated respondents; the integral over the coefficients is computed for each sequence by importance sampling around its mode, with control variates and bias corrections, because one set of draws for all sequences overstates the information of long sequences. The search uses a Laplace approximation of that information, first with average blocks, then block by block; reported values come from the panel model itself, and how much such a simulated value moves with the seed is measured by repeating the evaluation. |
| **Criterion** | D, A, B, S, C (WTP), imbalance, combinations | D, A, C (WTP) or S as the objective, per model; weighted sums of criteria of one model through two entries, each on its own scale. Utility balance and choice shares are always reported, and so are the S-error (for the coefficients with a non-zero prior mean) and, when a cost coefficient is known, the C-error and the willingness to pay with its standard errors. No B-error and no imbalance term as objectives (level balance is a constraint here). |
| **Bayesian priors** | normal, uniform; `fixed` (default), `mean`, `median` | normal, uniform; normal priors with a covariance matrix (`priorCovariance`); `mean` (default; `median` for the C-error and the S-error, whose means do not exist when the prior of a coefficient they divide by reaches zero), `median` (searched on a stand-in, the geometric mean of the middle half of the draws), `fixed` |
| **Prior draws** | Halton (default 200), Sobol, MLHS, pseudo-random, Gauss quadrature | scrambled Sobol (default) or randomised Halton. 128 draws in the search, with moves ranked on a few draws first; 2048 for the reported values (64 for `rp` and 16 for `rppanel` models). |
| **Several models** | weighted sum of raw measures | weighted sum; by default each active criterion is scaled against a single-model reference design, so weights mean relative importance |
| **Constants** | left out of the measure unless `;con` | included unless `constants = false` |
| **Bayesian priors in the objective** | only with `mean` or `median` in `;eff`; otherwise the prior means are used | integrated in the default reported criterion; selection of panel refinement moves starts at the prior means |
| **Coding** | linear, dummy, effects; base = last level | the same; base = first level unless `base` says otherwise; `dce_check` prints the mapping |
| **Interactions** | any order; level-specific terms `x.dummy[2]` | up to three varying attributes per term; no level-specific terms |
| **Search** | `swap` (default; relabel/swap/cycle), `mfederov`, `neldermead`; the user picks one; the default runs until stopped | chosen from the specification: exchanges within columns where level frequencies are fixed exactly; in addition level changes and row exchange over the feasible candidate tasks (modified Fedorov) where they have room; exhaustive for problems small enough. Incremental information updates; moves ranked, and for the D-error bounded, by the gradient of the criterion; several starts, the best of them continued by iterated local search; stops by itself |
| **Constraints** | `;cond` only with `swap`; `;reject` / `;require` only with `mfederov` (no level balance) | `reject` and `require` with every method and together with level balance or frequency bounds; an error with a diagnosis when they cannot be met |
| **Dominance** | `*` on alternatives: identical, dominated, repeated in another order | automatic for alternatives with the same utility structure, on all their attributes including fixed ones; also `maxProb` |
| **Level balance** | by construction in `swap`; count bounds `(2-4,...)`; imbalance penalty | strict by default; `frequency` with exact, minimum and maximum counts |
| **Blocking** | minimises correlation between the block number and the columns | balanced blocking (Bliemer, Hess, Collins & Amaris 2026): no level absent from a block, lowest and highest cost in every block, then level balance; reports each block's information |
| **Status quo, opt-out, scenario variables, labelled alternatives** | yes | yes (`fixed`, empty utility, `scenario`, alternative-specific parameters and `altLevels`) |
| **Evaluate an existing design** | `;eval` | `dce_evaluate`, also for `.ngd` files |
| **Start from a design** | `;start` | `Start` / `spec.start`; `dce_update` after a pilot: the estimates become the priors (with their covariance matrix), the search starts from the old cards, and the old and the new design are compared |
| **Full factorial** | `;fact`, all rows or a random fraction, with `;reject` / `;require`; cannot be blocked | `dce_full`: all tasks or all feasible distinct tasks, or a random fraction; blocked and evaluated |
| **Orthogonal designs** | `;orth = sim`, `seq`, `seq2`, `ood`; orthogonal blocking column | `dce_orthogonal`: simultaneous and sequential, arrays of strength 2 with mixed levels found by search (Xu 2002), rows raised to the first size with an array, blocks as a column of the array where possible. No optimal orthogonal-in-the-differences designs (`ood`). |
| **Advice** | warnings on syntax and on level balance | `dce_advise`: size of the problem and time of an exhaustive search, rows and blocks against level balance, observations per parameter, priors, constraints, weakest parameter and sample size, agreement of starts, lower bound on the D-error and the design's efficiency against it |
| **Checks of the specification** | syntax | every coefficient read back in one sentence (level, base level, prior, effect over the range of the attribute); the willingness to pay that the priors imply; warnings for a prior in an implausible unit, a positive cost coefficient and coefficients that no design can tell apart, with their names; errors that name the field for values of the wrong type |
| **Simulation** | not in the manual | `dce_simulate`: simulated respondents answer the design, the multinomial logit is estimated; bias, standard errors, power and the spread of the willingness to pay for a given number of respondents, also for true coefficients other than the priors, and also with the mixed logit itself estimated by maximum simulated likelihood (means and spreads, cross-sectional and panel) |
| **Design for a multinomial logit, estimation of a mixed logit** | not in the manual | `mxlCheck`: every design made for multinomial logits is also evaluated for the panel mixed logit that goes with the model: identified or not, respondents for the means and for the spreads; on request the search returns only a design that identifies it |
| **Sample size** | S-estimates per parameter; S-error as an objective | S-estimates per parameter, the S-error (also as an objective) and the respondents they mean for the blocked design (`result.sampleSize`) |
| **Not in this toolbox** | pivot designs, covariates and segments (`;fisher`), availability and partial-profile designs through candidate files, optimal orthogonal-in-the-differences designs, continuous levels (Nelder-Mead), fold-over | see [Possible extensions](#possible-extensions) |
| **Reproducibility** | draw seeds and algorithm-specific stopping rules | a seed fixes the starts and draws for the selected draw method; store the exact call and versions, and use fixed effort for replay |
| **Automation** | GUI only | functions and a command-line entry (`dce_cli`: JSON in, JSON out), in MATLAB and as a Python package (`python -m dcedesign`) that needs no MATLAB |
| **Self-test** | none | `dce_selftest`: published designs, numerical derivatives, Monte Carlo, enumeration, the panel information against simulation with very many draws. The Python package has a smaller one and is tested against numbers that MATLAB computed |

Ngene scripts are read by `dce_ngene`. It keeps the script's content and the base-level rule, uses the toolbox's conventions for constants, Bayesian priors, the panel unit and model weights, and lists each such case in the result's notes; `'Emulate', true` keeps Ngene's conventions to reproduce Ngene's values. Of the 620 Ngene files from our studies of 2012–2026, 588 (95%) are translated, and 233 designs that were saved together with their scripts are evaluated. Of the other 32 files, 15 use features in the "not in this toolbox" row (optimal orthogonal-in-the-differences designs 7, models with different sets of alternatives 3, continuous levels 2, other syntax 3), 10 are incomplete or cannot be read, and 7 contain inconsistencies detected by the translator or evaluator: an attribute name misspelt in one utility function (5 files), a panel model without random parameters, and a saved design with levels that its script does not list.

## What other tools do, and what was taken from them

| Tool | Worth knowing | Taken |
|---|---|---|
| idefix (R) | modified Fedorov and coordinate exchange; Bayesian DB-error as the mean D-error over supplied draws; reports the share of draws with an infinite D-error; evaluate-only functions | share of draws not identified; evaluate-only mode; search on few draws and re-evaluate on many |
| spdesign (R) | Ngene-like utility strings carrying priors and levels; MNL; RSC, modified Fedorov and random search; exclusions with the Fedorov and random searches | one readable utility syntax; refusing anything that is not understood instead of ignoring it |
| cbcTools (R) | dominance by prior choice probability ("total") and by attributes ("partial"); power by simulation | `maxProb`; the Monte Carlo check of standard errors in the self-test |
| SAS `%ChoicEff`, `%MktBlock` | efficiency for a parameter subset; blocking factor chosen for D-efficiency | `exclude` with nuisance or known parameters |
| JMP, DCEDesignSA | Bayesian D-criterion as the expected log-determinant; radial-spherical quadrature; coordinate exchange; simulated annealing | not taken: the criterion here is the mean D-error, as in Ngene, so that values are comparable with past designs |
| Cuervo, Kessels, Goos & Sörensen (2016) | store each choice set's contribution and update the information matrix from the sets that change, for every prior draw | the incremental update |
| Kessels, Jones, Goos & Vandebroek (2009); Jonker & Bliemer (2019) | a small designed sample of prior points ranks designs as well as a large one | ranking on 8 draws where many moves are left, confirming on all |
| Bliemer & Rose (2010); Ngene forum | designs optimised for MNL do well under panel mixed logit, cross-sectional ones do not; optimise for MNL and evaluate under the panel model | `PanelSurrogate = 'mnl'`, the default until version 0.3. In two of our designs with wide spreads the MNL criterion hardly followed the panel criterion (correlations of 0.14 and 0.30 over 31 designs; 0.70 and 0.99 for the Laplace approximation) |
| Zhang, Mandal & Stufken (2017) | approximations of the panel information matrix (importance sampling, Laplace, joint sampling) and how they rank designs | the idea of searching on a Laplace approximation; the default panel surrogate |
| Bliemer, Rose & Chorus (2017) | dominance from prior signs; row-based search handles task constraints | the dominance rule (tested on their four designs) |

## The other tools at the end of 2026

Checked on 2026-12-30 from the pages named; what a page does not mention is reported as missing, which can be wrong.

| Tool | Version | Has, and this toolbox does not | Not documented in the sources checked, and this toolbox has |
|---|---|---|---|
| Ngene Online | browser version of 2025 (manual of 2025-07-29); Ngene 1.4 for the desktop gets no further updates | random regret; error components; pivot designs; segments with optimised shares; covariates; Gaussian quadrature and MLHS draws; choice-task mock-ups; a link to SurveyEngine | lognormal and triangular coefficients; the panel criterion by block (the manual says that blocking is ignored in panel models); a lower bound on the D-error; simulation; a command line |
| idefix (R) | 1.1.0 (2025-03-13) | individually adaptive designs during the survey (SeqMOD, SeqCEA, SeqKL); a survey application; an option for overlapping attributes | designs for mixed logit models, constraints by expression, dominance, blocking by balance |
| spdesign (R) | 0.0.8 (2026-10-30) | nothing found in the sources checked (it has the C-error and the S-error as objectives, as this toolbox now does) | models other than the multinomial logit, several models, dominance |
| cbcTools (R) | 0.7.1 (2025-10-20) | power by simulation with plots; priors with correlated random parameters; designs made respondent by respondent | an information matrix for mixed logit models, A-error, a bound |
| JMP | 19.2 | partial profiles as an option | mixed logit, constraints by expression |
| Sawtooth Lighthouse Studio | 9.17.4 (December 2026) | many questionnaire versions; partial profiles; adaptive CBC; thresholds for standard errors of simulated answers | priors and efficient designs |
| choicedesign (Python) | 1.1.0 (2026-05-20) | nothing found in the sources checked (it has the C-error, as this toolbox now does) | mixed logit, several models |

Sources: choice-metrics.com (features, pricing, manual of Ngene Online, forum), CRAN pages and vignettes of idefix, spdesign and cbcTools, the JMP 19.2 help on choice designs, the Sawtooth Lighthouse Studio and Discover help, pypi.org/project/choicedesign.

## Possible extensions

In rough order of usefulness for the designs made here:

1. The Python package (`python/`, which runs the toolbox without MATLAB): starts of the search and replications of the simulation in parallel; tests on Linux and macOS, with older Python versions and with other numerical libraries (so far it was run only on Windows with Python 3.14).
2. Criteria: a list of criteria inside one model (a weighted sum now lists the model twice and evaluates it twice); a t-ratio other than 1.96 for the S-error; the B-error.
3. After a pilot: estimating the pilot from its choice data inside the toolbox; estimates in WTP space or with correlated random coefficients; designs that hold over a grid of shifted priors.
4. Speed of the inner loop: a compiled kernel (the interpreted loop makes fewer calls per move since version 0.6.0), and exact evaluation of a move through the matrix determinant lemma for models with many parameters.
5. Panel models: exchanges between blocks in the block-by-block stage (now only within blocks, to keep the blocks' level balance); a second-order control variate for uniform and triangular coefficients (now first order; normal and lognormal coefficients have the exact one); the noise figure for the other simulated values (cross-sectional mixed logit, Bayesian values of a multinomial logit).
6. Simulation with the mixed logit: correlated random coefficients; a likelihood ratio test for the spreads (the t-ratio of a spread is only a guide); an estimator that integrates around each respondent's mode, for long panels with many random coefficients.
7. Mixed logit check: correlated random coefficients (the toolbox has no mixed logit with them).
8. Partial profiles and overlap constraints; export of cards to survey tools.
9. A tighter lower bound on the D-error (with level balance, for Bayesian priors and for more than 5000 feasible tasks).
10. Optimal orthogonal-in-the-differences designs; orthogonal arrays from a catalogue for sizes where the search does not find one.
11. Error components; pivot designs; covariates and segments.

## References

- Bliemer, Hess, Collins & Amaris (2026). On the blocking of non-orthogonal experimental designs for choice experiments. ITLS-WP-26-22.
- Bliemer & Rose (2010). Construction of experimental designs for mixed logit models allowing for correlation across choice observations. Transportation Research Part B 44, 720–734.
- Bliemer, Rose & Chorus (2017). Detecting dominance in stated choice data and accounting for dominance-based scale differences in logit models. Transportation Research Part B 102, 83–104.
- Bliemer, Rose & Hess (2008). Approximation of Bayesian efficiency in experimental choice designs. Journal of Choice Modelling 1, 98–126.
- ChoiceMetrics (2024). Ngene 1.4 User Manual & Reference Guide.
- Cook & Nachtsheim (1980). A comparison of algorithms for constructing exact D-optimal designs. Technometrics 22, 315–324.
- Cuervo, Kessels, Goos & Sörensen (2016). An integrated algorithm for the optimal design of stated choice experiments with partial profiles. Transportation Research Part B 93, 648–669.
- Jonker & Bliemer (2019). On the optimization of Bayesian D-efficient discrete choice experiment designs for the estimation of QALY tariffs that are corrected for nonlinear time preferences. Value in Health 22, 1162–1169.
- Kessels, Jones, Goos & Vandebroek (2009). An efficient algorithm for constructing Bayesian optimal choice designs. Journal of Business & Economic Statistics 27, 279–291.
- Kuhfeld (2010). Marketing Research Methods in SAS (MR-2010).
- Scarpa & Rose (2008). Design efficiency for non-market valuation with choice modelling: how to measure it, what to report and why. Australian Journal of Agricultural and Resource Economics 52, 253–282.
- Traets, Sanchez & Vandebroek (2020). Generating optimal designs for discrete choice experiments in R: the idefix package. Journal of Statistical Software 96(3).
- Zhang, Mandal & Stufken (2017). Approximations of the information matrix for a panel mixed logit model. Journal of Statistical Theory and Practice 11, 269–295.
- Xu (2002). An algorithm for constructing orthogonal and nearly-orthogonal arrays with mixed levels and small runs. Technometrics 44, 356–368.
- Zwerina, Huber & Kuhfeld (1996, in MR-2010E). A general method for constructing efficient choice designs.
