# GLmom 2.10.0

* gev_risk_difference() bounds the change in an exceedance count
  probability when both fits share the same dependence of block ranks.
  It also gives bounds when dependence can differ. The calculation
  accepts fitted models or marginal probabilities and uses lpSolve.

* gev_regression() can fit fixed-grid quantile averages with LME and
  GLME using one preliminary regression. With averages requested,
  coef() returns a named list to retain each set of candidate parameters.
* gev_bootstrap() can generate each common sample from a fitted average
  or an individual GEV and refit all requested methods on that sample.
* gev_validate() and gev_selection() now evaluate the same averages,
  fixed slopes and working slope specifications. Estimated slopes,
  any trimming, and weights are recomputed on each training set.
  Scenario forecasts invert the mixture of the fitted distributions.
  Regression averaging and working Gumbel slopes remain experimental.

* Additional tests check nonstationary return levels at zero and
  near-zero shape for unequally spaced years. We thank Sushan
  ([@sushan5140](https://github.com/sushan5140)) for independently
  reporting the Gumbel limit problem in version 2.0.1 and providing
  a correction and regression tests in
  [PR #1](https://github.com/sygstat/GLmom/pull/1).

# GLmom 2.9.0

* gev_ma() fits fixed-shape submodels with common location and log-scale
  slopes and averages their conditional quantiles. The fitted average
  can be used for prediction, horizon evaluation, exceedance probabilities,
  design levels and bootstrap refitting. This extension is experimental.
* gumbel_slopes() specifies joint preliminary estimation with optional
  regularization of the log-scale variation in gev_ma(), gev_regression()
  and the formula interface to gev_roots().
* ma.gev() retains its historical likelihood weights. Set aic = "smooth"
  to use exp(-Delta AIC / 2). compare_ma() respects each fit's convention,
  including objects created before this option was introduced.

# GLmom 2.8.0

* For unpenalized GEV regressions with varying scale, gev_roots()
  searches for other solutions of the transformed L-moment equations
  at the same slopes. It compares return levels across verified solutions
  and flags intervals where the search or local isolation is inconclusive.
  A formula can be used when the ordinary intercept fit fails.
  Fitting and prediction retain their previous defaults.

# GLmom 2.7.0

* gev_horizon() accepts empirical and deterministic forecasts through
  gev_ensemble(). Compare complete forecast paths on the same inner and
  outer periods as fitted GEV models. Dependence within a path is
  preserved unless independent empirical margins are requested.
* gev_risk() and gev_design() optionally include the empirical
  checkerboard copula for a supplied matrix of past sequences.
  gev_horizon() accepts a training function defining the history at
  each forecast origin. Tied ranks retain their full intervals.
  Existing calls continue to use conditional independence.

# GLmom 2.6.0

* gev_horizon() assesses probabilities of repeated exceedances and
  quantiles of the corresponding order statistics. It can compare
  fixed candidates and an inner selection rule across forecast origins,
  with alternative predictor paths and sensitivity to dependence.
  Fitted GEV11, stationary, regression, model average and external GEV
  predictions can be assessed on the same periods.
* gev_regression() accepts named location and log-scale slopes.
  Conditional refits retain supplied slopes in single and paired
  bootstrap calculations. Ordinary calls still estimate the slopes.
* The nsgev() documentation distinguishes compatibility of the calling
  interface from agreement of preliminary trend estimates.

# GLmom 2.5.1

* lme.gev() and gev_regression() retain a log distance to the finite
  endpoint for varying scales. The GEV11 scalar recovery and optional
  support solver do so as well. Support checks and predictions use
  changes in both location and scale at new predictor values.
* The support solver allows smaller positive excess scales and has a
  smooth scale parametrization at shape zero. When available, an
  admissible unpenalized solution supplies a starting point. The
  penalty and its weight are unchanged. Refit earlier regressions
  near a boundary, including fits that reported convergence. Some
  fitted quantiles can change substantially. The default penalized
  BFGS search of glme.gev11() is unchanged.

# GLmom 2.5.0

* Small exponential differences use a series near zero. This protects
  Gumbel limits and small exceedance probabilities on platforms where
  expm1() loses the difference from one.

* In constant-scale regressions, lme.gev() and gev_regression() can
  retain the distance to a finite endpoint even when that endpoint
  rounds to an observation. The transformed equations and the
  penalized criterion are still checked on the input scale.
  Keep the fitted object for prediction, support checks and risk.
  The printed coefficients can lose the distance to the endpoint.
* The L-skewness solver accounts for ties at the extremes and no
  longer stops the search at a transformed range product of 64.
* ma.gev() centers and scales the sample before fitting. A sample
  mean of zero no longer collapses the bounds on location in the
  optional constrained fits. The profile and the candidates share
  the GEV log likelihood, including its Gumbel limit. The initial
  grid source is reported in start. Refitting may change an adaptive
  grid, its weights and the resulting quantiles.

# GLmom 2.4.0

* gev_forward() constructs outer and inner validation sets from the
  release times of the response. gev_vintage() matches archived
  covariates to the decision time of each observation.
* gev_selection() can use a forecast when available and a specified
  regression otherwise. The rule applies to training and assessment.
  A failed forecast or fit does not change the rule.
* Positive period.weights select one candidate for several quantiles.
  Separate choices remain the default.
* gev_validate() and gev_selection() now share a single procedure for
  each training and test sample. With reuse = TRUE, deterministic
  repeated splits are evaluated once per model within a call.
  The default continues to refit every split.

# GLmom 2.3.0

* Regression predictions reuse scalar summaries such as mean(t) and sd(t)
  from the training sample in both formulas. Previously, a single-row
  I(t - mean(t)) could change a predicted quantile and its support check.
  Refit affected models from earlier versions.
* gev_validate() includes stationary profile fits. Regression forecasts
  can integrate over covariates supplied by a function of training data
  and assessment indices. compare_validation() separates losses above
  and below the quantile and reports observed exceedances.
* gev_scenarios() specifies a distribution over complete model and
  covariate paths. gev_risk() averages count probabilities over paths.
  gev_design() inverts these probabilities, including dependence bounds.
* gev_selection() evaluates a choice of model and penalty on separate
  outer test rows. Choices, incomplete comparisons and fixed candidate
  predictions are retained.

# GLmom 2.2.0

* compare_validation() checks both training and test indices and compares
  only paired predictions. It gives equal weight to each observation
  across overlapping windows and measures the influence of each score.
* gev_regression() fits ordinary and generalized L-moment regressions
  with distinct formulas for location and log scale. Each fit uses the
  same estimated slopes and a constant shape. It can solve the penalized
  problem even if the unpenalized transformed equations fail.
* gev_validate() rebuilds the design for each training set and retains
  every assessment row, including extrapolations and observations
  outside fitted support. Unsuccessful predictions carry a reason.
* gev_bootstrap() can simulate from a named regression and refit all
  methods on the same sample. A failed member invalidates the paired
  replicate. The original single-model interface is retained.

# GLmom 2.1.0

## Numerical checks in nonstationary fits

* Failed Broyden fits in lme.gev11() and glme.gev11(pen = "no") now
  trigger a scalar search at the same WLS slopes. The solution must
  pass both the original tolerance and an independent L-moment check.
  The solver field distinguishes this recovery from a WLS fallback.
* The log-scale regressions in strup.gev11(), GN16.gev11() and lme.gev()
  reject residuals that are zero within roundoff. Constant-scale
  covariate fits do not require this regression. Robust GEV11 trends
  must converge before their coefficients can be used.

## Probabilities and levels over a sequence of blocks

* gev_risk() evaluates the probability of exceeding a specified level
  in at least k blocks. gev_design() solves for a level at a given
  probability. Both report results for independent blocks and sharp
  probability bounds for arbitrary dependence. They accept fitted
  stationary and nonstationary models, averaged quantiles and sequences
  of GEV parameters from other software in the Hosking convention.
* gev_extrapolation() checks new combinations of location and scale
  covariates against the joint convex hull of the training design.
* gev_bootstrap() refits single GEV models at the original design.
  Several statistics or contrasts can be estimated on the same draws.
  Failed replicates are retained. No interval type is selected by default.
* The existing GEV11 solvers use vectorized binomial coefficients for
  the three untrimmed L-moments, in the original summation order.
* glme.gev11(method = "support") uses a positive scale above the endpoint
  constraint and analytic derivatives. The candidate is checked in the
  original units with the existing criterion. BFGS remains the default.

## GEV regression with covariates

* lme.gev() accepts separate location and log-scale formulas. With
  slopes fixed, a scalar search matches transformed L-skewness. A
  second scalar search handles a varying scale. The three equations
  of Shin et al. (2025, Section 6.1) are checked at the fitted values.
  The intercept-only model uses ordinary stationary L-moments.
* predict() evaluates conditional return levels on the training or a
  new design. gev_support() retains observations outside a fitted GEV
  and reports the endpoints and standard Gumbel transforms for valid
  observations. This also works for stationary GLME and GEV11 fits.
* The model-averaging procedure is unchanged.

## Weight and support of the penalty

* glme.gev() and glme.gev11() accept a positive pen.weight or "3/n"
  as discussed in Shin et al. (2026), equation (11). The default is 1.
  sensitivity() updates "3/n" on deletion and includes the weight change
  in the penalty component. Numeric weights remain fixed.
* strict.beta = TRUE excludes shapes outside active beta support. The
  default retains the finite outside cost used in previous versions.
  A warning and beta.outside flag identify estimates beyond the interval.

## Stationary estimation

* The new method = "profile" in glme.gev() projects the first three
  L-moments onto the fixed-shape constraint. It minimizes a scalar
  criterion and accepts vectorized user-defined negative log preferences.
  The default BFGS optimizer is retained. For three or more starts an
  informed starting point replaces the last random start when available.
  A warning identifies a missed improvement at the penalty mode.
* audit_glme() bounds the possible decrease in the objective on a finite
  shape interval by subdividing it. The profile() method evaluates the
  conditional estimates, half-distance, penalty and objective.
* A cumulative sum implementation computes the covariance without the
  n-by-n matrix of pairwise products. Both solvers use it by default.
  Use covariance = "lmoms.cov" to compare with lmomco. A bootstrap
  is used if the covariance is indefinite or poorly conditioned.
* Scalar and profile calculations use the same log-scale beta densities.
  Invalid penalty names fail early. Stationary beta preferences with
  unbounded densities are rejected. Theoretical moments, fixed-shape
  parameters and likelihoods use the continuous Gumbel limit at zero.

## Comparing estimates

* sensitivity() compares penalties and case deletions on a shared
  stationary distance grid. Cumulative sums on either side of a deleted
  rank give the moments and covariances for all deletions. The optional
  decomposition averages the changes due to moments, covariance and
  adaptive penalty over all six orders of substitution.
* GEV11 fitting, transformation, goodness of fit and prediction now
  respect time indices with gaps. Multiple settings in sensitivity()
  share the modified WLS estimates and random starts for each sample.
  No-penalty estimation now respects init.rob.
* predict() returns effective return levels for all four model classes.
  Failed fits cannot silently supply predictions.
* ma.gev() accepts a fixed grid of shapes. compare_ma() separates the
  difference between ordinary likelihood-weighted averages into changes
  in candidate quantiles, weights and grids. The MLE covariance now
  follows the same sign convention as the reported shape. Fixed-shape
  searches start inside the support. Model averaging uses a common
  sample scale, including candidate selection and standard errors.
  These changes can affect the selected submodels and estimates.
* An executable example is installed under examples/analysis.R.

The following changes were also made since the last release (2.0.1).

## Fit diagnostics

* The stationary and GEV11 fits distinguish a fixed beta penalty from
  the adaptive one. If the initial shape estimate is at least 0.5 and
  the adaptive penalty is constant, a warning and the beta.status field
  indicate this. The criterion and estimates are unchanged.
* Stationary fits record the covariance method. The print methods
  identify estimates returned after unsuccessful optimization.

## Bug fixes

* The stationary `glme.gev()` fit could stop prematurely when the objective
  was negative and could give different estimates after a change of units.
  Starting values and optimization now use standardized observations.
  The default BFGS fit uses a smaller finite-difference step and a relative
  tolerance of 1e-10 (the square of the tolerance argument). The estimates,
  covariance information and objective value refer to the input units.
  Estimates may change even when the previous fit reported convergence.
* The GEV11 fit could also stop at a negative objective before reaching
  a minimum. It now uses relative convergence on rescaled data. The
  preliminary trends are fitted without adding fixed offsets to individual
  values. These offsets made estimates depend on the units used in the
  WLS and GN16 regressions. Both the GEV11 L-moment solver and penalized
  fit use the original units for reporting estimates.
* GEV11 estimation now rejects trial parameters that would omit
  observations outside the support when calculating transformed sample
  L-moments. The transformation uses the Gumbel limit at zero shape.
  Only successful candidates are compared by the goodness-of-fit rule.
* `quagev.NS()` now returns Gumbel quantiles when the shape parameter is
  zero in the GEV01, GEV10, GEV11 and GEV20 models. Previously it returned
  `NaN`. For nonzero shape parameters the calculation uses `expm1()` to
  retain precision near zero.
* For Bayesian model averaging, print and summary now report the BMA
  estimates and weights. The predictive standard errors are shown when
  available. The Q-Q plot now uses a surrogate fitted with BMA weights.
  The ordinary MA surrogate remains available in `surr$par`.
* `ma.gev()` now handles initial grids with two or three submodels.
  It also checks the initial grid size, probabilities, weighting method
  and BMA prior. An invalid prior name could previously give zero estimates.
* For a given shape parameter, `ma.gev()` now selects the best converged
  fit over the starting values. The optimization step size is reduced for
  samples with a small scale. Previously, a failed fit could be selected
  even when another starting value gave a converged fit.
* Starting values outside the parameter bounds are skipped. With small
  observations the constrained optimizer could otherwise fail to return.
  Constrained fits are compared at the final parameter values. The optional
  Coles-Dixon and restricted maximum likelihood fits use data divided by
  their sample standard deviation and report estimates in the original units.
  This can affect results obtained with `CD = TRUE` or `remle = TRUE`.
* When a candidate is dropped, `ma.gev()` now uses the same set of shape
  parameters for the weights, prior probabilities, quantiles and covariance
  matrices. Previously, changing the units of measurement could lead to an
  indexing error or incorrect weights. Estimates and standard errors can
  change when a different fit or set of candidates is retained.
* `ma.gev()` now gives an informative error when an adaptive prior is
  requested for `weight = "cvt"`. The existing uniform prior is unchanged.

## References

* The GLME reference has been updated to the article in *Hydrological
  Sciences Journal*, 71(16), 3586-3604 (2026), doi:10.1080/02626667.2026.2729471.
  `citation("GLmom")` now lists the software and the three methods papers.
  The GLME estimating equations and penalty settings are unchanged.

# GLmom 2.0.1

Two corrections to the GLME objective and penalty layer, following the
revised methodology paper (Shin et al., 2026).

## Bug Fixes

* The constant term of the GLME objective now uses `log(det(V))/2`
  (the correct multivariate-normal constant) instead of `log(det(V))`,
  in both `glme.gev()` and `glme.gev11()`. This term does not depend on
  the parameters. The mathematical minimizer is unchanged. The effect
  of this constant on numerical stopping is addressed in version 2.1.0.
* The fixed literature penalties (`pen = "ms"`, `"park"`, `"cannon"`) are
  now evaluated on the shape-parameter interval (-0.5, 0.5), matching
  their definitions in the literature (e.g., the Martins-Stedinger
  geophysical prior), instead of (-1, 0.5). **Estimates obtained with
  these three penalties change**; the adaptive `"beta"`/`"norm"`
  penalties, `"cd"`, and `"no"` are unaffected.

# GLmom 2.0.0

This release integrates the revised GLME methodology of Shin et al.
(2026 revised version of arXiv:2512.20385) for both
the stationary GEV and the non-stationary GEV11 models. All functions and
datasets of v1.3.1 remain available and callable, but several defaults,
hyperparameter presets, and output fields changed, so numerical results
differ from v1.3.1.

## New Features

* New exported functions for the non-stationary GEV11 model:
  - `lme.gev11()` - pure L-moment estimation (renames `gado.prop_11()`;
    Shin et al. 2025b, JKSS).
  - `strup.gev11()` - weighted least squares estimation
    (Strupczewski & Kaczmarek 2001) with the modified final specification.
  - `GN16.gev11()` - quantile-based GN16 estimation.
  - `ran.gev_all()` - random number generation from stationary and
    non-stationary GEV models (gev, gev01, gev10, gev11, gev20).
* New exported penalty function `pk.beta()`, the unified data-adaptive beta
  penalty now shared by the stationary and non-stationary methods.
  `pk.beta.stnary()` is kept as an alias of the new implementation.
* The `PhliuAgromet` documentation now notes the significant increasing
  trend in the annual maxima (Mann-Kendall tau = 0.235, p = 0.033), which
  makes it the recommended example data for the non-stationary methods.
* Fitted objects are now classed (`"glme"`, `"glme11"`, `"lme11"`,
  `"magev"`) with `print()`, `summary()`, and `plot()` methods; `plot()`
  draws quantile-quantile diagnostics (on the standard Gumbel scale for
  the GEV11 fits). The objects remain plain lists, so all documented
  fields stay accessible; a `data` field storing the input series was
  added to support the diagnostics.
* `glme.gev()` and `glme.gev11()` gained arguments `c0` (beta penalty
  support half-width), `q` (fixed beta shape), and `show` (verbose);
  `glme.gev()` also gained `method`, `maxit`, `abstol` for `optim()`.

## Breaking Changes

* **The `streamflow`, `Trehafod`, and `glanteifi` datasets were removed.**
  All three originate from the UK National River Flow Archive (NRFA), whose
  data terms and conditions do not permit making the data available for
  download or redistributing them to third parties, so they cannot be
  shipped in a CRAN package. Users can obtain the underlying series
  directly from the NRFA Peak Flow Dataset
  (\<https://nrfa.ceh.ac.uk/peak-flow-dataset\>). The remaining example
  datasets are `PhliuAgromet`, `bangkok`, and `haenam`; all examples,
  tests, and documentation now use these.
* **Penalty hyperparameter presets were re-tuned** to match Table 1 and
  Eq. (15) of the revised paper:
  - beta `pen.choice` 1-6: (p, c1, c2) = (6,3,1), (6,5,2), (6,7,3),
    (2,3,0.5), (2,5,1), (2,7,1.5)  [was (6,10,5), (6,20,7), (6,30,9),
    (2,10,5), (2,20,7), (2,30,9)].
  - norm `pen.choice` 1-4: (mu, std) = (-0.5,0.25), (-0.5,0.15),
    (-0.6,0.25), (-0.6,0.15)  [std was 0.2/0.1].
* **Default arguments changed**: `glme.gev(ntry=5, pen.choice=1, c1=3, c2=1)`
  (was `ntry=10, pen.choice=NULL, c1=10, c2=5`);
  `glme.gev11(ntry=5, opt.choose="nllh", pen.choice=1, std=0.2, c1=5, c2=2)`
  (was `ntry=10, opt.choose="gof", pen.choice=NULL, std=0.3, c1=10, c2=5`).
* **`glme.gev11()` was restructured** following the revised methodology:
  the penalized estimation now starts from the WLS pre-estimate of
  `strup.gev11()` and uses the fixed asymptotic covariance matrix of the
  sample L-moments (Eq. 26 of the paper, rescaled by 300/n) instead of the
  bootstrap covariance. This is substantially faster.
  - Output field `para.lme` is now returned only when `pen="no"`
    (use `lme.gev11()` to obtain the pure L-moment estimates otherwise).
  - Output fields `strup.org`, `para.wls`, `para.gado`, `lme.sta` are
    still returned for compatibility.
  - New output fields: `convergence`, `pen_pen.choice`, `c0_c1_c2`
    (in addition to `pen`, `p_q`, `c1_c2`, `mu_std`).
  - Argument `glme.pre` is deprecated and ignored (warning);
    `init.rob` is still honored (passed to `strup.gev11()`).
* **`pk.beta.stnary()` behavior changed** (now an alias of `pk.beta()`):
  the adaptive support is (max(-1, xi-c0), min(0.3, xi+c0)) with default
  `c0=0.35` (was 0.3), the q-adaptation triggers at xi <= -0.05 (was 0),
  values outside the support return 1e-100 (was 1), and for fixed `q` the
  default support is (-1, 0.5) (was (-0.5, 0.5)). Consequently the fixed
  literature penalties ("ms", "park", "cannon") inside `glme.gev()` /
  `glme.gev11()` are now evaluated on (-1, 0.5), following the revised
  reference code.
* `init.glme()` is now the multi-model initializer (first argument `data`,
  new arguments `model`, `pretheta`); calls using the old named argument
  `xdat=` still work. The old behavior is available as `init.gevmax()`.
* `glme.gev()` output: parameter vectors are now named (mu, sig, xi) and
  `convergence`, `pen_pen.choice`, `c0_c1_c2` were added. The v1.x fields
  `pen`, `p_q`, `c1_c2`, `covinv.lmom`, `lcovdet` are still returned.

## Deprecated

* `gado.prop_11()` is deprecated in favor of `lme.gev11()`; it still
  returns the v1.x output fields (para.prop, para.gado, para.wls,
  strup.org, lme.sta), now reassembled from `lme.gev11()`,
  `GN16.gev11()`, and `strup.gev11()`.
* `nsgev()` is kept as a convenience wrapper around `lme.gev11()`.

## Internal Changes

* New internal functions: `check.penalty()`, `penalty.fun()` (unified
  penalty dispatcher), `boot.cov()`, `fun.lme.gev11()`, `find_max_beta.pk()`,
  `trans.gum01()` (vectorized).
* Removed internal functions (affects `:::` users only): `pk.beta.ns()`,
  `obj.lme.gev11()`, `gev11.GLD()`, `init.glme.gev11()`,
  `strup.glme.gev11()`, and the old `optim.glme.gev11()` (replaced by
  `opt.glme.gev11()`).
* MAGEV is untouched in this release: `set.prior()` (BMA prior) now uses a
  frozen internal copy of the v1.x beta preference function, so `ma.gev()`
  results are identical to v1.3.1.
* Robustness fixes in the multi-start loops: a failed `optim()`/`nleqslv()`
  try no longer aborts the remaining tries.
* `time.m.gev11()`: fixed the `checkmom=` typo (now `checklmom=FALSE`).
* Console output now uses `message()` or is gated behind `show=TRUE`.

# GLmom 1.3.1

## Bug Fixes

* Replaced all `\dontrun{}` with unwrapped examples or `\donttest{}` per CRAN policy.
* Wrapped `Trehafod` and `glme.gev11()` examples in `\donttest{}` (> 5 sec on Debian).
* Fixed invalid URL for UK National River Flow Archive Peak Flow Dataset.
* Single-quoted acronyms and proper names in DESCRIPTION to avoid spell-check notes.

# GLmom 1.3.0

## Breaking Changes

* **BREAKING**: `glme.gev()` output names changed for consistency:
  - `lme` → `para.lme`
  - `glme` → `para.glme`
  - `nllh.pref` → `nllh.glme`
  - `covinv` → `covinv.lmom`
* **BREAKING**: `ma.gev()` output names changed for consistency:
  - `zp.ma` → `qua.ma`
  - `zp.bma` → `qua.bma`
  - `fin.se.ma` → `fixw.se.ma`
  - `adj.se.ma` → `ranw.se.ma`
  - `numk_ma` and `numk_bma` → `run.numk`
  - `pick_xi_ma` and `pick_xi_bma` → `pick_xi`
  - `remle1` → `para.remle1` (in return and internal use)
  - `remle2` → `para.remle2` (in return and internal use)

## Internal Function Renames

* Renamed internal functions for consistency (these are not exported but may affect code using `:::` accessor):
  - `init.glme()` → `init.gevmax()`
  - `new_pf_norm()` → `pk.norm.stnary()` (with backward-compatible alias)
  - `gev.rl.delta_new()` → `gev.rl.delta()`
  - `lme.boots.new()` → `lme.boots()`
  - `cand.xi.new.paper()` → `cand.xi()`
  - `weight.com.new()` → `weight.com()`
  - `cov.interp.new()` → `cov.interp()`
  - `gev.profxi.mdfy.paper()` → `gev.profxi.mdfy()`
  - `comp.prof.ci.new()` → `comp.prof.ci()`
  - `gev1.CD()` → `mle.gev.CD()`
  - `gev.remle()` → `remle.gev()`
  - `ginit.max()` → `init.gevmax()`
  - `pargev.xifix.ma()` → `pargev.xifix()`
* Penalty functions in `set.prior()` now use `pk.beta.stnary()` from glme.gev.R

# GLmom 1.2.0

## Breaking Changes

* **BREAKING**: `glme.gev11()` output `para.jkss` renamed to `para.lme` for consistency.
  Users accessing `result$para.jkss` should update their code to use `result$para.lme`.
* **BREAKING**: `glme.gev11()` and `gado.prop_11()` output `strup.final` renamed to `para.wls`.
  Users accessing `result$strup.final` should update their code to use `result$para.wls`.
* **BREAKING**: `glme.gev11()` no longer returns `strup.sta` in its output.

## New Features

* Enhanced `glme.gev11()` with new parameters:
  - `glme.pre = "wls"`: Pre-estimation method selection ("wls" or "gado")
  - `choose = "gof"`: Model selection criterion ("gof" for goodness-of-fit, "nllh" for negative log-likelihood)
  - `pen.choice = 6`: Default penalty hyperparameter choice changed from NULL to 6
* New `quagev.NS()` function for calculating quantiles from non-stationary GEV models
  - Supports GEV11, GEV10, GEV20, and stationary GEV00 models
  - Returns time-varying quantiles as vector or matrix
* Enhanced `ma.gev()` with new estimation options:
  - `CD = TRUE`: Coles-Dixon penalized MLE for shape parameter regularization
  - `remle = TRUE`: Restricted MLE with mean/median constraints
  - Returns `mle.CD`, `qua.CD`, `remle1`, `remle2`, `qua.remle1`, `qua.remle2`
  - Returns `quant` in output for convenience
  - BMA outputs now include `bma.se.between` and `bma.se.within`
* New diagnostic plotting functions for MAGEV:
  - `magev.ksensplot()`: K sensitivity analysis to select optimal number of submodels
  - `magev.qqplot()`: 2x2 Q-Q diagnostic plot comparing MLE, LME, surrogate, and REMLE
  - `magev.rlplot()`: Return level plot with 95% confidence intervals
* Added `bangkok` dataset: Annual maximum daily rainfall from Bangkok, Thailand
* Added `haenam` dataset: Annual maximum daily rainfall from Haenam, South Korea

## Bug Fixes

* Improved handling of single quantile (`numq = 1`) in `ma.gev()`

# GLmom 1.1.0

* Added Model Averaging GEV estimation (`ma.gev()`) for high quantile estimation.
  - Combines MLE and L-moment estimates through weighted model averaging
  - Multiple weighting schemes: `like`, `gLd`, `med`, `cvt` and variants
  - Optional Bayesian model averaging (`bma=TRUE`) with normal/beta priors
  - Returns model-averaged quantiles (`qua.ma`) with standard errors
* New dependencies: `ismev`, `Rsolnp`, `zoo`.
* Reference: Shin et al. (2026) SERA, 40(2), 47 (MAGEV method)

# GLmom 1.0.0

* Initial CRAN release.
* Stationary GEV parameter estimation using generalized L-moments (`glme.gev()`).
* Non-stationary GEV11 model estimation (`glme.gev11()`) where location
  (mu) and scale (sigma) parameters vary linearly with time.
  - `para.glme`: Proposed GLME estimates
  - `para.lme`: L-moment based estimates for non-stationary model
* Compatibility functions for Shin et al. (2025, J. Korean Stat. Soc.):
  - `nsgev()`: Simple interface for L-moment based non-stationary estimation
  - `gado.prop_11()`: Comprehensive estimation with multiple methods
* Multiple penalty function options: `"beta"` (default), `"norm"`, `"ms"`
  (Martins-Stedinger), `"park"`, `"cannon"`, `"cd"` (Coles-Dixon), and
  `"no"` (no penalty).
* Flexible hyperparameter specification via `pen.choice` or direct parameters
  (`p`, `c1`, `c2` for beta; `mu`, `std` for normal penalty).
* Included datasets: `streamflow`, `PhliuAgromet`, and `Trehafod`.
* References:
  - Shin et al. (2025a) arXiv:2512.20385 (GLME method)
  - Shin et al. (2025b) J. Korean Stat. Soc. 54:947-970 (Non-stationary L-moment)
