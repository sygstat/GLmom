# GLmom

An R package for **Generalized L-moments Estimation** of the Generalized Extreme Value (GEV) Distribution.

## Overview

This package provides three main estimation approaches for extreme value analysis:

1. **GLME (Generalized L-Moment Estimation)**: Combines L-moments (Hosking, 1990) with penalty functions to regularize the shape parameter, providing more stable estimates especially for small samples (Shin et al., 2026, HSJ).
2. **NS L-moment based estimation**: Pure L-moment equations for non-stationary models without penalty (Shin et al., 2025).
3. **MAGEV (Model Averaging GEV)**: Averages candidate quantiles using weights based on likelihood or L-moment discrepancies (Shin et al., 2026, SERRA).

### The GEV Distribution

For a nonzero shape parameter, the Generalized Extreme Value (GEV)
distribution in Hosking's parameterization has the following CDF on its support.

```
F(x) = exp{-[1 - xi*(x-mu)/sigma]^(1/xi)}
```

where `mu` is location, `sigma > 0` is scale, and `xi` is the shape parameter.
At `xi = 0`, the distribution is Gumbel. For `0 < p < 1`, its quantile
is `mu - sigma * log(-log(p))`. The same formula applies at each time
point when location and scale vary with time.

Note the sign convention: `xi < 0` corresponds to a heavy (Fréchet-type) upper
tail and `xi > 0` to a bounded (Weibull-type) upper tail. This is Hosking's
L-moment convention, used by `lmom`/`lmomco`; the shape parameter reported by
`evd`, `ismev`, and `extRemes` has the opposite sign.

### Non-stationary GEV11 Model

For time-varying extremes, the GEV11 model allows:

- **Location**: `mu(t) = mu0 + mu1 * t`
- **Scale**: `sigma(t) = exp(sigma0 + sigma1 * t)`
- **Shape**: `xi` (constant over time)

## Features

- **Stationary GEV estimation** (`glme.gev`): GLME with various penalty functions
- **Non-stationary GEV11 estimation** (`glme.gev11`): Time-varying parameters with GLME
- **Pure L-moment NS estimation** (`lme.gev11`, new in v2.0.0): Shin et al. (2025) method (renames `gado.prop_11`)
- **Component NS methods** (new in v2.0.0): `strup.gev11` (Strupczewski WLS), `GN16.gev11` (quantile-based GN16)
- **NS random number generation** (`ran.gev_all`, new in v2.0.0) and quantiles (`quagev.NS`)
- **Model averaging estimation** (`ma.gev`): High quantile estimation with multiple weighting schemes
- **Coles-Dixon penalized MLE** (`mle.gev.CD`): MLE with exponential penalty on shape parameter (Coles & Dixon, 1999), available via `ma.gev(..., CD=TRUE)`
- **Restricted MLE** (`remle.gev`): Constrained MLE matching sample mean (or median) and L-scale, available via `ma.gev(..., remle=TRUE)`
- **Shin et al. (2025) compatibility** (`nsgev`, `gado.prop_11`): Pure L-moment based estimation
- **Multiple penalty functions**: `beta`, `norm`, `ms`, `park`, `cannon`, `cd`, `no`
- **Multiple weighting schemes** (MAGEV): `like`, `gLd`, `med`, `cvt`
- **Classed fits with methods** (new in v2.0.0): `print()`, `summary()`, and `plot()` (Q-Q diagnostics) for the objects returned by `glme.gev`, `glme.gev11`, `lme.gev11`, and `ma.gev`
- **MAGEV diagnostic plots**: `magev.ksensplot`, `magev.qqplot`, `magev.rlplot`
- **Example datasets**: `PhliuAgromet`, `bangkok`, `haenam`

## Installation

For the version on [CRAN](https://CRAN.R-project.org/package=GLmom), run

```r
install.packages("GLmom")
```

For the development version on GitHub, run

```r
install.packages("remotes")  # if needed
remotes::install_github("sygstat/GLmom")
```

## Development version 2.10.0

The examples in this section use the GitHub version. See [NEWS.md](NEWS.md)
for changes since version 2.0.1, including the correction to nonstationary
GEV quantiles at zero shape.

### Comparing two exceedance probabilities

Suppose two models give exceedance probabilities of 0.10 and 0.11,
respectively, in each of three years. How much can the probability of
at least two exceedances change? Install the optional `lpSolve` package
for this calculation.

```r
library(GLmom)
gev_risk_difference(rep(0.10, 3), rep(0.11, 3), at.least = 2)
```

Using a common dependence structure for the annual ranks, the first
probability minus the second ranges from -0.03 to 0. Allowing the
dependence to differ between fits gives a wider range from -0.165
to 0.15. The calculation treats the annual probabilities as given.
It also accepts two fitted regressions with a common threshold and
predictor frame, or two GEV parameter tables with aligned rows.

### How much did the estimated return level change?

A fitted level and a change in that level answer different questions.
At constant scale, the location trend determines the entire change
when all methods share slopes. Compare two years with and without
a trend in scale.

```r
library(GLmom)
data(PhliuAgromet)
d <- transform(PhliuAgromet, t = (year - 2000)/10)
av <- list(MA = list(shape = seq(-0.4, 0.3, by = 0.05)))
change <- function(m) {
    q <- predict(m, 100, data.frame(t = c(0, 2.3)))
    v <- q[2, 1, ] - q[1, 1, ]
    c(v, "MA-ms" = unname(v["MA"] - v["ms"]))
}
fit <- function(s) gev_regression(prec ~ t, d, s, init.rob = FALSE, average = av)
change(fit(~1))
m <- fit(~t)
change(m)
set.seed(29107)
b <- gev_bootstrap(m, change, B = 499, generate = "ms")
table(b$ok)
if (all(b$ok)) apply(b$draws, 2, sd)
```

Each simulated sample has one preliminary regression. All three
methods use those slopes. The last column gives the difference of
the changes on each sample. Its standard deviation depends on the
generating model and includes the covariance between methods.
Setting `generate = "MA"` uses the experimental averaged quantile
function to generate each observation. Numerical slopes supplied to
`gev_regression()` remain fixed in every sample. For held-out
predictions, pass the same `average` list to `gev_validate()` or
`gev_selection()`. See [the example](examples/10_paired_changes.R).

### Conditional quantiles at common slopes

Suppose that the location of a block maximum varies linearly with time
and that the scale also changes. Fitting a stationary model to standardized
residuals and transforming its quantiles back can add a nonlinear term to
the location. `gev_ma()` fits the two intercepts for each specified shape
while keeping the location and log-scale slopes unchanged.

```r
library(GLmom)
data(PhliuAgromet)
d <- transform(PhliuAgromet, t = (year - 2000)/10)
k <- seq(-0.40, 0.30, by = 0.05)
s <- gumbel_slopes(scale.sd = 0.2)
a <- gev_ma(prec ~ t, d, ~t, shape = k, slopes = s)
g <- gev_regression(prec ~ t, d, ~t, slopes = s)
predict(a, c(10, 100), data.frame(t = 2.3))
predict(g, c(10, 100), data.frame(t = 2.3))
gev_risk(a, 300, newdata = data.frame(t = (2024:2028 - 2000)/10))
```

The optional preliminary Gumbel regression estimates both sets of
slopes together. The penalty is one half when the sample standard
deviation of the fitted log scales is 0.2 in this example. Compare with
`~1` for log scale and examine the prediction rows before extrapolation.
The experimental average uses the first two L-moments at each fixed
shape. Its performance depends on the design, the grid and the slope
estimator. See [the worked example](examples/09_regression_average.R).

To compare weight conventions at the same stationary candidates, use
`ma.gev(..., shape = k, aic = "legacy")` and `aic = "smooth"`. The
default relative weights are exp(-Delta AIC). The smooth option uses
exp(-Delta AIC / 2). For `like` methods the likelihood is evaluated at
the L-moment estimates. `compare_ma()` applies each fit's own convention.

### Alternative solutions at the same slopes

When the scale varies, different combinations of the intercepts and
shape can satisfy the same three transformed L-moment equations.
These constructed observations illustrate the effect on return levels.

```r
library(GLmom)
d <- data.frame(
  y = c(.1712, .9128, -1.0495, 1.3832, -.1191, -.6871,
        .0505, .9645, -.1059, -.3875, -.1403, .1713),
  small = c(1, rep(0, 10), 1))
m <- gev_regression(y ~ 1, d, ~ small, pen = "no",
                    slopes = list(log.scale = c(small = -log(9))))
a <- gev_roots(m, c(10, 100), data.frame(small = 0))
a$solutions
a$regions
a$levels
```

For `small = 0` the three 100-block return levels are 3.924, 2.178
and 1.753. The first is from the original fit. The spread measures
sensitivity to the choice of solution. It has no confidence level.
Inspect `a$unresolved` before interpreting the results. The numerical
search can miss very close roots. It leaves the original fit unchanged.
If the ordinary intercept fit fails, call `gev_roots(y ~ 1, data = d,
log.scale = ~ small, init.rob = FALSE)` to fit the slopes and search
directly. Check `original.error` as well as the number of admissible
solutions. Use `slopes` to supply fixed slopes as in the example.

### Comparing forecasts for consecutive blocks

For a threshold to be exceeded twice over the next two blocks, both
maxima must exceed it. A sample of previous pairs can be used directly
as a benchmark. A fitted GEV can instead supply the marginal distributions.
Use the ranks of previous pairs to examine dependence without changing
these margins. Each row below contains a complete pair.

```r
d <- data.frame(y = c(4, 1, 5, 7, 5, 9, 6, 7, 4, 8))
s <- list(last = list(train = 1:8, test = 9:10))
pairs <- function(a) matrix(a$y, ncol = 2, byrow = TRUE)
past <- function(a) {
  h <- pairs(a)
  function(future) gev_ensemble(h)
}
models <- list(past = past, GEV = function(a)
  glme.gev(a$y, pen = "no", method = "profile"))
ind <- gev_horizon(models, d, s, "y", level = 6, at.least = 2)
dep <- gev_horizon(models, d, s, "y", level = 6, at.least = 2,
                   history = pairs)
cbind(model = dep$fixed$model, observed = dep$fixed$observed,
      original = ind$fixed$estimate, history = dep$fixed$estimate)
```

With actual forecast data, form the history from complete sequences
available by the decision time. For example, arrange previous forecast
errors by week and forecast lead. Check the dates before reshaping a
record with gaps. Dependence in a short history may be poorly estimated.
See `?gev_ensemble` for empirical quantiles and `?gev_risk` for the
checkerboard calculation.

### Will a threshold be exceeded twice in five years?

Each five-year period supplies a single outcome for this question.
The second largest annual maximum exceeds the threshold exactly
when at least two years exceed it. A threshold estimated from the
training record is recomputed at each forecast origin.

```r
data(PhliuAgromet)
d <- transform(PhliuAgromet, t = year - min(year) + 1)
g <- gev_forward(d$t, d$t - 1, d$t, 7:8, ceiling(d$t / 5), inner = 2)
models <- list(fixed = function(x) glme.gev(x$prec, pen = "no"),
               trend = function(x) lme.gev(prec ~ t, x, init.rob = FALSE))
threshold <- function(x) quantile(x$prec, 0.9, type = 8)
z <- gev_horizon(models, d, g$splits, "prec", threshold, risk = 0.1,
                 at.least = 1:2, time = "t", inner = g$inner,
                 criterion = "brier", stress = c(0, 0.1, 0.5, 1))
z$selected
z$stress$choices
```

The inner comparison uses the Brier score for both counts. The
chosen candidate is then used to predict event probabilities and
the 0.90 quantiles of the two largest observations in a new period.
The stress calculation mixes independent ranks with a common rank
across the five years. Each weight is an assumption. Check the
number and timing of the inner assessments before interpreting
differences in loss. Two periods provide little information on
rare events. See `?gev_horizon` for the interface to other estimators.

To check how a specified time trend affects the estimates, fix the
two slopes and estimate the intercepts and shape conditionally.

```r
tr <- d[g$splits[[1]]$train, ]
a <- gev_regression(prec ~ t, tr, ~ t,
                    slopes = list(location = c(t = 0.5),
                                  log.scale = c(t = 0.02)))
coef(a)
```

### Checking a finite endpoint

A fitted upper endpoint can round to the largest observation even
when the observation lies within the support. A regression with constant or
varying scale can retain the log distance at a limiting row.
Keep the fitted object when computing tail probabilities. Use
`gev_support(fit)$inside` to check membership. Reconstructing the
endpoint from a printed coefficient table can discard the gap.
The same representation is used for new rows, validation, and
probabilities from `gev_risk()` and `gev_scenarios()`.

Refit models from earlier development versions if a varying scale put
a fitted endpoint near an observation. In some samples the penalized
search had stopped at a larger objective even when it reported convergence.
The support solver now uses an admissible unpenalized fit as a starting
point when available. The default BFGS option of `glme.gev11()` is unchanged.

An observation inside the support may still have a large effect on a
return level. The [worked example](examples/06_endpoint_sensitivity.R)
compares a small measurement change and a deletion at the same prediction
point, and simulates from the fitted model for comparison.

### Comparing quantiles under the same regression slopes

```r
library(GLmom)
data(fremantle, package = "ismev")
d <- transform(fremantle, t = Year - 1896)
pen <- c(LME = "no", MS = "ms")
set.seed(101)
fit <- gev_regression(SeaLevel ~ t + SOI, d, log.scale = ~ SOI, pen = pen)
at <- data.frame(t = 40, SOI = c(-1, 0, 1))
gap <- function(fit) {
  q <- predict(fit, 100, at)[, 1, ]
  q[, "MS"] - q[, "LME"]
}
gap(fit)
set.seed(812)
b <- gev_bootstrap(fit, gap, B = 49, generate = "MS")
table(b$ok)
apply(b$draws[b$ok, , drop = FALSE], 2, sd)
```

The two fits use the same estimated slopes within a sample. Each
bootstrap sample is generated once and both methods are refitted.
The 49 draws here illustrate the call. Inspect unsuccessful fits
before summarizing the draws. Additional draws reduce simulation error
but cannot ensure the nominal coverage of a percentile interval. This
matters particularly for long return periods and short records. These
calculations assume independent block maxima and fixed covariates.

```r
id <- seq_len(nrow(d))
folds <- lapply(id, function(i) list(train = id[-i], test = i))
set.seed(301)
z <- gev_validate(SeaLevel ~ t + SOI, d, folds, c(10, 100), pen = pen)
v <- compare_validation(z, "LME", "MS")
v$summary
d$Year[with(v$influence, index[return.period == 100 & reversal])]
```

The second example holds scale constant. For the estimated 0.99
quantile, dropping the loss for 1909 from the average reverses
the sign of the mean difference. This removes one score without
refitting the other samples. An omitted response can exceed the
fitted upper endpoint even at an interpolated predictor combination.
Inspect `inside` and `in.hull` in `z` separately.

### Which predictors are available at the time of prediction?

For a forecast made before the year starts, the SOI observed during
that year may be unavailable. In this example each past SOI in the
training set has equal probability. The forecast is the quantile of
the resulting mixture. Each test set consists of a single year.

```r
calendar <- d$t
past <- function(train, test) {
  w <- setNames(rep(1, nrow(train)), as.character(train$Year))
  paths <- lapply(train$SOI, function(x) data.frame(t = calendar[test], SOI = x))
  list(paths = setNames(paths, names(w)), weights = w)
}
ahead <- lapply(61:65, function(j) list(train = seq_len(j - 1), test = j))
s <- gev_validate(SeaLevel ~ 1, d, ahead, c(10, 100), pen = pen)
f <- gev_validate(SeaLevel ~ t + SOI, d, ahead, c(10, 100),
                  pen = pen, future = past, init.rob = FALSE)
compare_validation(s, "LME", "LME", f)$diagnostics
```

The stationary fit uses the original observations. The regression uses
transformed L-moments. Exceeding a fitted quantile and exceeding the
upper endpoint of a distribution are different events. When all maxima
fall below both fitted quantiles, the difference in losses is determined
by the difference in the predicted levels and the return period.

For model selection, use separate data for choosing and evaluating a
model. Here the five most recent training years are predicted in turn.
Both the regression design and the distribution of SOI are estimated
again for each of those predictions. The assessment year enters neither
calculation.

```r
spec <- list(S = SeaLevel ~ 1, T = SeaLevel ~ t,
             C = list(formula = SeaLevel ~ t + SOI, future = past))
recent <- function(ids) lapply(tail(ids, 5), function(j)
  list(train = ids[ids < j], test = j))
sel <- gev_selection(spec, d, ahead, recent, 10, pen = pen, init.rob = FALSE)
sel$choices
compare_validation(sel$fixed$T, "LME", "selected", sel$selected)$summary
```

The selected model can have a larger loss than a fixed model. The
short assessment period illustrates the calculation. A longer series
is needed to investigate the frequency of rare exceedances.

### What if a forecast has not yet been issued?

In this example, a predictor is issued before some of the annual
maxima and after others. The data and the release dates are simulated.
We fit a regression on past forecasts that were available in time. When
there is no forecast for a target, we use a time trend fitted to all
the available maxima.

```r
set.seed(907)
year <- 1:70
a <- data.frame(x = rnorm(70))
issued <- ifelse(year %% 4 == 0, year, year - 2)
v <- gev_vintage(year, year - 1, a, valid = year, issued = issued)
annual <- data.frame(y = 10 + year / 20 + a$x - log(-log(runif(70))),
                     t = year, x = v$data$x)
g <- gev_forward(year, year - 1, year + 1, assess = 12:14,
                 block = ceiling(year / 5), inner = 3)
candidates <- list(F = list(formula = y ~ t + x,
                            available = !is.na(v$audit$record), fallback = "T"),
                   T = y ~ t)
out <- gev_selection(candidates, annual, g$splits, g$inner, c(10, 50),
                     init.rob = FALSE, reuse = TRUE, period.weights = c(1, 1))
out$choices
with(out$fixed$F, table(source, return.period))
```

The regression and the time trend are assessed on the same dates.
The decision to use the time trend is made from the issue record
before the response is observed. An estimation failure remains a
failure. The example supposes that a maximum becomes available one
year after its target. A fit is held fixed for each five-year block,
but the available forecast is determined separately for each year.

With equal weights, a single model and penalty are selected for the
two quantiles by their average loss. The choice need not minimize the
loss for either quantile separately. If a coherent set of return levels
is required, specify the weights before evaluating the forecasts.
With `period.weights = NULL` the model and penalty can differ between
return periods and the estimated quantiles may cross.

Use `reuse = TRUE` only for deterministic calculations with
`init.rob = FALSE`. A split is reused within the call only if the
original training and test indices, including their order, agree.

### What if several future years share one covariate path?

The following two paths and their probabilities are illustrative.
One path applies to all three years. Given the path, the middle column
of risk estimates assumes independent annual maxima. The bounds allow
dependence within each path. To obtain a design level, the probability
is averaged over the paths before it is inverted.

```r
m <- lme.gev(SeaLevel ~ t + SOI, d, init.rob = FALSE)
paths <- list(a = list(object = m, newdata = data.frame(t = 94:96, SOI = c(-1, 0, 0))),
              b = list(object = m, newdata = data.frame(t = 94:96, SOI = c(1, 1, 0))))
z <- gev_scenarios(paths, c(a = 0.4, b = 0.6))
gev_risk(z, 1.9, at.least = 1:2)
gev_design(z, 0.1, at.least = 1:2)
```

### Which observations affect the estimated return level?

```r
library(GLmom)
data(haenam)
set.seed(1)
fit <- glme.gev(haenam$X1, method = "profile")
predict(fit, c(20, 100, 200))
audit_glme(fit)
z <- sensitivity(fit, c("beta", "ms"), delete = "each", decompose = TRUE)
z$year <- c(NA, haenam$year)[z$deleted + 1]
z[order(-abs(z$change))[1:5],
  c("year", "setting", "change", "moments", "covariance", "penalty")]
```

The estimated 100-year return level for Haenam is 506.78 mm under
the default beta penalty. Omitting 1981 reduces the estimate by
88.22 mm. Replacing the sample L-moments, covariance and penalty
one at a time gives different increments depending on the order of
replacement. Averaging the six orders gives changes of -55.50, -3.32
and -29.39 mm, respectively. These contributions describe a calculation.
They do not identify the most accurate estimator.

The stationary profile solver searches a finite grid and refines local
minima. For built-in penalties, `audit_glme()` bounds the possible
improvement in the criterion on the search interval. User-defined penalties
should be vectorized and may need a finer grid. A profile of the GLME
criterion does not provide likelihood confidence intervals.

### What changes when an observation is missing?

```r
data(PhliuAgromet)
set.seed(123)
ns <- glme.gev11(PhliuAgromet$prec)
sensitivity(ns, c("no", "beta"), delete = c(12, 40), time = 40)
```

The comparison holds the reference time fixed and re-estimates the
trends after each deletion. Use `time` in a direct GEV11 fit to retain
gaps. For a comparison of trimmed and untrimmed model averages, see
`?compare_ma` and the example in `system.file("examples", "analysis.R",
package = "GLmom")`.

> **Note (v2.0.0/2.0.1):** the GLME penalty presets and several defaults were
> re-tuned following the revised paper (Shin et al., 2026, HSJ), so numerical
> results differ from v1.3.1; v2.0.1 additionally corrects the objective
> constant and evaluates the fixed penalties (`ms`, `park`, `cannon`) on
> (-0.5, 0.5). All v1.3.1 functions remain available.
> The `streamflow`, `Trehafod`, and `glanteifi` datasets were removed
> because their source (UK National River Flow Archive) does not permit
> redistribution; see `NEWS.md` for details.

## Quick Start

```r
library(GLmom)

# Stationary GEV
data(haenam)
result <- glme.gev(haenam$X1)
result            # classed object: print/summary/plot methods (v2.0.0)
result$para.glme  # fields remain directly accessible: (mu, sigma, xi)

# Non-stationary GEV11
data(PhliuAgromet)
result <- glme.gev11(PhliuAgromet$prec)
result$para.glme  # (mu0, mu1, sigma0, sigma1, xi)

# Pure L-moment method (Shin et al. 2025)
result_lme <- lme.gev11(PhliuAgromet$prec)
result_lme$lme.gev11
```

## Examples

### 1. Stationary GEV Estimation

```r
library(GLmom)
data(haenam)
x <- haenam$X1  # 52 annual maxima of daily rainfall, Haenam, Korea

# Default: beta penalty (adaptive), preset pen.choice = 1
set.seed(1)
result <- glme.gev(x)
result$para.glme  # GLME estimates
#>       mu      sig       xi
#> 113.1647  37.1897  -0.3230
result$para.lme   # Traditional L-moment estimates
#>       mu      sig       xi
#> 113.4524  37.3533  -0.3104

# Compare different penalty functions
glme.gev(x, pen = "beta")$para.glme[3]    # xi ~= -0.323
glme.gev(x, pen = "ms")$para.glme[3]      # xi ~= -0.221 (Martins-Stedinger)
glme.gev(x, pen = "park")$para.glme[3]    # xi ~= -0.263
glme.gev(x, pen = "no")$para.glme[3]      # xi ~= -0.310 (no penalty = L-moment)
```

Starting with version 2.1.0, `glme.gev()` standardizes the observations
internally and reports the estimates in the original units. For Haenam,
the estimated 100-year return level is 506.78 mm, or 0.50678 m if the
observations are supplied in meters.

### 2. Non-stationary GEV11 Estimation

```r
library(GLmom)
data(PhliuAgromet)
x <- PhliuAgromet$prec  # 40 years of annual max daily precipitation, Thailand

# Estimate with GLME (default: beta penalty, pen.choice = 1)
set.seed(123)
result <- glme.gev11(x, ntry = 10)

# GLME estimates (with penalty)
result$para.glme
#>      mu0      mu1   sigma0   sigma1       xi
#> 126.6157   0.5699   2.7563   0.0408  -0.0375

# L-moment estimates (no penalty) - Shin et al. (2025)
set.seed(123)
result_lme <- lme.gev11(x, ntry = 10)
result_lme$lme.gev11
#>      mu0      mu1   sigma0   sigma1       xi
#> 126.7738   0.5699   2.7591   0.0408  -0.0303

# Interpretation:
# - mu0 = 126.6: baseline location at t=0
# - mu1 = 0.57: location increases ~0.6 mm per year
# - sigma0, sigma1: log-scale parameters (scale also increases over time)
# - xi = -0.04: near-Gumbel upper tail (Hosking convention: xi < 0 is Frechet-type)

# Companion methods (new in v2.0.0)
strup.gev11(x)$strup.mdfy      # WLS (Strupczewski & Kaczmarek 2001)
GN16.gev11(x)$para.gado.org    # GN16 method
```

### 3. Shin et al. (2025) Compatibility Functions

For users following the methodology in Shin et al. (2025):

```r
library(GLmom)
data(PhliuAgromet)

# Recommended interface (v2.0.0): lme.gev11()
set.seed(123)
result0 <- lme.gev11(PhliuAgromet$prec, ntry = 10)
result0$lme.gev11

# Simple wrapper - returns proposed L-moment estimates
set.seed(123)
result1 <- nsgev(PhliuAgromet$prec, ntry = 10)
result1$para.prop
#>      mu0      mu1   sigma0   sigma1       xi
#> 126.7738   0.5699   2.7591   0.0408  -0.0303

# Comprehensive output - multiple estimation methods (deprecated wrapper)
result2 <- gado.prop_11(PhliuAgromet$prec, ntry = 10)

# Compare methods:
result2$para.prop    # Proposed L-moment method (= lme.gev11)
result2$para.gado    # GN16 method (= GN16.gev11()$para.gado.org)
result2$para.wls     # Weighted Least Squares (= strup.gev11()$strup.mdfy)
result2$lme.sta      # Stationary L-moments (mu, sigma, xi)
```

### 4. Comparing Penalty Functions

```r
library(GLmom)
data(PhliuAgromet)

# All penalty options for non-stationary model
penalties <- c("beta", "norm", "ms", "park", "cannon", "cd", "no")

results <- sapply(penalties, function(p) {
  set.seed(123)
  r <- glme.gev11(PhliuAgromet$prec, ntry = 10, pen = p)
  r$para.glme[5]  # shape parameter xi
})

print(round(results, 4))
#>  beta.xi norm.xi   ms.xi park.xi cannon.xi   cd.xi   no.xi
#>  -0.0375 -0.0539 -0.0670 -0.0264   -0.0560 -0.0182 -0.0303
```

### 5. Custom Hyperparameters

```r
library(GLmom)
data(haenam)

# Preset choices (1-6 for beta, 1-4 for norm; Table 1 / Eq. 15 of the paper)
glme.gev(haenam$X1, pen = "beta", pen.choice = 2)
glme.gev(haenam$X1, pen = "norm", pen.choice = 1)

# Beta penalty with custom hyperparameters (set pen.choice = NULL)
glme.gev(haenam$X1, pen = "beta", pen.choice = NULL, p = 6, c1 = 5, c2 = 2)

# Normal penalty with custom mean and std
glme.gev(haenam$X1, pen = "norm", pen.choice = NULL, mu = -0.5, std = 0.2)
```

### 6. Model Averaging for High Quantiles (MAGEV)

```r
library(GLmom)
data(haenam)
x <- haenam$X1

# Model averaging with likelihood weights (default)
set.seed(42)
result <- ma.gev(x, quant = c(0.95, 0.99, 0.995), weight = 'like1', B = 200)

# Compare estimates
result$qua.mle    # MLE quantiles
#> [1] 310.72 569.44 741.63
result$qua.lme    # L-moment quantiles
#> [1] 295.67 494.90 615.84
result$qua.ma     # Model-averaged quantiles (recommended)
#> [1] 296.38 517.61 659.83

# Standard errors
result$fixw.se.ma # SE under fixed weights
result$ranw.se.ma # SE under random weights

# Using generalized L-moment distance weights
result2 <- ma.gev(x, quant = c(0.99), weight = 'gLd')
print(result2$w.ma)  # Model weights across K submodels

# Using Bayesian Model Averaging
result3 <- ma.gev(x, quant = c(0.99), bma = TRUE, pen = "norm")
print(result3$qua.bma)
```

### 7. Coles-Dixon Penalized MLE and Restricted MLE

The `ma.gev()` function provides optional access to two additional estimation
methods via `CD` and `remle` arguments.

**Coles-Dixon penalized MLE** (`mle.gev.CD`) applies an exponential penalty on the shape parameter to prevent extreme negative estimates, following Coles & Dixon (1999).

**Restricted MLE** (`remle.gev`) maximizes the GEV likelihood subject to moment constraints. Two stages are computed:

- **Stage 1** (`remle1`): Single constraint — the GEV mean (L1) matches the sample mean
- **Stage 2** (`remle2`): Dual constraints — both L1 and L2 (L-scale) match the sample L-moments

```r
library(GLmom)
data(haenam)
x <- haenam$X1

# CD-MLE: Coles-Dixon penalized MLE
result_cd <- ma.gev(x, quant = c(0.99, 0.995), weight = "like1",
                    B = 50, CD = TRUE)
result_cd$mle.CD   # Coles-Dixon penalized MLE parameters (mu, sigma, xi)
result_cd$qua.CD   # Quantiles from CD-MLE

# REMLE: Restricted MLE with mean constraint
result_re <- ma.gev(x, quant = c(0.99, 0.995), weight = "like1",
                    B = 50, remle = TRUE)
result_re$remle1      # REMLE stage 1 parameters (mean constraint)
result_re$qua.remle1  # Quantiles from REMLE stage 1
result_re$remle2      # REMLE stage 2 parameters (mean + L-scale constraints)
result_re$qua.remle2  # Quantiles from REMLE stage 2

# Combined: all methods at once
result_all <- ma.gev(x, quant = c(0.98, 0.99, 0.995), weight = "like1",
                     B = 50, CD = TRUE, remle = TRUE)
result_all$qua.mle     # Standard MLE quantiles
result_all$qua.CD      # CD-penalized MLE quantiles
result_all$qua.remle1  # REMLE (mean) quantiles
result_all$qua.remle2  # REMLE (mean + L-scale) quantiles
result_all$qua.ma      # Model-averaged quantiles
```

## Datasets

| Dataset          | Description                                        | n  | Variables |
| ---------------- | -------------------------------------------------- | -- | --------- |
| `PhliuAgromet` | Annual max daily precipitation, Phliu, Thailand (1984-2023, has trend) | 40 | year, prec, ... |
| `bangkok`      | Annual max daily rainfall, Bangkok                 | 58 | X1-X5     |
| `haenam`       | Annual max daily rainfall, Haenam, Korea           | 52 | year, X1  |

```r
# Load and explore datasets
data(PhliuAgromet)
head(PhliuAgromet$prec)
#> [1] 108.1 103.1 140.5 137.6 188.9 123.8
```

## Function Reference

### Main Functions

| Function              | Description                        | Output                                                                          |
| --------------------- | ---------------------------------- | ------------------------------------------------------------------------------- |
| `gev_roots()` | Solutions at fixed regression slopes | Return levels and unresolved intervals |
| `gev_regression()` | Jointly specified location and log scale | Matched GEV fits |
| `gev_vintage()` | Match a forecast to a decision time | Predictors and issue records |
| `gev_forward()` | Account for delayed observations | Outer and inner splits |
| `gev_validate()` | Assess held-out observations | Quantile losses and support |
| `gev_ensemble()` | Supply complete empirical or deterministic paths | Benchmark for horizon assessment |
| `gev_horizon()` | Evaluate repeated exceedances and order statistics | Forecasts, scores and choices by dependence assumption |
| `gev_selection()` | Evaluate model and penalty choices | Decisions, scores and predictions |
| `compare_validation()` | Compare validation results | Paired losses and diagnostics |
| `gev_risk()`, `gev_design()` | Evaluate sequences of maxima | Risks and design levels |
| `glme.gev()`        | Stationary GEV estimation          | `para.glme`, `para.lme`, `nllh.glme`, `convergence`                     |
| `glme.gev11()`      | Non-stationary GEV11 (GLME)        | `para.glme`, `nllh.glme`, `convergence`, `para.wls`, `para.gado`, ...  |
| `lme.gev11()`       | Pure L-moment NS estimation (v2.0.0) | `lme.gev11`, `precis`                                                     |
| `strup.gev11()`     | WLS estimation (Strupczewski)      | `strup.para`, `strup.mdfy`                                                  |
| `GN16.gev11()`      | GN16 estimation                    | `para.gado.org`, `para.gado.mdfy`                                           |
| `ran.gev_all()`     | NS GEV random number generation    | numeric vector                                                                  |
| `ma.gev()`          | Model averaging for high quantiles | `qua.ma`, `qua.mle`, `qua.lme`, `w.ma`, `qua.CD`, `qua.remle1`, ... |
| `nsgev()`           | Simple L-moment interface          | `para.prop`, `precis`                                                       |
| `gado.prop_11()`    | Comprehensive L-moment (deprecated) | `para.prop`, `para.gado`, `para.wls`, `lme.sta`                        |
| `quagev.NS()`       | NS GEV quantile function           | quantiles (vector/matrix)                                                       |
| `magev.ksensplot()` | K sensitivity plot                 | optimal K value                                                                 |
| `magev.qqplot()`    | Q-Q diagnostic plot                | (graphical)                                                                     |
| `magev.rlplot()`    | Return level plot                  | (graphical)                                                                     |
| `print()` / `summary()` / `plot()` | Methods for fitted objects (`glme`, `glme11`, `lme11`, `magev` classes) | console summary / Q-Q diagnostics |

### Auxiliary Estimation Functions (via `ma.gev()`)

| Function         | Description                            | Activated by                | Output                                                     |
| ---------------- | -------------------------------------- | --------------------------- | ---------------------------------------------------------- |
| `mle.gev.CD()` | Coles-Dixon penalized MLE for GEV      | `ma.gev(..., CD=TRUE)`    | `$mle.CD`, `$qua.CD`                                   |
| `remle.gev()`  | Restricted MLE with moment constraints | `ma.gev(..., remle=TRUE)` | `$remle1`, `$qua.remle1`, `$remle2`, `$qua.remle2` |

- **`mle.gev.CD()`**: Maximizes the GEV log-likelihood with an exponential penalty on the shape parameter ξ (Coles & Dixon, 1999). The penalty is neutral for ξ ≥ 0 and increasingly penalizes extreme negative ξ values, reducing the weight given to very heavy upper tails.
- **`remle.gev()`**: Maximizes the GEV log-likelihood subject to equality constraints. Stage 1 constrains the distribution mean (L1) to match the sample mean. Stage 2 additionally constrains L-scale (L2) to match the sample L-scale. Uses `Rsolnp::solnp()` for constrained optimization with multiple random starting points.

### Penalty Functions

| Penalty    | Description             | Parameters            | Reference                  |
| ---------- | ----------------------- | --------------------- | -------------------------- |
| `beta`   | Adaptive beta (default) | `p`, `c0`, `c1`, `c2` | Shin et al. (2026, HSJ)  |
| `norm`   | Normal distribution     | `mu`, `std`       | -                          |
| `ms`     | Martins-Stedinger       | Beta(6,9) fixed       | Martins & Stedinger (2000) |
| `park`   | Park                    | Beta(2.5,2.5) fixed   | -                          |
| `cannon` | Cannon                  | Beta(2,3.3) fixed     | -                          |
| `cd`     | Coles-Dixon             | exponential           | Coles & Dixon (1999)       |
| `no`     | No penalty              | -                     | Pure L-moments             |

### Weighting Schemes (MAGEV)

| Weight                                | Description                   | Trim       |
| ------------------------------------- | ----------------------------- | ---------- |
| `like`, `like0`, `like1`        | Likelihood-based (AIC)        | 0, 0, 1    |
| `gLd`, `gLd0`, `gLd1`, `gLd2` | Generalized L-moment distance | 0, 0, 1, 2 |
| `med`, `med1`, `med2`           | Median + L-moment distance    | 0, 1, 2    |
| `cvt`                               | Fixed-shape ML scores         | -          |

Adaptive BMA priors are available for `like`, `gLd`, `med` and their trimmed
variants. For `cvt`, the only BMA case is the uniform prior obtained with
`pen = "norm"` when the L-moment estimate of the shape parameter is nonnegative.

### Helper Functions

| Function             | Description                              |
| -------------------- | ---------------------------------------- |
| `glme.like()`      | GLME likelihood function                 |
| `init.glme()`      | Multi-start initialization (gev00/gev11) |
| `init.gevmax()`    | Parameter initialization (v1.x)          |
| `pargev.kfix()`    | GEV with fixed shape                     |
| `MS_pk()`          | Martins-Stedinger penalty                |
| `pk.beta()`        | Unified adaptive beta penalty (v2.0.0; alias `pk.beta.stnary()`) |
| `pk.norm.stnary()` | Normal penalty function                  |
| `cd.hos()`         | Coles-Dixon penalty for `mle.gev.CD()` |

## Authors

- **Yonggwan Shin**, Senior Researcher, Electronics and Telecommunications Research Institute, Korea ([syg.stat@etri.re.kr](mailto:syg.stat@etri.re.kr))
- **Seokkap Ko**, Principal Researcher, Electronics and Telecommunications Research Institute, Korea ([softgear@etri.re.kr](mailto:softgear@etri.re.kr))
- **Jihong Park**, Chonnam National University, Korea ([jihong8090@gmail.com](mailto:jihong8090@gmail.com))
- **Yire Shin**, Ph.D, Chonnam National University, Korea ([shinyire87@gmail.com](mailto:shinyire87@gmail.com))
- **Jeong-Soo Park**, Professor, Chonnam National University, Korea ([jspark@chonnam.ac.kr](mailto:jspark@chonnam.ac.kr))

## Citation

Use `citation("GLmom")` for the [R package](https://doi.org/10.32614/CRAN.package.GLmom)
and the papers describing the methods used in your analysis.

## References

- Shin, Y., Shin, Y., Park, J., & Park, J.-S. (2026). Generalized method of L-moment estimation for hydrological data. *Hydrological Sciences Journal*, 71(16), 3586-3604. https://doi.org/10.1080/02626667.2026.2729471
- Shin, Y., Shin, Y., & Park, J.-S. (2025). Building nonstationary extreme value model using L-moments. *Journal of the Korean Statistical Society*, 54, 947-970. https://doi.org/10.1007/s42952-025-00325-3
- Shin, Y., Shin, Y., & Park, J. S. (2026). Model averaging with mixed criteria for estimating high quantiles of extreme values: Application to heavy rainfall. *Stochastic Environmental Research and Risk Assessment*, 40(2), 47. https://doi.org/10.1007/s00477-025-03167-x
- Strupczewski, W. G., & Kaczmarek, Z. (2001). Non-stationary approach to at-site flood frequency modelling II. Weighted least squares estimation.  *Journal of Hydrology* ,  *248* (1-4), 143-151.
- Hosking, J.R.M. (1990). L-moments: Analysis and estimation of distributions using linear combinations of order statistics. *Journal of the Royal Statistical Society B*, 52, 105-124.
- Martins, E.S., & Stedinger, J.R. (2000). Generalized maximum-likelihood generalized extreme-value quantile estimators for hydrologic data. *Water Resources Research*, 36, 737-744.
- Coles, S., & Dixon, M. (1999). Likelihood-based inference for extreme value models. *Extremes*, 2, 5-23.

## License

GPL (>= 3)
