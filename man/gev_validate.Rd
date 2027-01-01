\name{gev_validate}
\alias{gev_validate}
\title{Validate GEV Quantiles on Withheld Observations}
\usage{
gev_validate(formula, data, splits, return.period, log.scale = ~1,
             pen = c("no", "ms"), init.rob = TRUE, k.max = 2000L,
             ntry = 5L, ftol = 1e-6, future = NULL,
             slopes = NULL, average = NULL)
}
\arguments{
\item{formula, data, log.scale, pen, init.rob, k.max, ntry, ftol, slopes, average}{
See \code{\link{gev_regression}}. Include the observed response in
\code{data}, with finite values and one row per observation.}
\item{splits}{A nonempty list, optionally named. Each entry is a list of
disjoint integer row indices \code{train} (at least six) and \code{test}
(at least one). Rows may be left unused.}
\item{return.period}{Distinct return periods greater than one.}
\item{future}{For regression, an optional function of the training data
frame and the original test indices, in that order. Return a list with
\code{paths}, a named list of predictor data frames with one row per
test index in the supplied order, and \code{weights}, positive finite
numbers with matching names. All paths must have the same columns.
The default uses the observed test covariates.}
}
\description{
Compare held-out values with the fitted support and predicted quantiles.
For regressions, rebuild both designs on the training rows and share the
estimated slopes across methods within a split.
}
\details{
With intercepts only in both formulas, the function calls
\code{\link{glme.gev}} with \code{method = "profile"} for each penalty setting.
It uses the L-moments of the original observations. With predictors
in either formula, \code{\link{gev_regression}} uses transformed
L-moments. The regression controls apply only to these latter models.

Each entry of \code{average} is fitted on the training rows, including
for an intercept-only model. A finite upper (lower) endpoint requires
all shapes with positive weight to be positive (negative). Averages
use the weighted sum of the corresponding endpoints. When scenarios
are specified, inversion of the mixture of their distribution functions
follows the averaging of quantiles within each scenario.

Use \code{slopes} only with predictors. A \code{\link{gumbel_slopes}}
specification is fitted again within each training set. Numerical slopes
are held fixed across splits and must be available independently of the
assessment responses. Specify grids, weights and any other choices
without using assessment data.

For a quantile of order \eqn{p = 1 - 1/T}, loss is
\eqn{(y-q)(p-I(y<q))}. The quantile loss remains defined for an observation
outside fitted support. It is retained without clipping. Extrapolation
uses the convex hull of the joint design, as in
\code{\link{gev_extrapolation}}. Membership can be undetermined.
Use explicit time columns for temporal validation and retain time gaps.
See \code{\link{gev_forward}} for training sets with delayed response
availability and \code{\link{gev_vintage}} for archived predictors.
See \code{\link{lme.gev}} for transformations based on the training sample.

Using covariates measured during a held-out year gives a conditional
assessment. If these measurements are unavailable at the forecast origin,
use \code{future} to specify possible covariate paths. The provider is
called once per successfully fitted split, with no test measurements.
The caller must ensure that it uses only information available at the
forecast origin. Each test quantile is obtained by inverting the weighted
average of the marginal distribution functions for that row. No path is
dropped or reweighted on failure. For the probability of several
exceedances over a horizon, use \code{\link{gev_scenarios}}.
}
\value{
A data frame with one row per split, method, test row and period.
\code{index} is the original row number. \code{estimate} is the predicted
quantile. \code{inside} concerns the response relative to \code{lower}
and \code{upper}. \code{in.hull} concerns the predictor row and is missing
for stationary fits. With a forecast distribution, \code{inside} refers
to the union of the supports and \code{in.hull} requires membership for
every path. The attributes \code{estimation} and \code{prediction}
identify the type of fit and prediction. Failed
predictions are reported with \code{ok = FALSE}, a \code{detail} message
and missing numerical predictions. Invalid split indices raise an error.
The validation plan is stored as an attribute to check matching in
\code{\link{compare_validation}}. A failed test row does not invalidate
the other rows of its block.
}
\examples{
data(fremantle, package = "ismev")
d <- transform(fremantle, t = Year - 1896)
i <- which(d$Year == 1909)
g <- list(omit1909 = list(train = seq_len(nrow(d))[-i], test = i))
set.seed(101)
a <- gev_validate(SeaLevel ~ t + SOI, d, g, c(20, 100))
a[, c("method", "return.period", "observed", "estimate", "inside", "in.hull")]

# A retrospective forecast using past SOI values with equal weights.
calendar <- d$t
past <- function(train, test) {
  w <- setNames(rep(1, nrow(train)), as.character(train$Year))
  paths <- lapply(train$SOI, function(x) data.frame(t = calendar[test], SOI = x))
  list(paths = setNames(paths, names(w)), weights = w)
}
s <- list(list(train = 1:60, test = 61))
b <- gev_validate(SeaLevel ~ t + SOI, d, s, 10, future = past, init.rob = FALSE)
compare_validation(b, "no", "ms")$diagnostics
}
