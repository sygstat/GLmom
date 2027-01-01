\name{gev_regression}
\alias{gev_regression}
\alias{print.gevreg}
\alias{print.glmegev}
\alias{predict.gevreg}
\alias{coef.gevreg}
\title{Fit GEV Regressions with Common Slopes}
\usage{
gev_regression(formula, data, log.scale = ~1, pen = c("no", "ms"),
               init.rob = TRUE, k.max = 2000L, ntry = 5L, ftol = 1e-6,
               slopes = NULL, average = NULL)

\method{coef}{gevreg}(object, ...)

\method{predict}{gevreg}(object, return.period = 100, newdata = NULL, ...)

\method{print}{gevreg}(x, ...)

\method{print}{glmegev}(x, ...)
}
\arguments{
\item{formula}{Location formula with a numeric response column.}
\item{data}{Data frame with one row per block maximum.}
\item{log.scale}{One-sided formula for log scale. Both formulas must
include an intercept. Specify a predictor in at least one formula.
Use \code{\link{glme.gev}} for stationary estimation.}
\item{pen}{Distinct names of built-in penalties or a named list of
settings as in \code{\link{sensitivity}} for GEV11. The default compares
ordinary estimation (\code{"no"}) with the fixed Martins--Stedinger
penalty (\code{"ms"}). The other choices are \code{"beta"}, \code{"park"},
\code{"cannon"}, \code{"norm"} and \code{"cd"}. List entries can also set
\code{pen.weight} and \code{strict.beta}.}
\item{init.rob}{Use robust MM regression for the first location fit.
Use \code{FALSE} for least squares.}
\item{k.max}{Maximum number of S refinement steps for the initial robust fit.}
\item{ntry, ftol}{Number of deterministic starts and tolerance control for
the support-constrained optimization, as in \code{\link{glme.gev11}}.}
\item{slopes}{Optional named list of \code{location} and \code{log.scale}
vectors. Name each coefficient by its model matrix column, excluding
the intercept. Supply all slopes in the original model matrix units.
Omit an intercept-only component. Alternatively pass a
\code{\link{gumbel_slopes}} specification for joint preliminary
estimation. By default slopes are estimated by separate regressions.}
\item{average}{Optional named list of quantile averages. Each entry is a
list with a fixed \code{shape} grid and optional \code{trim} and
\code{aic} arguments as in \code{\link{gev_ma}}. Use distinct names
across all methods. Set \code{pen = NULL} to fit only averages.}
\item{object, x}{A fitted group or, for the single-model print method,
one of its penalized fits.}
\item{return.period}{Return periods greater than one, in blocks.}
\item{newdata}{Predictor rows for conditional quantiles. If omitted,
use the training design.}
\item{...}{Reserved for other methods.}
}
\description{
Estimate the slopes once and solve for the location intercept, log-scale
intercept and constant shape for each LME or GLME fit. An optional
fixed-grid average uses the same preliminary regression. The same column
centering, factor contrasts, basis functions and rows are used for every fit.
}
\details{
With \code{average}, the experimental procedure in \code{\link{gev_ma}}
fits intercepts at each fixed shape and averages the conditional quantiles.
All methods share the preliminary intercept and slopes, including when
a robust regression is used. Trimming in an average acts after the common
slope fit and leaves the other methods unchanged. For a paired comparison,
pass the group to \code{\link{gev_bootstrap}} with one generating method.
With constant scale, the change in a quantile between two design rows is
the change in location for all these methods, at every return period.

With \code{\link{gumbel_slopes}} the preliminary Gumbel location
intercept is used when forming initial residuals. The slopes are
re-estimated during bootstrapping. This option overrides \code{init.rob}
and \code{k.max}.

With supplied numerical slopes the two intercepts and the shape are fitted
conditionally. The preliminary location intercept is the mean after
removing the specified location trend. This affects the starting values
and can affect adaptive penalties. The controls \code{init.rob} and
\code{k.max} have no effect on the slopes. The usual design checks
still apply. Setting all slopes to zero retains the transformed
regression equations. Stationary L-moment estimation uses the original
observations and can yield different estimates. A bootstrap conditions on the specified slopes
and omits uncertainty in their estimation.

By default the regressions follow \code{\link{lme.gev}}. The log-scale slopes are
estimated by least squares on log absolute residuals of the first fit.
Unpenalized fits solve the transformed equations of Shin et al. (2025).
The penalized calculation uses the criterion of Shin et al. (2026,
Section 5), with the covariance for 300 observations multiplied by
300 divided by the sample size. It uses the first three raw L-moments
of transformed observations and the GEV11 support solver. A positive
shape denotes a finite upper endpoint. Output is verified on the input
scale using \code{lmomco::TLmoms}. Multiple starts do not guarantee
a global optimum.

For constant and varying scales the solver can retain a small excess
above the support constraint on the log scale. The value of
\code{scaled$endpoint} in each fit is then used for
\code{\link{gev_support}} and \code{\link{gev_risk}}. Keep the
fitted object when the finite endpoint rounds to an observation.

The first start in a shape interval uses the unpenalized solution
when it is available and admissible. Other starts use the preliminary
fit. Each start uses L-BFGS-B, with \code{nlminb} and then Nelder-Mead
as fallbacks if a solution is not accepted. A failed unpenalized fit
does not prevent the penalized search. The start does not change the
penalty or its weight.

The initial shape for an adaptive penalty is obtained from stationary
L-moments of the first location residuals divided by the fitted relative
scales. This step does not require a solution of the unpenalized
transformed equations. For \code{"beta"}, the default preset has
\code{p = 6}, \code{c1 = 3}, \code{c2 = 1}, \code{c0 = 0.35}.
The inactive region and finite outside cost follow
\code{\link{glme.gev11}}. Use a fixed penalty for a comparison that
does not depend on the preliminary shape. The formula approach does
not apply the final WLS trend modification of \code{\link{strup.gev11}}.
Even with time as the only predictor, the fitted slopes can therefore
differ from those of \code{\link{glme.gev11}}.

Supply actual times as predictors, retaining gaps. Specify a seed
before robust fits. Data-dependent bases must support prediction from
training terms. See \code{\link{lme.gev}} for supported summaries.
Avoid expressions which use information from future
rows. Check new combinations with \code{\link{gev_extrapolation}}.
}
\value{
A \code{gevreg} object with named \code{fits}, per-method \code{status},
the training \code{design}, \code{settings}, \code{control} and \code{call}.
Each successful LME or GLME fit inherits from \code{lmegev} and can be used with
\code{\link{gev_support}}, \code{\link{gev_risk}} and
\code{\link{gev_bootstrap}}. Penalized fits also contain the verified
\code{objective}, \code{initial.shape} and \code{pen.weight}. Failure
of a single method produces a warning and a NULL entry. Failure of
every method or the shared design raises an error.
An average has class \code{gevma}. With \code{average = NULL},
\code{coef} returns a matrix with one row per method. With averages
requested, it returns a named list with coefficient vectors for single
GEVs, the slopes and candidate table for each average, and \code{NULL}
for failed fits.
\code{predict} returns an array indexed by row, return period and method.
Failed predictions give NA. Print methods return their input invisibly.
}
\references{
Shin Y, Shin Y, Park JS (2025). Building Nonstationary Extreme Value Model
Using L-Moments. \doi{10.1007/s42952-025-00325-3}.

Shin Y, Shin Y, Park J, Park JS (2026). Generalized Method of L-Moment
Estimation for Hydrological Data. \doi{10.1080/02626667.2026.2729471}.
}
\seealso{Use \code{\link{gev_roots}} to compare solutions of the
unpenalized transformed L-moment equations at fixed slopes.}
\examples{
data(fremantle, package = "ismev")
d <- transform(fremantle, t = Year - 1896)
set.seed(101)
m <- gev_regression(SeaLevel ~ t + SOI, d, log.scale = ~ SOI,
                    pen = c(LME = "no", MS = "ms"))
coef(m)
fixed <- list(location = c(t = 0.001, SOI = 0.002),
              log.scale = c(SOI = 0))
coef(gev_regression(SeaLevel ~ t + SOI, d, ~ SOI, slopes = fixed))
s <- data.frame(t = 40, SOI = c(-1, 0, 1))
predict(m, 100, s)[, 1, ]
gev_extrapolation(m$fits$MS, s)
gap <- function(obj) {
    a <- predict(obj, 100, s)[, 1, ]
    a[, "MS"] - a[, "LME"]
}
b <- gev_bootstrap(m, gap, B = 3, generate = "MS")
b$draws

av <- list(MA = list(shape = seq(-0.4, 0.3, by = 0.05)))
mixed <- gev_regression(SeaLevel ~ t + SOI, d, ~ SOI,
                        init.rob = FALSE, average = av)
predict(mixed, 100, s)[, 1, ]
}
