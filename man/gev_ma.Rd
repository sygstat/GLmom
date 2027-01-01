\name{gev_ma}
\alias{gev_ma}
\alias{predict.gevma}
\alias{print.gevma}
\title{Average Fixed-Shape GEV Quantiles with Common Regression Slopes}
\usage{
gev_ma(formula, data, log.scale = ~1, shape, trim = 0L, init.rob = TRUE,
       k.max = 2000L, slopes = NULL, aic = c("legacy", "smooth"))

\method{predict}{gevma}(object, return.period = 100, newdata = NULL, ...)

\method{print}{gevma}(x, ...)
}
\arguments{
\item{formula, data, log.scale}{An intercept and a numeric response in
the location formula, a data frame with one maximum per row, and a
one-sided formula with intercept for log scale. As in
\code{\link{gev_regression}}, predictor transformations are evaluated
using the training design. Both formulas may be intercept only.}
\item{shape}{An increasing vector of at least two distinct values in
(-1, 0.5). A positive shape denotes a finite upper endpoint.}
\item{trim}{Nonnegative number of lowest preliminary standardized
residuals to omit. At least three observations must remain.}
\item{init.rob, k.max}{Use robust preliminary location regression and
set its refinement limit. Set \code{init.rob = FALSE} for least squares.
Set a seed when using a robust fit.}
\item{slopes}{By default estimate slopes as in \code{\link{gev_regression}}.
Alternatively supply its named list of fixed coefficients or a
\code{\link{gumbel_slopes}} specification. Either option overrides
\code{init.rob} and \code{k.max}.}
\item{aic}{Use the historical or smooth exponential weight convention
of \code{\link{ma.gev}}.}
\item{object, x}{An object returned by \code{gev_ma}.}
\item{return.period}{Return periods greater than one, in blocks.}
\item{newdata}{Prediction rows. The default uses all training rows.}
\item{...}{Reserved for other methods.}
}
\description{
For each specified shape, estimate two intercepts, keeping the slopes of
location and log scale common to all candidates. Average the conditional
quantiles at each prediction row using the same weights at all periods.
}
\details{
Use the \code{average} argument of \code{\link{gev_regression}} to fit
an average together with LME and GLME on a common preliminary regression.
The same specification can be used in \code{\link{gev_validate}} and
\code{\link{gev_selection}}.

This experimental extension of the stationary fixed-grid procedure uses
two L-moments before the Gumbel transformation. It does not solve the
three transformed equations used for a free shape in
\code{\link{gev_regression}}. The fitted shape grid must be chosen
before prediction. Results can depend appreciably on the range and
spacing of the grid and on the estimated scale trend.

Write \eqn{y_i} for the response after subtracting the non-intercept
location terms and \eqn{v_i} for the exponential of the non-intercept
log-scale terms. For a specified Hosking shape \eqn{k}, location
intercept \eqn{m} and scale intercept \eqn{s>0} on the natural scale,
the first two sample L-moments of \eqn{(y_i-m)/v_i} must equal
\eqn{s C_k} and \eqn{s D_k}, where
\deqn{C_k=(1-\Gamma(1+k))/k, \quad
      D_k=\Gamma(1+k)(1-2^{-k})/k.}
At zero these factors equal Euler's constant and \eqn{\log 2}.
Fitting a stationary model to residuals about a preliminary intercept
can add a multiple of \eqn{v_i} to location on back-transformation.
Solving for \eqn{m} on the original scale avoids this term.

Let \eqn{B} denote the average of \eqn{1/v_i}, set
\eqn{w_i=1/(B v_i)}, and let \eqn{d} be the average of \eqn{w_i y_i}.
With \eqn{A=L_2(w_i(y_i-d))} and \eqn{x_i=w_i(y_i-d)/A},
solve \eqn{L_2(w_i+t x_i)=D_k/C_k} for positive \eqn{t}.
Then \eqn{m=d-A/t} and \eqn{s=BA/(t C_k)}. The left side is convex
and piecewise linear. If the target exceeds \eqn{L_2(w_i)} there is
one positive crossing. Otherwise the procedure checks both sides
of the minimum. Two admissible solutions for one shape, an unresolved
boundary or a numerical failure raise an error.

Slopes are estimated before trimming. All candidates use the same
retained rows for the equations and the likelihood. Ties are ordered by
relative scale. Shapes with no solution or no admissible fit have zero
weight. At least one admissible candidate is required. Given the
negative log likelihood \eqn{l_k} at the fitted coefficients and
\eqn{d_k=l_k-\min_j l_j}, relative weights are
\eqn{\exp(-2d_k)} for \code{"legacy"} and \eqn{\exp(-d_k)} for
\code{"smooth"}. These are plug-in likelihood weights. With intercepts
only, the estimates agree with a successful fixed-grid
\code{\link{ma.gev}} fit using \code{weight = "like"} and the same trim
and weight rule. No auxiliary maximum likelihood fit is required here.

Use \code{\link{gev_risk}} or \code{\link{gev_design}} for a sequence of
future covariates. The marginal distribution is obtained by inverting
the weighted quantile. It generally differs from a mixture of the
candidate distributions. \code{\link{gev_bootstrap}} uses this same
quantile and re-estimates the weights in each sample.
}
\value{
A \code{gevma} object. \code{location} and \code{log.scale} contain
the slopes on the input model matrix scales. \code{candidates} gives
shapes, both intercepts (scale on the log scale), negative log
likelihoods, weights, numbers of positive crossings before checking
support and fit status. Inadmissible rows have missing intercepts.
\code{retained} identifies observations used for the two equations.
\code{working} gives the preliminary Gumbel coefficients when requested.
The prediction method returns a matrix with one row per observation and
one column per period. Printing returns the object invisibly.
}
\examples{
data(PhliuAgromet)
d <- transform(PhliuAgromet, t = (year - 2000)/10)
m <- gev_ma(prec ~ t, d, ~t, shape = seq(-0.4, 0.3, by = 0.05),
            slopes = gumbel_slopes(0.2))
future <- data.frame(t = (2024:2028 - 2000)/10)
predict(m, c(10, 100), future)
gev_risk(m, 200, newdata = future)
}
\seealso{\code{\link{gev_horizon}}, \code{\link{gev_extrapolation}}}
