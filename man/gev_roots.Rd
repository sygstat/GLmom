\name{gev_roots}
\alias{gev_roots}
\title{Search for Alternative Solutions of the Transformed GEV L-Moment Equations}
\usage{
gev_roots(object, return.period = 100, newdata = NULL,
          resolution = 1e-8, max.cells = 16384L, data = NULL,
          log.scale = ~1, init.rob = TRUE, k.max = 2000L, slopes = NULL)
}
\arguments{
  \item{object}{A covariate fit from \code{\link{lme.gev}}, or a
  \code{\link{gev_regression}} object containing one successful
  unpenalized fit. The individual unpenalized fit is also accepted.
  Alternatively supply a two-sided location formula with \code{data}
  to search even if the ordinary intercept fit fails.}
  \item{return.period}{One or more finite return periods greater than one.}
  \item{newdata}{A data frame of predictor values as in
  \code{\link{predict.lmegev}}. The default uses the observed design.}
  \item{resolution}{Width at which subdivision stops, as a fraction of the
  response range after subtracting the fitted location slopes. A number
  between \code{1e-10} and \code{0.1}.}
  \item{max.cells}{Maximum number of intervals tested for exclusion,
  an integer from 1 to 100000.}
  \item{data}{A data frame for the formula interface.}
  \item{log.scale}{One-sided formula for the log scale.}
  \item{init.rob}{Use robust estimation of the preliminary location
  slopes. Set a seed when using a robust fit.}
  \item{k.max}{Maximum number of refinement steps for the robust fit.}
  \item{slopes}{Optional \code{\link{gumbel_slopes}} specification or list of named slopes as in \code{\link{gev_regression}}.
  The last five arguments apply only to a formula.}
}
\description{
Searches for other combinations of the two intercepts and the shape
satisfying the three transformed L-moment equations at the fitted slopes.
Compares the corresponding return levels without changing the original fit.
}
\details{
The solution need not be unique if the scale varies with covariates.
For a trial location intercept, subtract the location terms and divide
the residuals by their relative scales. The location of a constant-scale
transformed L-moment fit to these residuals must be zero.
The search starts with the range of the responses adjusted for the
location slopes. The transformed observations must straddle zero.

For each interval the algorithm bounds the ordered normalized residuals
and the position of zero. At a trial transformation it can exclude an
interval if the L-skewness discrepancy and the transformed location
discrepancy have strictly opposite signs throughout. Otherwise the
interval is bisected until the resolution or the search limit is reached.
The location equation is evaluated at endpoints and midpoints of retained
cells. Sign changes are refined by \code{\link[stats]{uniroot}}.
Each additional solution must have positive scales, shape greater than
\eqn{-1} in the package convention, valid support and absolute discrepancies
at most \code{1e-8} for the transformed first and second L-moments and
L-skewness. Two locations are treated as the same solution when
their difference is at most \code{1e-10} times the adjusted range.

The formula interface estimates or sets the slopes once. If the ordinary
intercept fit fails with varying scale, the search can still return other
solutions. There is no default selection among them. An invalid design
or failed preliminary regression stops the calculation.

A separate check bounds the derivative of the location discrepancy
along the L-skewness equation. It checks for a fixed sign over each
remaining region, allowing for changes in the ordering of the residuals.
For constant relative scales the location equation is linear and no search
is required. A stationary fit without predictors uses different equations.
Penalized fits and the legacy GEV11 functions are outside the scope of
this calculation.

These checks use double precision. Very close solutions, tangencies
and solutions near support boundaries may escape detection. The original
fit is retained even if the search budget is exhausted.
}
\value{
A list with the following components.
\item{solutions}{A data frame with solution identifier, region number,
location and log-scale intercepts on the original design, shape
\code{xi} and the largest absolute discrepancy. The first row is the
original fit if available. Its region is missing if the search did
not recover it. If no solution is available, \code{solutions},
\code{levels} and \code{range} have zero rows.}
\item{levels}{Return level for each solution, design row and period.}
\item{range}{Minimum, maximum and width among the solutions found, by
design row and period. These describe sensitivity to the choice of
solution. They do not measure sampling uncertainty.}
\item{regions}{Remaining location intervals on the original design,
whether the budget was reached (\code{limited}), whether a trial or
verification failed (\code{failed}), whether a candidate had shape at or below
\eqn{-1} (\code{outside}), the number of retained solutions,
and whether a single solution passed the local isolation check
(\code{isolated}).}
\item{unresolved}{Logical. True when the original fit was outside the
retained intervals or any interval remains unresolved. Try a smaller
\code{resolution} and a larger \code{max.cells} in this case.
False does not provide a mathematical guarantee of completeness.}
\item{original.error}{The message from the failed ordinary intercept
fit, or \code{NULL} on success. A region containing only one excluded
root may be resolved even though no admissible solution was found.}
\item{evaluated}{Number of intervals tested for exclusion.}
\item{resolution}{Requested relative resolution.}
}
\references{
Shin, Shin and Park (2025), equation (20). \doi{10.1007/s42952-025-00325-3}.
}
\seealso{\code{\link{lme.gev}}, \code{\link{gev_regression}}}
\examples{
# Constructed observations with two relative scales.
d <- data.frame(
  y = c(.1712, .9128, -1.0495, 1.3832, -.1191, -.6871,
        .0505, .9645, -.1059, -.3875, -.1403, .1713),
  small = c(1, rep(0, 10), 1))
m <- gev_regression(y ~ 1, d, ~ small, pen = "no",
                    slopes = list(log.scale = c(small = -log(9))))
a <- gev_roots(m, c(10, 100), data.frame(small = 0))
a$solutions
a$regions
a$range

# Fit and search in the same call.
b <- gev_roots(y ~ 1, data = d, log.scale = ~ small,
               slopes = list(log.scale = c(small = -log(9))))
b$original.error
}
