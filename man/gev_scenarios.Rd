\name{gev_scenarios}
\alias{gev_scenarios}
\title{Exceedance Risk under Alternative Models and Covariate Paths}
\usage{
gev_scenarios(paths, weights)
}
\arguments{
\item{paths}{A named list. Each element is a list with a fitted
\code{object} and the corresponding \code{newdata}, \code{time} or
\code{blocks} argument of \code{\link{gev_risk}}. Alternatively, supply
a data frame of GEV parameters with columns \code{mu}, \code{sigma}
and \code{xi} for that path. All paths must refer to the same blocks
in the same order and to maxima in the same units.}
\item{weights}{Finite positive numbers named for the paths. The function
aligns the weights by name and divides them by their sum. Omit paths
assigned zero probability.}
}
\description{
Calculate block parameters for a finite set of alternative paths.
Pass the result to \code{\link{gev_risk}} or \code{\link{gev_design}}.
Each path specifies both the model and the covariates for the entire
sequence of block maxima.
}
\details{
Let \eqn{w_s} denote the probability of path \eqn{s}. Conditional on
this path, let \eqn{N} count the blocks in which a common level is
exceeded. The probability of at least \eqn{k} exceedances is
\eqn{\sum_s w_s P(N \ge k \mid s)}. The expected count is averaged
in the same way. The column \code{independent} assumes independence
of the maxima given the path. Even under this assumption, the maxima
can be dependent after averaging over paths. Sampling a different path
for each block generally gives a different count distribution.

The lower and upper bounds allow arbitrary dependence within each
path, retaining its marginal distributions and the supplied path
probabilities. They describe dependence uncertainty for the specified
scenarios. They do not measure estimation error. For a target risk,
\code{gev_design} inverts each averaged probability curve, using the
first crossing when a curve is flat at the target. For one block this
gives the quantile of a mixture of distributions. In general it differs
from a weighted mean of quantiles as used in \code{\link{ma.gev}}.

If a model and a covariate sequence are both uncertain, give their
joint weight for each combination. The function does not estimate
these weights. It checks horizon lengths and explicitly supplied GEV11
times. For data frames, block alignment is by position. The caller
must check dates, units and the plausibility of extrapolation.
}
\value{
A \code{gevscenarios} object containing block parameters (\code{paths}),
normalized \code{weights} and the number \code{n} of blocks. The fitted
objects need not be retained for subsequent risk calculations.
}
\references{
Gneiting T, Ranjan R (2013). Combining predictive distributions.
Electronic Journal of Statistics. \doi{10.1214/13-EJS823}.
}
\examples{
data(fremantle, package = "ismev")
d <- transform(fremantle, t = Year - 1896)
m <- lme.gev(SeaLevel ~ t + SOI, d, init.rob = FALSE)
# Illustrative paths and weights for three annual maxima.
a <- data.frame(t = 94:96, SOI = c(-1, 0, 0))
b <- data.frame(t = 94:96, SOI = c(1, 1, 0))
s <- gev_scenarios(list(a = list(object = m, newdata = a),
                        b = list(object = m, newdata = b)),
                   weights = c(a = 0.4, b = 0.6))
gev_risk(s, 1.9, at.least = 1:2)
gev_design(s, 0.1, at.least = 1:2)
}
