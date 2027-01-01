\name{gev_ensemble}
\alias{gev_ensemble}
\title{Complete Forecast Paths for Comparison with GEV Models}
\usage{
gev_ensemble(draws, type = 1L, independent = FALSE)
}
\arguments{
\item{draws}{Finite numeric matrix. Each row is a possible sequence
of maxima in assessment order. Use a single row for a point forecast.}
\item{type}{Use 1 for the left inverse of the empirical distribution
or 8 for an interpolated sample quantile as in \code{\link[stats]{quantile}}.}
\item{independent}{If TRUE, combine the empirical distributions of
the columns independently within each scenario. Use type 1 in this case.}
}
\description{
Supply a reference forecast to \code{\link{gev_horizon}}. A prediction
function can return an ensemble for comparison with fitted GEV models
on the same observations and forecast origins.
}
\details{
By default each row has equal probability within its scenario. For
each requested count, the event probability is the proportion of
rows with at least that many strict exceedances. The design level
uses the corresponding order statistic in each row. This preserves
the association of the values within a row. A point forecast has event
probability zero or one. Its score is a baseline for evaluating a
distributional forecast.

When \code{independent = TRUE}, the block probabilities are empirical
fractions. The count distribution uses a Poisson binomial calculation.
The design level is the first value in the combined support at which
the tail probability is no greater than the requested risk. With
several scenarios, probabilities are averaged before inversion.
Type 8 is available only for joint rows of equal overall weight.
It estimates a population quantile and can interpolate between atoms.
If the row weights differ, a type 8 quantile fails while the event
forecast remains available.

All scenarios for a candidate must return ensembles with the same
settings. Every matrix must have one column per assessment block.
The columns are matched by position. The rows must be complete.
These forecasts stay fixed in comparisons using \code{history} and
\code{stress}. GEV bounds, common rank probabilities and the associated
selection separation flag are unavailable for ensemble comparisons.
}
\value{
An object of class \code{gevensemble} for a prediction function in
\code{\link{gev_horizon}}.
}
\examples{
d <- data.frame(y = c(4, 1, 5, 7, 5, 9, 6, 7, 4, 8))
s <- list(one = list(train = 1:8, test = 9:10))
past <- function(train) {
  h <- matrix(train$y, ncol = 2, byrow = TRUE)
  function(future) gev_ensemble(h)
}
m <- list(past = past, GEV = function(a)
  glme.gev(a$y, pen = "no", method = "profile"))
gev_horizon(m, d, s, "y", level = 6, risk = 0.1, at.least = 1:2)$fixed
}
