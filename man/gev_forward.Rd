\name{gev_forward}
\alias{gev_forward}
\title{Forward Validation with Delayed Observations}
\usage{
gev_forward(target, origin, available, assess, block = seq_along(target),
            inner = 0L)
}
\arguments{
\item{target}{Strictly increasing times of the maxima, one per data
row. Use numeric times, \code{Date} or \code{POSIXct}.}
\item{origin}{Decision time for each target, at or before the target.
All time vectors must use the same type and units.}
\item{available}{Time at which each response could first be used,
at or after its target. A missing time excludes the response from
training and from the selection criterion.}
\item{assess}{Distinct labels of the blocks to be assessed.}
\item{block}{One numeric, character or factor label per target.
Rows of a block must be consecutive. The default assesses individual
observations.}
\item{inner}{Number of preceding complete assessment blocks used for
model selection. Zero omits the inner plan.}
}
\description{
Form expanding training sets for \code{\link{gev_validate}} and
\code{\link{gev_selection}}. Use the reported release time when deciding which observations can
be used for fitting a model or scoring earlier predictions.
}
\details{
One fit is used for a whole assessment block. Include all earlier rows
whose response was available by the earliest decision time in the block.
Allow at least six training observations for each fit. Model estimation
may require a larger sample. The forecast covariates for each row can
still be updated up to that row's own decision time.

For each outer training set, the last \code{inner} whole blocks belonging
to it are used for selection. In each of these blocks, repeat the
availability check at its own cutoff. A block with even one response
still unavailable at the outer cutoff cannot be scored for selection.
The inner function raises an error if too few complete blocks remain.

Use the response values corresponding to the stated availability times.
If a series was revised, the dates on which the original observations
were published may be too early for the revised values. The function
does not reconstruct the revision history. See \code{\link{gev_vintage}}
for matching versions of forecast predictors.
}
\value{
A list with \code{splits} (outer training and test indices),
\code{inner} (a function of outer training indices or \code{NULL}) and
\code{audit} (cutoff, latest included release, training size, number
of earlier responses held back and test size by block).
}
\examples{
data(fremantle, package = "ismev")
d <- transform(fremantle, t = Year - 1896)
# Suppose that the maximum for year j is released in year j + 1.
g <- gev_forward(d$Year, d$Year - 1, d$Year + 1, 1988:1989,
                 block = d$Year, inner = 3)
g$audit
fit <- gev_selection(list(S = SeaLevel ~ 1, T = SeaLevel ~ t),
                     d, g$splits, g$inner, c(10, 50), init.rob = FALSE,
                     period.weights = c(1, 1), reuse = TRUE)
fit$choices
}
