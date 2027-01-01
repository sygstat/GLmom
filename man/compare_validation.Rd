\name{compare_validation}
\alias{compare_validation}
\title{Compare Quantile Losses on Matched Validation Samples}
\usage{
compare_validation(x, from, to, y = x)
}
\arguments{
\item{x, y}{Full results from \code{\link{gev_validate}} with the same
observation order, row names, response values, splits and periods. A
second result permits comparing different regression specifications.}
\item{from, to}{A single method name from \code{x} and \code{y}, respectively.}
}
\description{
Match estimates by split, row index and period before comparing losses.
Report the effect of leaving out each original observation in the
assessment, keeping the fitted models unchanged.
}
\details{
Each pair requires two successful predictions. Invalid fits remain in
the pair table and cause a warning. A value outside the fitted support
still has a quantile loss. For overlapping test sets the losses for
a given observation are averaged over its matched appearances first.
Each distinct observation with a pair then receives equal weight.
The reported difference is the loss for \code{to} minus the loss for
\code{from}. Negative values favor \code{to}. Failure rates can affect
the interpretation of conditional comparisons.

The calculation removes all matched scores for one observation from
the average without refitting. A reversal requires strictly opposite
signs before and after omission. A tie does not count as a reversal.
The omitted average is undefined for an unmatched observation or if
fewer than two observations have pairs. No sampling independence of
the losses is assumed and no significance test is provided.

An exceedance occurs when the observed maximum exceeds the predicted
quantile. It can occur within the fitted support. For quantile order
\eqn{p = 1-1/T}, the two parts of the loss are
\eqn{p \max(y-q,0)} and \eqn{(1-p)\max(q-y,0)}. If neither method has an
exceedance, the loss difference equals the mean quantile difference
divided by \eqn{T}. Such a sample contains no observed loss from
underestimating the maximum at that quantile.
}
\value{
A list with method names \code{from} and \code{to}, a \code{summary} by
period, an \code{influence} table by period and observation, and a
\code{pairs} data frame, together with \code{diagnostics}. Counts of failures and support violations
refer to prediction rows. Support counts use matched rows.
\code{observations} counts distinct matched row indices.
In \code{influence}, \code{without} is the mean difference after
omitting an index, and \code{reversal} indicates a change of sign.
In \code{diagnostics}, \code{exceedances} counts matched prediction rows
above the fitted quantile. The rate, mean estimate and mean losses
\code{loss.above} and \code{loss.below} give equal weight to each matched
observation, averaging its appearances first. The two mean losses sum
to the reported overall mean loss. With no pairs these means and the
rate are missing. The nominal exceedance probability is \code{target}.
}
\examples{
data(fremantle, package = "ismev")
d <- transform(fremantle,t = Year - 1896)
s <- list(a = list(train = 1:60, test = 61:66),
          b = list(train = 1:63, test = 64:70))
set.seed(45)
x <- gev_validate(SeaLevel ~ t + SOI, d, s, c(10, 100))
z <- compare_validation(x, "no", "ms")
z$summary
z$diagnostics
}
