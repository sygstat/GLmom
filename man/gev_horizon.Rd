\name{gev_horizon}
\alias{gev_horizon}
\title{Assess Forecasts of Exceedance Counts and Order Statistics}
\usage{
gev_horizon(models, data, splits, response, level = NULL, risk = NULL,
            at.least = 1L, time = NULL, future = NULL, inner = NULL,
            criterion = NULL, stress = NULL, history = NULL)
}
\arguments{
\item{models}{Named list of functions. Each receives a training data
frame and returns a single fit from \code{\link{glme.gev}},
\code{\link{ma.gev}}, \code{\link{gev_ma}}, \code{\link{lme.gev}}, \code{\link{gev_regression}},
\code{\link{lme.gev11}} or \code{\link{glme.gev11}}. Select one entry
from \code{fits} for a group with several methods. An external model
can return a prediction function, as described below.}
\item{data}{Data frame with one row per block maximum in time order.}
\item{splits}{List of pairs of increasing row indices named \code{train}
and \code{test}. Training must precede assessment. All assessment sets
must have the same size, including those used for model selection.}
\item{response}{Name of the finite numeric response column.}
\item{level}{One finite threshold or a function returning one threshold
from the training data. Request this, \code{risk}, or both.}
\item{risk}{One exceedance probability strictly between zero and one
for a design level over the whole assessment period.}
\item{at.least}{Distinct positive integer counts up to the number of
blocks in one assessment period.}
\item{time}{Optional name of a strictly increasing, finite numeric time
column known at the forecast origin. Required for GEV11. Use the same
times, including gaps, when fitting a GEV11 model.}
\item{future}{Optional function of the training data and test row
indices. Return a named list of predictor data frames in \code{paths}
and positive named \code{weights}, as in \code{\link{gev_validate}}.
Use one row per test index in the specified order.}
\item{inner}{Optional function of the outer training indices. Return
inner splits indexed in the original data, all within those training
indices. See \code{\link{gev_forward}} for delayed observations.}
\item{criterion}{With inner splits, use \code{"brier"} for event
probabilities or \code{"quantile"} for design levels. Specify this
when both targets are requested.}
\item{stress}{Optional distinct weights in \eqn{[0,1]} for a common
rank within a path. Requires \code{level} and, for selection, the
Brier criterion.}
\item{history}{Optional function of a training data frame returning
a finite numeric matrix of past sequences with one column per block
in assessment order. Each row must form a complete sequence. Use at
least two rows. The function is evaluated once per split. See
\code{\link{gev_risk}} for the empirical checkerboard copula.}
}
\description{
For each forecast origin, fit each candidate once. Assess the probability
of at least \eqn{k} exceedances in the next group of blocks, the
quantile of the \eqn{k}th largest maximum, or both. An assessment period
supplies one observation for each count and target.
}
\details{
Only the declared time column is passed from assessment rows to the
prediction step. Without \code{time} or \code{future} the predictor
frame has zero columns and one row per test index. A future provider
is evaluated once per split and shared by candidates. The response
is excluded and a declared time column is added or checked. Stationary
and GEV11 fits use the horizon length and the declared times,
respectively. For regression and external models a failed branch
invalidates the forecast. Each branch applies to the entire horizon.
Ensure that all information used by callbacks, including variables in
their environments, is available at the first decision time. Avoid
using later forecast revisions. Set a seed for stochastic fitting.

An external fitting function must return a function of one predictor
data frame. Return one row per block with columns \code{mu}, \code{sigma}
and \code{xi} in the sign convention of \code{\link{gev_risk}}. A
positive shape denotes a finite upper endpoint. For native model
averages the weighted quantile function is used directly.

Alternatively the predictor can return a \code{\link{gev_ensemble}}
object containing complete historical, simulated or deterministic
forecast paths. This permits an empirical benchmark in the same inner
and outer comparisons. Each row is retained jointly by default. A
failed scenario cannot be omitted from the ensemble.

Let \eqn{Y} denote the \eqn{k}th largest maximum in the assessment
period. For a threshold \eqn{u}, the observed event is \eqn{Y>u}.
The Brier loss is the squared difference between the probability and
the event indicator. At risk \eqn{a} the predicted design level
\eqn{q} is the \eqn{1-a} quantile of \eqn{Y}. Its loss is
\eqn{(1-a)(Y-q)} for \eqn{Y\ge q} and \eqn{a(q-Y)} otherwise.
The GEV forecasts assume conditional independence within each path
by default. With \code{history}, the same training rank intervals
are used for all GEV candidates at that origin. The estimates and
scores then use the checkerboard probabilities and design levels.
For example, return one sequence of previous forecast errors per
row, with columns corresponding to the same leads as in the test
period. Preserve gaps and check alignment when constructing these
sequences. An invalid history invalidates GEV forecasts for that split.
The pointwise bounds in \code{\link{gev_risk}} and
\code{\link{gev_design}} allow unknown dependence. The smallest loss
in the interval is obtained at the point nearest the observation and
the largest at an endpoint. The bounds need not be attained jointly
over counts or periods. They are not sampling intervals.

With \code{inner}, minimize mean inner loss, weighting each scheduled
period and each count equally. This selects one candidate per outer
origin, applied to all requested targets. Overlapping periods may reuse
observations. Ties use input order. An incomplete inner comparison
leaves the choice missing. A failed outer forecast remains missing
even if another method succeeded. No draws or forecasts are replaced.

For a stress weight \eqn{w}, with probability \eqn{w} use the same
uniform quantile rank in every block of the path and otherwise use
the specified GEV dependence model (independence by default). In the former case the probability of at least
\eqn{k} exceedances is the \eqn{k}th largest marginal exceedance
probability. Average over paths after calculating the count probability
in each path. Mix the two probabilities before scoring. Repeat the
inner choice at each weight without refitting. This sensitivity
analysis leaves the marginal laws unchanged. The weight is specified
by the user. It is neither an estimate of serial correlation nor a
description of all possible forms of dependence.
}
\value{
A list with \code{fixed} rows for every split, model, count and target.
The rows include the observation, \code{estimate}, \code{lower},
\code{upper}, \code{loss}, \code{loss.lower}, \code{loss.upper},
\code{ok} and \code{detail}. For event forecasts \code{shared} gives
the probability with a single rank per path. Inspect failures before
summarizing.

With selection, \code{inner} contains the assessment records for
each outer origin, \code{scores} contains mean losses and their bounds,
\code{choices} contains decisions and \code{selected} the corresponding
outer records. The flag \code{separated} is true if the chosen method's
upper mean loss is below every other lower mean loss. A false flag
leaves the ordering unresolved under the bounds. The list also contains
\code{splits}, inner \code{plans} and the \code{criterion}. When
requested, \code{stress} contains \code{fixed}, \code{scores},
\code{choices} and \code{selected} for Brier loss by weight.
An empirical benchmark is held fixed under stress. Its bounds, loss
bounds and \code{shared} are NA. If a comparison includes such a
benchmark, \code{separated} is NA. Unused components are NULL.
}
\examples{
data(PhliuAgromet)
d <- transform(PhliuAgromet, t = year - min(year) + 1)
g <- gev_forward(d$t, d$t - 1, d$t, assess = 8,
                 block = ceiling(d$t / 5), inner = 2)
models <- list(fixed = function(x) glme.gev(x$prec, pen = "no"),
               trend = function(x) lme.gev(prec ~ t, x, init.rob = FALSE))
threshold <- function(x) quantile(x$prec, 0.9, type = 8)
v <- gev_horizon(models, d, g$splits, "prec", threshold, 0.1,
                 at.least = 1:2, time = "t", inner = g$inner,
                 criterion = "brier", stress = c(0, 0.5, 1))
v$selected
v$stress$choices
}
\seealso{\code{\link{gev_scenarios}}, \code{\link{gev_selection}}}
