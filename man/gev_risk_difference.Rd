\name{gev_risk_difference}
\alias{gev_risk_difference}
\title{Compare Exceedance Count Probabilities under Common Dependence}
\usage{
gev_risk_difference(object, reference, level = NULL, at.least = 1L,
                    newdata = NULL, time = NULL, blocks = NULL)
}
\arguments{
\item{object, reference}{Two fits or two GEV parameter data frames as
in \code{\link{gev_risk}}, evaluated on the same ordered blocks with the
same design arguments. Alternatively, two numeric vectors of marginal
exceedance probabilities, of equal length with matching names if named.
The direction of the difference is object minus reference.}
\item{level}{One finite threshold for both fits. Omit this and all
design arguments when supplying probabilities.}
\item{at.least}{One or more positive integer counts up to the number of blocks.}
\item{newdata, time, blocks}{As in \code{\link{gev_risk}}. Use one
predictor frame for regressions, one time vector for GEV11, or the
number of blocks for two stationary fits.}
}
\description{
Compute the range of the difference between two probabilities of at
least a given number of exceedances. The two models have fixed marginal
distributions and share the dependence structure of the block ranks.
Requires the suggested package \pkg{lpSolve}.
}
\details{
For block \eqn{i} let the two exceedance probabilities be \eqn{p_i}
and \eqn{q_i}. Use a common uniform variable \eqn{U_i} and compare
the indicators of \eqn{U_i < p_i} and \eqn{U_i < q_i}. The joint law
of the uniforms can vary freely across blocks, but the same law is used
for both calculations. This assumption is appropriate when comparing
marginal fits under a common dependence model. If the two dependence
structures may differ, use the separate bounds.

A linear program groups the outcomes by whether each of the two
counts reaches the target. For each of the four groups it retains the
group probability and the joint probabilities of group membership
and each individual exceedance. Within each block the two indicators
are ordered by their marginal probabilities. Within each group their
respective sums are constrained by the prescribed count events.
The conditional polytope has integral vertices. After row sign
changes its non-unit constraints have the form of a node-arc
incidence matrix. Consequently the probability bounds are sharp
for the stated assumptions. Identical pairs of marginal probabilities
are grouped by symmetry. The number of variables is at most
\eqn{8n+4} for \eqn{n} blocks.

The calculation checks feasibility and a dual bound to absolute
tolerance \eqn{10^{-8}}. Very small differences should be interpreted
with caution. Each count is optimized separately. These ranges
condition on the fitted margins and do not cover sampling uncertainty.
Use a single path. Scenario mixtures and observed rank histories
require additional assumptions about how the models are coupled.
}
\value{
A data frame with \code{blocks}, \code{at.least}, the paired
\code{lower} and \code{upper} bounds, and the difference under
independent blocks (\code{independent}). The columns
\code{separate.lower} and \code{separate.upper} allow different
dependence structures for the two fits.}
\references{
Pr\enc{é}{e}kopa A (1990). Sharp Bounds on Probabilities Using Linear
Programming. Operations Research, 38(2), 227--239.
\doi{10.1287/opre.38.2.227}.
}
\examples{
if (requireNamespace("lpSolve", quietly = TRUE)) {
    # The first model assigns a smaller probability in every block.
    a <- gev_risk_difference(rep(0.10, 3), rep(0.11, 3), at.least = 2)
    print(a)
    # The order can also differ across blocks.
    gev_risk_difference(c(0.1, 0.4, 0.5), c(0.4, 0.2, 0.2), at.least = 1:3)
}
}
