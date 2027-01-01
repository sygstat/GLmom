\name{gumbel_slopes}
\alias{gumbel_slopes}
\title{Estimate Common Slopes by a Preliminary Gumbel Regression}
\usage{
gumbel_slopes(scale.sd = Inf)
}
\arguments{
\item{scale.sd}{Positive penalty scale for the sample standard deviation
of fitted log scales over the training rows. The default \code{Inf}
omits the penalty.}
}
\description{
Specify a preliminary Gumbel regression for \code{\link{gev_ma}},
\code{\link{gev_regression}} or the formula interface to
\code{\link{gev_roots}}. Estimate location and log-scale slopes jointly
before fitting the intercepts and the shape or shape grid by L-moments.
}
\details{
For location and log-scale model matrices \eqn{X} and \eqn{S}, minimize
\deqn{\sum_i \{a_i+z_i+\exp(-z_i)\}+
       \frac{\mathrm{var}(a)}{2 c^2},
       \quad a=S h,\quad z_i=(y_i-X_i b)\exp(-a_i),}
where \eqn{c} is \code{scale.sd} and the variance has denominator
\eqn{n-1}. A standard deviation equal to \eqn{c} adds one half to the
negative log likelihood. The penalty acts on the fitted log scales, so
it is unchanged by rescaling a predictor or recoding a factor without
changing the column space. It does not constrain the range of future
predictions. Small values favor nearly constant scales. A strong
penalty can obscure a real scale change.

The working model fixes shape at zero for slope estimation only.
The location intercept from this fit enters the preliminary residuals.
The final intercepts are estimated again. Local curvature and the
score are checked at the solution. A global optimum is not guaranteed.
The final likelihood weights in \code{\link{gev_ma}} use the retained
data without an additional slope penalty.

Use prior knowledge or validation on training data to choose the penalty
scale. Compare with a constant-scale fit. An example value of 0.2 is
illustrative. The working distribution may give poor slopes for very
heavy tails. Bootstrapping re-estimates these slopes on each draw.
}
\value{
A \code{gumbelslopes} specification to pass as \code{slopes}.
}
\examples{
data(PhliuAgromet)
d <- transform(PhliuAgromet, t = (year - 2000)/10)
s <- gumbel_slopes(0.2)
m <- gev_regression(prec ~ t, d, ~t, slopes = s)
coef(m)
}
