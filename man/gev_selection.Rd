\name{gev_selection}
\alias{gev_selection}
\title{Evaluate Model and Method Selection on Withheld Block Maxima}
\usage{
gev_selection(models, data, splits, inner, return.period,
              pen = c("no", "ms"), init.rob = TRUE, k.max = 2000L,
              ntry = 5L, ftol = 1e-6, reuse = FALSE,
              period.weights = NULL, average = NULL)
}
\arguments{
\item{models}{Named list of location formulas or lists with a
\code{formula} and optional \code{log.scale}, \code{slopes} and \code{future} arguments
of \code{\link{gev_validate}}. All formulas must use the same response.
Every specification is fitted with each requested method, including
the same prespecified shape grids. Supply numerical slopes only if
available independently of all assessment responses.
Supply at least two combinations. A list can also contain
\code{available}, a logical vector with one decision per data row,
and \code{fallback}, the name of another model with no such rule.}
\item{data, return.period, pen, init.rob, k.max, ntry, ftol, average}{
See \code{\link{gev_validate}}.}
\item{splits}{Outer training and assessment indices, as in
\code{\link{gev_validate}}.}
\item{reuse}{If \code{TRUE}, use a previously computed validation result
within this call when the ordered original training and assessment
indices are identical. Requires \code{init.rob = FALSE} and deterministic
predictors, penalties and covariate paths. See Details.}
\item{period.weights}{If supplied, select one candidate for all
periods. Give one positive finite weight per return period, in the
order of \code{return.period} or named by period. The function divides
the weights by their sum. The default selects each period separately.}
\item{inner}{A function of the vector of outer training indices.
It returns a list of inner splits in the same format. Both the training
and test indices must be original row numbers from this vector.}
}
\description{
Select a model and estimation method by quantile loss within each training sample.
Evaluate the selected combination and every fixed candidate on the
outer assessment rows.
}
\details{
For each return period and each outer split, the choice minimizes
the inner mean loss. As in \code{\link{compare_validation}}, repeated
inner predictions for the same observation are averaged first. Every
candidate must have a valid prediction on every planned inner row. If
any prediction is missing, the choice is left undetermined for this
split and period. Exact ties are resolved in model order, then in
method order (\code{pen} followed by \code{average}). An unsuccessful outer fit is retained as a failure
without substituting a different candidate.

For a single fitted distribution across periods, supply
\code{period.weights}. The criterion is the weighted mean of the
period-specific inner losses. A missing inner prediction at any period
leaves the joint selection undetermined. Equal weights give each loss
the same coefficient. Periods with larger losses can then have more
influence. Choose the weights before examining the assessment data.

Use \code{available} to specify whether a forecast can be used on
each date. A model with this rule is fitted only on eligible training
rows and predicts only eligible test rows. On the remaining test rows
the named fallback model, fitted on the entire training sample, supplies
the predictions under the same method. It is also evaluated
as a candidate in its own right. A fallback cannot refer to another
fallback. Fewer than six eligible training responses, an estimation
error or a missing predictor on an eligible date is a failure. None
changes the rule. The function trusts the flags. They must be known
at the decision time. See \code{\link{gev_vintage}} and
\code{\link{gev_forward}}.

For temporal prediction, arrange both sets of splits in chronological
order with the appropriate gaps. The function checks index membership
and disjointness. It cannot check when individual covariates became
available. A \code{future} function receives the training data for
its own split and the original indices of the relevant test rows.
Use the same information available at the forecast origin for every
candidate. Set a seed for robust fitting or simulated covariate paths.

With \code{reuse = TRUE}, each model keeps its own results, including
failures. Matching splits can have different names. The multiplicity
of their losses is unchanged. Predictions computed at an inner step
may also be used for the same outer split. No future predictions enter
the choice. Each entry is released after its last use within the call.
Storage depends on the number and size of outstanding entries. The default
recomputes every split. Use the default for random or stateful functions
and whenever a result could depend on anything other than the specified
training and test rows. The function checks for changes to the R random
seed on repeated computations. This cannot detect all sources of
non-determinism.

The outer scores evaluate the specified selection rule. The frequencies
of the choices describe sensitivity to the training period. They are
not posterior probabilities or measures of confidence. Separate selections for
different return periods need not give a single ordered quantile curve.
}
\value{
A list with the following components.
\item{selected}{A validation data frame with method \code{"selected"}.
Compare it with a fixed result using \code{\link{compare_validation}}.}
\item{choices}{The selected specification and method, inner mean loss,
the difference between the second and first ordered losses (\code{gap})
and the number of candidates attaining the minimum (\code{ties}).
For joint selection, \code{mean.loss} is still the individual period
loss. The gap and tie count refer to \code{joint.loss}, the criterion
of the selected candidate.}
\item{scores}{Inner scores and failure counts for all candidates.}
\item{fixed}{Named validation data frames for each fixed specification
on the outer splits. If any availability rule is used, the fixed and
selected tables include \code{source}, the model used for each row,
and \code{train.n}, its training sample size.}
\item{period.weights}{Normalized weights, only for a joint choice.}
\item{inner}{The inner splits for each outer training sample, in original
row numbers.}
}
\references{
Varma S, Simon R (2006). Bias in error estimation when using
cross-validation for model selection. BMC Bioinformatics.
\doi{10.1186/1471-2105-7-91}.
}
\examples{
data(fremantle, package = "ismev")
d <- transform(fremantle, t = Year - 1896)
s <- list(a = list(train = 1:60, test = 61:65),
          b = list(train = 1:65, test = 66:70))
recent <- function(i) list(list(train = head(i, -10), test = tail(i, 10)))
z <- gev_selection(list(S = SeaLevel ~ 1, T = SeaLevel ~ t),
                   d, s, recent, 10, init.rob = FALSE)
z$choices
compare_validation(z$fixed$S, "no", "selected", z$selected)$summary
}
