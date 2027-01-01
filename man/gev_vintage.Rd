\name{gev_vintage}
\alias{gev_vintage}
\title{Match Archived Predictors to Forecast Origins}
\usage{
gev_vintage(target, origin, archive, valid, issued)
}
\arguments{
\item{target}{Distinct, increasing target times in data order.}
\item{origin}{Decision time for each target, at or before the target.}
\item{archive}{Data frame of predictors. Each row is one version of
the predictors for a target. Supply columns from the same issue.}
\item{valid}{Target time of each archive row, with repetitions allowed.}
\item{issued}{Time when each archive row became available.}
}
\description{
For each target, take the most recent predictor record available by its
decision time. Use this operation on the training years as well as the
assessment years to fit a regression on historical forecasts.
}
\details{
All times must be complete and use a common type and units, either
numeric, \code{Date} or \code{POSIXct}. Timestamps are compared as
instants. An issue exactly at the decision time is eligible. A tie
for the latest eligible record raises an error. If no issue qualifies,
the corresponding row of predictors is missing. A missing predictor
in the chosen record stays missing. Columns from different issues
are never combined.

A recorded preparation time may precede delivery. Choose \code{issued}
to reflect access to the record. The number of late versions is useful
for an audit after the event. It cannot be used as a predictor at the
forecast origin. For a model using a forecast only when available,
pass \code{!is.na(v$audit$record)} as its \code{available} argument
in \code{\link{gev_selection}}, where \code{v} is the result.
Use \code{\link{gev_forward}} to handle delayed responses separately.
}
\value{
A list containing the predictor data frame \code{data} and a data
frame \code{audit}. The latter gives the target and decision times,
the original record number and issue time, the total and eligible
record counts, and the status (\code{selected}, \code{late} or
\code{missing}). The last status indicates no matching target at all.
}
\examples{
v <- gev_vintage(10:12, 9:11, data.frame(x = c(8, 9, 11, 14)),
                 valid = c(10, 10, 11, 12), issued = c(7, 9, 11, 10))
v$audit
v$data
}
