# A plan can leave a gap between training and assessment, or hold out
# a whole block. Never infer the time coordinate from the row number.
.reg_splits <- function(splits,n) {
  if (!is.list(splits) || !length(splits)) stop("Supply a nonempty list of splits.")
  if (is.null(names(splits))) names(splits) <- as.character(seq_along(splits))
  if (anyNA(names(splits)) || any(!nzchar(names(splits))) || anyDuplicated(names(splits)))
    stop("Split names must be distinct and nonempty.")
  valid <- function(x) is.numeric(x) && is.null(dim(x)) && length(x)>0L &&
    all(is.finite(x) & x>=1 & x<=n & x==floor(x)) && !anyDuplicated(x)
  for (s in splits) {
    if (!is.list(s) || length(s)!=2L || !setequal(names(s),c("train","test")) ||
        !valid(s$train) || !valid(s$test) || length(s$train)<6L ||
        length(intersect(s$train,s$test)))
      stop("Use disjoint train and test row indices with at least six training rows.")
  }
  splits
}

.validation_periods <- function(return.period) {
  periods <- .period(return.period)
  if (anyDuplicated(periods)) stop("Return periods must be distinct.")
  periods
}

.validation_reference <- function(splits,periods,y,rows) {
  original <- lapply(splits,function(s) list(train=as.integer(s$train),
                                              test=as.integer(s$test)))
  list(splits=original,period=as.numeric(periods),observed=as.numeric(y),row.names=rows)
}

# Check containment before fitting a single candidate. A logical mask
# avoids concatenating all training samples for every outer origin.
.inner_plans <- function(splits,inner,n) {
  lapply(splits,function(s) {
    g <- .reg_splits(inner(s$train),n)
    allowed <- logical(n)
    allowed[s$train] <- TRUE
    for (z in g) if (!all(allowed[z$train]) || !all(allowed[z$test]))
      stop("Every inner training and assessment row must be in its outer training set.")
    g
  })
}
