# model.frame() has already applied makepredictcall() to the outer
# transformations (scale, poly, spline bases, ...). Preserve those calls
# and the original column names. Only replace known scalar summaries
# within the prediction expressions, after removing any response.
.training_terms <- function(tt, data) {
  tt <- stats::delete.response(tt)
  pred <- attr(tt, "predvars")
  if (length(pred) < 2L) return(tt)
  env <- environment(tt)
  summaries <- list(mean = base::mean, sd = stats::sd, median = stats::median,
                    min = base::min, max = base::max, var = stats::var,
                    sum = base::sum, IQR = stats::IQR, mad = stats::mad,
                    quantile = stats::quantile)
  freeze <- function(x) {
    if (!is.call(x)) return(x)
    h <- x[[1L]]
    qualified <- is.call(h) && identical(h[[1L]], as.name("::")) &&
      as.character(h[[2L]]) %in% c("stats", "base")
    nm <- if (qualified) as.character(h[[3L]]) else
      if (is.symbol(h)) as.character(h) else ""
    if (nm %in% names(summaries) && length(all.vars(x))) {
      fun <- if (qualified) eval(h, env) else get(nm, env, mode = "function")
      if (identical(fun, summaries[[nm]])) {
        val <- eval(x, data, env)
        if (!is.numeric(val) || length(val) != 1L || !is.null(dim(val)) ||
            !is.finite(val))
          stop("A summary in the predictor formula must give one finite number.")
        return(unname(val))
      }
    }
    for (i in seq_along(x)[-1L]) x[i] <- list(freeze(x[[i]]))
    x
  }
  attr(tt, "predvars") <- freeze(pred)
  tt
}

# Catch other common batch-dependent transformations. This diagnostic
# cannot prove prediction invariance for arbitrary user-defined functions.
.check_prediction_rows <- function(design, data) {
  pv <- as.list(attr(design$terms, "predvars"))[-1L]
  if (!any(vapply(pv, is.call, TRUE))) return(invisible(NULL))
  for (i in unique(c(1L, nrow(data), ceiling(nrow(data)/2)))) {
    original <- design$X[i, , drop = FALSE]
    one <- tryCatch(.design_at(design, data[i, , drop = FALSE]), error = identity)
    if (inherits(one, "error") ||
        any(abs(one-original) > 1e-8 * (1+abs(original))))
      stop("A predictor cannot be reproduced one row at a time. ",
           "Use a prediction-safe basis or compute this variable from training data.")
  }
  invisible(NULL)
}
