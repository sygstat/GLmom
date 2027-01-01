.period <- function(x) {
  if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(x) | x <= 1))
    stop("return.period must be a numeric vector of finite values greater than one.")
  x
}

.return_level <- function(theta, period) {
  g <- -log(-log1p(-1 / period))
  k <- theta[3]
  if (k != 0) g <- -.exp_delta(-k * g) / k
  unname(theta[1] + theta[2] * g)
}

.fitted_ok <- function(object) {
  if (!is.null(object$convergence) && !isTRUE(object$convergence == 0))
    stop("Estimation failed. The fallback is not a fitted model.")
}

#' Return levels from a fitted GEV model
#'
#' @param object A fitted stationary, nonstationary or model-averaged GEV.
#' @param return.period A vector of return periods greater than one, in blocks.
#' @param time Times at which to evaluate a GEV11 fit, on the original time
#'   scale. The default is all observation times.
#' @param ... Reserved for other methods.
#' @return A numeric vector for stationary or averaged fits. For GEV11, a
#'   matrix with one row per time and one column per period. These are
#'   effective return levels at each time. A model average is a weighted
#'   sum of candidate quantiles. Fallback objects are rejected.
#' @examples
#' data(haenam)
#' fit <- glme.gev(haenam$X1, method = "profile")
#' predict(fit, c(20, 100, 200))
#' @name predict.glme
#' @export
predict.glme <- function(object, return.period = 100, ...) {
  .fitted_ok(object)
  .return_level(object$para.glme, .period(return.period))
}

.predict11 <- function(object, theta, return.period, time) {
  .fitted_ok(object)
  if (!is.numeric(time) || !is.null(dim(time)) || !length(time) || any(!is.finite(time)))
    stop("Supply finite time points on the fitted scale.")
  return.period <- .period(return.period)
  factor <- .return_level(c(0,1,theta[5]), return.period)
  scale <- exp(theta[3] + theta[4] * time)
  if (any(!is.finite(scale) | scale <= 0)) stop("Invalid scale at the requested time.")
  value <- theta[1] + theta[2] * time + outer(scale, factor)
  edge <- .trend_endpoint(object$endpoint,time,theta)
  if (!is.null(edge)) {
    g <- -log(-log1p(-1/return.period))
    for (j in which(theta[5]*g>8))
      value[,j] <- .endpoint_quantile(edge,g[j],scale,theta[5])
  }
  dimnames(value) <- list(as.character(time), as.character(return.period))
  value
}

#' @rdname predict.glme
#' @export
predict.glme11 <- function(object, return.period = 100, time = object$time, ...) {
  .predict11(object, object$para.glme, return.period, time)
}

#' @rdname predict.glme
#' @export
predict.lme11 <- function(object, return.period = 100, time = object$time, ...) {
  .predict11(object, object$lme.gev11, return.period, time)
}

#' @rdname predict.glme
#' @export
predict.magev <- function(object, return.period = 100, ...) {
  .fitted_ok(object)
  weights <- if (is.null(object$w.bma)) object$w.ma else object$w.bma
  if (is.null(object$candidates) || !length(weights))
    stop("Refit with ma.gev() to obtain candidate parameters and weights.")
  p <- .period(return.period)
  i <- which(weights > 0)
  Q <- vapply(i, function(j) .return_level(object$candidates[j,], p), numeric(length(p)))
  drop(matrix(Q, nrow = length(p)) %*% weights[i])
}
