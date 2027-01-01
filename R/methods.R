# S3 methods (print, summary, plot) for the fitted objects returned by
# glme.gev() ["glme"], glme.gev11() ["glme11"], lme.gev11() ["lme11"],
# and ma.gev() ["magev"]. All methods return their first argument invisibly.

# one-line description of the penalty settings of a fit -------------------
penalty.label <- function(x) {
  label <- .penalty_description(x)
  if (identical(x$pen, "no") || is.null(x$pen.weight)) return(label)
  if (identical(x$spec$pen.weight, "3/n"))
    label <- paste0(label, sprintf(", weight = 3/n (%.6g)", x$pen.weight))
  else if (x$pen.weight != 1)
    label <- paste0(label, sprintf(", weight = %.6g", x$pen.weight))
  if (isTRUE(x$spec$strict.beta)) label <- paste0(label, ", strict beta support")
  label
}

.penalty_description <- function(x) {
  pen <- x$pen
  if (is.null(pen)) return("Penalty: unknown")
  choice <- if (length(x$pen_pen.choice) > 1) x$pen_pen.choice[2] else "custom"
  if (pen == "beta") {
    if (identical(x$beta.status, "constant"))
      return("Penalty: constant (adaptive beta inactive, initial shape >= 0.5)")
    if (length(x$p_q) != 2L) return("Requested penalty: beta")
    if (identical(x$beta.status, "fixed"))
      return(sprintf("Penalty: fixed beta, p = %.4g, q = %.4g", x$p_q[1], x$p_q[2]))
    # Objects saved before beta.status was introduced do not identify fixed q.
    variant <- if (identical(x$beta.status, "adaptive")) "adaptive beta" else "beta"
    sprintf("Penalty: %s (choice %s), p = %.4g, q = %.4g",
            variant, choice, x$p_q[1], x$p_q[2])
  } else if (pen == "norm") {
    if (length(x$mu_std) != 2L) return("Requested penalty: normal")
    sprintf("Penalty: normal (choice %s), mu = %.4g, sd = %.4g",
            choice, x$mu_std[1], x$mu_std[2])
  } else if (pen == "custom") {
    "Penalty: user-supplied negative log preference"
  } else if (pen == "no") {
    "Penalty: none (pure L-moment fit)"
  } else {
    sprintf("Penalty: %s (fixed)", pen)
  }
}

convergence.label <- function(x) {
  if (is.null(x$convergence)) return("")
  if (identical(unname(x$convergence), 0)) "(converged)" else "(NOT converged)"
}

# Gumbel-scale Q-Q plot shared by the GEV11 fits --------------------------
qq.gum01 <- function(xdat, para, main, time = NULL, edge = NULL, ...) {
  if (is.null(time)) time <- seq_along(xdat)
  z <- .transform11(xdat,para,time,edge)
  z <- sort(z[!is.na(z)])
  th <- -log(-log(ppoints(length(z))))
  plot(th, z, xlab = "Standard Gumbel quantiles",
       ylab = "Transformed observations", main = main, ...)
  abline(0, 1, lty = 2)
  invisible(NULL)
}

#' Methods for fitted GLmom objects
#'
#' @description
#' The estimation functions return classed objects: \code{\link{glme.gev}}
#' returns an object of class \code{"glme"}, \code{\link{glme.gev11}} of
#' class \code{"glme11"}, \code{\link{lme.gev11}} of class \code{"lme11"},
#' and \code{\link{ma.gev}} of class \code{"magev"}. The objects remain
#' ordinary lists, so all documented fields (e.g., \code{$para.glme}) stay
#' accessible as before.
#'
#' \code{print} shows the parameter estimates and the penalty settings;
#' \code{summary} additionally reports the auxiliary estimates stored in
#' the object; \code{plot} draws a quantile-quantile diagnostic: against
#' the fitted GEV distribution for \code{"glme"}, on the standard Gumbel
#' scale (after the transformation of Eq. 8 in the manuscript) for
#' \code{"glme11"} and \code{"lme11"}, and via \code{\link{magev.qqplot}}
#' for \code{"magev"}.
#'
#' @param x,object A fitted object.
#' @param ... Further arguments passed to plotting functions; ignored by
#'   \code{print} and \code{summary}.
#' @return \code{x} (or \code{object}), invisibly.
#'
#' @examples
#' data(haenam)
#' fit <- glme.gev(haenam$X1)
#' fit
#' summary(fit)
#' plot(fit)
#'
#' @name GLmom-methods
NULL

#' @rdname GLmom-methods
#' @export
print.glme <- function(x, ...) {
  cat("Generalized L-moment fit of the stationary GEV distribution\n")
  cat(penalty.label(x), "\n\n")
  if (isTRUE(x$convergence == 5))
    cat("Optimization failed. Returning the L-moment estimates.\n")
  cat("Estimates (para.glme):\n")
  print(round(x$para.glme, 4))
  cat("\nL-moment estimates (para.lme):\n")
  print(round(x$para.lme, 4))
  if (!is.null(x$nllh.glme))
    cat("\nPenalized criterion:", round(x$nllh.glme, 4),
        convergence.label(x), "\n")
  invisible(x)
}

#' @rdname GLmom-methods
#' @export
summary.glme <- function(object, ...) {
  print(object)
  if (!is.null(object$cov.method))
    cat("L-moment covariance:", object$cov.method, "\n")
  if (!is.null(object$c0_c1_c2))
    cat("Hyperparameters (c0, c1, c2):",
        paste(object$c0_c1_c2, collapse = ", "), "\n")
  cat("Sample size:", length(object$data), "\n")
  invisible(object)
}

#' @rdname GLmom-methods
#' @export
plot.glme <- function(x, ...) {
  n <- length(x$data)
  th <- quagev(ppoints(n), vec2par(x$para.glme, "gev"))
  plot(th, sort(x$data), xlab = "Fitted GEV quantiles",
       ylab = "Empirical quantiles", main = "Q-Q plot of the GLME fit", ...)
  abline(0, 1, lty = 2)
  invisible(x)
}

#' @rdname GLmom-methods
#' @export
print.glme11 <- function(x, ...) {
  cat("Generalized L-moment fit of the nonstationary GEV11 model\n")
  cat("  mu(t) = mu0 + mu1 t,  sigma(t) = exp(sigma0 + sigma1 t)\n")
  cat(penalty.label(x), "\n\n")
  if (isTRUE(x$convergence == 5))
    cat("Estimation failed. Returning the modified WLS estimates.\n")
  cat("Estimates (para.glme; mu1 and sigma1 held at the WLS pre-estimates):\n")
  print(round(x$para.glme, 4))
  .print_endpoint(x)
  if (!is.null(x$nllh.glme))
    cat("\nPenalized criterion:", round(x$nllh.glme, 4),
        convergence.label(x), "\n")
  if (!is.null(x$precis))
    cat("Precision of the L-moment equations:", signif(x$precis, 3), "\n")
  invisible(x)
}

#' @rdname GLmom-methods
#' @export
summary.glme11 <- function(object, ...) {
  print(object)
  cat("\nAuxiliary estimates:\n")
  aux <- rbind(WLS = object$para.wls, "WLS (original)" = object$strup.org)
  if (!is.null(object$para.gado)) aux <- rbind(aux, GN16 = object$para.gado)
  print(round(aux, 4))
  cat("\nStationary L-moment estimates (lme.sta):\n")
  print(round(object$lme.sta, 4))
  invisible(object)
}

#' @rdname GLmom-methods
#' @export
plot.glme11 <- function(x, ...) {
  qq.gum01(x$data, x$para.glme, edge = x$endpoint,
           time = x$time, main = "Gumbel-scale Q-Q plot of the GEV11 fit", ...)
  invisible(x)
}

#' @rdname GLmom-methods
#' @export
print.lme11 <- function(x, ...) {
  cat("L-moment fit of the nonstationary GEV11 model (Shin et al. 2025)\n")
  cat("  mu(t) = mu0 + mu1 t,  sigma(t) = exp(sigma0 + sigma1 t)\n\n")
  if (isTRUE(x$convergence == 5)) cat("Equation solver failed. Returning WLS estimates.\n")
  cat("Estimates (lme.gev11):\n")
  print(round(x$lme.gev11, 4))
  .print_endpoint(x)
  cat("\nPrecision of the L-moment equations:", signif(x$precis, 3), "\n")
  invisible(x)
}

#' @rdname GLmom-methods
#' @export
summary.lme11 <- function(object, ...) {
  print(object)
  cat("Sample size:", length(object$data), "\n")
  invisible(object)
}

#' @rdname GLmom-methods
#' @export
plot.lme11 <- function(x, ...) {
  qq.gum01(x$data, x$lme.gev11, edge = x$endpoint,
           time = x$time, main = "Gumbel-scale Q-Q plot of the GEV11 fit", ...)
  invisible(x)
}

#' @rdname GLmom-methods
#' @export
print.magev <- function(x, ...) {
  bma <- !is.null(x$w.bma)
  if (bma) {
    cat("Bayesian model-averaged GEV quantile estimates\n")
  } else {
    cat("Model-averaged GEV quantile estimates\n")
  }
  est <- rbind(MLE = x$qua.mle, LME = x$qua.lme)
  if (bma || !is.null(x$w.ma)) {
    cat(sprintf("Weights: '%s' over %d candidate shape parameters\n\n",
                x$weight, x$run.numk))
    if (bma) {
      est <- rbind(est, "Bayesian model average" = x$qua.bma)
    } else {
      est <- rbind(est, "Model average" = x$qua.ma)
    }
  } else {
    cat("Model weights unavailable. L-moment estimates were returned.\n\n")
  }
  colnames(est) <- paste0("q", x$quant)
  print(round(est, 2))
  if (bma && !is.null(x$pred.se.bma)) {
    cat("\nPredictive SE of the Bayesian model average:\n")
    print(round(x$pred.se.bma, 2))
  } else if (!bma && !is.null(x$fixw.se.ma)) {
    cat("\nSE of the model average (fixed weights):\n")
    print(round(x$fixw.se.ma, 2))
  }
  invisible(x)
}

#' @rdname GLmom-methods
#' @export
summary.magev <- function(object, ...) {
  print(object)
  if (is.null(object$pick_xi)) return(invisible(object))
  cat("\nCandidate shape parameters (pick_xi):\n")
  print(round(object$pick_xi, 4))
  key <- if (!is.null(object$w.bma)) "w.bma" else "w.ma"
  cat(sprintf("\nWeights (%s):\n", key))
  print(round(object[[key]], 4))
  invisible(object)
}

#' @rdname GLmom-methods
#' @export
plot.magev <- function(x, ...) {
  magev.qqplot(data = x$data, zx = x)
  invisible(x)
}
