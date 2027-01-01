#' Sensitivity of GEV return levels to penalties and individual observations
#'
#' @param object A \code{\link{glme.gev}} or \code{\link{glme.gev11}} fit.
#' @param pen NULL for the fitted penalty, a vector of penalty names, or a
#'   named list of names, penalty argument lists or (stationary models only)
#'   vectorized negative log preferences. Use \code{pen.choice=NULL} to
#'   override the parameters of a preset. New settings use weight 1 and
#'   finite outside costs unless specified. With \code{pen=NULL}, the fit's
#'   settings are reused, including the sample size rule for \code{pen.weight}.
#' @param return.period One or more return periods in blocks.
#' @param delete NULL for the full sample, "each" or indices to omit one at
#'   a time. At least six observations must remain.
#' @param gridsize Initial size of the stationary shape grid.
#' @param decompose Allocate each stationary change to sample L-moments,
#'   their covariance and adaptation of the penalty.
#' @param time A single reference time common to all GEV11 fits.
#' @param ... Reserved for other methods.
#' @details
#' The stationary method profiles all settings, including the full sample,
#' using the covariance stored in the fit. For deletions it computes the
#' first three L-moments and their covariance from cumulative sums over
#' ordered observations. It refits after a deletion if numerical scaling or
#' a bootstrap covariance is needed. The distance grid is shared across
#' penalties. The decomposition evaluates all eight combinations of full
#' and reduced sample moments, covariance and penalty. The penalty component
#' includes both the center and any change in \code{pen.weight} due to sample
#' size. A numeric weight is held fixed. Each effect
#' is the average increment over the six possible orders of replacement
#' (Shapley allocation). These are descriptive contributions to a fitted
#' difference. A fixed preference with constant weight has zero
#' adaptation effect.
#'
#' For GEV11 the two slopes are re-estimated once per reduced sample.
#' Their values and any random starting points are shared across penalties. Remaining observations retain
#' their time indices, even when the first or last observation is omitted.
#' Set a seed before estimation and sensitivity analysis for reproducible
#' bootstrap, robust regression and random starts.
#'
#' @references
#' Elamir EAH, Seheult AH (2004). Exact variance structure of sample L-moments.
#' \emph{Journal of Statistical Planning and Inference}, 124, 337-359.
#' \doi{10.1016/S0378-3758(03)00213-1}.
#'
#' Shorrocks A (2013). Decomposition procedures for distributional analysis.
#' \emph{The Journal of Economic Inequality}, 11, 99-126.
#' \doi{10.1007/s10888-011-9214-z}.
#' @return A data frame with one row per deletion (0 for the full sample),
#'   setting and period. The columns \code{pen.weight} and \code{strict.beta}
#'   give the resolved multiplier and support option. The column
#'   \code{beta.outside} flags fitted shapes outside active beta support,
#'   with NA for inactive or other penalties and failed fits. The change is the reduced estimate minus the full
#'   estimate. Failed fits have missing estimates and a diagnostic message.
#'   For stationary models the optional moments, covariance and penalty
#'   columns sum to change when all component fits succeeded. The status
#'   and detail columns distinguish partial decompositions from failed fits.
#' @examples
#' data(haenam)
#' a <- glme.gev(haenam$X1, method = "profile")
#' sensitivity(a, c("beta", "ms"), delete = c(2, 11), decompose = TRUE)
#' sensitivity(a, list(plain="no", ridge=function(xi) 10*xi^2))
#' sensitivity(a, list(original="beta",
#'   scaled=list(pen="beta", pen.weight="3/n", strict.beta=TRUE)),
#'   return.period=c(20,100), delete=2)
#' @export
sensitivity <- function(object, ...) UseMethod("sensitivity")

.deletion_indices <- function(delete, n) {
  if (is.null(delete)) return(0L)
  if (identical(delete,"each")) delete <- seq_len(n)
  if (n < 7L || !is.numeric(delete) || !is.null(dim(delete)) || !length(delete) ||
      any(!is.finite(delete) | delete < 1 | delete > n | delete != floor(delete)) ||
      anyDuplicated(delete)) stop("Use distinct valid deletion indices with at least six values remaining.")
  c(0L, as.integer(delete))
}

.settings <- function(object, pen, ns = FALSE) {
  if (is.null(pen)) {
    if (is.null(object$spec)) stop("Refit to recover the penalty settings.")
    spec <- list(object$spec)
    names(spec) <- object$pen
    return(spec)
  }
  if (is.character(pen)) {
    if (is.null(names(pen))) names(pen) <- pen
    pen <- as.list(pen)
  }
  if (!is.list(pen) || !length(pen) || is.null(names(pen)) || anyNA(names(pen)) ||
      any(!nzchar(names(pen))) || anyDuplicated(names(pen)))
    stop("Supply a vector of distinct penalty names or a uniquely named list.")
  lapply(pen, function(s) {
    if (is.character(s) || is.function(s)) s <- list(pen = s)
    if (!is.list(s) || is.null(s[["pen"]]) || anyDuplicated(names(s)) ||
        !all(names(s) %in% names(formals(.stationary_penalty))))
      stop("Each setting must specify pen and recognized penalty arguments.")
    if (ns && is.function(s$pen)) stop("Custom penalties require a stationary model.")
    if (ns) {
      if (is.null(s$mu)) s$mu <- -0.55
      if (is.null(s$c1)) s$c1 <- 5
      if (is.null(s$c2)) s$c2 <- 2
    }
    do.call(.stationary_penalty, s)
  })
}

.sens_row <- function(i, id, period) {
  data.frame(deleted=i, setting=id, return.period=period, xi=NA_real_,
             estimate=NA_real_, change=NA_real_, status="ok", detail="",
             beta.status=NA_character_, beta.outside=NA, stringsAsFactors=FALSE)
}

.failed_row <- function(row, err) {
  row$status <- "failed"
  row$beta.outside <- NA
  row$detail <- conditionMessage(err)
  row$estimate <- row$change <- row$xi <- NA_real_
  row
}

.sens_bind <- function(rows) {
  ans <- do.call(rbind, rows)
  rownames(ans) <- NULL
  .check_outside(ans$beta.outside)
  if (any(ans$status != "ok"))
    warning(sum(ans$status != "ok"), " result rows are incomplete. Inspect status and detail.",
            call. = FALSE)
  ans
}

#' @rdname sensitivity
#' @export
sensitivity.glme <- function(object, pen = NULL, return.period = 100, delete = NULL,
                             decompose = FALSE, gridsize = 801L, ...) {
  if (is.null(object$sample)) stop("Refit to obtain the sample statistics.")
  if (length(list(...))) stop("Unused argument to sensitivity.glme().")
  P <- object$sample
  x <- object$data
  P$n <- length(x)
  ids <- .deletion_indices(delete, length(x))
  specs <- .settings(object, pen)
  period <- .period(return.period)
  k <- .shape_grid(gridsize)
  if (length(ids) > 1L) cache <- .deletion_statistics((x - P$offset) / P$unit)
  base <- vector("list", length(specs))
  rows <- vector("list", length(ids) * length(specs))
  pos <- 0L
  for (i in ids) {
    D <- if (i == 0L) P else tryCatch(.deletion_sample(i, x, P, cache), error=identity)
    if (!inherits(D, "error")) grid <- .conditional_gev(D, k)
    for (j in seq_along(specs)) {
      pos <- pos + 1L
      spec <- specs[[j]]
      row <- .sens_row(i, names(specs)[j], period)
      row$cov.method <- NA_character_
      row$pen.weight <- .spec_weight(spec, list(n=length(x)-(i!=0L)))
      row$strict.beta <- isTRUE(spec$strict.beta)
      if (decompose) row$moments <- row$covariance <- row$penalty <- NA_real_
      rows[[pos]] <- tryCatch({
        if (inherits(D, "error")) stop(D)
        row$cov.method <- D$covariance
        if (identical(spec$pen, "beta")) {
          row$beta.status <- if (!is.null(spec$q)) "fixed" else if
            (.inactive_beta_center(D$lme[3])) "constant" else "adaptive"
        }
        ans <- .profile_min(D, spec, grid)
        row$xi <- ans$para[3]
        row$beta.outside <- .outside_beta(ans$para[3],D$lme[3],spec)
        row$estimate <- .return_level(ans$para, period)
        if (i == 0L) base[[j]] <- row$estimate
        if (is.null(base[[j]])) {
          row$status <- "no baseline"
          row$detail <- "Full sample fit failed."
        } else {
          row$change <- row$estimate - base[[j]]
          if (decompose) {
            effects <- if (i == 0L) matrix(0, length(period), 3) else
              tryCatch(.decompose_fit(P, D, spec, k, base[[j]], row$estimate, period),
                       error=identity)
            if (inherits(effects,"error")) {
              row$status <- "partial"
              row$detail <- conditionMessage(effects)
            } else row[c("moments","covariance","penalty")] <- as.data.frame(effects)
          }
        }
        row
      }, error=function(e) .failed_row(row,e))
    }
  }
  .sens_bind(rows)
}

#' @rdname sensitivity
#' @export
sensitivity.glme11 <- function(object, pen = NULL, return.period = 100, delete = NULL,
                               time = max(object$time), ...) {
  if (is.null(object$control)) stop("Refit to obtain the time indices and controls.")
  if (length(list(...))) stop("Unused argument to sensitivity.glme11().")
  if (!.scalar_number(time)) stop("Specify one finite reference time.")
  x <- object$data
  ids <- .deletion_indices(delete, length(x))
  specs <- .settings(object, pen, ns=TRUE)
  period <- .period(return.period)
  base <- vector("list", length(specs))
  rows <- vector("list", length(ids) * length(specs))
  pos <- 0L
  for (i in ids) {
    keep <- if (i == 0L) seq_along(x) else seq_along(x)[-i]
    t <- object$time[keep]
    v <- x[keep]
    wls <- if (i == 0L) list(strup.mdfy=object$para.wls, strup.para=object$strup.org) else
      tryCatch(strup.gev11(v, init.rob=object$control$init.rob, time=t), error=identity)
    starts <- NULL
    if (!inherits(wls, "error") && object$control$ntry >= 2 &&
        !(identical(object$control$method,"support") &&
          all(vapply(specs,function(s) s$pen!="no",logical(1)))) &&
        !(i == 0L && is.null(pen))) {
      scale <- sd(v)
      # Both solvers overwrite the third start with a Gumbel fit.
      # Avoid advancing the RNG for perturbations that are never used.
      count <- if (object$control$ntry == 3) 2 else object$control$ntry
      starts <- tryCatch(init.glme(v / scale, ntry=count,
                         model="gev11", pretheta=.gev11_units(wls$strup.mdfy, 1/scale)),
                         error=identity)
    }
    for (j in seq_along(specs)) {
      pos <- pos + 1L
      row <- .sens_row(i, names(specs)[j], period)
      row$time <- time
      row$pen.weight <- .spec_weight(specs[[j]], list(n=length(v)))
      row$strict.beta <- isTRUE(specs[[j]]$strict.beta)
      row$mu1 <- row$sigma1 <- NA_real_
      rows[[pos]] <- tryCatch({
        if (inherits(wls,"error")) stop(wls)
        if (inherits(starts,"error")) stop(starts)
        row$mu1 <- unname(wls$strup.mdfy[2])
        row$sigma1 <- unname(wls$strup.mdfy[4])
        m <- if (i == 0L && is.null(pen)) object else
          do.call(.glme11_fit, c(list(xdat=v, time=t, strup=wls, auxiliary=FALSE, starts=starts),
                                 object$control, specs[[j]]))
        if (!is.null(m$beta.outside)) row$beta.outside <- m$beta.outside
        if (!is.null(m$beta.status)) row$beta.status <- m$beta.status
        row$estimate <- as.vector(predict(m, period, time=time))
        row$xi <- unname(m$para.glme[5])
        if (i == 0L) base[[j]] <- row$estimate
        if (is.null(base[[j]])) {
          row$status <- "no baseline"
          row$detail <- "Full sample fit failed."
        } else row$change <- row$estimate - base[[j]]
        row
      }, error=function(e) .failed_row(row,e))
    }
  }
  .sens_bind(rows)
}
