# Evaluate likelihood weights on the supplied grid, retaining zero weights.
.likelihood_grid <- function(x, k, trim, prob, rule) {
  r <- wlik.xifix(x, length(k), k, "like", prior = rep(1, length(k)), trim = trim,
                  aic.rule = rule)
  theta <- r$kfix
  z <- vapply(seq_along(k), function(i)
    theta[1,i] + theta[2,i] * .gev_quantile_factor(prob, k[i]), numeric(length(prob)))
  list(q = matrix(z, nrow = length(prob)), w = r$wt)
}

#' Compare two likelihood-weighted GEV averages
#'
#' @description Split a change in model-averaged quantiles into changes in
#' candidate quantiles, weights and the candidate set. Repeat on both sets
#' to assess dependence on the reference grid.
#' @param from,to Two ordinary likelihood-weighted \code{\link{ma.gev}} fits
#'   to the same data at the same probabilities. Each fit keeps its own \code{aic} rule.
#' @details On each reference grid, the contribution from candidate
#'   quantiles is the sum of their changes multiplied by the average
#'   of the two weights. The contribution from weights is the sum of
#'   their changes multiplied by the average of the corresponding quantiles.
#'   The remaining difference accounts for changing the grid. The allocation
#'   is descriptive and depends on the reference grid.
#' @return A data frame with one row per reference grid and probability.
#'   The columns quantiles, weights and candidates add to total (to minus from).
#' @examples
#' \donttest{
#' data(haenam)
#' set.seed(11)
#' a <- ma.gev(haenam$X1, weight = "like0", varcom = FALSE)
#' b <- ma.gev(haenam$X1, weight = "like1", varcom = FALSE)
#' compare_ma(a, b)
#' }
#' @export
compare_ma <- function(from, to) {
  for (z in list(from, to)) {
    if (!inherits(z, "magev") || is.null(z$w.ma) ||
        !z$weight %in% c("like", "like0", "like1") || is.null(z$leftrim))
      stop("Use two ordinary likelihood-weighted ma.gev fits.")
    .fitted_ok(z)
  }
  if (!identical(as.numeric(from$data), as.numeric(to$data)) ||
      !identical(as.numeric(from$quant), as.numeric(to$quant)))
    stop("Both fits must use the same observations and probabilities.")
  center <- mean(from$data)
  unit <- sd(from$data)
  x <- (from$data-center)/unit
  prob <- from$quant
  total <- to$qua.ma - from$qua.ma
  on_grid <- function(k, ref) {
    a <- .likelihood_grid(x, k, from$leftrim, prob, from$aic.rule)
    b <- .likelihood_grid(x, k, to$leftrim, prob, to$aic.rule)
    qa <- center + unit*drop(a$q %*% a$w)
    qb <- center + unit*drop(b$q %*% b$w)
    if ((ref == "from" && !isTRUE(all.equal(qa, from$qua.ma, tolerance=1e-7))) ||
        (ref == "to" && !isTRUE(all.equal(qb, to$qua.ma, tolerance=1e-7))))
      stop("The supplied average could not be reproduced. Refit both models.")
    dq <- unit*drop((b$q - a$q) %*% (b$w + a$w)) / 2
    dw <- unit*drop((b$q + a$q) %*% (b$w - a$w)) / 2
    data.frame(grid=ref, probability=prob, n=length(k), from=qa, to=qb,
               quantiles=dq, weights=dw, candidates=(to$qua.ma-qb)+(qa-from$qua.ma),
               total=total, stringsAsFactors=FALSE)
  }
  rbind(on_grid(from$pick_xi, "from"), on_grid(to$pick_xi, "to"))
}
