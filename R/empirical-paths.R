#' Complete forecast paths for comparison with GEV forecasts
#' @export
gev_ensemble <- function(draws,type=1L,independent=FALSE) {
  if (!is.matrix(draws) || !is.numeric(draws) ||
      !nrow(draws) || !ncol(draws) || any(!is.finite(draws)))
    stop("Supply a finite numeric matrix with one complete path per row.")
  if (!.scalar_number(type) || !(type %in% c(1L,8L)))
    stop("Use quantile type 1 or 8.")
  if (!is.logical(independent) || length(independent)!=1L || is.na(independent) ||
      !is.null(dim(independent))) stop("Use TRUE or FALSE for independent.")
  if (independent && type!=1L)
    stop("Independent empirical margins require quantile type 1.")
  structure(list(draws=draws,type=as.integer(type),independent=unname(independent)),
            class="gevensemble")
}

.ensemble_paths <- function(a,weights,n) {
  if (!all(vapply(a,inherits,TRUE,what="gevensemble")))
    stop("Return the same forecast format for every scenario.")
  first <- a[[1L]]
  for (x in a) {
    if (ncol(x$draws)!=n) stop("Supply one ensemble column per assessment block.")
    if (x$type!=first$type || x$independent!=first$independent)
      stop("Use a common quantile type and dependence setting across scenarios.")
  }
  structure(list(draws=lapply(a,"[[","draws"),weights=weights,
                 type=first$type,independent=first$independent),class="ensemblepaths")
}

# Counts conditional on one scenario. A row retains within-path dependence.
.ensemble_tail <- function(x,level,k) {
  one <- function(a) {
    if (!x$independent) return(mean(rowSums(a>level)>=k))
    .poisson_tail(colMeans(a>level),colMeans(a<=level),k)
  }
  sum(x$weights*vapply(x$draws,one,0))
}

.ensemble_quantile <- function(x,alpha,k) {
  if (x$type==8L) {
    mass <- x$weights/vapply(x$draws,nrow,1L)
    if (max(mass)-min(mass)>16*.Machine$double.eps*max(mass))
      stop("Type 8 requires equal row weights after combining scenarios.")
    order.stat <- function(a) {
      j <- ncol(a)+1L-k
      apply(a,1L,function(b) sort.int(b,partial=j)[j])
    }
    y <- unlist(lapply(x$draws,order.stat),use.names=FALSE)
    return(unname(stats::quantile(y,1-alpha,type=8L)))
  }
  # Left inverse of a discrete distribution. Tests at an atom use a
  # strict exceedance and the actual probability, not an interpolated CDF.
  support <- sort(unique(unlist(x$draws,use.names=FALSE)))
  lo <- 1
  hi <- length(support)
  while (lo<hi) {
    j <- floor(lo+(hi-lo)/2)
    p <- .ensemble_tail(x,support[j],k)
    # Weighted sums such as .1 + .2 can straddle an exact CDF jump.
    tol <- 8*.Machine$double.eps*min(alpha,1-alpha,p,1-p)
    if (p-alpha>tol) lo <- j+1 else hi <- j
  }
  support[lo]
}

.ensemble_score <- function(path,level,risk,k,response) {
  event <- is.null(risk)
  z <- if (event) .ensemble_tail(path,level,k) else .ensemble_quantile(path,risk,k)
  score <- .horizon_loss(z,response,if(event)"brier" else "quantile",risk)
  if (!all(is.finite(c(z,score)))) stop("Non-finite ensemble prediction or loss.")
  # No GEV dependence bounds or artificial common rank for a benchmark.
  c(z,NA_real_,NA_real_,score,NA_real_,NA_real_,NA_real_)
}
