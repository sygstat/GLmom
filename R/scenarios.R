# A branch describes the entire horizon. The branch is drawn once.
# Re-drawing it for every block would change the count distribution.
.branch_weights <- function(branches, weights) {
  ids <- names(branches)
  if (!is.list(branches) || is.data.frame(branches) || !length(branches) ||
      is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("Supply a nonempty list with distinct, nonempty scenario names.")
  if (!is.numeric(weights) || !is.null(dim(weights)) ||
      length(weights)!=length(ids) || !setequal(names(weights),ids) ||
      any(!is.finite(weights) | weights<=0))
    stop("Supply a positive finite weight named for each scenario.")
  w <- weights[ids]/max(weights)
  w <- w/sum(w)
  if (any(w<=0)) stop("A scenario probability is too small to represent.")
  w
}

#' Combine alternative model and covariate paths over a common horizon
#' @export
gev_scenarios <- function(paths, weights) {
  w <- .branch_weights(paths, weights)
  branch <- function(z) {
    if (is.data.frame(z)) return(.risk_path(z,NULL,NULL,NULL))
    if (!is.list(z) || is.null(z[["object"]]) || anyDuplicated(names(z)) ||
        !all(names(z) %in% c("object","newdata","time","blocks")))
      stop("A path must specify an object and its horizon, or a parameter data frame.")
    .risk_path(z[["object"]],z[["newdata"]],z[["time"]],z[["blocks"]])
  }
  parts <- lapply(names(paths),function(id) tryCatch(branch(paths[[id]]),
    error=function(e) stop("Scenario '",id,"': ",conditionMessage(e),call.=FALSE)))
  names(parts) <- names(paths)
  n <- vapply(parts,function(z)z$n,0)
  if (any(n!=n[1L])) stop("Scenario horizons must have equal numbers of blocks.")
  times <- lapply(paths,function(z) if(!is.data.frame(z)) z[["time"]])
  times <- Filter(Negate(is.null),times)
  if (length(times) && !all(vapply(times,function(z)all(z==times[[1L]]),TRUE)))
    stop("All GEV11 scenarios must use the same times.")
  structure(list(paths=parts,weights=w,n=unname(n[1L])),class="gevscenarios")
}

# A decreasing risk can have a flat section, e.g., between disjoint
# bounded supports. Use the first crossing, not an arbitrary zero.
.mixture_inverse <- function(q,alpha,evaluate,above=function(x)evaluate(x)>alpha) {
  if (any(!is.finite(q))) stop("Non-finite design level at the requested risk.")
  lo <- min(q)
  hi <- max(q)
  if (lo==hi || !above(lo)) {
    hi <- lo
  } else {
    for (i in seq_len(1100L)) {
      # Bisect the signed bracket. A relative tolerance alone can
      # terminate too early for a very narrow component near zero.
      x <- if (lo<0 && hi>0) lo/2+hi/2 else lo+(hi-lo)/2
      if (x<=lo || x>=hi) break
      if (above(x)) lo <- x else hi <- x
    }
  }
  if (abs(evaluate(hi)-alpha)>1e-7*min(alpha,1-alpha))
    stop("Cannot verify the mixture risk at working precision.")
  unname(hi)
}

# Vectorized one-block mixture for many predictor draws. A compressed
# constant path has a single margin and already has unit total weight.
.marginal_level <- function(path,weights,alpha) {
  q <- .path_quantile(path,-log(-log1p(-alpha)))
  evaluate <- function(x) sum(weights*.block_probs(path,x)$p)
  .mixture_inverse(q,alpha,evaluate)
}

.scenario_risk <- function(object,level,k) {
  one <- function(path) {
    pr <- .block_probs(path,level)
    count <- if (path$constant) path$n*pr$p else sum(pr$p)
    c(count,.count_risk(pr,path$n,k))
  }
  drop(vapply(object$paths,one,numeric(4L)) %*% object$weights)
}

.scenario_design <- function(object,alpha,k) {
  if (length(object$paths)==1L)
    return(vapply(1:3,function(j).risk_inverse(object$paths[[1L]],alpha,k,j),0))
  # For equal margins, the tail probability at the requested count
  # risk is known. Extremes across all margins bracket the mixture.
  solve.one <- function(j) {
    p <- .equal_tail(object$n,k,alpha,j)
    if (!is.finite(p) || p<=0 || p>=1)
      stop("The required marginal probability is outside working precision.")
    q <- unlist(lapply(object$paths,.path_quantile,g=-log(-log1p(-p))),
                use.names=FALSE)
    risk <- function(x) .scenario_risk(object,x,k)[j+1L]
    .mixture_inverse(q,alpha,risk)
  }
  if (object$n==1L) rep(solve.one(2L),3L) else vapply(1:3,solve.one,0)
}

# Evaluate a forecast provider once per training sample. Do not supply
# the assessment responses or contemporaneous measurements.
.future_paths <- function(future,training,test) {
  x <- future(training,test)
  if (!is.list(x) || length(x)!=2L || !setequal(names(x),c("paths","weights")))
    stop("future must return a list with paths and weights.")
  w <- .branch_weights(x$paths,x$weights)
  valid <- function(z) is.data.frame(z) && nrow(z)==length(test) &&
    !anyDuplicated(names(z)) && setequal(names(z),names(x$paths[[1L]]))
  if (!all(vapply(x$paths,valid,TRUE)))
    stop("Supply one predictor row per test index, with the same columns in every path.")
  list(paths=x$paths,weights=w)
}

# Stack by path, with the same requested row order on each path. For
# validation, each response has its own marginal predictive quantile.
.future_frame <- function(s,idx) {
  do.call(rbind,unname(lapply(s$paths,function(z)z[idx,,drop=FALSE])))
}

.future_prediction <- function(m,dat,y,weights,period) {
  n <- length(y)
  vals <- .parameters_at(m,dat)
  k <- vals$xi
  rows <- matrix(seq_along(vals$mu),nrow=n)
  q <- matrix(NA_real_,n,length(period))
  lower <- rep(-Inf,n)
  upper <- rep(Inf,n)
  inside <- logical(n)
  for (i in seq_len(n)) {
    ix <- rows[i,]
    edge <- vals$endpoint
    if (!is.null(edge)) edge$shift <- edge$shift[ix]
    z <- .path_values(vals$mu[ix],vals$sigma[ix],k,endpoint=edge)
    q[i,] <- vapply(period,function(t).marginal_level(z,weights,1/t),0)
    # All branches of this regression share one shape. Their open
    # half-line supports have a common unbounded side.
    if (is.null(edge)) {
      if (k<0) lower[i] <- min(z$mu+z$sigma/k)
      if (k>0) upper[i] <- max(z$mu+z$sigma/k)
      inside[i] <- y[i]>lower[i] && y[i]<upper[i]
    } else {
      end <- .endpoint_value(edge,k)
      if (k<0) lower[i] <- min(end) else upper[i] <- max(end)
      inside[i] <- any(!is.na(.endpoint_transform(edge,y[i],z$sigma,k)))
    }
  }
  list(estimate=as.vector(q),lower=lower,upper=upper,inside=inside)
}
