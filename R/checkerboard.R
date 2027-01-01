# Empirical multilinear copula. A uniformly chosen historical row
# selects one rectangle. Sample independently within its rank intervals.
# Work in descending ranks so that a small exceedance is represented
# directly, even if subtracting it from one would round to one.
.checker_history <- function(history,n) {
  if (is.null(history)) return(NULL)
  if (!is.matrix(history) || !is.numeric(history) || ncol(history)!=n ||
      nrow(history)<2L || any(!is.finite(history)))
    stop("Use a finite numeric history matrix with at least two rows and one column per block.")
  m <- nrow(history)
  below <- above <- matrix(0,m,n)
  for (j in seq_len(n)) {
    a <- history[,j]
    below[,j] <- rank(-a,ties.method="min")-1
    above[,j] <- rank(a,ties.method="min")-1
  }
  list(below=below,above=above,width=m-below-above,m=m,n=n)
}

.checker_count <- function(h,pr,k) {
  if (h$n==1L) return(if (pr$p<=pr$q) c(0,pr$p*h$m) else c(h$m,-pr$q*h$m))
  # Conditional tails for a tied group use its entire rank interval.
  # Preserve accuracy at either endpoint by calculating both tails.
  cell <- function(x,b) {
    a <- (matrix(h$m*x,h$m,h$n,byrow=TRUE)-b)/h$width
    a[a<0] <- 0
    a[a>1] <- 1
    a
  }
  p <- cell(pr$p,h$below)
  q <- cell(pr$q,h$above)
  # Use the smaller unconditional tail to locate the interval.
  # Clipping both independently can produce a spurious nonzero at a knot.
  small <- rep_len(pr$p<=pr$q,h$n)
  q[,small] <- 1-p[,small,drop=FALSE]
  p[,!small] <- 1-q[,!small,drop=FALSE]
  # Only rows crossing a cut need a Poisson binomial calculation.
  fixed <- rowSums(q==0)
  maybe <- rowSums(p>0)
  uncertain <- which(fixed<k & maybe>=k)
  count <- sum(fixed>=k)
  if (!length(uncertain)) return(c(count,0))
  # Express a large row probability as one minus the opposite tail.
  # At a rank boundary the difference from the target can be smaller
  # than one ulp of the target, even far from the correct level.
  prob <- vapply(uncertain,function(i) .poisson_tail(p[i,],q[i,],k),0)
  large <- prob>.5
  if (any(large)) prob[large] <- -vapply(uncertain[large],function(i)
    .poisson_tail(q[i,],p[i,],h$n-k+1L),0)
  c(count+sum(large),sum(prob))
}

.checker_risk <- function(path,h,x,k,subtract=0) {
  one <- function(a) .checker_count(h,.block_probs(a,x),k)
  parts <- if (inherits(path,"gevscenarios"))
    drop(vapply(path$paths,one,numeric(2L)) %*% path$weights) else one(path)
  ((parts[1L]-h$m*subtract)+parts[2L])/h$m
}

.checker_value <- function(path,h,v,k,inverse,bounds) {
  curve <- function(x) .checker_risk(path,h,x,k)
  if (inverse) {
    above <- function(x) .checker_risk(path,h,x,k,v)>0
    return(.mixture_inverse(bounds,v,curve,above))
  }
  z <- curve(v)
  if (!is.finite(z) || z<bounds[1L]-1e-10 || z>bounds[2L]+1e-10)
    stop("Cannot verify the history-based probability.")
  min(bounds[2L],max(bounds[1L],z))
}
