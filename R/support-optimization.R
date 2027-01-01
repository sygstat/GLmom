# Optimize from one point. Order changes and changes of the limiting
# observation can make a line search stop before the criterion is
# minimized. Keep the same point and bounds for all three solvers.
.support_run <- function(start,P,lo,hi,ftol) {
  prev <- cached <- NULL
  evaluate <- function(a) {
    if (!identical(a,prev)) {
      cached <<- .support_eval(a,P)
      prev <<- a+0
    }
    cached
  }
  fun <- function(a) evaluate(a)$value
  grad <- function(a) evaluate(a)$gradient
  initial <- fun(start)
  if (!is.finite(initial)) return(NULL)
  lower <- c(-Inf,-Inf,lo)
  upper <- c(Inf,35,hi)
  tol <- max(1e-13,min(1e-9,ftol^2))
  accepted <- function(ans) {
    if (is.null(ans) || ans$convergence!=0L || any(!is.finite(ans$par)) ||
        any(ans$par<lower | ans$par>upper)) return(NULL)
    result <- evaluate(ans$par)
    if (is.finite(result$value) && result$value<=initial+1e-9) result
  }
  ans <- tryCatch(optim(start,fun,grad,method="L-BFGS-B",lower=lower,upper=upper,
       control=list(factr=tol/.Machine$double.eps,maxit=200L,pgtol=min(1e-7,ftol))),
       error=function(e) NULL)
  got <- accepted(ans)
  if (!is.null(got)) return(got)
  ans <- tryCatch(stats::nlminb(start,fun,gradient=grad,lower=lower,upper=upper,
       control=list(rel.tol=tol,x.tol=1e-10,iter.max=200L,eval.max=400L)),
       error=function(e) NULL)
  got <- accepted(ans)
  if (!is.null(got)) return(got)
  bounded <- function(a) if (any(a<lower | a>upper)) Inf else fun(a)
  ans <- tryCatch(optim(start,bounded,method="Nelder-Mead",
       control=list(maxit=600L,reltol=tol,parscale=c(1,max(1,abs(start[2L])),.25))),
       error=function(e) NULL)
  accepted(ans)
}

# Convert log(S-B) to the free search coordinate without first
# exponentiating a possibly very small difference.
.support_start <- function(m,loggap,k,B) {
  half <- .5*loggap
  unname(c(m,half+log(.5*exp(half)+sqrt(.25*exp(loggap)+B)),k))
}

# An admissible transformed L-moment solution is a useful starting
# point. It never determines the adaptive penalty or replaces a failed
# penalized fit. The regression slopes and data units must match P.
.moment_start <- function(P,theta,edge) {
  m <- (theta[1L]-P$shift)/P$unit
  k <- theta[3L]
  limits <- k*(P$u-m)/P$v
  if (any(!is.finite(limits))) return(NULL)
  B <- max(0,limits)
  if (!is.null(edge) && B>0 && limits[edge$row]==B) {
    loggap <- edge$log.gap+log(abs(k))-log(P$unit)-log(P$v[edge$row])
  } else {
    gap <- exp(theta[2L]+P$loc-log(P$unit))-B
    if (!is.finite(gap) || gap<=0) return(NULL)
    loggap <- log(gap)
  }
  .support_start(m,loggap,k,B)
}

.support_min <- function(P,ntry,ftol,show=FALSE,warm=NULL) {
  # Each beta interior is continuous. A finite cost outside support
  # is searched separately only if it could improve on the interior.
  bound <- 1-1e-8
  b <- P$beta
  active <- !is.null(b) && b$active
  best <- Inf
  solution <- NULL
  region <- function(lo,hi,anchor=NULL) {
    if (!is.finite(lo) || !is.finite(hi) || lo>=hi) return(NULL)
    clip <- function(z) max(lo+.01*(hi-lo),min(hi-.01*(hi-lo),z))
    seeds <- unique(c(clip(P$init[3L]),if(length(anchor)) clip(anchor),clip(0)))
    candidates <- seq(lo,hi,length.out=ntry+2L)[-c(1L,ntry+2L)]
    seeds <- unique(c(seeds,candidates))
    use <- length(warm)==3L && all(is.finite(warm)) && warm[2L]<=35 &&
           warm[3L]>lo && warm[3L]<hi
    for (i in seq_len(ntry)) {
      if (use && i==1L) {
        start <- warm
      } else {
        k <- seeds[i-as.integer(use)]
        m <- P$init[1L]
        minimum <- max(0,k*(P$u-m)/P$v)
        scale <- exp(P$init[2L])
        slack <- max(.15*scale,scale-minimum)
        start <- .support_start(m,log(slack),k,minimum)
      }
      if (any(!is.finite(start))) next
      got <- .support_run(start,P,lo,hi,ftol)
      if (is.null(got)) next
      if (show) cat("Initial shape",start[3L],"criterion",got$value+P$constant,"\n")
      if (is.finite(got$value) && got$value < best) {
        solution <<- got
        best <<- got$value
      }
    }
  }
  anchor <- .mode_anchor(list(lme=P$init),P$spec)
  if (active) {
    eps <- min(1e-9,(b$hi-b$lo)*1e-7)
    region(max(-bound,b$lo+eps),min(bound,b$hi-eps),anchor)
    # A failed interior search must not silently select an outside fit.
    if (!is.finite(best)) return(list(convergence=5L))
    if (!isTRUE(P$spec$strict.beta) && best>P$weight*(-log(1e-100))) {
      region(-bound,min(bound,b$lo))
      region(max(-bound,b$hi),bound)
    }
  } else region(-bound,bound,anchor)
  if (is.null(solution)) return(list(convergence=5L))
  h <- solution$theta
  theta <- c(P$shift+P$unit*h[1L],log(P$unit)+h[2L]-P$loc,h[3L])
  list(theta=unname(theta),nllh.glme=best+P$constant,convergence=0L,
       endpoint=solution$endpoint)
}
