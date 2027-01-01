#' Estimate common slopes by a preliminary Gumbel regression
#' @export
gumbel_slopes <- function(scale.sd=Inf) {
  if (!is.numeric(scale.sd) || length(scale.sd)!=1L || !is.null(dim(scale.sd)) ||
      is.na(scale.sd) || scale.sd<=0)
    stop("scale.sd must be a positive number or Inf.")
  structure(list(scale.sd=as.numeric(scale.sd)),class="gumbelslopes")
}

# This is a specification, not a vector of fixed coefficients. The
# preliminary regression must be repeated on every bootstrap sample.
.select_slopes <- function(z,slopes,init.rob,k.max) {
  if (is.null(slopes))
    return(.regression_slopes(z$y,z$loc$X,z$scl$X,init.rob,k.max))
  if (inherits(slopes,"gumbelslopes"))
    return(.working_slopes(z,gumbel_slopes(slopes$scale.sd)$scale.sd))
  .fixed_slopes(z,slopes)
}

# Minimize the Gumbel negative log likelihood plus
# var(S h)/(2 scale.sd^2). Work on orthogonal designs with similar
# curvature, even under strong regularization or a change of basis.
.working_slopes <- function(z,scale.sd) {
  X <- z$loc$X
  S <- z$scl$X
  n <- nrow(X)
  y0 <- mean(z$y)
  unit <- sd(z$y)
  v <- (z$y-y0)/unit
  qx <- qr(X)
  qs <- qr(S)
  initial <- qr.fitted(qx,v)
  err <- v-initial
  if (max(abs(err))<=100*.Machine$double.eps*max(abs(v)))
    stop("The design fits the response exactly. No residual scale is available.")
  U <- qr.Q(qx)*sqrt(n)
  V <- qr.Q(qs)*sqrt(n)
  # Centered columns after the intercept. Rescale the slope coordinates
  # without forming 1/scale.sd^2 when the specified spread is small.
  d <- scale.sd*sqrt(n-1)
  shrink <- if (d>=1) 1/sqrt(1+(1/d)^2) else d/sqrt(1+d^2)
  reg <- if (d>=1) (shrink/d)^2 else 1/(1+d^2)
  V[,-1L] <- V[,-1L]*shrink
  j <- seq_len(ncol(U))
  penalty <- c(0,rep(reg,ncol(V)-1L))
  s0 <- sqrt(6)*sd(err)/pi
  start <- c(drop(crossprod(U,initial-.5772156649015329*s0))/n,
             mean(V[,1L])*log(s0),numeric(ncol(V)-1L))
  evaluate <- function(par,order=0L) {
    a <- drop(V%*%par[-j])
    w <- exp(-a)
    r <- (v-drop(U%*%par[j]))*w
    p <- exp(-r)
    if (any(!is.finite(c(w,r,p))) || any(w==0)) {
      if (!order) return(Inf)
      stop("Non-finite working regression.")
    }
    if (!order) return(mean(a+r+p)+sum(penalty*par[-j]^2)/2)
    score <- c(crossprod(U,w*(p-1))/n,
               crossprod(V,1+r*(p-1))/n+penalty*par[-j])
    if (order==1L) return(score)
    mix <- 1+(r-1)*p
    B <- crossprod(U,(w*mix)*V)/n
    H <- crossprod(V,(r*mix)*V)/n
    diag(H) <- diag(H)+penalty
    hess <- rbind(cbind(crossprod(U,(p*w^2)*U)/n,B),cbind(t(B),H))
    list(score=score,hess=hess)
  }
  fit <- stats::optim(start,evaluate,function(p)evaluate(p,1L),method="BFGS",
                      control=list(reltol=1e-12,maxit=300L))
  par <- fit$par
  # Refine using the analytic curvature, then reject flat, indefinite or
  # poorly converged solutions rather than silently using initial slopes.
  for (i in 1:5) {
    b <- evaluate(par,2L)
    R <- tryCatch(chol(b$hess),error=function(e)NULL)
    if (is.null(R) || !is.finite(rcond(R)) || rcond(R)<1e-8)
      stop("The Gumbel working fit has insufficient local curvature.")
    step <- backsolve(R,forwardsolve(t(R),b$score))
    if (max(abs(step))<=1e-10 && max(abs(b$score))<=1e-7) break
    if (i==5L || evaluate(par-step)>evaluate(par)+1e-12)
      stop("The Gumbel working fit did not converge.")
    par <- par-step
  }
  b <- unname(qr.coef(qx,drop(U%*%par[j])))
  l <- unname(qr.coef(qs,drop(V%*%par[-j])))
  residual <- v-drop(X[,-1L,drop=FALSE]%*%b[-1L])
  a <- drop(S[,-1L,drop=FALSE]%*%l[-1L])
  if (any(!is.finite(c(b,l,a,residual))) || any(!is.finite(exp(a)) | exp(a)==0))
    stop("Invalid slopes from the Gumbel working fit.")
  list(center=y0,unit=unit,partial=residual,b=b,h=l[-1L],a=a,
       working=list(location=.unscale_coef(c(y0+unit*b[1L],unit*b[-1L]),z$loc),
                    log.scale=.unscale_coef(l+c(log(unit),numeric(length(l)-1L)),z$scl)))
}
