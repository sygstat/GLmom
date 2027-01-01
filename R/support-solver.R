# Reparameterize the scale to keep every observation in support.
# For partial responses u, relative scales v, location m and shape k,
# S must exceed max(0, max_i k*(u_i-m)/v_i). The remaining scale
# is positive by construction. The active observation can change.
.gev11_cov <- function(n) {
  matrix(c(0.0053986209,0.0015941445,0.0004516406,
           0.0015941445,0.0012886186,0.0005222434,
           0.0004516406,0.0005222434,0.0005117520),3,3)*300/n
}

.support_data <- function(y,offset,logmult,initial,spec) {
  n <- length(y)
  r <- y-offset
  unit <- .gev11_scale(r)
  shift <- mean(r)
  loc <- mean(logmult)
  v <- exp(logmult-loc)
  if (length(v)!=n || any(!is.finite(v) | v<=0) || any(!is.finite(initial)))
    stop("Invalid initial parameters or relative scales.")
  init <- unname(c((initial[1L]-shift)/unit,initial[2L]+loc-log(unit),initial[3L]))
  V <- .gev11_cov(n)
  j <- seq_len(n)-1
  a <- j/(n-1)
  W <- cbind(1,2*a-1,6*a*(j-1)/(n-2)-6*a+1)/n
  beta <- if (spec$pen %in% c("beta","ms","park","cannon"))
    .beta_spec(init[3L],spec)
  if (!is.null(beta) && beta$active && (beta$p<1 || beta$q<1))
    stop("Use p and q of at least one for the support solver.")
  list(u=(r-shift)/unit,v=v,varying=any(logmult!=logmult[1L]),init=init,unit=unit,shift=shift,loc=loc,
       target=c(.57721566,.69314718,.11778304),W=W,precision=solve(V),
       constant=1.5*log(2*pi)+.5*log(det(V)),spec=spec,beta=beta,
       weight=.spec_weight(spec,list(n=n)))
}

.support_penalty <- function(k,P) {
  b <- P$beta
  if (!is.null(b)) {
    cost <- .beta_cost(k,b,isTRUE(P$spec$strict.beta))
    deriv <- if (b$active && k>b$lo && k<b$hi)
      (1-b$p)/(k-b$lo)+(b$q-1)/(b$hi-k) else 0
  } else if (P$spec$pen=="norm") {
    d <- dnorm(k,P$spec$mu,P$spec$std)
    cost <- -log1p(d)
    deriv <- (k-P$spec$mu)*d/((1+d)*P$spec$std^2)
  } else if (P$spec$pen=="cd") {
    cost <- max(0,-k/(1+k))
    deriv <- if (k<0) -1/(1+k)^2 else 0
  } else stop("A built-in shape penalty is needed.")
  P$weight*c(cost,deriv)
}

.support_eval <- function(a,P) {
  invalid <- list(value=Inf,gradient=rep(0,3))
  if (any(!is.finite(a))) return(invalid)
  m <- a[1L]
  k <- a[3L]
  r <- (P$u-m)/P$v
  b <- k*r
  if (any(!is.finite(b))) return(invalid)
  j <- which.max(b)
  active <- b[j]>0
  # Write B for the largest positive constraint and E for exp(t).
  # S = E + B^2/(B+E) has zero derivative in B at B=0. The previous
  # B + exp(t) had a kink when the active end changed at shape zero.
  # Evaluate the equivalent B + E^2/(B+E) to retain log(S-B).
  B <- if (active) b[j] else 0
  E <- exp(a[2L])
  total <- B+E
  if (!is.finite(total) || total<=0) return(invalid)
  slack <- if (active) 2*a[2L]-log(total) else a[2L]
  excess <- exp(slack)
  S <- B+excess
  # When the finite endpoint is close, S-b[j] may be zero even
  # though the log excess is finite. Use the active row as the origin.
  anchored <- active && is.finite(S) && b[j]>S/2
  if (anchored) {
    offset <- if (P$varying) k*(r[j]-r) else k*(P$u[j]-P$u)
    gap <- excess+offset
  } else gap <- S-b
  if (!is.finite(S) || S<=0 || any(!is.finite(gap) | gap<0) || (!anchored && any(gap==0)))
    return(invalid)
  d <- r/S
  if (anchored) {
    ld <- log(gap)
    ld[offset==0] <- slack
    z <- (log(S)-ld)/k
  } else z <- if (k==0) d else -log1p(-k*d)/k
  if (any(!is.finite(z))) return(invalid)
  o <- order(r)
  e <- drop(crossprod(P$W,z[o]))-P$target
  w <- drop(P$precision%*%e)
  pen <- .support_penalty(k,P)
  value <- .5*sum(w*e)+pen[1L]
  # Between changes in rank the L-moments are linear in the ordered z.
  dz <- numeric(length(o))
  dz[o] <- P$W%*%w
  if (anchored) {
    # Differentiate log(S) - log(excess + k*(r[j]-r[i])) as a
    # whole. At equal multipliers the second location term vanishes,
    # including at the limiting row where gap can underflow to zero.
    ratio <- exp(slack-ld)
    dm <- -sum(dz)/(P$v[j]*S)
    if (P$varying) {
      i <- P$v!=P$v[j]
      dm <- dm-sum(dz[i]*((P$v[j]-P$v[i])/P$v[i]/P$v[j])/gap[i])
    }
    ds <- -sum(dz*d*ratio)
    shape <- sum(dz*(d*ratio-z))/k+pen[2L]
    # Chain rule for the log excess t -> 2*t - log(B+E).
    dm <- dm+ds*k/P$v[j]/total
    shape <- shape-ds*r[j]/total
    ds <- ds*(1+B/total)
  } else {
    ds <- -sum(dz*d/gap)
    dm <- -sum(dz/(P$v*gap))
    # (d/(1-k*d) - z)/k loses digits near the Gumbel limit.
    a0 <- k*d
    small <- abs(a0)<1e-4
    dk <- numeric(length(d))
    t <- a0[small]
    dk[small] <- d[small]^2*(.5+t*(2/3+t*(.75+.8*t)))
    dk[!small] <- (r[!small]/gap[!small]-z[!small])/k
    shape <- sum(dz*dk)+pen[2L]
    # At B=0 the derivative of S with respect to B is zero.
    if (active) {
      dB <- ds*(B/total)*(1+E/total)
      dm <- dm-k*dB/P$v[j]
      shape <- shape+r[j]*dB
    }
    ds <- ds*excess*(1+B/total)
  }
  edge <- if (active && slack-log(S)< -8)
    list(row=j,log.gap=log(P$unit)+log(P$v[j])+slack-log(abs(k)))
  grad <- unname(c(dm,ds,shape))
  if (any(!is.finite(grad))) return(invalid)
  list(value=unname(value),gradient=grad,
       theta=unname(c(m,log(S),k)),residual=e,endpoint=edge)
}

.support_gev11 <- function(xdat,time,pre,spec,ntry,ftol,show) {
  P <- .support_data(xdat,pre[2L]*time,pre[4L]*time,pre[c(1,3,5)],spec)
  alt <- tryCatch(.scalar11(xdat,time,pre,ftol),error=function(e) NULL)
  warm <- if (!is.null(alt)) .moment_start(P,alt$para[c(1,3,5)],alt$endpoint)
  ans <- .support_min(P,ntry,ftol,show,warm)
  if (ans$convergence==0L) {
    h <- ans$theta
    # Verify on the original scale using the established transformation
    # and lmomco, independently of the fast order-statistic weights.
    par <- c(h[1L],pre[2L],h[2L],pre[4L],h[3L])
    edge <- .record11(ans$endpoint,xdat,time)
    g <- .transform11(xdat,par,time,edge)
    if (any(!is.finite(g)) || min(g)==max(g)) return(list(convergence=5L))
    err <- P$target - lmomco::TLmoms(g,nmom=3)$lambdas
    audit <- .5*sum(err*(P$precision%*%err))+P$constant+
      .support_penalty(h[3L],P)[1L]
    if (any(!is.finite(err)) || any(err>=1e5) || !is.finite(audit) ||
        abs(audit-ans$nllh.glme)>1e-7*(1+abs(audit))) return(list(convergence=5L))
    ans$endpoint <- edge
    ans$para.glme <- par
    ans$nllh.glme <- unname(audit)
    ans$theta <- NULL
  }
  ans
}
