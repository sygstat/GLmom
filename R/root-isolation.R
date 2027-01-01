# A sufficient test within one retained band. Use a common range for
# all m, so that p_i' is constant and the position p0 of zero is fixed.
# W(p,k) = -log(1-k*p)/k, k = 1-exp(-h). The sign test brackets the
# unique solution k(m) of F=0. Along it the sign of dG/dm is the
# sign of G_m F_k - F_m G_k, since F_k is positive there.
.root_monotone <- function(y,v,lower,upper) {
  lo <- (y-upper)/v
  hi <- (y-lower)/v
  a <- min(lo)
  b <- max(hi)
  span <- b-a
  if (!is.finite(span) || span<=0) return(FALSE)
  p <- (lo-a)/span
  q <- (b-lo)/span
  P <- (hi-a)/span
  Q <- (b-hi)/span
  n <- length(y)
  w <- .root_weights(n)
  f <- w$low[seq_len(n)]+w$high[seq_len(n)]
  g <- w$g1[seq_len(n)]
  guard <- 1e-11
  # Fixed common endpoints may be too wide for the required
  # transformation. In that case leave the band unresolved.
  mid <- (y-(lower+upper)/2)/v
  h <- tryCatch(.gumbel_equations(mid,trial=TRUE,details=TRUE)$h,
                error=function(e) NA_real_)
  if (!is.finite(h) || abs(h)>28) return(FALSE)
  i <- order(p)
  j <- order(P)
  x <- c(p[i],P[j])
  z <- c(q[i],Q[j])
  step <- 1e-7
  repeat {
    h1 <- h-step
    h2 <- h+step
    if (max(abs(h1),abs(h2))>30) return(FALSE)
    phi <- function(t) {
      if (t==0) return(x)
      if (abs(t)<0.5) return(-log1p(x*expm1(-t))/t)
      -log(z+x*exp(-t))/t
    }
    if (sum(w$high*phi(h1))< -guard && sum(w$low*phi(h2))>guard) break
    step <- step*2
  }
  # W_k is the integral of t/(1-k*t)^2 from 0 to p. It increases
  # both in p and in k. Use a short series near the removable zero.
  dk <- function(p,q,h) {
    if (h==0) return(p*p/2)
    k <- -expm1(-h)
    t <- if (abs(h)<0.5) -log1p(-k*p) else -log(q+p*exp(-h))
    ans <- expm1(t)-t
    b <- abs(t)<0.01
    s <- t[b]
    ans[b] <- s*s*(1/2+s*(1/6+s*(1/24+s*(1/120+s*(1/720+s/5040)))))
    ans/(k*k)
  }
  l <- dk(c(p[i],-a/span),c(q[i],b/span),h1)
  u <- dk(c(P[j],-a/span),c(Q[j],b/span),h2)
  fk <- c(sum(w$low*c(l[-(n+1L)],u[-(n+1L)])),sum(w$high*c(l[-(n+1L)],u[-(n+1L)])))
  gk <- c(sum(g*l[seq_len(n)])-u[n+1L],sum(g*u[seq_len(n)])-l[n+1L])
  # Bound the derivative for every possible ordering, including
  # crossings. f is convex quadratic in rank, g is decreasing.
  first <- 1L+findInterval(p-guard,P[j],left.open=TRUE)
  last <- findInterval(P+guard,p[i])
  bottom <- pmax(first,pmin(last,which.min(f)))
  r <- 1/(span*v)
  d1 <- -r/pmin(q+p*exp(-h1),Q+P*exp(-h1),q+p*exp(-h2),Q+P*exp(-h2))
  d2 <- -r/pmax(q+p*exp(-h1),Q+P*exp(-h1),q+p*exp(-h2),Q+P*exp(-h2))
  fl <- f[bottom]
  fu <- pmax(f[first],f[last])
  fm <- c(sum(pmin(fu*d1,fu*d2)),sum(pmax(fl*d1,fl*d2)))
  gm <- c(sum(g[first]*d1),sum(g[last]*d2))
  if (any(!is.finite(c(fm,gm,fk,gk)))) return(FALSE)
  left <- as.vector(outer(gm,fk))
  right <- as.vector(outer(fm,gk))
  margin <- guard*max(1,abs(left),abs(right))
  isTRUE(fk[1L]>guard && (min(left)-max(right)>margin ||
                           min(right)-max(left)>margin))
}
