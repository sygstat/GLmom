# Unbiased probability-weighted moments and covariance after each single
# deletion. Deleting rank d leaves ranks below d unchanged and shifts each
# higher rank down by one. For i < j, split the pair sum into j < d,
# i > d and i < d < j. The third sum is a product of two one-sided sums.
# Cost after sorting is linear in n for the three moments, including ties.
.deletion_statistics <- function(y) {
  n <- length(y)
  if (n < 7L) stop("At least seven observations are needed for deletions.")
  order.y <- order(y)
  v <- y[order.y]
  r <- seq_len(n) - 1
  before <- function(x) c(0, cumsum(x)[-n])
  after <- function(x) c(rev(cumsum(rev(x)))[-1L], 0)
  fall <- function(i, k) switch(k + 1L, rep.int(1, n), i, i * (i - 1))
  den <- function(k) prod(n - seq_len(k))
  b <- matrix(0, n, 3L)
  pair <- array(0, c(3L, 3L, n))
  for (k in 0:2) {
    a <- before(v * fall(r, k))
    shifted <- v * fall(r - 1, k)
    b[,k+1L] <- (a + after(shifted)) / den(k + 1)
    for (j in 0:2) {
      right <- after(v * fall(r - 2 - k, j))
      left <- before(a * v * fall(r - 1 - k, j))
      pair[k+1L,j+1L,] <- left + after(shifted * right) + a * right
    }
  }
  W <- array(0, c(3L, 3L, n))
  for (i in 1:3) for (j in i:3) {
    W[i,j,] <- W[j,i,] <- b[,i] * b[,j] -
      (pair[i,j,] + pair[j,i,]) / den(i + j)
  }
  A <- rbind(c(1,0,0), c(-1,2,0), c(1,-6,6))
  list(l = b %*% t(A), W = W, A = A, rank = order(order.y))
}

# Use the full sample's scale for the eight possible combinations of
# moments, covariance and penalty. The objective constant cancels.
.deletion_sample <- function(i, x, P, cache) {
  j <- cache$rank[i]
  l <- cache$l[j,]
  V <- cache$A %*% cache$W[,,j] %*% t(cache$A)
  # A dominant observation may leave a nearly constant sample. Recenter
  # before forming the differences to avoid cancellation in its covariance.
  if (any(!is.finite(l)) || l[2] < 1e-4 || !.usable_cov(V)) {
    D <- .stationary_sample(x[-i], "prefix")
    ratio <- D$unit / P$unit
    l <- D$l * ratio
    l[1] <- l[1] + (D$offset - P$offset) / P$unit
    V <- D$V * ratio^2
    kind <- D$covariance
    initial <- D$lme
    initial[1] <- (D$offset - P$offset) / P$unit + ratio * initial[1]
    initial[2] <- ratio * initial[2]
  } else {
    kind <- "prefix"
    initial <- .lme_start(l)
  }
  if (length(initial) != 3 || any(!is.finite(initial))) stop("LME unavailable after deletion.")
  list(n=length(x)-1L, l=l, V=V, unit=P$unit, offset=P$offset, lme=initial, covariance=kind,
       constant=1.5*log(2*pi) + 0.5*as.numeric(determinant(V)$modulus) + 3*log(P$unit))
}

# Average each increment over the six orders of replacement. Columns of
# Q correspond to subsets {}, L, V, LV, P, LP, VP, LVP respectively.
.allocate_change <- function(Q) {
  out <- matrix(0, nrow(Q), 3L)
  for (j in 1:3) {
    bit <- 2^(j-1)
    idx <- which((0:7 %/% bit) %% 2 == 0)
    out[,j] <- (Q[,idx+bit,drop=FALSE] - Q[,idx,drop=FALSE]) %*% (c(2,1,1,2)/6)
  }
  colnames(out) <- c("moments", "covariance", "penalty")
  out
}

.decompose_fit <- function(P, D, spec, k, base, current, period) {
  Q <- matrix(NA_real_, length(period), 8L)
  Q[,1] <- base
  Q[,8] <- current
  adaptive <- (identical(spec$pen,"beta") && is.null(spec$q)) ||
    (identical(spec$pen.weight,"3/n") && !identical(spec$pen,"no"))
  for (mask in 1:6) {
    if (!adaptive && mask >= 3) break
    S <- P
    if (mask %% 2 == 1) S$l <- D$l
    if (mask %% 4 >= 2) S$V <- D$V
    if (mask >= 4) {
      S$lme <- D$lme
      S$n <- D$n
    }
    fit <- .profile_min(S, spec, .conditional_gev(S,k))
    Q[,mask+1] <- .return_level(fit$para,period)
  }
  if (!adaptive) {
    Q[,4] <- current
    Q[,5:8] <- Q[,1:4]
  }
  .allocate_change(Q)
}
