# Unbiased covariance of the first three L-moments.
# For ranks i < j accumulate the part depending on i exactly once.
# All ranks are doubles to avoid integer overflow in the products.
.cov3_prefix <- function(x, moments = FALSE) {
  n <- length(x)
  if (n < 6L) stop("At least six observations are required.")
  v <- sort(as.double(x))
  rank <- seq_len(n) - 1
  falling <- function(i, k) switch(k + 1L, rep.int(1, length(i)), i, i*(i-1))
  den <- function(k) prod(n - (seq_len(k) - 1))
  partial <- lapply(0:2, function(k) cumsum(v * falling(rank,k)))
  b <- vapply(0:2, function(k) partial[[k+1]][n]/den(k+1), numeric(1))
  # For i<j, the factor involving i depends only on its rank and x[i].
  pair <- function(k,r) {
    sum(v[-1L] * falling(rank[-1L] - 1 - k,r) * partial[[k+1]][-n])
  }
  W <- matrix(0,3,3)
  for (k in 0:2) for (r in k:2) {
    W[k+1,r+1] <- W[r+1,k+1] <- b[k+1]*b[r+1] -
      (pair(k,r)+pair(r,k))/den(k+r+2)
  }
  A <- rbind(c(1,0,0),c(-1,2,0),c(1,-6,6))
  V <- A %*% W %*% t(A)
  if (moments) return(list(l = drop(A %*% b), V = V))
  V
}

# First three unbiased sample L-moments when the covariance is not needed.
.sample_l3 <- function(x) {
  n <- length(x)
  v <- sort(as.double(x))
  r <- seq_len(n) - 1
  b0 <- mean(v)
  b1 <- sum(v * r) / n / (n-1)
  b2 <- sum(v * r * (r-1)) / n / (n-1) / (n-2)
  c(b0, 2*b1-b0, 6*b2-6*b1+b0)
}

.lme_start <- function(l) {
  if (length(l) != 3L || any(!is.finite(l)) || l[2] <= 0 || abs(l[3]) >= l[2])
    stop("The initial GEV L-moment estimate is not defined for this sample.")
  lm <- list(L1=l[1], L2=l[2], L3=l[3], TAU3=l[3]/l[2], TAU4=NA_real_)
  theta <- unname(pargev(lm)$para)
  if (length(theta) != 3L || any(!is.finite(theta))) stop("Initial LME unavailable.")
  theta
}

# First L-moment = mu - sigma * delta, second = sigma * factor.
# The series uses the first two derivatives of Gamma at 1.
.gev_factors <- function(k) {
  euler <- 0.57721566490153286
  delta <- -euler + (euler^2 / 2 + pi^2 / 12) * k
  i <- abs(k) > 1e-7
  delta[i] <- .exp_delta(lgamma(1 + k[i])) / k[i]
  factor <- rep(log(2), length(k))
  tau <- rep(2 * log(3) / log(2) - 3, length(k))
  j <- k != 0
  den <- .exp_delta(-k[j] * log(2))
  factor[j] <- -gamma(1 + k[j]) * den / k[j]
  tau[j] <- 2 * .exp_delta(-k[j] * log(3)) / den - 3
  list(delta = delta, factor = factor, tau = tau)
}

.check_sample <- function(x, n = 6L) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) < n ||
      any(!is.finite(x)) || !is.finite(sd(x)) || sd(x) <= 0)
    stop("Use a nonconstant finite numeric vector of length at least ", n, ".")
}

.usable_cov <- function(V) {
  all(is.finite(V)) && isSymmetric(V, tol = 1e-10, check.attributes = FALSE) &&
    !inherits(try(chol(V), silent = TRUE), "try-error") && rcond(V) > 1e-12
}

.stationary_sample <- function(x, covariance) {
  .check_sample(x)
  m <- mean(x)
  s <- sd(x)
  y <- (x - m) / s
  if (covariance == "prefix") {
    stats <- .cov3_prefix(y, moments=TRUE)
    l <- stats$l
    V <- stats$V
  } else {
    l <- unname(lmoms(y, nmom=3)$lambdas)
    V <- lmoms.cov(y, nmom=3)
  }
  lme <- .lme_start(l)
  if (!.usable_cov(V)) {
    V <- boot.cov(y, BB = 100)
    covariance <- "bootstrap"
    if (!.usable_cov(V)) stop("The bootstrap covariance is singular or ill-conditioned.")
  }
  logdet <- as.numeric(determinant(V, logarithm = TRUE)$modulus)
  list(n = length(x), l = l, V = unname(V), offset = m, unit = s, lme = lme,
       covariance = covariance, logdet = logdet,
       constant = 1.5 * log(2 * pi) + logdet / 2 + 3 * log(s))
}

.stationary_penalty <- function(pen = "beta", pen.choice = 1, mu = -0.5,
                                std = 0.2, p = 6, c1 = 3, c2 = 1, c0 = 0.35,
                                q = NULL, pen.weight = 1, strict.beta = FALSE) {
  .pen_weight(pen.weight, 1L)
  .check_strict(strict.beta, pen)
  options <- list(pen.weight=pen.weight, strict.beta=strict.beta)
  if (is.function(pen)) return(c(list(pen = pen),options))
  ch <- check.penalty(pen, pen.choice, p, c1, c2, mu, std)
  if (ch$pen == "beta") {
    .check_beta(c0, q)
    if (ch$p < 1 || (!is.null(q) && q < 1))
      stop("Unbounded beta preference. Use p and q of at least one.")
  }
  c(ch, list(c0 = c0, q = q, pen.choice = pen.choice), options)
}

.cost <- function(k, P, spec) {
  .spec_weight(spec, P) *
    .penalty_cost(k, spec$pen, P$lme[3], spec$p, spec$q, spec$c0,
                  spec$c1, spec$c2, spec$mu, spec$std, isTRUE(spec$strict.beta))
}

# Project l onto the plane u'l = 0 where u = (0, -tau, 1).
.conditional_gev <- function(P, k) {
  f <- .gev_factors(k)
  V <- P$V
  tau <- f$tau
  den <- V[3,3] - 2 * tau * V[2,3] + tau^2 * V[2,2]
  residual <- P$l[3] - tau * P$l[2]
  first <- P$l[1] - (V[1,3] - tau * V[1,2]) * residual / den
  second <- P$l[2] - (V[2,3] - tau * V[2,2]) * residual / den
  distance <- 0.5 * residual^2 / den
  scale <- second / f$factor
  mu <- P$offset + P$unit * (first + scale * f$delta)
  sigma <- P$unit * scale
  bad <- !is.finite(sigma) | sigma <= 0 | !is.finite(mu) | den <= 0
  distance[bad] <- Inf
  mu[bad] <- sigma[bad] <- NA_real_
  list(xi = k, distance = distance, mu = mu, sigma = sigma)
}

.shape_grid <- function(gridsize) {
  if (!.scalar_number(gridsize) || gridsize != floor(gridsize) || gridsize < 11)
    stop("gridsize must be an integer of at least 11.")
  k <- seq(-1 + 1e-7, 1 - 1e-7, length.out = gridsize)
  k[abs(k) < 1e-15] <- 0
  sort(unique(c(k, 0)))
}

# Include the penalty mode explicitly. A narrow penalty may otherwise
# fall entirely between grid points. Custom functions have no known mode.
.mode_anchor <- function(P, spec) {
  if (is.function(spec$pen) || spec$pen %in% c("no","cd")) return(NULL)
  if (spec$pen == "norm") return(spec$mu)
  b <- .beta_spec(P$lme[3], spec)
  if (!b$active) return(NULL)
  fraction <- if (b$p + b$q == 2) 0.5 else (b$p-1)/(b$p+b$q-2)
  b$lo + (b$hi-b$lo) * max(1e-8, min(1-1e-8, fraction))
}

.profile_min <- function(P, spec, grid) {
  k <- grid$xi
  dist <- grid$distance
  anchor <- .mode_anchor(P,spec)
  if (length(anchor) && anchor > k[1] && anchor < k[length(k)] && !anchor %in% k) {
    pos <- findInterval(anchor,k)
    k <- append(k, anchor, after=pos)
    dist <- append(dist, .conditional_gev(P, anchor)$distance, after=pos)
  }
  obj <- dist + .cost(k, P, spec)
  if (!any(is.finite(obj))) stop("No admissible shape on the search grid.")
  # Use the first point of a flat minimum. Retain the grid value if a
  # refinement crosses a discontinuity or leaves the feasible region.
  low <- which(is.finite(obj) & obj < c(Inf, obj[-length(k)]) &
                 obj <= c(obj[-1L], Inf))
  objective <- function(t) {
    value <- .conditional_gev(P, t)$distance + .cost(t, P, spec)
    if (is.finite(value)) value else .Machine$double.xmax / 4
  }
  refine <- function(i) {
    interval <- k[c(max(i - 1L, 1L), min(i + 1L, length(k)))]
    opt <- stats::optimize(objective, interval, tol = 1e-10)
    if (opt$objective < obj[i]) opt$minimum else k[i]
  }
  ks <- vapply(low, refine, numeric(1))
  best <- .conditional_gev(P, ks)
  penalties <- .cost(ks, P, spec)
  totals <- best$distance + penalties
  i <- which.min(totals)
  if (!is.finite(totals[i]) || abs(ks[i]) >= 1 - 2e-7)
    stop("No interior minimum was found. Check the profile and search limits.")
  list(para = c(best$mu[i], best$sigma[i], ks[i]), value = totals[i] + P$constant,
       minima = length(low), distance = best$distance[i], penalty = penalties[i])
}

#' Shape profile of the stationary GEV fit
#'
#' At fixed shape, let u be (0, minus the theoretical L-skewness, 1).
#' The projected L-moments are \eqn{l - V u (u^T l)/(u^T V u)}. Half the
#' minimum generalized L-moment distance is \eqn{(u^T l)^2/(2 u^T V u)}.
#' A nonpositive projected scale is infeasible. The fit uses its original
#' covariance matrix, including any bootstrap estimate. This is a profile
#' of the penalized L-moment criterion, not a likelihood confidence interval.
#'
#' @param fitted A \code{\link{glme.gev}} fit from GLmom 2.1.0 or later.
#' @param xi Numeric vector of shapes in (-1, 1) in the Hosking convention.
#' @param ... Reserved for other methods.
#' @return A data frame with xi, distance, conditional mu and sigma,
#'   penalty (negative log preference), and objective (including the constant).
#' @examples
#' data(haenam)
#' fit <- glme.gev(haenam$X1, method = "profile")
#' profile(fit, xi = c(-0.35, -0.3, 0))
#' plot(profile(fit))
#' @export
profile.glme <- function(fitted, xi = .shape_grid(801L), ...) {
  if (is.null(fitted$sample) || is.null(fitted$spec))
    stop("Refit with glme.gev() to obtain the sample and penalty specification.")
  if (!is.numeric(xi) || !is.null(dim(xi)) || !length(xi) ||
      any(!is.finite(xi) | abs(xi) >= 1))
    stop("xi must be a numeric vector in (-1, 1).")
  P <- fitted$sample
  z <- as.data.frame(.conditional_gev(P, xi))
  z$penalty <- .cost(xi, P, fitted$spec)
  z$objective <- z$distance + z$penalty + P$constant
  class(z) <- c("glme_profile", "data.frame")
  z
}

#' @rdname profile.glme
#' @param x Result of \code{profile} for a stationary fit.
#' @param y Unused.
#' @param term Profile component to display.
#' @export
plot.glme_profile <- function(x, y = NULL, term = c("objective", "distance", "penalty"), ...) {
  term <- match.arg(term)
  i <- order(x$xi)
  plot(x$xi[i], x[[term]][i], type = "l", xlab = "Shape", ylab = term, ...)
  invisible(x)
}
