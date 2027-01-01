# Stationary GLME. Test the public defaults on both sides of zero
# for the reported objective. A convergence code alone is insufficient.
library(GLmom)
data(haenam)
x <- haenam$X1
fit <- function(x, ...) {
  set.seed(1)
  glme.gev(x, ...)
}
base <- fit(x)
V <- lmomco::lmoms.cov(x, nmom = 3)
stopifnot(base$convergence == 0, base$nllh.glme > 0,
          max(abs(base$covinv.lmom - solve(V))) < 1e-8,
          abs(base$lcovdet - log(det(V))) < 1e-8)

# Independently minimize the distance over location and scale at each
# shape. Project the sample L-moments onto lambda3 = tau3 * lambda2.
l <- lmomco::lmoms(x, nmom = 3)$lambdas
k <- unname(base$para.lme[3])
a <- max(-1, k - 0.35)
b <- min(0.3, k + 0.35)
q <- 6 + min(3 * abs(k), 1)  # Haenam has k < -0.05.
profile <- function(t) {
  tau <- if (t == 0) 2 * log(3) / log(2) - 3 else
    2 * expm1(-t * log(3)) / expm1(-t * log(2)) - 3
  u <- c(0, -tau, 1)
  D <- sum(u * l)^2 / (2 * drop(crossprod(u, V %*% u)))
  D - dbeta((t - a) / (b - a), 6, q, log = TRUE) + log(b - a)
}
opt <- optimize(profile, c(a, b), tol = 1e-11)
stopifnot(abs(base$para.glme[3] - opt$minimum) < 1e-6,
          abs(base$nllh.glme - opt$objective -
              1.5 * log(2 * pi) - log(det(V)) / 2) < 1e-7)

for (u in c(1, 10, 1000)) {
  f <- if (u == 1) base else fit(x / u)
  factor <- c(u, u, 1)
  val <- glme.like(f$para.glme, x / u, lmomco::lmoms(x / u, nmom = 3),
                   f$covinv.lmom, f$lcovdet, -0.5, 0.25, f$para.lme,
                   "beta", 6, 3, 1)
  stopifnot(f$convergence == 0, identical(f$data, x / u),
            max(abs(f$para.lme * factor - base$para.lme)) < 1e-7,
            max(abs(f$para.glme * factor - base$para.glme)) < 1e-4,
            max(abs(f$covinv.lmom / u^2 - base$covinv.lmom)) < 1e-8,
            abs(f$lcovdet + 6 * log(u) - base$lcovdet) < 1e-8,
            abs(f$nllh.glme + 3 * log(u) - base$nllh.glme) < 1e-7,
            abs(val - f$nllh.glme) < 1e-7,
            abs(u * quagev.NS(0.99, f$para.glme, model = "gev") -
                506.782251) < 0.001)
}
stopifnot(f$nllh.glme < 0)
# A failed optimization must return the LME in the original units.
failed <- suppressMessages(fit(x, maxit = 1, ntry = 1))
stopifnot(failed$convergence == 5, identical(failed$para.glme, failed$para.lme),
          max(abs(failed$para.lme - base$para.lme)) < 1e-7)
stopifnot(inherits(try(fit(rep(1, 10)), silent = TRUE), "try-error"),
          inherits(try(fit(x, ntry = 0), silent = TRUE), "try-error"),
          inherits(try(fit(x, abstol = -1), silent = TRUE), "try-error"))
