# Nonstationary GEV quantiles in the Gumbel case and on either side of it.
library("GLmom")

year <- 1:5
p <- c(0.01, 0.5, 0.99, 1 - 1e-12)
g <- -log(-log(p))
specs <- list(
  gev01 = list(par = c(8, log(2), 0.05), mu = rep(8, 5),
               sigma = 2 * exp(0.05 * year)),
  gev10 = list(par = c(8, -0.3, log(2)), mu = 8 - 0.3 * year,
               sigma = rep(2, 5)),
  gev11 = list(par = c(8, -0.3, log(2), 0.05), mu = 8 - 0.3 * year,
               sigma = 2 * exp(0.05 * year)),
  gev20 = list(par = c(8, -0.3, 0.05, log(2)),
               mu = 8 - 0.3 * year + 0.05 * year^2, sigma = rep(2, 5))
)
for (model in names(specs)) {
  s <- specs[[model]]
  for (xi in c(0, -1e-16, 1e-16, -1e-8, 1e-8, -0.2, 0.2)) {
    # Use the Taylor series near zero and the power formula elsewhere.
    h <- if (abs(xi) < 1e-7) {
      g * (1 - xi * g / 2 + (xi * g)^2 / 6)
    } else {
      (1 - (-log(p))^xi) / xi
    }
    ref <- s$mu + outer(s$sigma, h)
    theta <- c(s$par, xi = xi)
    q <- quagev.NS(p, theta, length(year), model)
    single <- quagev.NS(p[3], theta, length(year), model)
    stopifnot(identical(dim(q), dim(ref)), all(is.finite(q)),
              max(abs(q - ref) / pmax(1, abs(ref))) < 1e-12,
              is.null(dim(single)), length(single) == length(year),
              max(abs(single - q[, 3])) < 1e-12)
  }
}

# At irregular observation times, both return-level functions must use
# the supplied years, including when the shape is zero (PR #1).
q11 <- getFromNamespace("qns.gev11", "GLmom")
qall <- getFromNamespace("qns.gev_all", "GLmom")
times <- c(1, 3, 8, 12)
for (period in c(20, 100, 1000)) {
  u <- -log(-log1p(-1 / period))
  for (xi in c(0, -1e-12, 1e-12)) {
    theta <- c(8, -0.3, log(2), 0.05, xi)
    expected <- 8 - 0.3 * times +
      2 * exp(0.05 * times) * u * (1 - xi * u / 2)
    for (value in list(q11(period, theta, times),
                       qall(period, theta, times, "gev11"))) {
      stopifnot(length(value) == length(times), is.null(dim(value)),
                max(abs(value - expected)) < 1e-11)
    }
  }
}

# Probability limits and the stationary aliases.
stopifnot(identical(quagev.NS(c(0, 1), rep(0, 5), 1, "gev11"),
                    matrix(c(-Inf, Inf), 1L)),
          identical(quagev.NS(NA_real_, rep(0, 5), 1, "gev11"), NA_real_))
for (model in c("gev", "gev00")) {
  stopifnot(max(abs(quagev.NS(p, c(8, 2, 0), model = model) - (8 + 2 * g))) < 1e-12)
}
stopifnot(inherits(try(quagev.NS(1.1,c(0,1,0),model="gev"), silent=TRUE),"try-error"),
          inherits(try(quagev.NS(.5,c(0,0,0),model="gev"), silent=TRUE),"try-error"),
          inherits(try(quagev.NS(.5,c(0,1,0),model="unknown"), silent=TRUE),"try-error"))
