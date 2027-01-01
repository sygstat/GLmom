# GEV11 fits must use all observed maxima and return the original units.
library(GLmom)
data(PhliuAgromet)
x <- PhliuAgromet$prec
n <- length(x)
t <- seq_len(n)
rescale <- function(p, u) {
  p[1:2] <- p[1:2] * u
  p[3] <- p[3] + log(u)
  p
}
test_fit <- function(u) {
  set.seed(123)
  m <- glme.gev11(x / u)
  set.seed(123)
  l <- lme.gev11(x / u)
  stopifnot(m$convergence == 0, m$nllh.glme < 0, l$precis < 1e-5,
            identical(m$data, x / u), identical(l$data, x / u))
  p <- rescale(m$para.glme, u)
  q <- quagev.NS(0.99, p, n, model = "gev11")
  stopifnot(abs(q[n] - 553.7363) < 0.02,
            max(abs(m$para.glme[c(2,4)] - m$para.wls[c(2,4)])) < 1e-9)
  c(p, rescale(m$para.wls, u), rescale(m$para.gado, u),
    rescale(l$lme.gev11, u), m$nllh.glme, q[n])
}
mm <- test_fit(1)
for (u in c(10, 1000)) {
  alt <- test_fit(u)
  stopifnot(max(abs(alt - mm)) < 0.001)
}
# Coles-Dixon used to admit a fit that dropped out-of-support maxima.
set.seed(123)
cd <- glme.gev11(x, ntry = 10, pen = "cd")
p <- cd$para.glme
stopifnot(cd$convergence == 0,
          all(1 - p[5] * (x - p[1] - p[2] * t) / exp(p[3] + p[4] * t) > 0))
# Check a Gumbel starting point and rejection of a single invalid value.
transform11 <- getFromNamespace("trans.gum01", "GLmom")
residual11 <- getFromNamespace("fun.lme.gev11", "GLmom")
z <- transform11(x, c(120, 1, log(50), 0, 0), na.ok = TRUE)
stopifnot(max(abs(z - (x - 120 - t) / 50)) < 1e-10)
bad <- c(rep(0:1, 10), 11)
stopifnot(all(residual11(c(0, 0, 0.1), bad, rep(0, 5)) == 1e6))
