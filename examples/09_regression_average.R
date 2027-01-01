# A common covariate effect on location, even when scale changes
library(GLmom)
data(PhliuAgromet)
d <- transform(PhliuAgromet, t = (year - 2000)/10)
grid <- seq(-0.40, 0.30, by = 0.05)
s <- gumbel_slopes(scale.sd = 0.2)
m <- gev_ma(prec ~ t, d, ~t, shape = grid, slopes = s)
g <- gev_regression(prec ~ t, d, ~t, pen = c("no", "ms"), slopes = s)
stopifnot(all(g$status$ok))
for (fit in g$fits) {
  stopifnot(isTRUE(all.equal(fit$location[-1], m$location)),
            isTRUE(all.equal(fit$log.scale[-1], m$log.scale)))
}

# The p = exp(-1) quantile is the location parameter at every shape.
# Its slope is fixed by the location formula.
year <- c(1984, 2000, 2023)
nd <- data.frame(t = (year - 2000)/10)
period <- 1/(1 - exp(-1))
q <- predict(m, c(period, 100), nd)
stopifnot(max(abs(diff(q[,1])/diff(nd$t) - m$location)) < 1e-8)
print(data.frame(year, location = q[,1], average100 = q[,2],
                 LME100 = predict(g$fits$no, 100, nd)[,1],
                 MS100 = predict(g$fits$ms, 100, nd)[,1]))

# A separate question concerns the probability of at least one exceedance
# in a future five-year period. Inspect the extrapolation before use.
f <- data.frame(t = (2024:2028 - 2000)/10)
print(gev_extrapolation(m, f))
print(gev_risk(m, 300, newdata = f))
design <- gev_design(m, 0.1, newdata = f)
print(design)
stopifnot(abs(gev_risk(m, design$independent, newdata = f)$independent - .1) < 1e-7)

# Compare the forecast with a constant-scale model on held-out observations.
models <- list(fixed = function(z) gev_ma(prec ~ t, z, shape = grid, slopes = s),
               varying = function(z) gev_ma(prec ~ t, z, ~t, grid, slopes = s))
splits <- list(last = list(train = 1:35, test = 36:40))
h <- gev_horizon(models, d, splits, "prec", level = 300, time = "t")
stopifnot(all(h$fixed$ok))
print(h$fixed)
