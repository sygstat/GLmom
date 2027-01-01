# Change in the 100-year return level, 2000 to 2023.
library(GLmom)
data(PhliuAgromet)
d <- transform(PhliuAgromet, t = (year - 2000)/10)
nd <- data.frame(t = c(0, 2.3))
av <- list(MA = list(shape = seq(-0.4, 0.3, by = 0.05)))
fit <- function(s) gev_regression(prec ~ t, d, s, init.rob = FALSE, average = av)
change <- function(f) {
    q <- predict(f, 100, nd)
    delta <- q[2, 1, ] - q[1, 1, ]
    c(delta, "MA-ms" = unname(delta["MA"] - delta["ms"]))
}
# At constant scale the common location trend determines the entire change.
fixed.scale <- change(fit(~1))
print(fixed.scale)
stopifnot(abs(fixed.scale["MA-ms"]) < 1e-8)

m <- fit(~t)
print(change(m))
# Generate one common sample from the MS fit, then re-estimate slopes
# once per sample. Increase B and vary generate for a sensitivity analysis.
set.seed(29107)
b <- gev_bootstrap(m, change, B = 49, generate = "ms")
print(table(b$ok))
if (any(!b$ok)) print(table(b$error))
if (all(b$ok)) print(apply(b$draws, 2, sd))

# Scores use held-out observations. A change across years alone cannot
# identify the most accurate estimator.
n <- nrow(d)
splits <- list(last = list(train = seq_len(n - 5), test = (n - 4):n))
v <- gev_validate(prec ~ t, d, splits, c(10, 100), ~t, init.rob = FALSE, average = av)
if (all(v$ok)) print(aggregate(loss ~ method + return.period, v, mean)) else print(v[!v$ok, ])
