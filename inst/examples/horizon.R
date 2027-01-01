# Compare two covariate sequences on the same fitted model.
# The time range is historical. The SOI values are hypothetical.
library(GLmom)
data(fremantle, package = "ismev")
d <- transform(fremantle, t = Year - 1896)
set.seed(211)
fit <- lme.gev(SeaLevel ~ t + SOI, d)
low <- data.frame(t = 31:50, SOI = -1)
high <- data.frame(t = 31:50, SOI = 1)
for (path in list(low, high)) {
  stopifnot(all(gev_extrapolation(fit, path)$in.hull))
  # Count years whose annual maximum sea level exceeds 1.85 m.
  print(gev_risk(fit, 1.85, at.least = 1:2, newdata = path))
  # Find levels giving a 10 percent risk of at least k exceedances.
  print(gev_design(fit, .10, at.least = 1:2, newdata = path))
}

# The two probabilities and their difference are paired on every refit.
# These draws quantify sampling variation under independent annual maxima.
# The dependence bounds in gev_risk answer a separate question.
compare <- function(model) {
  a <- gev_risk(model, 1.85, 2, newdata = low)$independent
  b <- gev_risk(model, 1.85, 2, newdata = high)$independent
  c(low = a, high = b, difference = b - a)
}
set.seed(3910)
results <- gev_bootstrap(fit, compare, B = 199)
print(results$estimate)
print(table(results$ok))
if (all(results$ok)) print(apply(results$draws, 2, sd))

# A pointwise 100-year level has a different probability over 30 years.
data(haenam)
m <- glme.gev(haenam$X1, method = "profile")
q <- predict(m, 100)
risk <- gev_risk(m, q, at.least = 1:2, blocks = 30)
print(risk)
stopifnot(abs(risk$independent[1] - (1 - .99^30)) < 1e-10)
