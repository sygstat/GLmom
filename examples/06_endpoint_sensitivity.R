# Sensitivity of a conditional return level to an extreme residual.
# Use GLmom 2.5.0 or later. This example deliberately uses a distribution
# outside the fitted family. A change on deletion is not a reason to
# discard an observation.
library(GLmom)
set.seed(317)
d <- data.frame(x = seq(-1, 1, length.out = 2400))
d$y <- 2 * d$x + log(-log1p(-runif(nrow(d))))
target <- data.frame(x = 1)
fit <- function(data) lme.gev(y ~ x, data, init.rob = FALSE)
model <- fit(d)
s <- gev_support(model)
stopifnot(all(s$inside))
index <- order(s$gumbel)
j <- index[nrow(d)]
middle <- index[ceiling(nrow(d) / 2)]
print(s[j, c("index", "observed", "upper", "inside", "gumbel")])

# Repeat the whole fit. Evaluate each fit at the same covariate value.
# Change 'step' to the relevant measurement tolerance for the application.
step <- 0.0005
less <- more <- d
less$y[j] <- d$y[j] - step
more$y[j] <- d$y[j] + step
models <- list(full = model, lower = fit(less), higher = fit(more),
               omit.maximum = fit(d[-j, ]), omit.middle = fit(d[-middle, ]))
q <- vapply(models, function(m) as.numeric(predict(m, 50, target)), 0)
print(data.frame(q98 = q, change = q - q[1]))

# Compare the largest transformed residual with maxima obtained after
# simulation and refitting. This reference assumes independent observations
# and fixed predictors. It is descriptive and is not a rejection rule.
b <- gev_bootstrap(model, function(m) max(gev_support(m)$gumbel), B = 99)
print(c(observed = b$estimate[1], successful = sum(b$ok),
        failed = sum(!b$ok), warnings = sum(!is.na(b$warning))))
if (any(b$ok)) print(quantile(b$draws[b$ok, 1], c(.5, .95, 1)))
if (any(!b$ok)) print(table(b$error[!b$ok]))
