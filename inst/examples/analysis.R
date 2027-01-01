library(GLmom)
data(haenam)
data(PhliuAgromet)

# Return levels and a numerical check of the stationary objective.
set.seed(1)
x <- haenam$X1
fit <- glme.gev(x, method = "profile")
print(predict(fit, c(20, 100, 200)))
print(audit_glme(fit))

# Which year changes the estimate most? Compare the same two penalties
# on each reduced sample and separate the three sources of the change.
tab <- sensitivity(fit, c("beta", "ms"), delete = "each", decompose = TRUE)
tab$year <- c(NA, haenam$year)[tab$deleted + 1L]
stopifnot(all(tab$status == "ok"))
print(tab[order(-abs(tab$change))[1:6],
          c("year", "setting", "change", "moments", "covariance", "penalty")])
print(sensitivity(fit, list(plain="no", beta2=list(pen="beta",pen.choice=2),
                            quadratic=function(xi) 10*xi^2)))

# Index 40 still denotes the final year if observation 12 or 40 is omitted.
set.seed(123)
ns <- glme.gev11(PhliuAgromet$prec)
print(sensitivity(ns, c("no", "beta"), delete = c(12, 40), time = 40))

# Compare two selection rules, then repeat on exactly the same shapes.
average <- function(w, k = NULL) {
  set.seed(11)
  ma.gev(x, weight = w, shape = k, numk = 15, B = 100, varcom = FALSE)
}
a <- average("like0")
b <- average("like1")
print(compare_ma(a,b))
fixed <- average("like1", a$pick_xi)
print(predict(fixed, c(50, 100, 200)))
