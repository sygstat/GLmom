# Regression tests for model averaging after unsuccessful fixed-shape fits.
library(GLmom)
data(haenam)
x <- haenam$X1
set.seed(11)

# A run that did not converge can have a smaller objective than a valid fit.
# Keep the optimizer stub local to this copy of the internal function.
single <- getFromNamespace("gev.xifix.sing", "GLmom")
environment(single) <- new.env(parent = environment(single))
environment(single)$optim <- local({
  attempt <- 0L
  function(...) {
    attempt <<- attempt + 1L
    if (attempt == 1L) stop("failed start")
    list(convergence = if (attempt == 2L) 52L else 0L,
         value = c(NA, 1, 5, 3, 4)[attempt], par = c(140, 35))
  }
})
best <- single(x, -0.1, varcom = TRUE)
stopifnot(best$conv == 0L, best$nllh == 3, all(is.finite(best$cov)))
environment(single)$optim <- function(...) stop("failed start")
failed <- single(x, -0.1, ntry = 1L, varcom = TRUE)
stopifnot(failed$conv != 0L, length(failed$mle) == 3L, all(is.na(failed$mle)),
          identical(dim(failed$cov), c(2L, 2L)), all(is.na(failed$cov)))

# Infeasible starting points must never reach solnp. Compare the final
# objectives, since earlier iterates may violate equality constraints.
bounded <- getFromNamespace("bounded.solnp", "GLmom")
environment(bounded) <- new.env(parent = environment(bounded))
environment(bounded)$solnp <- function(pars, ...) {
  if (pars[1] < 0) return(list(convergence = 0L, values = -10, pars = pars))
  values <- if (pars[1] == 1) c(1, 8) else c(5, 3)
  list(convergence = 0L, values = values, pars = pars)
}
opt <- bounded(rbind(c(-1, 2), c(1, 2), c(2, 2)), sum, c(0, 0), c(3, 3))
stopifnot(opt$convergence == 0L, opt$value == 3, opt$pars[1] == 2)

# An omitted interior point must give the same fit as the shorter grid.
weights <- getFromNamespace("weight.com", "GLmom")
fit_grid <- function(grid, method, bma, varcom) {
  set.seed(11)
  h <- list(quant = c(0.95, 0.99), lme = c(140, 35, -0.1),
            B = 10L, weight = method, pertr = 0.85,
            cov.lambda = diag(1e4, 3), cov.med.lam = diag(1e4, 3))
  weights(data = x, numk = length(grid), hosking = h, kpar = grid,
          trim = 1L, cov.type = "lambda", varcom = varcom, bma = bma, pen = "norm")
}
for (method in c("like", "gLd", "med", "cvt")) {
  for (varcom in c(TRUE, FALSE)) {
    bma <- method != "cvt"
    kept <- c(-0.3, -0.15, 0.08)
    a <- fit_grid(c(kept[1], NA_real_, kept[-1]), method, bma, varcom)
    b <- fit_grid(kept, method, bma, varcom)
    stopifnot(isTRUE(all.equal(a, b)), identical(a$kpar, kept),
              a$numk == 3L, all(a$prob.call$mle3[, 3] == kept),
              ncol(a$zp) == 3L, abs(sum(a$wtgd) - 1) < 1e-10,
              length(a$bmaw) == 3L, abs(sum(a$bmaw) - 1) < 1e-10)
    if (varcom) stopifnot(length(a$prob.call$cov2) == 3L)
  }
}
one <- fit_grid(c(NA_real_, -0.1), "like", TRUE, TRUE)
stopifnot(identical(dim(one$prob.call$mle3), c(1L, 3L)),
          identical(dim(one$zp), c(2L, 1L)),
          one$wtgd == 1, one$bmaw == 1, length(one$prob.call$cov2) == 1L)

# There is no adaptive prior for conventional AIC. Preserve the uniform case.
prior <- getFromNamespace("set.prior", "GLmom")
stopifnot(all(prior("norm", 2, 0.1, c(-0.1, 0.1), "cvt")$prior == 0.5))
for (pen in c("beta", "norm")) {
  msg <- tryCatch(prior(pen, 2, -0.1, c(-0.1, 0.1), "cvt"),
                  error = conditionMessage)
  stopifnot(is.character(msg), grepl("adaptive BMA prior", msg))
}

# Changing rainfall from millimetres to metres previously raised an indexing
# error. Compare estimates and fixed-weight standard errors on the same scale.
fit_units <- function(divisor) {
  set.seed(11)
  fit <- ma.gev(x / divisor, quant = c(0.95, 0.99, 0.995), numk = 15, B = 100)
  stopifnot(length(fit$w.ma) == fit$run.numk,
            length(fit$pick_xi) == fit$run.numk,
            ncol(fit$zp) == fit$run.numk, abs(sum(fit$w.ma) - 1) < 1e-10,
            max(abs(fit$zp %*% fit$w.ma - fit$qua.ma)) < 1e-8)
  c(fit$qua.ma, fit$fixw.se.ma) * divisor
}
mm <- fit_units(1)
metres <- fit_units(1000)
stopifnot(all(is.finite(mm)), all(is.finite(metres)),
          max(abs(mm - metres) / mm) < 1e-3)

# The two optional constrained fits also return estimates in the input units.
constrained <- function(divisor) {
  set.seed(11)
  z <- ma.gev(x / divisor, quant = 0.99, B = 50, CD = TRUE, remle = TRUE)
  q <- c(z$qua.CD, z$qua.remle1, z$qua.remle2)
  stopifnot(length(q) == 3L, all(is.finite(q)),
            abs(lmomco::lmomgev(lmomco::vec2par(z$remle1, "gev"))$lambdas[1] *
                divisor - mean(x)) < 0.01)
  q * divisor
}
stopifnot(max(abs(constrained(1) - constrained(1000))) < 0.1)

# BMA objects have their own quantiles, predictive SEs and weights.
set.seed(11)
bayes <- ma.gev(x, bma = TRUE)
out <- capture.output(ans <- summary(bayes))
stopifnot(identical(ans, bayes), any(grepl("Bayesian model average ", out)),
          any(grepl("Predictive SE", out)), !any(grepl("fixed weights", out)),
          any(grepl("Weights (w.bma)", out, fixed = TRUE)),
          all(is.finite(bayes$surr$par.bma)), length(bayes$surr$par.bma) == 3L,
          all(capture.output(print(round(bayes$w.bma, 4))) %in% out),
          all(capture.output(print(round(bayes$pred.se.bma, 2))) %in% out))
grDevices::pdf(NULL)
stopifnot(identical(plot(bayes), bayes))
grDevices::dev.off()

# With only two initial candidates, use the two profile endpoints once.
set.seed(11)
pair <- ma.gev(x, numk = 2, B = 50, quant = 0.99, varcom = FALSE)
stopifnot(is.finite(pair$qua.ma), abs(sum(pair$w.ma) - 1) < 1e-10,
          length(pair$pick_xi) == pair$run.numk)

# Unrecognized prior names must not silently produce zero quantiles.
expect_error <- function(expr, field) {
  msg <- tryCatch({force(expr); ""}, error = conditionMessage)
  stopifnot(grepl(field, msg, fixed = TRUE))
}
expect_error(ma.gev(x, bma = TRUE, pen = "nrom"), "pen")
expect_error(ma.gev(x, weight = "lik1"), "weight")
expect_error(ma.gev(x, numk = 1), "numk")
expect_error(ma.gev(x, quant = c(0.95, 1.2)), "quant")
