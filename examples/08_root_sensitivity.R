# Sensitivity to the solution used for simulation and the solution used
# in each refit. This example uses independent blocks and one prediction
# row. The slopes are supplied or estimated by least squares.
library(GLmom)

root_sensitivity <- function(formula, data, log.scale, newdata, slopes = NULL,
                             period = 100, B = 199L) {
  stopifnot(is.data.frame(newdata), nrow(newdata) == 1L, length(period) == 1L,
            length(B) == 1L, is.finite(B), B >= 1, B == floor(B))
  f <- gev_regression(formula, data, log.scale, pen = "no",
                      init.rob = FALSE, slopes = slopes)$fits[[1L]]
  a <- gev_roots(f, period, newdata)
  if (a$unresolved) stop("Check the original location regions before simulation.")
  s <- a$solutions
  v <- gev_support(f)
  # Use the same uniforms at each solution of the original equations.
  g <- matrix(-log(-log(runif(nrow(data) * B))), nrow = nrow(data))
  fit_one <- function(y) {
    data[[f$response]] <- y
    z <- tryCatch(gev_roots(formula, period, newdata, data = data,
                           log.scale = log.scale, init.rob = FALSE, slopes = slopes),
                  error = identity)
    if (inherits(z, "error")) return(data.frame(
      status = conditionMessage(z), roots = NA_integer_, original = NA_real_,
      low = NA_real_, high = NA_real_))
    ok <- is.null(z$original.error)
    data.frame(status = if (!ok) z$original.error else if (z$unresolved)
                 "unresolved" else "ok",
               roots = nrow(z$solutions),
               original = if (ok) z$levels$estimate[1L] else NA_real_,
               low = z$range$lower[1L], high = z$range$upper[1L])
  }
  simulate_one <- function(i) {
    k <- s$xi[i]
    mu <- v$mu + (s$location[i] - f$location[1L])
    sigma <- v$sigma * exp(s$log.scale[i] - f$log.scale[1L])
    y <- mu + sigma * (if (k == 0) g else -expm1(-k * g) / k)
    draws <- do.call(rbind, lapply(seq_len(B), function(j) fit_one(y[, j])))
    data.frame(generator = s$root[i], replicate = seq_len(B), draws)
  }
  draws <- do.call(rbind, lapply(seq_len(nrow(s)), simulate_one))
  paired <- rowSums(matrix(draws$status == "ok", nrow = B)) == nrow(s)
  draws$paired <- paired[draws$replicate]
  # Each column is summarized on exactly the same replicates.
  medians <- if (any(paired))
    aggregate(cbind(original, low, high) ~ generator, draws[draws$paired, ], median)
  list(original = a, draws = draws, complete = sum(paired), medians = medians)
}

# A deliberately small example to illustrate the calculation.
# Nine replicates cannot estimate tail probabilities reliably.
d <- data.frame(y = c(.1712, .9128, -1.0495, 1.3832, -.1191, -.6871,
                      .0505, .9645, -.1059, -.3875, -.1403, .1713),
                small = c(1, rep(0, 10), 1))
set.seed(3517)
experiment <- root_sensitivity(y ~ 1, d, ~ small, data.frame(small = 0),
                               slopes = list(log.scale = c(small = -log(9))), B = 9L)
print(experiment$original$levels)
print(with(experiment$draws, table(generator, status)))
print(experiment$medians)
