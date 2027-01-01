# Fit a standardized sample. Location limits have to allow both signs,
# even when the mean is exactly zero. A barrier is only for the search.
.ma_bound <- function(x) max(abs(x))+sd(x)
.ma_barrier <- function(x) 1e6*max(1,length(x))

# solnp can keep iterating when started outside its bounds. Select a
# converged fit using the objective at the returned parameters. Earlier
# iterates need not satisfy the equality constraints in a restricted fit.
bounded.solnp <- function(init, fun, LB, UB, ..., verify = NULL) {
  best <- list(convergence = 1L, value = Inf, pars = rep(NA_real_, ncol(init)))
  for (i in seq_len(nrow(init))) {
    start <- init[i, ]
    if (any(!is.finite(start)) || any(start <= LB | start >= UB)) next
    fit <- try(solnp(start, fun = fun, LB = LB, UB = UB, ...), silent = TRUE)
    if (is(fit, "try-error") || !isTRUE(fit$convergence == 0L) ||
        !length(fit$values) || length(fit$pars) != ncol(init) ||
        !all(is.finite(fit$pars))) next
    value <- fit$values[length(fit$values)]
    # A finite search penalty is never evidence of an admissible fit.
    if (!is.null(verify)) value <- verify(fit$pars)
    if (is.finite(value) && value < best$value) {
      best <- list(convergence = 0L, value = value, pars = fit$pars)
    }
  }
  best
}


#' MLE for GEV distribution using constrained optimization
#'
#' @description Internal function that computes maximum likelihood estimates
#' of GEV parameters using the Rsolnp constrained optimizer with multiple
#' random starting points.
#'
#' @param xdat Numeric vector of data.
#' @param ntry Number of random starting points for optimization. Default is 5.
#'
#' @return A list containing:
#' \describe{
#'   \item{nsample}{Sample size}
#'   \item{conv}{Convergence status (0 = success)}
#'   \item{nllh}{Negative log-likelihood at the optimum}
#'   \item{mle}{MLE estimates (mu, sigma, xi) in Hosking style}
#' }
#'
#' @keywords internal
gev.max <- function(xdat, ntry = 5) {
  z <- list()
  nsample <- length(xdat)
  z$nsample <- nsample

  init <- init.gevmax(xdat, ntry)
  upsig <- sqrt(var(xdat)) * 5
  upmu <- .ma_bound(xdat)

  gev.lik.max <- function(a) gev.xilik(a, a[3], xdat)

  x <- bounded.solnp(init, gev.lik.max,
                     verify = function(a) .gev_nll(a,a[3],xdat),
                     LB = c(-upmu, 0, -1), UB = c(upmu, upsig, 1),
                     control = list(trace = 0, outer.iter = 10,
                                    delta = 1.e-6, inner.iter = 200, tol = 1.e-5))
  z$conv <- x$convergence
  z$nllh <- x$value
  z$mle <- x$pars

  return(z)
}


#' Initialize parameters for GEV MLE estimation
#'
#' @description
#' This function initializes parameters for GEV maximum likelihood estimation.
#'
#' @param data A numeric vector of data to be fitted.
#' @param ntry Number of initial parameter sets to generate.
#'
#' @details
#' The function generates `ntry` sets of initial parameters for the GEV distribution.
#' It uses L-moment estimates as a starting point and then generates additional
#' sets of parameters using random perturbations.
#'
#' @return A matrix with `ntry` rows and 3 columns, where each row represents
#' a set of initial parameters (location, scale, shape) for the GEV distribution.
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#' @keywords internal
init.gevmax <- function(data = NULL, ntry = NULL) {
  if (ntry < 2) ntry <- 2
  n <- ntry
  init <- matrix(NA, ntry, 3)

  lmom_init <- lmoms(data, nmom = 3)
  lmom_est <- pargev(lmom_init)

  init[1, 1] <- lmom_est$para[1]
  init[1, 2] <- lmom_est$para[2]
  init[1, 3] <- lmom_est$para[3]

  step <- min(1, init[1, 2])
  maxm1 <- ntry
  maxm2 <- maxm1 - 1
  init[2:maxm1, 1] <- init[1, 1] + step * rnorm(n = maxm2, mean = 0, sd = 5)
  init[2:maxm1, 2] <- init[1, 2] + step * rnorm(n = maxm2, mean = 3, sd = 3)
  init[2:maxm1, 3] <- runif(n = maxm2, min = -0.45, max = 0.4)
  init[2:maxm1, 2] <- pmax(0.1 * step, init[2:maxm1, 2])

  return(init)
}


#' GEV parameter estimation with fixed shape parameter (MAGEV internal)
#'
#' @description Internal function that estimates GEV location and scale
#' parameters given a fixed shape parameter, using L-moment equations.
#'
#' @param lmom L-moments object from \code{lmomco::lmoms()}.
#' @param xifix Fixed shape parameter value. Default is 0.1.
#' @param checklmom Logical. Whether to check L-moment validity. Default is TRUE.
#' @param ... Additional arguments (unused).
#'
#' @return A list with components:
#' \describe{
#'   \item{type}{Character "gev"}
#'   \item{para}{Numeric vector of GEV parameters (mu, sigma, xi)}
#'   \item{source}{Character "pargev"}
#' }
#'
#' @keywords internal
pargev.xifix <- function(lmom, xifix = 0.1, checklmom = TRUE, ...) {
  if (!length(lmom$lambdas)) lmom <- lmorph(lmom)
  f <- .gev_factors(xifix)
  scale <- lmom$lambdas[2] / f$factor
  para <- c(lmom$lambdas[1] + scale * f$delta, scale, xifix)
  list(type = "gev", para = para, source = "pargev")
}


#' MLE with return level and delta method SE
#'
#' @description Internal function that computes GEV MLE using both
#' constrained optimization (solnp) and ismev::gev.fit, selects the
#' better fit, and returns the covariance matrix for delta method SE.
#'
#' @param data Numeric vector of data.
#' @param ntry Number of optimization attempts. Default is 5.
#' @param quant Numeric vector of probabilities for quantile estimation.
#'
#' @return A list containing:
#' \describe{
#'   \item{nllh}{Negative log-likelihood}
#'   \item{mle}{MLE estimates (mu, sigma, xi) in Hosking style}
#'   \item{qua.mle}{Quantile estimates at \code{quant} probabilities}
#'   \item{data}{Input data}
#'   \item{cov}{3x3 covariance matrix from MLE}
#'   \item{quant}{Input quantile probabilities}
#' }
#'
#' @keywords internal
gev.rl.delta <- function(data, ntry = 5, quant) {
  # Only the starting value may be limited. Changing an estimated
  # shape would invalidate the likelihood and covariance at that fit.
  fit <- function(...) {
    z <- tryCatch(gev.fit(data,show=FALSE,...),error=function(e) NULL)
    if (!isTRUE(z$conv==0L) || length(z$mle)!=3L ||
        any(!is.finite(z$mle)) || abs(z$mle[3])>=1) return(NULL)
    change <- c(1,1,-1)
    z$mle <- z$mle*change
    z$nllh <- .gev_nll(z$mle,z$mle[3],data)
    if (!is.finite(z$nllh)) return(NULL)
    if (!is.null(z$cov)) z$cov <- z$cov*outer(change,change)
    z
  }
  bounded <- gev.max(data,ntry=ntry)
  best <- fit()
  if (is.finite(bounded$nllh) &&
      (is.null(best) || bounded$nllh<best$nllh)) {
    a <- bounded$mle
    alt <- fit(muinit=a[1],siginit=a[2],shinit=max(-.49,min(.49,-a[3])))
    if (!is.null(alt) && (is.null(best) || alt$nllh<best$nllh)) best <- alt
    if (is.null(best)) best <- bounded
  }
  if (is.null(best))
    return(list(nllh=Inf,mle=rep(NA_real_,3),qua.mle=rep(NA_real_,length(quant)),
                data=data,quant=quant))
  list(nllh=best$nllh,mle=best$mle,cov=best$cov,
       qua.mle=quagev(quant,vec2par(best$mle,'gev')),data=data,quant=quant)
}


#' Initialize parameters for GEV with fixed xi
#'
#' @description Internal function that generates initial (mu, sigma) values
#' for optimization with fixed shape parameter, using Gumbel L-moment estimates
#' and random perturbations.
#'
#' @param data Numeric vector of data.
#' @param ntry Number of initial parameter sets to generate.
#'
#' @return A matrix with \code{ntry} rows and 2 columns (mu, sigma).
#'
#' @keywords internal
ginit.xifix <- function(data, ntry) {
  initx <- matrix(0, nrow = ntry, ncol = 2)

  lmom_init <- lmoms(data, nmom = 5)
  lmom_est <- pargum(lmom_init, checklmom = TRUE)

  initx[1, 1] <- lmom_est$para[1]
  initx[1, 2] <- lmom_est$para[2]
  if (ntry == 1L) return(initx)

  step <- min(1, initx[1, 2])
  maxm1 <- ntry
  maxm2 <- maxm1 - 1
  initx[2:maxm1, 1] <- initx[1, 1] + step * rnorm(n = maxm2, mean = 0, sd = 7)
  initx[2:maxm1, 2] <- initx[1, 2] + step * rnorm(n = maxm2, mean = 2, sd = 2)
  initx[2:maxm1, 2] <- pmax(0.1 * step, initx[2:maxm1, 2])

  return(initx)
}


#' MLE for GEV with fixed shape parameter (single candidate)
#'
#' @description Internal function that computes MLE of GEV location and scale
#' parameters with a fixed shape parameter using L-BFGS-B optimization.
#' Optionally computes Prescott-Walden Hessian for variance estimation.
#'
#' @param xdat Numeric vector of data.
#' @param xifix Fixed shape parameter value. Default is -0.1.
#' @param ntry Number of optimization attempts. Default is 5.
#' @param varcom Logical. If TRUE, computes Prescott-Walden covariance matrix.
#'
#' @return A list of class "gev.xifix" containing:
#' \describe{
#'   \item{conv}{Convergence status (0 = success)}
#'   \item{nllh}{Negative log-likelihood at the optimum}
#'   \item{mle}{MLE estimates (mu, sigma, xi)}
#'   \item{cov}{2x2 covariance matrix (if \code{varcom=TRUE})}
#' }
#'
#' @keywords internal
gev.xifix.sing <- function(xdat = NULL, xifix = -0.1, ntry = 5, varcom = NULL) {
  init <- ginit.xifix(xdat, ntry)
  upsig <- diff(quantile(xdat, probs = c(0.25, 0.75))) * 5
  upmu <- .ma_bound(xdat)
  # A finite objective outside the support can have a zero numerical
  # gradient. Start each fixed-shape search strictly inside the support.
  endpoint <- if (xifix > 0) max(xdat) else min(xdat)
  init[,1] <- pmax(-upmu, pmin(upmu, init[,1]))
  required <- xifix * (endpoint - init[,1])
  init[,2] <- pmax(init[,2], 1.05 * required)
  upsig <- max(upsig, 1.1 * max(init[,2]))
  # Use smaller finite-difference steps when the scale is small.
  step <- min(1, init[1, 2])
  best <- NULL
  for (i in seq_len(nrow(init))) {
    fit <- tryCatch(
      optim(init[i, ], fn = gev.xilik, xifix = xifix, xdat = xdat,
            lower = c(-upmu, 0), upper = c(upmu, upsig),
            method = "L-BFGS-B", control = list(parscale = rep(step, 2))),
      error = function(e) NULL
    )
    # The likelihood returns a finite penalty outside the GEV support.
    if (is.null(fit) || fit$convergence != 0L || !is.finite(fit$value) ||
        !all(is.finite(fit$par)) || fit$par[2] <= 0 ||
        !is.finite(.gev_nll(fit$par,xifix,xdat))) next
    if (is.null(best) || fit$value < best$value) best <- fit
  }

  zx <- list(conv = 1L, nllh = Inf, mle = rep(NA_real_, 3))
  if (isTRUE(varcom)) zx$cov <- matrix(NA_real_, 2, 2)
  if (!is.null(best)) {
    zx$conv <- best$convergence
    zx$nllh <- best$value
    zx$mle <- c(best$par, xifix)
    if (isTRUE(varcom)) {
      Hess <- PrescottW(par2 = best$par, xifix = xifix, nsam = length(xdat))
      if (all(is.finite(Hess)) && det(Hess) > 0) zx$cov <- solve(Hess)
    }
  }

  class(zx) <- "gev.xifix"
  return(zx)
}


#' Prescott-Walden expected information matrix for GEV with fixed xi
#'
#' @description Internal function that computes the Prescott-Walden expected
#' information (Hessian) matrix for GEV parameters (mu, sigma) with fixed xi.
#'
#' @param par2 Numeric vector of (mu, sigma) estimates.
#' @param xifix Fixed shape parameter value.
#' @param nsam Sample size.
#'
#' @return A 2x2 expected information matrix.
#'
#' @keywords internal
PrescottW <- function(par2 = NULL, xifix = NULL, nsam = NULL) {
  sig <- par2[2]
  xi <- xifix
  Hess <- matrix(NA, 2, 2)

  if (xi < 0.5) {
    # The Gamma ratios cancel at zero. Expand log Gamma before dividing.
    if (abs(xi) < 1e-4) {
      e <- 0.57721566490153286
      zeta3 <- 1.2020569031595943
      h <- (e - 1) + (pi^2/12 - 0.5)*xi + (zeta3 - 1)*xi^2/3
      u <- pi^2/6 + 2*zeta3*xi + 7*pi^4/180*xi^2
      b <- exp(xi * h)
      delta <- if (xi == 0) h else .exp_delta(xi * h) / xi
      v <- if (xi == 0) u else b^2 * .exp_delta(xi^2 * u) / xi^2
    } else {
      b <- gamma(2 - xi)
      delta <- (b - 1) / xi
      v <- b^2 * .exp_delta(lgamma(1-2*xi) - 2*lgamma(1-xi)) / xi^2
    }
    cross <- b * delta + xi * v
    Hess <- nsam / sig^2 * matrix(c(b^2 + xi^2 * v, cross, cross,
                                    delta^2 + v), 2, 2)
  }

  return(Hess)
}

#' GEV negative log-likelihood with fixed xi
#'
#' @description Internal function that computes the negative log-likelihood
#' for the GEV distribution with a fixed shape parameter (Hosking parameterization).
#'
#' @param a Numeric vector of (mu, sigma).
#' @param xifix Fixed shape parameter value.
#' @param xdat Numeric vector of data.
#'
#' @return Negative log-likelihood value (scalar). Returns a finite search penalty if invalid.
#'
#' @keywords internal
gev.xilik <- function(a, xifix = NULL, xdat = NULL) {
  nll <- .gev_nll(a, xifix, xdat)
  if (is.finite(nll)) nll else .ma_barrier(xdat)
}

.gev_nll <- function(a, xi, x) {
  if (!all(is.finite(c(a,xi))) || a[2] <= 0) return(Inf)
  z <- (x - a[1]) / a[2]
  if (any(!is.finite(z)) || any(xi * z >= 1)) return(Inf)
  h <- if (xi == 0) -z else log1p(-xi * z) / xi
  length(x) * log(a[2]) + sum((xi - 1) * h + exp(h))
}

#' Modified profile likelihood for GEV shape parameter
#'
#' @description Internal function that computes the profile log-likelihood
#' for the GEV shape parameter with linear extrapolation beyond the
#' observed range. Used for constructing confidence intervals on xi.
#'
#' @param data Numeric vector of data.
#' @param mle MLE parameter estimates (mu, sigma, xi) in Coles parameterization.
#' @param xlow Lower bound for xi search.
#' @param xup Upper bound for xi search.
#' @param pick.v Numeric vector of confidence levels for CI computation.
#' @param nint Number of grid points. Default is 256.
#' @param figure Logical. Whether to plot the profile likelihood. Default is FALSE.
#'
#' @return A list containing:
#' \describe{
#'   \item{fail}{Logical. TRUE if profile likelihood is degenerate}
#'   \item{start}{Starting method recommendation}
#'   \item{w1}{Profile CI results from \code{comp.prof.ci()}}
#'   \item{ymin}{Minimum y value for plotting}
#'   \item{ymax}{Maximum y value for plotting}
#' }
#'
#' @keywords internal
gev.profxi.mdfy <- function(data = NULL, mle = NULL, xlow, xup,
                                  pick.v = NULL, nint = 256,
                                  figure = FALSE) {
  pick <- pick.v[1]
  w <- list()
  v <- numeric(nint)

  w$fail <- FALSE
  w$start <- 'mle'

  conf <- pick.v
  xlow.t <- min(xlow, xup)
  xup.t <- max(xlow, xup)
  xlow <- max(-0.9, xlow.t, na.rm = TRUE)
  xup <- min(0.9, xup.t, na.rm = TRUE)
  x <- seq(xlow, xup, length.out = nint)
  sol <- c(mle[1], mle[2])

  # The profile grid uses the Coles sign. Convert once, then evaluate
  # the same Hosking log likelihood as for the candidate fits.
  v[] <- NA_real_
  for (i in seq_along(x)) {
    k <- -x[i]
    start <- sol
    start[2] <- max(start[2],1.05*max(k*(data-start[1])))
    opt <- tryCatch(optim(start,gev.xilik,xifix=k,xdat=data),
                    error=function(e) NULL)
    if (is.null(opt) || opt$convergence!=0L) next
    value <- .gev_nll(opt$par,k,data)
    if (!is.finite(value)) next
    sol <- opt$par
    v[i] <- value
  }

  d <- na.omit(data.frame(x=x,v=-v))
  if (nrow(d)<3L) return(list(fail=TRUE,start="lme"))

  idmax <- which.max(d$v)
  if (idmax==1L || idmax==nrow(d)) {
    w$start <- 'lme'
    w$fail <- TRUE
    return(w)
  }

  port <- 1.3
  x0 <- min(d$x)
  x9 <- max(d$x)
  bd0 <- max(0.2, abs(x0)) * sign(x0)
  bd9 <- max(0.2, abs(x9)) * sign(x9)

  xmin <- min(-0.7, x0 - sign(x0) * port * bd0)
  xmax <- max(0.7, x9 + sign(x9) * port * bd9)

  inter <- 1
  n.add <- 32
  yleft <- rep(NA, n.add)
  yright <- rep(NA, n.add)

  if (xmax > x9) {
    idmost <- which.max(d$x)
    b.over <- (d$v[idmost] - d$v[idmost - 1]) / (d$x[idmost] - d$x[idmost - 1])
    extra.over <- seq(d$x[idmost], xmax, by = (xmax - d$x[idmost]) / n.add)
    b.over <- b.over * 1.2
    for (i in 1:length(extra.over)) {
      yright[i] <- d$v[idmost] - b.over * (d$x[idmost] - extra.over[i])
    }
  }

  if (x0 > xmin) {
    idlst <- which.min(d$x)
    b.bef <- (d$v[idlst + 1] - d$v[idlst]) / (d$x[idlst + 1] - d$x[idlst])
    extra.bef <- seq(xmin, d$x[idlst], by = (d$x[idlst] - xmin) / n.add)
    b.bef <- b.bef * 1.2
    for (i in 1:(length(extra.bef))) {
      yleft[i] <- d$v[idlst] - b.bef * (d$x[idlst] - extra.bef[i])
    }
  }

  msp1 <- data.frame(x = c(extra.bef, d$x, extra.over), y = c(yleft, d$v, yright))
  dv1 <- msp1$y

  w1 <- comp.prof.ci(d = msp1, v = dv1, conf = conf)

  w$w1 <- w1
  inter <- 1
  d <- msp1
  d$v <- msp1$y

  if (figure == TRUE & pick >= .90) {
    halfchi <- 0.5 * qchisq(conf[1], 1)
    w$ymin <- w$w1$vmax - (halfchi * 2.7) + 0.2
    w$ymax <- w$w1$vmax + 0.8 * halfchi - 0.2

    xlim0 <- -(w$w1$ci2 + (w$w1$ci_length) / 4)
    xlim1 <- -(w$w1$ci1 - (w$w1$ci_length) / 4)

    if (inter == 1) {
      co <- "green"
    } else if (inter == 2) {
      co <- "blue"
    }

    plot(-d$x, d$v,
         xlim = c(xlim0[1] - 0.02, xlim1[1] + 0.02),
         ylim = c(w$w1$vmax - (halfchi * 2.7), w$w1$vmax + 0.8 * halfchi),
         type = "l", xlab = "xi_Hosking in GEV",
         col = co, lwd = 2,
         ylab = "Profile Log-likelihood", main = c("Profile CI for xi"))
    ma <- w$w1$vmax
    abline(h = ma, col = 4)
    abline(h = ma - 0.5 * qchisq(conf[1], 1), col = 4)
    abline(v = c(-w$w1$xmax), col = 2, lty = 2, lwd = 2)
    text(x = c(-mle[3]), y = w$ymax, labels = "mle")
    abline(v = c(-w$w1$ci1[1], -w$w1$ci2[1]), col = 2, lty = 2)
    text(x = -w$w1$ci1[1], y = w$ymax,
         labels = paste("", round(-w$w1$ci1[1], 2), sep = ""), col = 2)
    text(x = -w$w1$ci2[1], y = w$ymax,
         labels = paste("", round(-w$w1$ci2[1], 2), sep = ""), col = 2)

    lm <- lmoms(data)
    lme <- pargev(lm)$para[3]
    abline(v = lme, lty = 5, lwd = 2, col = "purple")
    text(x = lme, y = w$ymin, labels = "lme")
  }

  return(w)
}


#' Compute profile likelihood confidence intervals
#'
#' @description Internal function that extracts confidence intervals from
#' a profile log-likelihood curve at specified confidence levels.
#'
#' @param d Data frame with columns \code{x} (xi values) and \code{v} (log-likelihood).
#' @param v Numeric vector of log-likelihood values.
#' @param conf Numeric vector of confidence levels (e.g., 0.95).
#'
#' @return A list containing:
#' \describe{
#'   \item{vmax}{Maximum log-likelihood value}
#'   \item{nllh}{Same as vmax}
#'   \item{xmax}{xi value at maximum likelihood}
#'   \item{ci1}{Lower CI bounds for each confidence level}
#'   \item{ci2}{Upper CI bounds for each confidence level}
#'   \item{ci_length}{CI lengths for each confidence level}
#' }
#'
#' @keywords internal
comp.prof.ci <- function(d, v, conf = NULL) {
  w <- list()
  numcf <- length(conf)
  d$v <- v
  w$vmax <- max(d$v)
  nmsp <- length(d$v)

  w$nllh <- w$vmax
  idmax <- which.max(d$v)
  w$xmax <- d$x[idmax]

  ci1 <- rep(NA, numcf)
  ci2 <- rep(NA, numcf)
  ci_length <- rep(NA, numcf)

  for (i in 1:numcf) {
    chisq <- w$vmax - 0.5 * qchisq(conf[i], 1)
    diff <- d$v - chisq

    ci1[i] <- d$x[which.min(abs(diff[1:idmax]))]
    ci2[i] <- d$x[(idmax + 1):nmsp][which.min(abs(diff[(idmax + 1):nmsp]))]

    ci_min <- min(ci1[i], ci2[i])
    ci_max <- max(ci1[i], ci2[i])
    ci1[i] <- ci_min
    ci2[i] <- ci_max

    ci_length[i] <- ci2[i] - ci1[i]
  }

  w$ci1 <- ci1
  w$ci2 <- ci2
  w$ci_length <- ci_length

  return(w)
}
