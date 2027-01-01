# Model Averaging for GEV High Quantile Estimation
#
# Reference: Shin, Y., Shin, Y., & Park, J. S. (2026). Model averaging with
# mixed criteria for estimating high quantiles of extreme values: Application
# to heavy rainfall. Stochastic Environmental Research and Risk Assessment,
# 40(2), 47. https://doi.org/10.1007/s00477-025-03167-x


#' Model Averaging for GEV High Quantile Estimation
#'
#' @description
#' This function estimates high quantiles of the Generalized Extreme Value (GEV)
#' distribution using model averaging with mixed criteria. It combines Maximum
#' Likelihood Estimation (MLE) and L-moment Estimation (LME) to construct
#' candidate submodels and assign weights effectively.
#'
#' @param data A numeric vector of data to be fitted (e.g., annual maxima).
#' @param quant A numeric vector of probabilities strictly between 0 and 1.
#'   Default is c(0.98, 0.99, 0.995).
#' @param weight The weighting method name. Options are:
#'   \itemize{
#'     \item 'like', 'like0', 'like1' (default): Likelihood weights at L-moment estimates
#'     \item 'gLd', 'gLd0', 'gLd1', 'gLd2': Generalized L-moment distance weights
#'     \item 'med', 'med1', 'med2': Median-based weights
#'     \item 'cvt': Likelihood weights at fixed-shape maximum likelihood estimates
#'   }
#'   Variants with numbers indicate left trimming level (0, 1, or 2).
#' @param numk The initial number of candidate submodels K, an integer of at least 2. Default is 12.
#' @param aic Weight convention for \code{"like"}, \code{"like0"},
#'   \code{"like1"} and \code{"cvt"}. The default \code{"legacy"} uses
#'   \eqn{\exp(-\Delta AIC)} as in earlier releases. Set \code{"smooth"}
#'   for \eqn{\exp(-\Delta AIC/2)}. For \code{"like"} variants the
#'   likelihood is evaluated at L-moment estimates and the parameter count
#'   is the same across candidates. This is a plug-in score. For an
#'   adaptive grid, the choice can also change subsequent candidate sets.
#' @param shape Optional increasing vector of fixed candidate shapes in
#'   (-1, 0.5). Overrides numk. The set is used once without selection or
#'   refinement. For likelihood weights the L-moment submodels are fitted
#'   directly. Candidates outside the data support receive zero weight.
#'   A failed required fit or a grid with no usable candidate raises an error.
#' @param B The number of bootstrap samples. Default is 200.
#' @param varcom Logical. Whether to compute variance of quantile estimates.
#'   Default is TRUE.
#' @param trim The number of left trimming for L-moments. Usually 0 (default), 1, or 2.
#' @param fig Logical. Whether to produce diagnostic plots. Default is FALSE.
#' @param bma Logical. Whether to use Bayesian Model Averaging. Default is FALSE.
#' @param pen Penalty type for BMA prior: 'norm' (normal, default) or 'beta'.
#' @param CD Logical. Whether to compute Coles-Dixon penalized MLE. Default is FALSE.
#' @param remle Logical. Whether to compute restricted MLE. Default is FALSE.
#'
#' @details
#' The model averaging approach works as follows:
#' \enumerate{
#'   \item MLE and LME of GEV parameters are computed
#'   \item K candidate shape parameters (xi) are selected from profile likelihood CI
#'   \item For each candidate xi, MLE with fixed xi is computed
#'   \item Weights are assigned based on the selected method
#'   \item Final quantile estimates are weighted averages across submodels
#' }
#'
#' The weighting schemes include:
#' \itemize{
#'   \item 'like': Likelihood weights at fixed-shape L-moment estimates
#'   \item 'gLd': Weights based on generalized L-moment distance
#'   \item 'med': Weights based on median and L-moment distance
#'   \item 'cvt': Likelihood weights at fixed-shape maximum likelihood estimates
#' }
#'
#' For each shape parameter, the converged fit with the smallest negative
#' log-likelihood is selected. If none of the starting values gives a
#' converged fit, the corresponding shape parameter is omitted. For
#' \code{"like"} and its variants, location and scale are then estimated
#' by L-moments for each retained shape parameter. These estimates are used
#' to calculate both the likelihood weights and the quantiles. If none of
#' the fixed-shape fits converges, this method uses the original set of
#' shape parameters for L-moment estimation.
#'
#' The constrained optimizer is started only from points inside the
#' parameter bounds. Subtract the sample mean and divide by the sample
#' standard deviation before fitting. Location parameters and quantiles
#' are shifted back to the original origin. Standard errors and
#' covariances are rescaled without a shift. The same likelihood is
#' evaluated at the fitted parameters for both the profile and the
#' candidate fits. If no admissible maximum likelihood fit is found,
#' MLE results are missing and the adaptive grid uses bootstrap L-moment
#' estimates. A fixed grid is retained.
#'
#' When \code{bma = TRUE}, \code{pen} specifies the prior. Adaptive priors
#' are available for \code{"like"}, \code{"gLd"}, \code{"med"} and their
#' trimmed variants. With \code{"cvt"}, only the uniform prior obtained
#' for \code{pen = "norm"} and a nonnegative L-moment estimate of the
#' shape parameter is defined.
#'
#' @return A list containing:
#' \itemize{
#'   \item start - Source of the initial grid, \code{"mle"}, \code{"lme"}
#'     or \code{"fixed"}.
#'   \item mle.hosking - MLE estimates in Hosking style (mu, sigma, xi)
#'   \item qua.mle - Quantile estimates from MLE
#'   \item mle.cov3 - Covariance of MLE in the Hosking convention (3x3).
#'   \item aic.rule - Exponential weight convention.
#'   \item candidates - One row of location, scale and shape per final candidate.
#'   \item fixed, convergence - Fixed grid indicator and code (0 success,
#'     5 fallback).
#'   \item qua.se.mle.delta - Standard errors of MLE quantiles (delta method)
#'   \item lme - L-moment estimates (mu, sigma, xi)
#'   \item lme.cov3 - Covariance matrix of LME (bootstrap)
#'   \item qua.lme - Quantile estimates from LME
#'   \item qua.se.lme.boots - Standard errors of LME quantiles (bootstrap)
#'   \item qua.ma - Model-averaged quantile estimates when bma=FALSE
#'   \item w.ma - Weights used for model averaging when bma=FALSE
#'   \item fixw.se.ma - Asymptotic SE under fixed weights
#'   \item ranw.se.ma - Asymptotic SE under random weights
#'   \item surr - Surrogate GEV parameters in \code{par}. For bma=TRUE,
#'   \code{par.bma} gives the additional fit using the Bayesian weights.
#'   \item pick_xi - Selected xi values for K submodels
#'   \item qua.bma - (if bma=TRUE) BMA quantile estimates
#'   \item w.bma - (if bma=TRUE) BMA weights
#'   \item pred.se.bma - Predictive standard errors when bma=TRUE and varcom=TRUE
#'   \item mle.CD - (if CD=TRUE) Coles-Dixon penalized MLE
#'   \item qua.CD - (if CD=TRUE) Quantile estimates from CD-MLE
#'   \item remle1 - (if remle=TRUE) Restricted MLE (first constraint)
#'   \item qua.remle1 - (if remle=TRUE) Quantile estimates from remle1
#'   \item remle2 - (if remle=TRUE) Restricted MLE (second constraint)
#'   \item qua.remle2 - (if remle=TRUE) Quantile estimates from remle2
#'   \item quant - The quantile probabilities used
#' }
#'
#' @references
#' Shin, Y., Shin, Y., & Park, J. S. (2026). Model averaging with mixed criteria
#' for estimating high quantiles of extreme values: Application to heavy rainfall.
#' \emph{Stochastic Environmental Research and Risk Assessment}, 40(2), 47.
#' \doi{10.1007/s00477-025-03167-x}
#'
#' @seealso \code{\link{glme.gev}} for stationary GLME estimation,
#'   \code{\link{magev.ksensplot}} for K sensitivity analysis,
#'   \code{\link{magev.qqplot}} for Q-Q diagnostic plots,
#'   \code{\link{magev.rlplot}} for return level plots.
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#'
#' @examples
#' # Load example data
#' data(haenam)
#' x <- haenam$X1
#'
#' # Basic usage with likelihood weights
#' result <- ma.gev(x, quant = c(0.95, 0.99), weight = 'like1', B = 100)
#' print(result$qua.ma)     # Model-averaged quantiles
#' print(result$qua.mle)    # MLE quantiles for comparison
#' print(result$qua.lme)    # LME quantiles for comparison
#'
#' # Using generalized L-moment distance weights
#' result2 <- ma.gev(x, quant = c(0.95, 0.99), weight = 'gLd', B = 100)
#' print(result2$w.ma)      # Model weights
#'
#' @export
ma.gev <- function(data = NULL, quant = c(0.98, 0.99, 0.995),
                   weight = 'like1', numk = 12, B = 200, varcom = TRUE,
                   trim = 0, fig = FALSE, bma = FALSE, pen = "norm",
                   CD = FALSE, remle = FALSE, shape = NULL,
                   aic = c("legacy", "smooth")) {
  aic <- match.arg(aic)
  .check_sample(data)
  if (!.scalar_number(B) || B != floor(B) || B < 2)
    stop("B must be an integer of at least 2.")
  if (!.scalar_number(trim) || trim < 0 || trim != floor(trim) || trim > length(data)-3)
    stop("Use a nonnegative integer trim leaving at least three observations.")
  if (!is.null(shape)) {
    .check_ma_grid(shape)
    numk <- length(shape)
  }

  if (!is.numeric(numk) || length(numk) != 1L || !is.finite(numk) ||
      numk < 2 || numk != floor(numk)) {
    stop("numk must be an integer of at least 2.")
  }
  if (!is.numeric(quant) || !length(quant) ||
      any(!is.finite(quant) | quant <= 0 | quant >= 1)) {
    stop("quant must contain probabilities strictly between 0 and 1.")
  }
  if (length(weight) != 1L ||
      !weight %in% c("like", "like0", "like1", "gLd", "gLd0", "gLd1", "gLd2",
                     "gld", "gld0", "gld1", "gld2", "med", "med1", "med2", "cvt")) {
    stop("Unknown weight. See help for ma.gev() for supported weighting methods.")
  }
  if (bma && (length(pen) != 1L || !pen %in% c("norm", "beta"))) {
    stop("For bma = TRUE, pen must be 'norm' or 'beta'.")
  }

  original <- data
  center <- mean(data)
  unit.data <- sd(data)
  if (!is.finite(unit.data) || unit.data<=0) stop("Invalid dispersion for model averaging.")
  data <- (data-center)/unit.data
  zx <- list()
  numq <- length(quant)
  if (aic=="smooth" && !weight %in% c("like","like0","like1","cvt"))
    stop("Smooth AIC weights require like, like0, like1 or cvt.")
  zx$aic.rule <- aic
  zx$weight <- weight
  start <- "mle"
  zx$quant <- quant

  # Internal defaults
  pick <- 0.95
  pertr <- 0.85
  surr <- TRUE
  numom <- 3
  order <- 3
  boot.lme <- TRUE
  cov.lme <- NULL
  type <- 'full'
  cov.type <- 'lambda'
  fix.kpar <- !is.null(shape)
  zx$fixed <- fix.kpar
  zx$convergence <- 0
  pick.xi <- shape
  if (surr == FALSE) fig <- FALSE
  if (fig == TRUE) {
    surr <- TRUE
    boot.lme <- TRUE
    varcom <- TRUE
  }

  # Normalize weight names
  if (weight == 'gld') weight <- 'gLd'
  if (cov.type == 'r') cov.type <- 'ratio'
  if (cov.type == 'l') cov.type <- 'lambda'
  if (weight == 'like0') {
    weight <- 'like'
    trim <- 0
  }
  if (weight == 'like1') {
    weight <- 'like'
    trim <- 1
  }
  if (weight == 'gld0' | weight == 'gLd0') {
    weight <- 'gLd'
    trim <- 0
  }
  if (weight == 'gld1' | weight == 'gLd1') {
    weight <- 'gLd'
    trim <- 1
  }
  if (weight == 'gld2' | weight == 'gLd2') {
    weight <- 'gLd'
    trim <- 2
  }
  if (weight == 'med1') {
    weight <- 'med'
    trim <- 1
  }
  if (weight == 'med2') {
    weight <- 'med'
    trim <- 2
  }

  zx$data <- data
  org.numk <- numk

  para3 <- matrix(NA, nrow = numk, ncol = 3)
  wtgd <- rep(NA, numk)
  zp <- matrix(NA, numq, numk)
  zpf <- rep(NA, numq)

  nsample <- length(data)
  delta <- list()

  # ------- MLE and SE by delta method -------------------
  delta <- gev.rl.delta(data = data, ntry = 10, quant = quant)

  if (!is.finite(delta$nllh)) {
    start <- "lme"
    warning("No admissible maximum likelihood fit. MLE results are unavailable.",
            call.=FALSE)
  }
  zx$mle.hosking <- delta$mle
  zx$qua.mle <- delta$qua.mle
  zx$mle.cov3 <- delta$cov

  if (varcom == TRUE & !is.null(delta$cov)) {
    qua.se.mle <- rep(NA, numq)
    for (i in 1:numq) {
      qua.se.mle[i] <- delta.gev(gevf3 = delta, quant = quant[i], d3yes = TRUE)$v3
    }
    zx$qua.se.mle.delta <- sqrt(qua.se.mle)
  }

  # ----- LME and SE by bootstrap --------------------
  if (is.null(cov.lme)) {
    if (start == 'lme' | weight == 'med' | start == 'mix' |
        weight == 'lcv' | weight == 'opt') {
      boot.lme <- TRUE
    }
  }

  hosking <- list()
  hosking <- lme.boots(data = data, B = B, quant = quant,
                           boot = boot.lme, trim = trim)

  if (boot.lme == TRUE) {
    zx$lme.cov3 <- hosking$cov.par
  } else if (boot.lme == FALSE) {
    zx$lme.cov3 <- cov.lme$cov.par
  }

  zx$lme <- hosking$lme
  zx$qua.lme <- hosking$qua.lme
  zx$leftrim <- trim
  hosking$mle <- delta$mle

  # Optional fits use the same centered observations as the candidates.
  if (CD || remle) {
    CD.mle <- hosking$lme
    if (CD) {
      CD.mle <- mle.gev.CD(xdat=data,ntry=5)$mle
      zx$mle.CD <- CD.mle
      if (anyNA(CD.mle)) {
        zx$qua.CD <- rep(NA_real_,length(quant))
        CD.mle <- NULL
      } else zx$qua.CD <- quagev(quant,vec2par(CD.mle,'gev'))
    }
    if (remle) {
      rem <- remle.gev(xdat=data,ntry=5,rest="mean",quant=quant,
                       CD.mle=CD.mle,mle=delta$mle,second=TRUE,w.mpse=FALSE)
      zx$remle1 <- rep_len(rem$para.remle1,3)
      zx$qua.remle1 <- rep_len(rem$qua.remle1,length(quant))
      zx$remle2 <- rep_len(rem$para.remle2,3)
      zx$qua.remle2 <- rep_len(rem$qua.remle2,length(quant))
    }
  }

  hosking$start <- start
  hosking$numk <- numk
  hosking$quant <- quant
  hosking$weight <- weight
  hosking$B <- B
  hosking$trim <- trim
  hosking$data <- data
  hosking$boot.lme <- boot.lme

  # --- xi_k picking for candidate submodels ---------------------------
  kpar <- rep(NA, numk)

  if (fix.kpar == FALSE) {
    kpar.list <- list()

    kpar.list <- cand.xi(data, hosking = hosking, mle = zx$mle.hosking,
                                   pick0 = pick, nint = 256, start = start,
                                   numk = numk, figure = fig, bma = bma, pen = pen)

    kpar <- kpar.list$kpar
    hosking$start <- kpar.list$start
  } else if (fix.kpar == TRUE) {
    kpar <- pick.xi
    hosking$start <- start
  }
  zx$start <- if (fix.kpar) "fixed" else hosking$start
  hosking$cov.type <- cov.type

  # ------- Zp and weights computing -----------------------------------
  xqa <- c(0.5, .65, .8, .85, .9, .925, .95, .965, .98,
           .985, .99, .9925, .995, .9965, .998, .999)
  hosking$pertr <- pertr
  hosking$fixed <- fix.kpar
  hosking$aic.rule <- aic
  for (run in seq_len(5L)) {
    hosking$kpar <- kpar
    hosking$numk <- numk
    mywt <- weight.com(data, numk = numk, hosking = hosking,
                       kpar = kpar, numom = numom,
                       xqa = xqa, varcom = varcom, boot.lme = boot.lme,
                       cov.lme = cov.lme, surr = surr,
                       type = type, trim = trim, cov.type = cov.type,
                       bma = bma, pen = pen)

    # weight.com returns all quantities in the order of the retained fits.
    mywt$data <- data
    kpar <- mywt$kpar
    numk <- mywt$numk
    para3 <- mywt$prob.call$mle3
    zp <- mywt$zp
    xzp <- mywt$xzp
    wtgd <- mywt$wtgd
    bmaw <- mywt$bmaw

    active <- if (bma) bmaw else wtgd
    if (fix.kpar) {
      if (!identical(as.numeric(kpar), as.numeric(shape)) ||
          any(!is.finite(para3)) || any(!is.finite(zp)) ||
          any(!is.finite(active)) || !isTRUE(all.equal(sum(active), 1, tolerance=1e-8)))
        stop("The fixed grid could not be evaluated without changing the candidates.")
      break
    }
    if (run == 5L) break
    if (run > 1L && !any(active[c(1, numk)] > 0.1, active > 0.5, na.rm = TRUE)) break
    newk <- new.kpar2(wtgd = active, numk = numk, kpar = kpar)
    if (newk$aw < 1) break
    kpar <- newk$kpar2
    numk <- newk$numk
  }

  idp3 <- which(is.na(para3[, 1]))
  if (length(idp3) > 0) {
    para3[idp3, ] <- 0
    wtgd[idp3] <- 0
    bmaw[idp3] <- 0
  }

  # Handle NA in zp - different handling for numq==1 vs numq>1
  if (numq > 1) {
    id <- which(is.na(t(zp)[, 1]))
    if (length(id) > 0) {
      zp[, id] <- 0
      wtgd[id] <- 0
      bmaw[id] <- 0
    }
  } else if (numq == 1) {
    id <- which(is.na(zp))
    if (length(id) > 0) {
      zp[id] <- 0
      wtgd[id] <- 0
      bmaw[id] <- 0
    }
  }

  wtgd[!is.finite(wtgd)] <- 0
  if (all(wtgd == 0)) {
    zx$convergence <- 5
    message("All return levels are NA, returning LME quantiles")
    zx$qua.ma <- zx$qua.lme
    zx$qua.bma <- zx$qua.lme
    return(.ma_units(zx, original, unit.data, center))
  }

  bmaw[which(is.na(bmaw))] <- 0.0
  if (any(wtgd < 0) || !isTRUE(all.equal(sum(wtgd), 1, tolerance=1e-8)))
    stop("Model weights could not be normalized.")

  if (bma && !isTRUE(all.equal(sum(bmaw), 1, tolerance = 1e-8))) {
    stop("Bayesian model weights could not be normalized.")
  }

  zpf <- rep(NA, numq)
  zpf.bma <- rep(NA, numq)
  if (numq > 1) {
    for (iq in 1:numq) {
      zpf[iq] <- t(wtgd) %*% t(zp)[1:numk, iq]
      if (bma == TRUE) zpf.bma[iq] <- t(bmaw) %*% t(zp)[1:numk, iq]
    }
  } else if (numq == 1) {
    zpf[1] <- sum(wtgd * as.vector(zp))
    if (bma == TRUE) zpf.bma[1] <- sum(bmaw * as.vector(zp))
  }

  # ---- calculating asymptotic SE by delta method -----------------
  if (varcom == TRUE) {
    covint <- cov.interp(numk, para3, cov2 = mywt$prob.call$cov2)
    avar <- asymp.var(mywt, covint, qqq = quant, order)
  }

  # ----- finding surrogate for MA using GEV -----------
  if (surr == TRUE) {
    zpf.surr <- t(wtgd) %*% t(xzp)
    para.ma <- t(wtgd) %*% para3
    surro <- surrogate(zpf.surr, xqa, init.surr = para.ma)
    zx$surr <- list()
    zx$surr$par <- as.vector(surro$par)
    if (bma) {
      # Keep the original MA fit available alongside the BMA diagnostic.
      surro.bma <- surrogate(t(bmaw) %*% t(xzp), xqa,
                             init.surr = t(bmaw) %*% para3)
      zx$surr$par.bma <- as.vector(surro.bma$par)
    }
  }

  # ----- Predictive posterior variance ----------------
  if (varcom == TRUE & bma == TRUE) {
    zpdiff <- matrix(NA, numq, numk)
    loc.var <- matrix(NA, numq, numk)
    for (ip in 1:numk) {
      if (numq > 1) {
        zpdiff[1:numq, ip] <- (zp[1:numq, ip] - zpf.bma[1:numq])^2
      } else if (numq == 1) {
        zpdiff[1:numq, ip] <- (zp[ip] - zpf.bma[1:numq])^2
      }
      loc.var[1:numq, ip] <- avar$MatC[ip, ip, 1:numq]
    }
    msm <- t(bmaw) %*% t(zpdiff)
    mse <- t(bmaw) %*% t(loc.var)
  }

  if (varcom == TRUE) {
    zx$fixw.se.ma <- avar$fin.se.MA.qua
    zx$ranw.se.ma <- avar$adj.se.MA.qua
    if (bma == TRUE) {
      zx$pred.se.bma <- as.vector(sqrt(msm + mse))
      zx$bma.se.between <- sqrt(msm)
      zx$bma.se.within <- sqrt(mse)
    }
  }

  if (boot.lme == TRUE) {
    zx$qua.se.lme.boots <- hosking$qua.lme.se
  } else {
    zx$qua.se.lme.boots <- cov.lme$qua.lme.se
  }

  # ------- finalization ---------------------------
  if (bma != TRUE) {
    zx$zp <- zp
    zx$qua.ma <- zpf
    zx$w.ma <- wtgd
    zx$pick_xi <- kpar
    zx$run.numk <- numk
  }

  if (bma == TRUE) {
    zx$qua.bma <- zpf.bma
    zx$pen <- pen
    zx$w.bma <- bmaw

    set <- set.prior(pen = pen, numk = numk, xi_lme = hosking$lme[3],
                     kpar = kpar, weight = weight)
    if (pen == "norm") zx$prior_mu_std <- set$prior_mu_std
    if (pen == "beta") zx$p_q_beta <- set$p_q_beta

    zx$pick_xi <- kpar
    zx$run.numk <- numk
  }

  colnames(para3) <- c("mu", "sigma", "xi")
  zx$candidates <- para3
  zx$zp <- zp
  zx$run_kpar <- run
  zx$original.numk <- org.numk

  .ma_units(zx, original, unit.data, center)
}

# Convert every dimensional quantity back together. A change in units
# affects covariance entries twice and leaves the shape unchanged.
.ma_units <- function(z, data, unit, center) {
  z$data <- data
  scale <- c(unit,unit,1)
  restore <- function(par) par*scale+c(center,0,0)
  for (nm in c("mle.hosking","lme","mle.CD","remle1","remle2")) {
    if (length(z[[nm]]) == 3L) z[[nm]] <- restore(z[[nm]])
  }
  for (nm in c("mle.cov3","lme.cov3")) {
    if (!is.null(z[[nm]])) z[[nm]] <- z[[nm]] * outer(scale,scale)
  }
  for (nm in c("qua.mle","qua.lme","qua.CD","qua.remle1","qua.remle2",
               "qua.ma","qua.bma","zp")) {
    if (!is.null(z[[nm]])) z[[nm]] <- center + z[[nm]]*unit
  }
  for (nm in c("qua.se.mle.delta","qua.se.lme.boots",
               "fixw.se.ma","ranw.se.ma","pred.se.bma","bma.se.between",
               "bma.se.within")) {
    if (!is.null(z[[nm]])) z[[nm]] <- z[[nm]] * unit
  }
  if (!is.null(z$candidates)) {
    z$candidates[,1] <- center + unit*z$candidates[,1]
    z$candidates[,2] <- unit*z$candidates[,2]
  }
  if (!is.null(z$surr)) z$surr <- lapply(z$surr, restore)
  class(z) <- "magev"
  z
}
