# ------------------------------------------------------------------
# Estimate parameters of NS GEV11 by the Weighted Least Squares
# method of Strupczewski and Kaczmarek (2001)
# ------------------------------------------------------------------

# Multiplying the observations by s changes mu0, mu1 and the intercept
# of log(sigma), but neither the log-scale slope nor the shape.
.gev11_units <- function(theta, s) {
  theta[1:2] <- theta[1:2] * s
  theta[3] <- theta[3] + log(s)
  theta
}

.gev11_controls <- function(ntry, ftol) {
  if (!is.numeric(ntry) || length(ntry) != 1L || !is.finite(ntry) ||
      ntry < 1 || ntry != floor(ntry))
    stop("ntry must be a positive integer.")
  if (!is.numeric(ftol) || length(ftol) != 1L || !is.finite(ftol) || ftol <= 0)
    stop("ftol must be a finite, positive number.")
}

.gev11_scale <- function(x) {
  s <- sd(x)
  if (!is.finite(s) || s <= 0)
    stop("xdat must have a finite, positive sample standard deviation.")
  s
}

# Numerical zero is relative to the operands of the subtraction. The
# cutoff is not a lower bound on a physical residual. Never replace
# zero by an arbitrary positive number before taking its logarithm.
.log_abs_residual <- function(res, y, magnitude=0) {
  if (length(res)!=length(y) || any(!is.finite(res)))
    stop("Invalid location residuals.")
  tol <- 100*.Machine$double.eps*max(abs(y),abs(y-res),magnitude)
  j <- which(abs(res)<=tol)
  if (length(j)) stop("A zero residual prevents log-scale regression ",
                      "(within roundoff at row ",j[1L],").")
  log(abs(res))
}

.checked_robust <- function(fit) {
  if (!isTRUE(fit$converged) || any(!is.finite(fit$coefficients)))
    stop("Robust trend regression did not converge.")
  fit$coefficients
}

# The final WLS location adjustment may be almost linear. If the
# robust fit fails, remove the fitted line and rescale its residuals
# before refitting the same regression. An exactly linear adjustment
# already determines both coefficients without another robust fit.
.gev11_trend <- function(y, time, robust) {
  hint <- "For calendar years, use a common time origin near the first observation."
  if (any(!is.finite(y)))
    stop("Nonfinite values in the final location regression. ",hint)
  dat <- data.frame(y = y, time = time)
  line <- lm(y ~ time, data = dat)
  unit <- max(abs(line$residuals))
  if (!robust || unit <= 100*.Machine$double.eps*max(abs(y)))
    return(line$coefficients)
  fit <- tryCatch(lmrob(y ~ time, data = dat, k.max=2000L), error=identity)
  if (!inherits(fit,"error") && isTRUE(fit$converged)) return(.checked_robust(fit))
  dat$y <- line$residuals/unit
  scaled <- lmrob(y ~ time, data = dat, k.max=10000L)
  if (!isTRUE(scaled$converged))
    stop("The final robust location regression did not converge after rescaling. ",hint)
  adjusted <- line$coefficients + unit*.checked_robust(scaled)
  if (any(!is.finite(adjusted))) stop("Invalid final regression coefficients. ",hint)
  message("The final robust location regression converged after rescaling.")
  adjusted
}

#' Weighted least squares estimation for the non-stationary GEV11 model
#'
#' @description
#' Estimates the parameters of the non-stationary GEV11 model by the
#' weighted least squares (WLS) method of Strupczewski and Kaczmarek (2001),
#' with the final-specification modification described in Shin et al.
#' (2025, JKSS). The result is used as the pre-estimate (starting value)
#' by \code{\link{glme.gev11}} and \code{\link{lme.gev11}}.
#'
#' @param time Positive, strictly increasing time indices, one per observation.
#'   Use the original indices for incomplete series, for example, 1, 2, 4.
#'   Set the origin near the start of the series rather than using calendar
#'   years directly. The default is the observation number.
#' @param xdat A numeric vector of data to be fitted.
#' @param init.rob If TRUE (default), the initial location trend is fitted
#'   by robust regression (\code{\link[robustbase]{lmrob}}); otherwise by
#'   ordinary least squares.
#' @param wls.rob If TRUE, the log-scale regression uses robust regression
#'   (default FALSE).
#' @param strup.fin.rob If TRUE (default), the final location trend
#'   re-specification uses robust regression.
#'
#' @details The regressions are performed after division by the sample
#' standard deviation. The fitted trend is used without perturbations,
#' and the parameter estimates are returned in the original units.
#' The regression of log absolute residuals stops if a residual is zero
#' within 100 times machine precision times the largest absolute response
#' or fitted value. Robust regressions must converge. If the final robust
#' location regression fails, it is retried after removing a linear
#' trend and rescaling the remainder. The trend and scale are restored
#' before returning the coefficients. Warnings from the first attempt
#' are retained. The modification includes a reference point at time zero.
#' For years 1962 to 2008, for instance, use year minus 1961 throughout
#' training, deletion, and prediction. Changing this origin can change
#' the estimated trend.
#'
#' @return A list containing:
#' \itemize{
#'   \item strup.para - Original WLS estimates (mu0, mu1, sigma0, sigma1, xi).
#'   \item strup.mdfy - Modified (re-specified) WLS estimates.
#' }
#'
#' @references
#' Strupczewski, W. G. & Kaczmarek, Z. (2001). Non-stationary approach to
#' at-site flood frequency modelling II. Weighted least squares estimation.
#' Journal of Hydrology, 248(1-4), 143-151.
#'
#' Shin, Y., Shin, Y. & Park, J.-S. (2025). Building nonstationary extreme value
#' model using L-moments. Journal of the Korean Statistical Society, 54, 947-970.
#' \doi{10.1007/s42952-025-00325-3}
#'
#' @seealso \code{\link{glme.gev11}}, \code{\link{lme.gev11}},
#'   \code{\link{GN16.gev11}}.
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#'
#' @examples
#' data(PhliuAgromet)
#' result <- strup.gev11(PhliuAgromet$prec)
#' print(result$strup.mdfy)
#'
#' @export
strup.gev11 = function(xdat, init.rob=TRUE,
                       wls.rob=FALSE, strup.fin.rob=TRUE, time=seq_along(xdat)){
  .check_time(xdat, time)
  force(time)
  w=list()
  s <- .gev11_scale(xdat)
  xdat <- xdat / s
  ns=length(xdat)
  year <- time

  reg.dat=data.frame( cbind(year, xdat) )

  if(init.rob==FALSE){
    mu.init= lm(xdat~year, reg.dat)$coefficients  # regression
  }else{
    mu.init <- .checked_robust(lmrob(xdat~year, reg.dat, k.max=2000L))
  }
  res= xdat -(mu.init[1]+mu.init[2]*year)

  wls= wls.gev11(xdat, res=res, rob=wls.rob, time=time)  # log-scale regression

  wls$res = res/exp(wls$sig[1] + wls$sig[2]*year)
  strup.sta = pargev(lmoms(wls$res), checklmom=FALSE)$para

  strup.para = c(mu.init[1:2], wls$sig, strup.sta[3])
  w$strup.para <- .gev11_units(strup.para, s)

  #------to specify final parameter values ----------
  # See JKSS(2025) paper by Shin, Shin, Park

  year2 <- c(0, time)
  yt <- strup.para[1] + strup.para[2] * year2 +
        strup.sta[1] * exp(strup.para[3] + strup.para[4] * year2)
  mu.f <- .gev11_trend(yt, year2, strup.fin.rob)
  sigmaf_0 = strup.para[3] + log(strup.sta[2])

  w$strup.mdfy <- .gev11_units(c(mu.f, sigmaf_0, strup.para[4], strup.sta[3]), s)
  names(w$strup.para) <- names(w$strup.mdfy) <- c("mu0",
                               "mu1","sigma0","sigma1","xi")
  w
}

#------------------------------------------------------------------
#' Log-scale regression step of the Strupczewski WLS method
#'
#' @description Internal step of \code{\link{strup.gev11}}: regresses the
#' log absolute residuals on time to estimate the log-scale coefficients
#' (sigma0, sigma1).
#'
#' @param xdat Numeric data vector.
#' @param res Residuals from the location trend fit.
#' @param rob If TRUE, uses robust regression (setting "KS2014").
#' @return A list with element \code{sig} (the two coefficients).
#' @keywords internal
#' @param time Observed time indices.
wls.gev11= function(xdat, res=NULL, rob=NULL, time=seq_along(xdat)){

  z=list()
  ns=length(res)
  year <- time

  lres.pr <- .log_abs_residual(res, xdat)
  sig.dat=data.frame( cbind(year, lres.pr) )

  if(rob==FALSE){
    z$sig= lm(lres.pr~year, sig.dat)$coefficients
  }else{
    z$sig <- .checked_robust(lmrob(lres.pr~year, data=sig.dat,
                                     setting="KS2014", k.max=2000L))
  }
  return(z)
}

.check_time <- function(xdat, time) {
  .check_sample(xdat)
  if (!is.numeric(time) || !is.null(dim(time)) || length(time) != length(xdat) ||
      any(!is.finite(time) | time <= 0) || any(diff(time) <= 0))
    stop("Use one positive, strictly increasing time index per observation.")
}
