# -----------------------------------------------------------------
# Building NS gev11 model using L-moments
# See the paper by Shin, Shin, and Park at JKSS (2025)
# -----------------------------------------------------------------

#' L-moment parameter estimation for the non-stationary GEV11 model
#'
#' @description
#' Estimates the parameters of the non-stationary GEV11 model
#' (mu(t) = mu0 + mu1*t, sigma(t) = exp(sigma0 + sigma1*t), constant xi)
#' by the pure L-moment method of Shin et al. (2025, JKSS).
#' Starting from the WLS pre-estimate of \code{\link{strup.gev11}},
#' the three L-moment equations (matching the sample L-moments of the
#' Gumbel-transformed data with the population L-moments of the standard
#' Gumbel distribution) are solved by Broyden's method for
#' (mu0, sigma0, xi), and the best solution is chosen by a goodness-of-fit
#' measure. If these attempts fail, two nested scalar searches solve the
#' same equations at the fixed WLS slopes. This recovery uses the
#' transformed L-skewness calculation of \code{\link{lme.gev}}. All
#' observations must lie in the fitted support. The three L-moments are
#' checked in the original units against the standard Gumbel targets
#' (maximum absolute discrepancy at most \eqn{10^{-8}}). The original
#' mean absolute error criterion with rounded constants must also pass.
#' The scalar solver can store the limiting observation and log distance
#' to the endpoint in \code{endpoint}. Use \code{\link{gev_support}} on
#' the fitted object when a boundary rounds to the observed value.
#'
#' This function replaces \code{\link{gado.prop_11}} of GLmom v1.x
#' (renamed in v2.0.0, with slightly changed input/output).
#' It is also equivalent to \code{glme.gev11(xdat, pen="no")}.
#'
#' The solver uses observations divided by their sample standard deviation.
#' The fitted parameters are reported in the original units. A solution
#' must permit the Gumbel transformation for every observation.
#'
#' @param time Positive, strictly increasing time indices, one per observation.
#'   Use the original indices for incomplete series, for example, 1, 2, 4.
#'   Set the origin near the start of the series rather than using calendar
#'   years directly. The default is the observation number.
#' @param xdat A numeric vector of data to be fitted.
#' @param ntry Number of attempts (initial points) for the nonlinear solver
#'   (default 5).
#' @param ftol Function tolerance for the solver (default 1e-5).
#' @param show If TRUE, prints the precision and parameters of each try.
#'
#' @param init.rob Use robust regression for the preliminary trend.
#' @return A list containing:
#' \itemize{
#'   \item lme.gev11 - The L-moment estimates (mu0, mu1, sigma0, sigma1, xi).
#'     If no solution is found, the WLS pre-estimate is returned.
#'   \item precis - Precision (mean absolute residual of the L-moment
#'     equations) of the selected solution.
#'   \item time, para.wls, convergence - Indices, modified WLS estimates and
#'     code (zero for success, five for fallback).
#'   \item solver - "Broyden", "scalar" for a verified recovery or
#'     "failed" if both searches failed.
#'   \item data - The input data (used by the plot method).
#' }
#' The object has class \code{"lme11"}; see \code{\link{GLmom-methods}}.
#'
#' @references
#' Shin, Y., Shin, Y. & Park, J.-S. (2025). Building nonstationary extreme value
#' model using L-moments. Journal of the Korean Statistical Society, 54, 947-970.
#' \doi{10.1007/s42952-025-00325-3}
#'
#' @seealso \code{\link{glme.gev11}} for the penalized (GLME) version,
#'   \code{\link{strup.gev11}} for the WLS pre-estimation,
#'   \code{\link{GN16.gev11}} for the GN16 method,
#'   \code{\link{nsgev}} and \code{\link{gado.prop_11}} for the v1.x
#'   compatibility wrappers.
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#'
#' @examples
#' \donttest{
#' data(PhliuAgromet)
#' result <- lme.gev11(PhliuAgromet$prec, ntry = 5)
#' print(result$lme.gev11)
#' }
#'
#' @export
lme.gev11 = function(xdat, ntry=5, ftol=1e-5, show=FALSE,
                        time=seq_along(xdat), init.rob=TRUE){
  .gev11_controls(ntry, ftol)
  wls <- strup.gev11(xdat, init.rob=init.rob, time=time)$strup.mdfy
  fit <- .lme11_fit(xdat, ntry, ftol, show, time, wls)
  fit$control <- list(ntry=ntry,ftol=ftol,init.rob=init.rob)
  fit
}

# The WLS slopes are fixed. For a trial location intercept, divide
# each residual by its relative scale. Find the location at which the
# resulting constant-scale L-moment fit has zero location. Verify the
# three raw L-moments on the input scale independently of the search.
.scalar11 <- function(y, time, wls, ftol) {
  u <- wls[2L]*time
  v <- wls[4L]*time
  center <- mean(v)
  root <- .scale_root(y-u,exp(v-center),details=TRUE)
  theta <- root$theta
  if (abs(theta[3L])>=1) stop("Shape outside the GEV11 parameter range.")
  par <- unname(c(theta[1L],wls[2L],log(theta[2L])-center,wls[4L],theta[3L]))
  edge <- .record11(root$endpoint,y,time)
  g <- .transform11(y,par,time,edge)
  if (any(!is.finite(g))) stop("Invalid Gumbel transform.")
  m <- lmomco::TLmoms(g,nmom=3)$lambdas
  target <- c(.57721566490153286,log(2),2*log(3)-3*log(2))
  # ftol refers to the original solver with its rounded constants.
  err <- mean(abs(m-c(.57721566,.69314718,.11778304)))
  if (any(!is.finite(m)) || max(abs(m-target))>1e-8 || err>=ftol)
    stop("GEV11 equations did not meet the requested tolerance.")
  list(para=par,precis=err,endpoint=edge)
}

.lme11_fit <- function(xdat, ntry, ftol, show, time, wls, starts=NULL) {

  .gev11_controls(ntry, ftol)
  z <- list()
  model="gev11"
  init=matrix(NA, ntry,3)

  s <- .gev11_scale(xdat)
  x <- xdat / s

  pretheta <- .gev11_units(wls, 1 / s)

  init[1,]= pretheta[c(1,3,5)]+0.02
  if(ntry >= 2){
   if (is.null(starts)) starts <- init.glme(x, ntry=ntry, pretheta=pretheta,
                                             model=model)
   init[2:ntry,] <- starts[seq_len(ntry-1),]
   if (ntry >= 3) init[3, ] <- c(pretheta[c(1, 3)], 0)
  }

  precis=rep(1000, ntry)
  para.sel=matrix(NA,ntry,ncol=5)

  for(i in 1:ntry) {

    kt <- try(
            nleqslv(x=as.vector(init[i,1:3]),
                    fn= fun.lme.gev11,
                    method="Broyden",
                    control=list(ftol=ftol, xtol=ftol*10),
                    xdat=x, pretheta=pretheta, time=time),
            silent=TRUE)

    if(inherits(kt, "try-error")) next   # precis stays 1000

    precis[i]= mean(abs(kt$fvec))
    if(is.na(precis[i])) precis[i]= 1000

    if( precis[i] < ftol) {
      para.sel[i, ] <- .gev11_units(c(kt$x[1], pretheta[2], kt$x[2],
                                      pretheta[4], kt$x[3]), s)
    }

    if( abs( kt$termcd ) > 3 ) {
      precis[i]=1000
      para.sel[i,]=NA
    }

    if(show==TRUE){
     cat("--- itry, precision=",i, precis[i],"\n")
     cat("--- itry, para=",i, round(para.sel[i,1:5],4),"\n","\n")
    }
  } #end for

  ok <- which(precis < ftol & is.finite(para.sel[, 1]))
  if (length(ok)) {
    sel <- sel.para_all(xdat, para.sel[ok, , drop = FALSE], model,
                        obj.fun = precis[ok], time=time)
    z$lme.gev11 <- sel$para
    z$precis <- precis[ok[sel$min.itry]]
    z$solver <- "Broyden"
  } else {
    alt <- tryCatch(.scalar11(xdat,time,wls,ftol),error=identity)
    if (inherits(alt,"error")) {
      z$lme.gev11 <- wls
      z$precis <- min(precis)
      z$solver <- "failed"
      message("No L-moment solution. WLS pre-estimate returned. ",
              conditionMessage(alt))
    } else {
      z$lme.gev11 <- alt$para
      z$endpoint <- alt$endpoint
      z$precis <- alt$precis
      z$solver <- "scalar"
      if (show) cat("Scalar recovery, precision =",z$precis,"\n")
    }
  }
  names(z$lme.gev11) <- c("mu0","mu1","sigma0","sigma1","xi")
  z$time <- time
  z$convergence <- if (z$solver=="failed") 5 else 0
  z$para.wls <- wls
  z$data = xdat
  class(z) = "lme11"
  return(z)
}
