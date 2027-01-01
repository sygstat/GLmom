# ---------------------------------------------------------------
# Generalized L-moment estimation (GLME) for the stationary GEV
# L-me under a preference (prior) function for stationary GEV
# ---------------------------------------------------------------

#' Initialize starting values for GLME optimization
#'
#' @description
#' Generates multiple starting parameter sets for multi-start optimization
#' in GLME estimation, for both the stationary GEV (\code{model="gev00"})
#' and the non-stationary GEV11 (\code{model="gev11"}). Uses L-moment
#' estimates as a base and adds random perturbations.
#'
#' For \code{model="gev11"} the second column is returned on the log scale
#' (matching sigma0 of the GEV11 parameterization), and when \code{pretheta}
#' is supplied the first candidate is a perturbation of the pre-estimate.
#'
#' @param data A numeric vector of data to be fitted.
#' @param ntry Number of initial parameter sets to generate (minimum 2).
#' @param model Either "gev00" (stationary, default) or "gev11".
#' @param pretheta Optional pre-estimate (mu0, mu1, sigma0, sigma1, xi)
#'   used for the first candidate when \code{model="gev11"}.
#' @param xdat Deprecated alias of \code{data} (v1.x compatibility).
#'
#' @return A matrix with \code{ntry} rows and 3 columns,
#'   where each row is a candidate starting point for optimization.
#'
#' @seealso \code{\link{glme.gev}}, \code{\link{glme.gev11}} which use this
#'   function internally.
#'
#' @examples
#' data(haenam)
#' inits <- init.glme(haenam$X1, ntry = 5)
#' print(inits)
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#' @export
init.glme = function(data = NULL, ntry = NULL, model="gev00",
                     pretheta=NULL, xdat=NULL)
{
  if(is.null(data) & !is.null(xdat)) data <- xdat  # v1.x compatibility

  if (is.null(ntry)) ntry <- 2L
  if (!.scalar_number(ntry) || ntry < 1 || ntry != floor(ntry))
    stop("ntry must be a positive integer.")
  if (ntry < 2) ntry <- 2
  init <- matrix(NA, ntry, 3)

  init[2, 1:3] <- .lme_start(.sample_l3(data))
  init[1, 1:3] = c(mean(data)*0.75, sd(data)*0.5,
                   max(init[2,3]-0.03,-0.99))

  if(ntry >= 3){
    maxm2 <- ntry - 2
    init[3:ntry, 1] <- init[2, 1] + rnorm(n = maxm2, mean = 0,
                                       sd = 5)
    init[3:ntry, 2] <- pmax(0.1, init[2, 2] + rnorm(n = maxm2,
                                      mean = 3, sd = 3))
    init[3:ntry, 3] <- runif(n = maxm2, min = -0.49, max = 0.4)
  }

  if(model=="gev11"){
    init[,2] <- log(init[,2])

    if(!is.null(pretheta)){
      init[1, 1:3] = c( pretheta[1]*0.98, max(pretheta[3]-0.1, 0.1),
                        max(pretheta[5]-0.03, -0.99) )
    }
  }
  return(init)
}


#' Bootstrap covariance of sample L-moments
#'
#' @description Computes the covariance matrix of the first three sample
#' L-moments by nonparametric bootstrap. Used as a fallback when the
#' direct covariance estimate is singular.
#'
#' @param xdat Numeric data vector.
#' @param BB Number of bootstrap replicates.
#' @return A 3x3 covariance matrix.
#' @keywords internal
boot.cov = function(xdat,BB){
  sam.lmom= matrix(NA,BB,3)
  ns= length(xdat)

  for(ib in 1:BB){
    idx= sample.int(ns,ns,replace=TRUE)
    sam.lmom[ib,1:3] <- .sample_l3(xdat[idx])
  }
  cov(sam.lmom)
}


#' Calculate the likelihood for Generalized L-moments estimation of GEV distribution
#'
#' @description
#' This function calculates the likelihood (or more precisely, a penalized negative log-likelihood)
#' for the Generalized L-moments estimation of the Generalized Extreme Value (GEV) distribution.
#'
#' @param par A vector of GEV parameters (location, scale, shape).
#' @param xdat A numeric vector of data.
#' @param slmgev Sample L-moments of the data.
#' @param covinv Inverse of the covariance matrix of the sample L-moments.
#' @param lcovdet Log determinant of the covariance matrix.
#' @param mu Mean for the normal penalization (used when pen='norm').
#' @param std Standard deviation for the normal penalization (used when pen='norm').
#' @param lme L-moment estimates of the parameters.
#' @param pen Penalization method: 'norm', 'beta', 'ms', 'park', 'cannon', 'cd', or 'no'.
#' @param p Shape parameter for beta penalty.
#' @param c1 Scaling parameter for beta penalty.
#' @param c2 Upper limit parameter for beta penalty.
#' @param c0 Half-width of the adaptive beta penalty support (default 0.35).
#' @param q Optional fixed second shape parameter for the beta penalty.
#' @param pen.weight Positive multiplier of the negative log preference in
#'   equation (11) of Shin et al. (2026). The default is 1. Use
#'   \code{"3/n"} to recompute the weight for each sample, including
#'   after case deletion, or supply a fixed number. For an unpenalized
#'   fit use \code{pen="no"}.
#' @param strict.beta If TRUE, exclude shapes outside the open interval
#'   of an active built-in beta preference. By default the preference
#'   outside is \eqn{10^{-100}}, so the cost there also decreases as
#'   the weight decreases. Inactive adaptive penalties remain constant.
#'   With strict support a local optimizer may fail at infeasible starts.
#'
#' @details
#' The function performs the following steps:
#' 1. Checks if the parameters are within valid ranges.
#' 2. Calculates the expected L-moments based on the current parameters.
#' 3. Computes the difference between expected and sample L-moments.
#' 4. Calculates the generalized L-moments distance.
#' 5. Applies a penalization term based on the specified method.
#' 6. Adds half the distance, the normalizing constant and the penalty.
#'
#' @return A numeric value representing the penalized negative log-likelihood.
#' A lower value indicates a better fit.
#'
#' @references
#' Shin, Y., Shin, Y., Park, J. & Park, J.-S. (2026). Generalized method of
#' L-moment estimation for hydrological data.
#' \emph{Hydrological Sciences Journal}, 71(16), 3586-3604.
#' \doi{10.1080/02626667.2026.2729471}
#'
#' @seealso \code{\link{glme.gev}} which calls this function for optimization.
#'
#' @examples
#' data(haenam)
#' x <- haenam$X1
#' slm <- lmomco::lmoms(x, nmom = 3)
#' cov_mat <- lmomco::lmoms.cov(x, nmom = 3)
#' lme_par <- lmomco::pargev(slm)$para
#' glme.like(par = lme_par, xdat = x, slmgev = slm,
#'           covinv = solve(cov_mat), lcovdet = log(det(cov_mat)),
#'           mu = -0.5, std = 0.2, lme = lme_par, pen = "beta",
#'           p = 6, c1 = 3, c2 = 1)
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#' @export
glme.like = function(par, xdat=xdat, slmgev=slmgev, covinv=covinv,
                     lcovdet=lcovdet, mu=mu, std=std, lme=lme,
                     pen=pen, p=p, c1=c1, c2=c2, c0=0.35, q=NULL,
                     pen.weight=1, strict.beta=FALSE){

  if( par[2] <= 0) return(10^8)
  if( abs(par[3]) >= 1) return(10^8)
  f <- .gev_factors(par[3])
  second <- par[2] * f$factor
  emom <- c(par[1] - par[2] * f$delta, second, second * f$tau)
  if (any(!is.finite(emom))) return(1e8)

  zvec= emom - slmgev$lambdas[1:3]

  gld= t(zvec) %*% covinv %*% zvec
  prob.norm =  gld/2  + (3/2)*log(2*pi) + lcovdet/2

  .check_strict(strict.beta,pen)
  pk_beta = penalty.fun(par=par, mu=mu, std=std, lme=lme,
                    pen=pen, p=p, c0=c0, c1=c1, c2=c2, q=q, strict.beta=strict.beta)
  as.numeric(prob.norm + .pen_weight(pen.weight,length(xdat)) * pk_beta)
}


#' Generalized L-moments estimation for generalized extreme value distribution
#'
#' @description
#' This function estimates the parameters of the Generalized Extreme Value
#' distribution by the generalized method of L-moment estimation (GLME),
#' which minimizes the generalized L-moment distance plus a penalty
#' (preference) function on the shape parameter.
#'
#' @param xdat A nonconstant vector of at least six finite observations.
#' @param ntry Number of attempts for parameter estimation (default 5). Higher
#'   values increase the chance of finding the global optimum by trying
#'   different initial conditions. For three or more starts a feasible
#'   conditional fit at the penalty mode replaces the last random start
#'   when a mode is available. Use \code{\link{audit_glme}} to check a fit.
#' @param pen Type of penalty function: Choose among "norm", "beta" (default),
#'   "ms", "park", "cannon", "cd", and "no" (without penalty function).
#' @param pen.choice Choice number of penalty function specifying hyperparameters
#'   (default 1). For "beta": 1-6 correspond to (p, c1, c2) =
#'   (6,3,1), (6,5,2), (6,7,3), (2,3,0.5), (2,5,1), (2,7,1.5).
#'   For "norm": 1-4 correspond to (mu, std) =
#'   (-0.5,0.25), (-0.5,0.15), (-0.6,0.25), (-0.6,0.15).
#'   Set \code{pen.choice=NULL} to use the hyperparameters given by
#'   \code{p, c1, c2} (beta) or \code{mu, std} (norm) directly.
#' @param mu Mean hyperparameter for "norm" penalty function (default -0.5).
#' @param std Standard deviation hyperparameter for "norm" penalty function (default 0.2).
#' @param p Shape hyperparameter for "beta" penalty function (default 6).
#' @param c1 Scaling hyperparameter for "beta" penalty function (default 3).
#' @param c2 Upper limit hyperparameter for "beta" penalty function (default 1).
#' @param c0 Half-width of the adaptive beta penalty support (default 0.35).
#' @param q Optional fixed second shape parameter for the beta penalty. If
#'   given, the beta penalty support is fixed instead of data-adaptive.
#'   The stationary objective requires p and q of at least one.
#' @param show If TRUE, prints the objective value and parameters of each try.
#' @param method Optimization method passed to \code{\link[stats]{optim}}
#'   (default "BFGS") or "profile" for the one-dimensional search.
#'   For the latter, \code{pen} may also be a vectorized function returning
#'   one negative log preference per shape. Use positive infinity to exclude
#'   values. A finite grid can miss a narrow interval or a local minimum.
#' @param pen.weight Positive multiplier of the negative log preference in
#'   equation (11) of Shin et al. (2026). The default is 1. Use
#'   \code{"3/n"} to recompute the weight for each sample, including
#'   after case deletion, or supply a fixed number. For an unpenalized
#'   fit use \code{pen="no"}.
#' @param strict.beta If TRUE, exclude shapes outside the open interval
#'   of an active built-in beta preference. By default the preference
#'   outside is \eqn{10^{-100}}, so the cost there also decreases as
#'   the weight decreases. Inactive adaptive penalties remain constant.
#'   With strict support a local optimizer may fail at infeasible starts.
#' @param gridsize Initial profile grid size. Zero is added if necessary.
#'   The search refines local minima on the grid between -1 + 1e-7 and
#'   1 - 1e-7. No feasible point or an optimum at a search limit raises
#'   an error. The arguments ntry, maxit and abstol apply only to optim.
#' @param covariance "prefix" (default) computes the moments and covariance
#'   by cumulative sums. "lmoms.cov" uses the equivalent lmomco calculation.
#'   Set a seed to reproduce the bootstrap fallback (100 resamples).
#' @param maxit Maximum number of iterations for \code{optim} (default 70).
#' @param abstol Nonnegative tolerance for the stationary fit (default 1e-5).
#'   For methods using \code{reltol}, the relative tolerance on the
#'   objective is \code{max(abstol^2, .Machine$double.eps)}. An absolute
#'   cutoff on the objective is inappropriate since it can be negative.
#'
#' @details
#' The equations for the L-moments for LME of the GEVD are
#' \deqn{ \underline{\bf \lambda} - \underline{\bf l} = \underline{\bf 0},}
#' where \eqn{ \underline{\bf \lambda} =(\lambda_1,\; \lambda_2,\; \lambda_3)^t } and \eqn{\underline{\bf l} =(l_1,\; l_2,\; l_3)^t}.
#' Next, we define the generalized L-moments distance (GLD) as;
#' \deqn{(\underline{\bf \lambda} -\underline{\bf l})^t V^{-1} (\underline{\bf \lambda} -\underline{\bf l}),}
#' where \eqn{V} is the variance-covariance matrix of the sample L-moments up to the third order.
#'
#' The observations are centered and divided by their sample standard
#' deviation before generating starting values and fitting the model.
#' The estimates, inverse covariance matrix, log determinant and objective
#' value are returned in the input units. Multiplying all observations by
#' a positive constant \eqn{c} changes the objective by \eqn{3\log(c)}
#' at corresponding parameter values.
#'
#' @return The glme.gev function returns a list containing the following elements:
#' \itemize{
#'  \item para.glme - The estimated parameters of the Generalized Extreme Value distribution.
#'  \item para.lme - The L-moment estimates of the parameters.
#'  \item nllh.glme - The penalized negative log-likelihood of the GLME solution.
#'    Only returned on successful optimization.
#'  \item beta.status - For \code{pen = "beta"}, \code{"adaptive"} or
#'     \code{"fixed"} (if \code{q} is supplied). If the stationary LME
#'     of shape is at least 0.5 and \code{q} is unspecified, this is
#'     \code{"constant"}. A warning indicates that the penalty is then
#'     constant across candidates, even if the optimizer converges.
#'  \item convergence - 0 if the optimization converged, 5 otherwise.
#'  \item pen, pen_pen.choice - The penalization method (and choice) used.
#'  \item p_q - (for beta penalty) The p and q values used.
#'  \item c1_c2, c0_c1_c2 - (for beta penalty) The hyperparameters used.
#'  \item mu_std - (for norm penalty) The mu and std values used.
#'  \item cov.method - "lmoms.cov", "prefix", or "bootstrap" if the original
#'    covariance was not positive definite or was poorly conditioned.
#'   \item beta.outside - TRUE when the fitted shape lies outside an active
#'     beta interval. A finite outside cost can allow this. NA if the
#'     penalty is inactive, is of another type, or estimation failed.
#'  \item pen.weight - Numeric multiplier for the fitted sample.
#'  \item method, sample, spec - Solver, sample statistics and resolved penalty.
#'  \item attempts - Results by starting value when using optim.
#'  \item minima, gridsize - Number of brackets refined and requested grid
#'    size when using the profile solver. See \code{\link{profile.glme}}.
#'  \item covinv.lmom - The inverse of the covariance matrix of the L-moments.
#'  \item lcovdet - The log determinant of the covariance matrix.
#'  \item data - The input data (used by the plot method).
#' }
#' The object has class \code{"glme"}; see \code{\link{GLmom-methods}}.
#'
#' @references
#' Shin, Y., Shin, Y., Park, J. & Park, J.-S. (2026). Generalized method of
#' L-moment estimation for hydrological data.
#' \emph{Hydrological Sciences Journal}, 71(16), 3586-3604.
#' \doi{10.1080/02626667.2026.2729471}
#'
#' @seealso \code{\link{glme.gev11}} for non-stationary GEV estimation,
#'   \code{\link{ma.gev}} for model averaging estimation,
#'   \code{\link{glme.like}} for the objective function,
#'   \code{\link{quagev.NS}} for quantile computation.
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#'
#' @examples
#' # Load example heavy-rainfall data
#' data(haenam)
#' x <- haenam$X1
#'
#' # Estimate GEV parameters using beta penalty (default)
#' result <- glme.gev(x, ntry = 5)
#' print(result$para.glme)
#'
#' # Using Martins-Stedinger penalty
#' result_ms <- glme.gev(x, ntry = 5, pen = "ms")
#' print(result_ms$para.glme)
#' weighted <- glme.gev(x, method="profile", pen.weight="3/n", strict.beta=TRUE)
#' predict(weighted, c(50,100))
#'
#' @export
glme.gev= function(xdat, ntry=5, pen='beta', pen.choice=1,
                   mu= -0.5, std= 0.2, p=6, c1=3, c2=1,
                   c0=0.35, q=NULL, show=FALSE,
                   method="BFGS", maxit=70, abstol=1e-5,
                   covariance=c("prefix", "lmoms.cov"), gridsize=801L,
                   pen.weight=1, strict.beta=FALSE){
  method <- match.arg(method, c("BFGS", "profile", "Nelder-Mead", "L-BFGS-B",
                                "CG", "SANN"))
  covariance <- match.arg(covariance)
  use.profile <- method == "profile"
  if (is.function(pen) && !use.profile)
    stop("Use method = 'profile' for a custom penalty.")
  spec <- .stationary_penalty(pen, pen.choice, mu, std, p, c1, c2, c0, q,
                              pen.weight, strict.beta)
  if (!.scalar_number(abstol) || abstol < 0) stop("Use a nonnegative abstol.")
  if (!.scalar_number(ntry) || ntry < 1 || ntry != floor(ntry))
    stop("ntry must be a positive integer.")
  if (!.scalar_number(maxit) || maxit < 1 || maxit != floor(maxit))
    stop("maxit must be a positive integer.")
  .check_sample(xdat)
  x <- (xdat - mean(xdat)) / sd(xdat)
  if (!use.profile) sinit <- init.glme(x, ntry = ntry)
  P <- .stationary_sample(xdat, covariance)
  original <- function(par) {
    c(P$offset + P$unit * par[1], P$unit * par[2], par[3])
  }
  label <- if (is.function(pen)) "custom" else spec$pen
  z <- list(para.lme = original(P$lme), cov.method = P$covariance,
            covinv.lmom = solve(P$V) / P$unit^2,
            lcovdet = P$logdet + 6 * log(P$unit), method = method,
            sample = P, spec = spec, pen = label, pen_pen.choice = c(label, pen.choice),
            data = xdat, convergence = 0, pen.weight = .spec_weight(spec,P))
  z$control <- list(ntry=ntry,method=method,maxit=maxit,abstol=abstol,
                    covariance=covariance,gridsize=gridsize)
  names(z$para.lme) <- c("mu", "sig", "xi")
  if (label == "beta") {
    z$beta.status <- .beta_status(P$lme[3], q)
    b <- .beta_parameters(P$lme[3], spec$p, q, c0, spec$c1, spec$c2)
    z$p_q <- c(b$p, b$q)
    z$c1_c2 <- c(spec$c1, spec$c2)
    z$c0_c1_c2 <- c(c0, spec$c1, spec$c2)
  } else if (label == "norm") z$mu_std <- c(spec$mu, spec$std)
  if (use.profile) {
    grid <- .conditional_gev(P, .shape_grid(gridsize))
    ans <- .profile_min(P, spec, grid)
    z$para.glme <- ans$para
    z$nllh.glme <- ans$value
    z$minima <- ans$minima
    z$gridsize <- gridsize
    if (show) print(ans)
  } else {
    tol <- max(abstol^2, .Machine$double.eps)
    control <- list(maxit = maxit, ndeps = rep(.Machine$double.eps^(1/3), 3))
    if (method == "L-BFGS-B") {
      control$factr <- tol / .Machine$double.eps
    } else {
      control$abstol <- -Inf
      control$reltol <- tol
    }
    # Keep the original two starts. When possible, use a conditional
    # fit at the penalty mode in place of the last random start.
    mode <- .mode_anchor(P, spec)
    if (ntry >= 3 && length(mode) && abs(mode) < 1) {
      point <- .conditional_gev(P, mode)
      if (is.finite(point$distance))
        sinit[ntry,] <- c((point$mu-P$offset)/P$unit, point$sigma/P$unit, mode)
    }
    inv <- solve(P$V)
    best <- Inf
    z$attempts <- data.frame(start = seq_len(ntry), code = NA_integer_,
                             objective = NA_real_, message = "")
    for (i in seq_len(ntry)) {
      kt <- tryCatch(
        optim(par = sinit[i, ], fn = glme.like, method = method, control = control,
              xdat = x, slmgev = list(lambdas = P$l), covinv = inv,
              lcovdet = P$logdet, mu = spec$mu, std = spec$std, lme = P$lme,
              pen = label, p = spec$p, c1 = spec$c1, c2 = spec$c2, c0 = c0, q = q,
              pen.weight = z$pen.weight, strict.beta = strict.beta),
        error = identity)
      if (inherits(kt, "error")) {
        z$attempts$message[i] <- conditionMessage(kt)
        next
      }
      z$attempts$code[i] <- kt$convergence
      z$attempts$objective[i] <- kt$value + 3 * log(P$unit)
      if (kt$convergence == 0 && is.finite(kt$value) && kt$value < min(best, 1e8) &&
          kt$par[2] > 0 && abs(kt$par[3]) < 1) {
        best <- kt$value
        z$para.glme <- original(kt$par)
        z$nllh.glme <- z$attempts$objective[i]
      }
      if (show) print(z$attempts[i, ])
    }
    if (is.finite(best) && length(mode) && abs(mode) < 1) {
      alt <- .conditional_gev(P,mode)$distance + .cost(mode,P,spec) + P$constant
      if (is.finite(alt) && alt + 1e-6 < z$nllh.glme)
        warning("A better point exists at the penalty mode. Check audit_glme() ",
                "or refit with method = 'profile'.", call.=FALSE)
    }
    if (!is.finite(best)) {
      message("Optimization failed. Returning the L-moment estimates.")
      z$para.glme <- z$para.lme
      z$convergence <- 5
    }
  }
  z$beta.outside <- if (z$convergence == 0)
    .outside_beta(z$para.glme[3],P$lme[3],spec) else NA
  .check_outside(z$beta.outside)
  names(z$para.glme) <- names(z$para.lme)
  class(z) <- "glme"
  z
}


#' GEV parameter estimation with fixed shape parameter
#'
#' @description
#' Estimates GEV location and scale parameters from L-moments while keeping
#' the shape parameter fixed at a user-specified value. Modified from
#' \code{lmomco::pargev()}.
#'
#' @param lmom L-moments object.
#' @param kfix Fixed shape parameter value.
#' @param checklmom Whether to check L-moment validity.
#' @param ... Additional arguments.
#' @return A list with components:
#' \describe{
#'   \item{type}{Character "gev"}
#'   \item{para}{Numeric vector of GEV parameters (xi=location, alpha=scale, kappa=shape)}
#'   \item{source}{Character "pargev"}
#' }
#'
#' @references
#' Hosking, J. R. M. (1990). L-moments: Analysis and estimation of
#' distributions using linear combinations of order statistics.
#' Journal of the Royal Statistical Society, Series B, 52(1), 105-124.
#' \doi{10.1111/j.2517-6161.1990.tb01775.x}
#'
#' @seealso \code{\link{glme.gev}} for GLME estimation,
#'   \code{\link[lmomco]{pargev}} for the original L-moment GEV fitting.
#'
#' @examples
#' data(haenam)
#' lmom <- lmomco::lmoms(haenam$X1, nmom = 3)
#' pargev.kfix(lmom, kfix = -0.1)
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#' @export
pargev.kfix= function (lmom, kfix= 0.1, checklmom = TRUE, ...)
{

  # modified from 'pargev' function in lmomco package

  if (!.scalar_number(kfix) || kfix <= -1)
    stop("The fixed shape must be finite and greater than -1.")
  if (!length(lmom$L1)) lmom <- lmorph(lmom)
  if (checklmom && !are.lmom.valid(lmom)) {
    warning("L-moments are invalid")
    return(NULL)
  }
  f <- .gev_factors(kfix)
  scale <- lmom$L2 / f$factor
  para <- c(lmom$L1 + scale * f$delta, scale, kfix)
  names(para) <- c("xi", "alpha", "kappa")
  list(type = "gev", para = para, source = "pargev")
}
