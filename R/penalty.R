# Penalty (preference) functions for the GEV shape parameter
# Shared by the stationary (glme.gev) and non-stationary (glme.gev11) methods.

# This is the condition used in pk.beta(), evaluated once per fit for reporting.
.inactive_beta_center <- function(center) center >= 0.5

.beta_status <- function(center, q) {
  if (!is.null(q)) return("fixed")
  if (!.inactive_beta_center(center)) return("adaptive")
  warning("The initial shape estimate is at least 0.5. ",
          "The adaptive beta penalty is constant and does not affect ",
          "the minimizer.", call. = FALSE)
  "constant"
}

#' Beta function integrand for penalty calculation
#'
#' @param w Integration variable.
#' @param al Lower bound.
#' @param bl Upper bound.
#' @param p Shape parameter p.
#' @param q Shape parameter q.
#' @return Integrand value.
#' @keywords internal
Befun <- function(w, al=al, bl=bl, p=p, q=q) {
  ((-al+w)^(p-1)) * ((bl-w)^(q-1))
}


#' Martins-Stedinger prior function
#'
#' @description
#' Computes the Martins-Stedinger Beta(6,9) prior probability for the GEV
#' shape parameter on the interval \eqn{[-0.5, 0.5]}.
#'
#' @param para A vector of GEV parameters (location, scale, shape).
#' @param p Shape parameter for beta distribution (default 6).
#' @param q Shape parameter for beta distribution (default 9).
#' @return Prior probability value (scalar).
#'
#' @references
#' Martins, E. S. & Stedinger, J. R. (2000). Generalized maximum-likelihood
#' generalized extreme-value quantile estimators for hydrologic data.
#' Water Resources Research, 36(3), 737-744.
#' \doi{10.1029/1999WR900330}
#'
#' @seealso \code{\link{pk.beta}} for the adaptive beta penalty,
#'   \code{\link{glme.gev}} which uses these penalty functions.
#'
#' @examples
#' # Evaluate MS prior at xi = -0.2
#' MS_pk(para = c(100, 20, -0.2))
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#' @export
MS_pk = function(para=para, p=6, q=9){

  Bef <- function(x) { ((0.5+x)^(p-1)) * ((0.5-x)^(q-1)) }
  Be  <- integrate(Bef, lower=-0.5, upper=0.5)[1]$value

  if( abs(para[3]) < 0.5 ){
    pk.ms <- ((0.5+para[3])^(p-1))*((0.5-para[3])^(q-1))/ Be
  }else if ( abs(para[3]) >= 0.5 ) {
    pk.ms = 1e-20
  }

  pk.ms
}


#' Normal preference function for shape parameter
#'
#' @description
#' Computes a normal distribution-based preference (penalty) function value
#' for the GEV shape parameter. The alias \code{new_pf_norm} is provided
#' for backward compatibility.
#'
#' @param para A vector of GEV parameters.
#' @param mu Mean for normal distribution.
#' @param std Standard deviation for normal distribution.
#' @return Preference function value (scalar).
#'
#' @references
#' Shin, Y., Shin, Y., Park, J. & Park, J.-S. (2026). Generalized method of
#' L-moment estimation for hydrological data.
#' \emph{Hydrological Sciences Journal}, 71(16), 3586-3604.
#' \doi{10.1080/02626667.2026.2729471}
#'
#' @seealso \code{\link{pk.beta}} for the beta penalty,
#'   \code{\link{MS_pk}} for the Martins-Stedinger penalty,
#'   \code{\link{glme.gev}} which uses these penalty functions.
#'
#' @examples
#' # Normal preference with mean=-0.5, sd=0.2 at xi=-0.2
#' pk.norm.stnary(para = c(100, 20, -0.2), mu = -0.5, std = 0.2)
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#' @export
pk.norm.stnary = function(para=NULL, mu=NULL, std=NULL){
  1 + dnorm(para[3], mean= mu, sd=std)
}

#' @rdname pk.norm.stnary
#' @export
new_pf_norm = pk.norm.stnary


#' Beta preference function for the GEV shape parameter
#'
#' @description
#' Computes the data-adaptive Beta preference (penalty) function for the GEV
#' shape parameter, used by both the stationary (\code{\link{glme.gev}}) and
#' the non-stationary (\code{\link{glme.gev11}}) GLME methods (v2.0.0 unified
#' implementation).
#'
#' When \code{q} is \code{NULL} (adaptive mode), the support is
#' \eqn{(\max(-1, \hat\xi - c_0),\; \min(0.3, \hat\xi + c_0))} where
#' \eqn{\hat\xi} is \code{lme.center[3]}, and
#' \eqn{q = p + \min(|\hat\xi| c_1, c_2)} for \eqn{\hat\xi \le -0.05}
#' (otherwise \eqn{q = p}). If the initial shape estimate is at least
#' 0.5, the adaptive penalty is constant at \code{1e-100} for every
#' candidate. The fitting functions warn once in this case.
#' When \code{q} is given (fixed mode), the support
#' is \code{(min.xi, max.xi)}; this mode is used for the fixed literature
#' penalties ("ms", "park", "cannon").
#'
#' \code{pk.beta.stnary} is kept as a backward-compatible alias. Note that
#' since v2.0.0 both names use this unified implementation (the v1.x default
#' hyperparameters \code{c0=0.3, c2=5} changed to \code{c0=0.35, c2=2}, and
#' out-of-support values now return \code{1e-100} instead of \code{1}).
#'
#' @param para A vector of GEV parameters; only \code{para[3]} (shape) is used.
#' @param lme.center L-moment estimates used as the center (adaptive mode).
#' @param p First shape parameter of the beta distribution.
#' @param q Second shape parameter (optional; if provided, fixed mode is used).
#' @param min.xi Lower support limit in fixed mode (default -1).
#' @param max.xi Upper support limit in fixed mode (default 0.5).
#' @param c0 Half-width of the adaptive support (default 0.35).
#' @param c1 Scaling hyperparameter for q (default 10).
#' @param c2 Upper limit hyperparameter for q (default 2).
#' @return A list containing:
#' \describe{
#'   \item{pk.one}{Preference function value (scalar)}
#'   \item{p}{Shape parameter p used}
#'   \item{q}{Shape parameter q used}
#' }
#'
#' @references
#' Shin, Y., Shin, Y., Park, J. & Park, J.-S. (2026). Generalized method of
#' L-moment estimation for hydrological data.
#' \emph{Hydrological Sciences Journal}, 71(16), 3586-3604.
#' \doi{10.1080/02626667.2026.2729471}
#'
#' @seealso \code{\link{pk.norm.stnary}} for the normal penalty,
#'   \code{\link{MS_pk}} for the Martins-Stedinger penalty,
#'   \code{\link{glme.gev}}, \code{\link{glme.gev11}}.
#'
#' @examples
#' # Adaptive beta preference for xi = -0.2 centered at LME xi = -0.15
#' pk.beta(para = c(100, 20, -0.2),
#'         lme.center = c(100, 20, -0.15), p = 6, c1 = 3, c2 = 1)
#'
#' @author Yonggwan Shin, Seokkap Ko, Jihong Park, Yire Shin, Jeong-Soo Park
#' @export
pk.beta = function(para=NULL, lme.center=NULL, p=NULL,
                   q=NULL, min.xi=-1.0, max.xi=0.5,
                   c0=0.35, c1=10, c2=2){

  b <- .beta_parameters(lme.center[3], p, q, c0, c1, c2, min.xi, max.xi)
  list(pk.one = exp(-.beta_cost(para[3], b)), p = b$p, q = b$q)
}

.beta_parameters <- function(center, p, q, c0, c1, c2, lo = -1, hi = 0.5) {
  fixed <- !is.null(q)
  if (!fixed) {
    lo <- max(-1, center - c0)
    hi <- min(0.3, center + c0)
    q <- p + if (center <= -0.05) min(abs(center) * c1, c2) else 0
  }
  active <- fixed || !.inactive_beta_center(center)
  if (active && lo >= hi) stop("Empty beta support. Check c0 and the initial shape.")
  list(p = p, q = q, lo = lo, hi = hi, active = active)
}

.beta_cost <- function(xi, b, strict.beta = FALSE) {
  outside <- if (strict.beta && b$active) Inf else -log(1e-100)
  value <- rep(outside, length(xi))
  inside <- b$active & xi > b$lo & xi < b$hi
  width <- b$hi - b$lo
  if (any(inside)) {
    value[inside] <- log(width) -
      stats::dbeta((xi[inside] - b$lo) / width, b$p, b$q, log = TRUE)
  }
  value
}

.fixed_beta <- function(pen) {
  pq <- switch(pen, ms=c(6,9), park=c(2.5,2.5), cannon=c(2,3.3),
               stop("Unknown beta penalty."))
  list(p=pq[1], q=pq[2], lo=-0.5, hi=0.5, active=TRUE)
}

.beta_spec <- function(center, spec) {
  if (spec$pen != "beta") return(.fixed_beta(spec$pen))
  .beta_parameters(center,spec$p,spec$q,spec$c0,spec$c1,spec$c2)
}

# The finite penalty outside a beta interval can be outweighed by the
# distance term. Separate this from an inactive or absent preference.
.outside_beta <- function(xi, center, spec) {
  if (!is.character(spec$pen) || !spec$pen %in% c("beta","ms","park","cannon"))
    return(NA)
  b <- .beta_spec(center,spec)
  if (!b$active) return(NA)
  xi <= b$lo || xi >= b$hi
}

.check_outside <- function(outside) {
  if (any(outside,na.rm=TRUE))
    warning("A fitted shape is outside active beta support. ",
            "The outside cost is finite. Use strict.beta = TRUE to exclude such shapes.",
            call.=FALSE)
}

# Keep the rule in the fit. Evaluate 3/n at the sample size used for
# each fit, including when a case is omitted. Older fits have no rule.
.pen_weight <- function(pen.weight, n) {
  if (identical(pen.weight, "3/n")) {
    if (!.scalar_number(n) || n < 1) stop("A sample is needed for the 3/n rule.")
    return(3/n)
  }
  if (!.scalar_number(pen.weight) || pen.weight <= 0)
    stop('Use a positive pen.weight or "3/n". Use pen = "no" for an unpenalized fit.')
  unname(pen.weight)
}

.spec_weight <- function(spec, P) {
  if (is.null(spec$pen.weight)) 1 else .pen_weight(spec$pen.weight, P$n)
}

.check_strict <- function(strict.beta, pen) {
  if (!is.logical(strict.beta) || length(strict.beta) != 1L ||
      !is.null(dim(strict.beta)) || is.na(strict.beta))
    stop("strict.beta must be TRUE or FALSE.")
  if (strict.beta && (!is.character(pen) ||
      !tolower(pen) %in% c("beta", "ms", "park", "cannon")))
    stop("strict.beta requires a built-in beta penalty.")
}

# Both the scalar and profile solvers use the same penalty on the log scale.
.penalty_cost <- function(xi, pen, center, p, q, c0, c1, c2, mu, std,
                          strict.beta=FALSE) {
  if (is.function(pen)) {
    cost <- pen(xi)
    if (!is.numeric(cost) || !is.null(dim(cost)) || length(cost) != length(xi) ||
        anyNA(cost) || any(cost == -Inf))
      stop("A custom penalty must return one finite cost or +Inf per shape.")
    return(unname(cost))
  }
  switch(pen,
    no = rep(0, length(xi)),
    cd = ifelse(xi <= -1, 1e6, pmax(0, -xi / (1 + xi))),
    norm = -log1p(dnorm(xi, mu, std)),
    beta = .beta_cost(xi, .beta_parameters(center, p, q, c0, c1, c2), strict.beta),
    ms = , park = , cannon = .beta_cost(xi, .fixed_beta(pen), strict.beta),
    stop("Unknown penalty."))
}

#' @rdname pk.beta
#' @export
pk.beta.stnary = pk.beta


#' Validate and resolve penalty settings
#'
#' @description
#' Normalizes the penalty name (e.g., "Beta" to "beta") and, when
#' \code{pen.choice} is given, resolves the preset hyperparameters:
#' for \code{pen="beta"}, choices 1-6 give (p, c1, c2) =
#' (6,3,1), (6,5,2), (6,7,3), (2,3,0.5), (2,5,1), (2,7,1.5);
#' for \code{pen="norm"}, choices 1-4 give (mu, std) =
#' (-0.5,0.25), (-0.5,0.15), (-0.6,0.25), (-0.6,0.15).
#' See Table 1 and Eq. (15) in Shin et al. (2026) for the beta and normal
#' presets, respectively.
#'
#' @param pen Penalty name (character).
#' @param pen.choice Preset number or NULL.
#' @param p,c1,c2 Beta penalty hyperparameters (used when pen.choice is NULL).
#' @param mu,std Normal penalty hyperparameters (used when pen.choice is NULL).
#' @return A list with elements pen, p, c1, c2, mu, std.
#' @keywords internal
check.penalty = function(pen=NULL,pen.choice=NULL,p=NULL,
                         c1=NULL,c2=NULL,mu=NULL,std=NULL){

  if (!is.character(pen) || length(pen) != 1L || is.na(pen)) {
    stop("pen should be given as a character")}
  if(pen=="Beta" ) pen="beta"  ;  if(pen=="CD") pen="cd"
  if(pen=="MS") pen="ms"       ;  if(pen=="Park") pen="park"
  if(pen=="normal") pen="norm" ;  if(pen=="Cannon") pen="cannon"

  if (!pen %in% c("beta", "norm", "no", "ms", "park", "cannon", "cd"))
    stop("Unknown penalty: ", pen)
  if (!is.null(pen.choice) && !.scalar_number(pen.choice))
    stop("pen.choice must be a single integer or NULL.")
  if(pen=='beta' & is.null(pen.choice)){
    if(is.null(p) | is.null(c1) | is.null(c2)){
      stop("if pen.choice is null, p, c1, c2 should be specified")}
  }
  if(pen=='norm' & is.null(pen.choice)){
    if(is.null(mu) | is.null(std)){
      stop("if pen.choice is null, mu, std should be specified")}
  }

  if(pen=='beta' & !is.null(pen.choice)){
    if(pen.choice %% 1 != 0 | pen.choice < 1 | pen.choice > 6 ){
      stop("pen.choice for beta should be an integer: 1~6")
    }
    pc1c2= matrix(c(6,6,6, 2,2,2, 3,5,7, 3,5,7,
                    1,2,3, 0.5,1,1.5), 6,3, byrow=FALSE)
    p= pc1c2[pen.choice,1]
    c1=pc1c2[pen.choice,2]
    c2=pc1c2[pen.choice,3]
  }
  if(pen=='norm' & !is.null(pen.choice)){
    if(pen.choice %% 1 != 0 | pen.choice < 1 | pen.choice > 4 ){
      stop("pen.choice for norm should be an integer: 1~4")
    }
    mustd= matrix(c(-.5,.25, -.5,.15,
                    -.6,.25, -.6,.15), 4,2, byrow=TRUE)
    mu= mustd[pen.choice,1]
    std=mustd[pen.choice,2]
  }
  if (pen == "beta" && (!.scalar_number(p) || p <= 0 ||
      !.scalar_number(c1) || !.scalar_number(c2) || c1 < 0 || c2 < 0))
    stop("Use p > 0 and finite nonnegative c1 and c2.")
  if (pen == "norm" && (!.scalar_number(mu) || !.scalar_number(std) || std <= 0))
    stop("Use finite mu and positive std.")
  result=list(pen=pen, p=p, c1=c1, c2=c2, mu=mu, std=std)
  return(result)
}


#' Penalty dispatcher (negative log prior)
#'
#' @description
#' Returns the negative log of the preference (prior) function for the
#' selected penalty type. Dispatches to \code{\link{pk.norm.stnary}}
#' ("norm"), the adaptive \code{\link{pk.beta}} ("beta"), the fixed
#' literature beta penalties ("ms": Beta(6,9); "park": Beta(2.5,2.5);
#' "cannon": Beta(2,3.3)), the Coles-Dixon exponential penalty ("cd"),
#' or zero ("no").
#'
#' @param par Parameter vector; only \code{par[3]} (shape) is penalized.
#' @param mu,std Hyperparameters for the normal penalty.
#' @param lme Center (L-moment pre-estimate) for the adaptive beta penalty.
#' @param pen Penalty type.
#' @param p,c0,c1,c2,q Hyperparameters for the beta penalty.
#' @param strict.beta Assign infinite cost outside active beta support.
#' @return Negative log prior value (scalar).
#' @keywords internal
penalty.fun = function(par, mu=NULL, std=NULL, lme=NULL, pen='beta',
                       p=NULL, c0=0.35, c1=NULL, c2=NULL, q=NULL,
                       strict.beta=FALSE){
  if (is.character(pen)) {
    pen <- tolower(pen)
    if (pen == "normal") pen <- "norm"
  }
  .penalty_cost(par[3], pen, lme[3], p, q, c0, c1, c2, mu, std, strict.beta)
}

.scalar_number <- function(x) {
  is.numeric(x) && length(x) == 1L && is.null(dim(x)) && is.finite(x)
}

.check_beta <- function(c0, q) {
  if (!.scalar_number(c0) || c0 <= 0 ||
      (!is.null(q) && (!.scalar_number(q) || q <= 0)))
    stop("Use positive c0 and, if supplied, positive q.")
}
