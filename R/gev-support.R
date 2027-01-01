#' Check observations against a fitted GEV distribution
#'
#' Check an observed or held-out response before using standard Gumbel
#' residuals. Endpoints are open. Records outside the support are retained
#' and have a missing transform. No values are clipped.
#'
#' @details A regression with constant or varying scale can retain the log
#'   distance to a finite endpoint. The GEV11 scalar and support solvers
#'   also use this information when available.
#'   The printed endpoint may then round to the observed value.
#'   Use \code{inside} for membership. Comparisons with \code{lower} or
#'   \code{upper} alone can give a different result after rounding.
#' @param object A single fit in the \code{fits} list from
#'   \code{\link{gev_regression}} is accepted. A single GEV fitted by \code{\link{lme.gev}},
#'   \code{\link{glme.gev}}, \code{\link{lme.gev11}} or
#'   \code{\link{glme.gev11}}. A weighted mean of quantiles does not
#'   generally have a single GEV parameter vector.
#' @param xdat Observations to assess. By default the training observations
#'   are used. With \code{newdata}, the response can be given as a column
#'   of the same name as in the location formula. For covariate models,
#'   omitting newdata evaluates xdat on the training design. No design
#'   is required for a stationary fit.
#' @param newdata Data frame for \code{lme.gev}, with one row per observation.
#' @param time Time indices for a GEV11 fit. Specify both \code{time}
#'   and \code{xdat} to check held-out observations.
#' @return A data frame with the observation number, value, location,
#'   scale, shape, support endpoints, membership indicator and standard
#'   Gumbel transform. A support violation can be caused by sampling
#'   variation and is not a test for excluding an observation.
#' @examples
#' data(fremantle, package = "ismev")
#' d <- transform(fremantle, t = Year - 1896)
#' set.seed(21)
#' fit <- lme.gev(SeaLevel ~ t + SOI, d[d$Year != 1909, ])
#' gev_support(fit, newdata = d[d$Year == 1909, ])
#' @export
gev_support <- function(object,xdat=NULL,newdata=NULL,time=NULL) {
  stationary <- inherits(object,"glme")
  location <- inherits(object,"lmegev")
  trend <- inherits(object,"lme11") || inherits(object,"glme11")
  if (!stationary && !location && !trend)
    stop("A fitted single GEV distribution is required.")
  .fitted_ok(object)
  if (!location && !is.null(newdata)) stop("newdata requires an lme.gev fit.")
  if (!trend && !is.null(time)) stop("time requires a GEV11 fit.")
  if (trend && xor(is.null(time),is.null(xdat)))
    stop("Use xdat and time together for a new GEV11 sample.")
  if (!is.null(newdata)) {
    if (is.null(xdat)) {
      if (!is.data.frame(newdata) || !object$response %in% names(newdata))
        stop("Supply xdat or include the response in newdata.")
      xdat <- newdata[[object$response]]
    }
  } else if (is.null(xdat)) xdat <- object$data
  if (!is.numeric(xdat) || !is.null(dim(xdat)) || !length(xdat) || any(!is.finite(xdat)))
    stop("Supply a nonempty vector of finite observations.")
  n <- length(xdat)
  edge <- NULL
  if (location) {
    param <- .parameters_at(object,newdata)
    edge <- param$endpoint
    mu <- param$mu
    scale <- param$sigma
    xi <- param$xi
    if (is.null(newdata) && length(object$location)==1L &&
        length(object$log.scale)==1L) {
      mu <- rep(mu[1L],n)
      scale <- scale[1L]
    }
  } else if (stationary) {
    theta <- unname(object$para.glme)
    mu <- rep(theta[1L],n)
    scale <- theta[2L]
    xi <- theta[3L]
  } else {
    theta <- unname(if (inherits(object,"lme11")) object$lme.gev11 else object$para.glme)
    if (is.null(time)) time <- object$time
    if (!is.numeric(time) || !is.null(dim(time)) || length(time)!=n || any(!is.finite(time)))
      stop("Supply one finite time per observation.")
    mu <- theta[1L]+theta[2L]*time
    scale <- exp(theta[3L]+theta[4L]*time)
    xi <- theta[5L]
    edge <- .trend_endpoint(object$endpoint,time,theta)
  }
  if (length(mu)!=n) stop("Supply one design row per observation.")
  if (any(!is.finite(c(mu,scale,xi))) || any(scale<=0))
    stop("Invalid parameters at the requested design.")
  lower <- if (xi<0) mu+scale/xi else rep(-Inf,n)
  upper <- if (xi>0) mu+scale/xi else rep(Inf,n)
  inside <- xdat>lower & xdat<upper
  z <- rep(NA_real_,n)
  d <- (xdat-mu)/scale
  if (!is.null(edge)) {
    end <- .endpoint_value(edge,xi)
    if (xi>0) upper <- end else lower <- end
    z <- .endpoint_transform(edge,xdat,scale,xi)
    inside <- !is.na(z)
  } else if (xi==0) z <- d else {
    j <- inside & xi*d<1
    z[j] <- -log1p(-xi*d[j])/xi
    # Recover distances very near a finite endpoint without replacing
    # observations by the endpoint or using the result outside support.
    j <- inside & !j
    if (any(j)) {
      endpoint <- if (xi>0) upper else lower
      z[j] <- -(log(abs(endpoint[j]-xdat[j]))+log(abs(xi))-
                   log(rep_len(scale,n)[j]))/xi
    }
  }
  if (any(inside & !is.finite(z))) stop("Non-finite transform within fitted support.")
  data.frame(index=seq_len(n),observed=unname(xdat),mu=unname(mu),sigma=unname(scale),
             xi=unname(xi),lower=unname(lower),upper=unname(upper),
             inside=unname(inside),gumbel=unname(z),row.names=NULL)
}
