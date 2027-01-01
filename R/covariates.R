# Equation (20) of Shin, Shin and Park (2025), given fixed slopes and
# constant scale. Let p rescale the ordered residuals to [0,1] and let
# h be xi times the range of their standard Gumbel transforms. The
# standardized transforms are u = -log(1-p+p*exp(-h))/h, with u=p at 0.
# The order stays fixed. The first two equations determine the affine
# transformation of u. Only the equation for L-skewness needs a search.
.gumbel_equations <- function(r,trial=FALSE,details=FALSE) {
  n <- length(r)
  y <- sort(as.double(r))
  span <- y[n] - y[1L]
  if (!is.finite(span) || span <= 0 || length(unique(y)) < 3L)
    stop("At least three distinct finite residuals are needed.")
  p <- (y - y[1L]) / span
  q <- (y[n]-y)/span
  j <- seq_len(n-1L) * 1.0
  w <- (j/n) * ((n-j)/(n-1))
  a <- (2*j-n)/(n-2)
  goal <- 2*log(3)/log(2) - 3
  euler <- 0.57721566490153286
  # Log of a convex combination. Evaluate near the nearer endpoint
  # without forming an inexact value of 1-exp(-abs(h)) at that endpoint.
  transform <- function(h) {
    if (h == 0) return(p)
    v <- if (h < 0) q else p
    back <- if (h < 0) p else q
    t <- abs(h)
    if (t < 0.5) u <- -log1p(v*.exp_delta(-t))/t else {
      j <- back>0
      u <- rep(1,n)
      u[j] <- -log(back[j]+v[j]*exp(-t))/t
    }
    if (h < 0) 1-u else u
  }
  f <- function(h) {
    gap <- w*diff(transform(h))
    sum(a*gap)/sum(gap)-goal
  }
  # L-skewness is a weighted average of increasing spacing indices.
  # As h increases the relative mass of later spacings increases.
  d <- f(0)
  if (abs(d) < 16*.Machine$double.eps) {
    h <- 0
  } else {
    end <- -sign(d)
    # At either limit only the spacing by the extreme tie group survives.
    index <- if (end>0) sum(y<y[n]) else sum(y==y[1L])
    if (d*(a[index]-goal)>=0)
      stop("No finite transformed L-skewness root for these tied extremes.")
    while (d*f(end)>0) {
      end <- 2*end
      if (!is.finite(end)) stop("Cannot bracket the transformed L-skewness equation.")
    }
    h <- stats::uniroot(f, sort(c(0,end)),tol=1e-13,check.conv=TRUE)$root
  }
  u <- transform(h)
  width <- log(2)/sum(w*diff(u))
  z0 <- euler - width*mean(u)
  xi <- h/width
  if (!trial && xi <= -1) stop("The fitted shape has no finite population mean.")
  if (h == 0) {
    sigma <- span/width
    mu <- y[1L] - sigma*z0
  } else if (h < -0.5) {
    sigma <- span * (-xi / -.exp_delta(h)) * exp(xi*(z0+width))
    mu <- y[n] + span * (.exp_delta(xi*(z0+width)) / -.exp_delta(h))
  } else {
    sigma <- span * (xi / -.exp_delta(-h)) * exp(xi*z0)
    mu <- y[1L] - span * (.exp_delta(xi*z0) / -.exp_delta(-h))
  }
  if (!is.finite(mu) || !is.finite(sigma) || sigma <= 0)
    stop("Cannot recover the location and scale at working precision.")
  if (details) return(list(theta=c(mu,sigma,xi),h=h,span=span))
  c(mu,sigma,xi)
}

.eq20_residual <- function(y, mu, sigma, xi, edge=NULL) {
  z <- .reg_transform(y,mu,sigma,xi,edge)
  l <- .sample_l3(z)
  c(l1=l[1L]-0.57721566490153286,l2=l[2L]-log(2),
    t3=l[3L]/l[2L]-(2*log(3)/log(2)-3))
}

# For a scale multiplier s[i] and a trial location m, the centered and
# rescaled responses must have zero location. This is another scalar
# equation. Its search limits follow from L1 < L2 and L1 > 0 for the
# standard Gumbel: the transformed observations must straddle zero.
.scale_root <- function(y, multiplier, details=FALSE) {
  if (any(!is.finite(multiplier) | multiplier<=0))
    stop("The estimated scale multipliers are not positive and finite.")
  low <- min(y)
  span <- diff(range(y))
  if (!is.finite(span) || span<=0) stop("No finite residual scale.")
  u <- (y-low)/span
  solve_at <- function(m) .gumbel_equations((u-m)/multiplier,trial=TRUE)
  shift <- function(m) solve_at(m)[1L]
  m <- stats::uniroot(shift,c(0,1),tol=1e-13,check.conv=TRUE)$root
  .scale_at_root(u,m,multiplier,low,span,details)
}

# Recover the same endpoint information at any proposed location.
.scale_at_root <- function(u,m,multiplier,low,span,details=TRUE) {
  r <- (u-m)/multiplier
  root <- .gumbel_equations(r,details=TRUE)
  b <- root$theta
  theta <- c(low+m*span,b[2L]*span,b[3L])
  if (!details) return(theta)
  edge <- NULL
  t <- abs(root$h)
  if (t>8) {
    j <- which.max(sign(root$h)*r)
    # The distance for the constant-scale problem is measured in r.
    # Convert it back at this row, including its relative scale.
    edge <- list(row=j,log.gap=log(span)+log(multiplier[j])+log(root$span)-
                   t-log(-.exp_delta(-t)))
    theta[1L] <- low+(m+multiplier[j]*b[1L])*span
  }
  list(theta=theta,endpoint=edge)
}

# A design stores the training terms (including the prediction calls
# for bases), factor levels and contrasts. Centering protects calendar
# year designs and does not change the reported coefficient scale.
.gev_design <- function(formula,data,response,location) {
  if (!inherits(formula,"formula") || length(formula)!=(if (location) 3L else 2L))
    stop("Use a response formula for location and a one-sided formula for log scale.")
  spec <- stats::terms(formula,data=data)
  if (attr(spec,"intercept")!=1L || length(attr(spec,"offset")) ||
      !all(all.vars(spec)%in%names(data)) ||
      response %in% all.vars(stats::delete.response(spec)))
    stop("Use an intercept, predictors in data, and no offset or response on the right.")
  frame <- stats::model.frame(spec,data=data,na.action=stats::na.fail,drop.unused.levels=TRUE)
  tt <- attr(frame,"terms")
  X <- stats::model.matrix(tt,frame)
  if (nrow(X)!=nrow(data) || !ncol(X) || any(!is.finite(X)) ||
      !all(X[,1L]==1) || anyDuplicated(colnames(X))) stop("Invalid regression design.")
  if (nrow(X)<ncol(X)+2L) stop("Too few observations for the number of coefficients.")
  if (location) frame <- frame[-1L]
  lev <- lapply(frame,function(x) {
    if (is.factor(x)) levels(x) else if (is.character(x)) levels(factor(x))
  })
  center <- numeric()
  scales <- numeric()
  if (ncol(X)>1L) {
    center <- colMeans(X[,-1L,drop=FALSE])
    B <- sweep(X[,-1L,drop=FALSE],2,center)
    scales <- sqrt(colSums(B^2)/(nrow(B)-1))
    if (any(!is.finite(scales) | scales<=0))
      stop("Constant or invalid predictor in regression design.")
    X[,-1L] <- sweep(B,2,scales,"/")
    if (qr(X)$rank<ncol(X)) stop("Rank-deficient regression design.")
  }
  design <- list(X=X,center=center,scales=scales,terms=.training_terms(tt,data),
       xlevels=Filter(Negate(is.null),lev),contrasts=attr(X,"contrasts"))
  .check_prediction_rows(design,data)
  design
}

.design_at <- function(design,newdata) {
  if (is.null(newdata)) return(design$X)
  tt <- design$terms
  if (!is.data.frame(newdata) || !nrow(newdata) || anyDuplicated(names(newdata)) ||
      !all(all.vars(tt)%in%names(newdata)))
    stop("newdata must be a nonempty data frame containing all predictors.")
  fr <- stats::model.frame(tt,newdata,na.action=stats::na.fail,xlev=design$xlevels)
  X <- stats::model.matrix(tt,fr,contrasts.arg=design$contrasts)
  if (!identical(colnames(X),colnames(design$X)) || nrow(X)!=nrow(newdata) ||
      any(!is.finite(X))) stop("Incompatible or non-finite prediction design.")
  if (ncol(X)>1L)
    X[,-1L] <- sweep(sweep(X[,-1L,drop=FALSE],2,design$center),2,design$scales,"/")
  X
}

.unscale_coef <- function(b,design) {
  slopes <- b[-1L]/design$scales
  stats::setNames(c(b[1L]-sum(slopes*design$center),slopes),colnames(design$X))
}

# Only the slopes enter the second stage. Never infer these slopes from
# a completed LME, which may itself have no admissible solution.
.regression_slopes <- function(y,X,S,init.rob,k.max) {
  y0 <- mean(y)
  unit <- sd(y)
  v <- (y-y0)/unit
  pre <- stats::lm.fit(X,v)
  if (max(abs(pre$residuals)) <= 100*.Machine$double.eps*max(abs(v)))
    stop("The design fits the response exactly. No residual scale is available.")
  if (init.rob) {
    # Additional S refinements can be needed in smaller training sets.
    pre <- robustbase::lmrob.fit(X,v,control=robustbase::lmrob.control(k.max=k.max))
    if (!isTRUE(pre$converged)) stop("Robust location regression did not converge.")
  }
  b <- unname(pre$coefficients)
  if (any(!is.finite(b))) stop("Invalid location regression coefficients.")
  partial <- v-drop(X[,-1L,drop=FALSE]%*%b[-1L])
  h <- numeric()
  if (ncol(S)>1L) {
    logs <- .log_abs_residual(partial-b[1L],v,max(abs(y))/unit)
    h <- unname(stats::lm.fit(S,logs)$coefficients[-1L])
  }
  if (any(!is.finite(h))) stop("Invalid log-scale regression.")
  list(center=y0,unit=unit,partial=partial,b=b,h=h,
       a=drop(S[,-1L,drop=FALSE]%*%h))
}

.fit_design <- function(y,X,S,init.rob,k.max,slopes=NULL) {
  if (ncol(X)==1L && ncol(S)==1L) {
    y0 <- mean(y)
    unit <- sd(y)
    theta <- .lme_start(.sample_l3((y-y0)/unit))
    return(list(mu=y0+unit*theta[1L],logscale=log(unit*theta[2L]),xi=theta[3L],
                equations=NULL))
  }
  if (is.null(slopes)) slopes <- .regression_slopes(y,X,S,init.rob,k.max)
  b <- slopes$b
  h <- slopes$h
  y0 <- slopes$center
  unit <- slopes$unit
  edge <- NULL
  if (!length(h)) {
    root <- .gumbel_equations(slopes$partial,details=TRUE)
    theta <- root$theta
    t <- abs(root$h)
    if (t>8) {
      j <- which.max(sign(root$h)*slopes$partial)
      edge <- .endpoint_record(y,X,j,log(unit)+log(root$span)-t-log(-.exp_delta(-t)))
    }
  } else {
    root <- .scale_root(slopes$partial,exp(slopes$a),details=TRUE)
    theta <- root$theta
    if (!is.null(root$endpoint))
      edge <- .endpoint_record(y,X,root$endpoint$row,log(unit)+root$endpoint$log.gap,S)
  }
  .check_regression_root(y,X,S,c(y0+unit*theta[1L],unit*b[-1L]),
                         c(log(unit*theta[2L]),h),theta[3L],edge)
}

.check_regression_root <- function(y,X,S,bm,bs,xi,edge) {
  mu <- drop(X%*%bm)
  sigma <- exp(drop(S%*%bs))
  if (any(!is.finite(c(bm,bs,mu,sigma))) || any(sigma<=0))
    stop("Invalid coefficients on the original data scale.")
  err <- .eq20_residual(y,mu,sigma,xi,.endpoint_at(edge,X,bm,S,bs,xi,sigma))
  if (any(!is.finite(err)) || max(abs(err))>1e-8)
    stop("The three transformed L-moment equations could not be verified.")
  list(mu=bm,logscale=bs,xi=xi,equations=err,endpoint=edge)
}

.parameters_at <- function(object,newdata) {
  X <- .design_at(object$location.design,newdata)
  S <- .design_at(object$scale.design,newdata)
  mu <- drop(X%*%object$scaled$mu)
  sigma <- exp(drop(S%*%object$scaled$logscale))
  if (any(!is.finite(c(mu,sigma))) || any(sigma<=0))
    stop("Invalid location or scale at requested covariates.")
  list(mu=unname(mu),sigma=unname(sigma),xi=object$xi,
       endpoint=.endpoint_at(object$scaled$endpoint,X,object$scaled$mu,
                             S,object$scaled$logscale,object$xi,sigma))
}

#' L-moment fit of a GEV with covariates
#'
#' @param formula Two-sided location formula with an intercept and one
#'   numeric response column. The predictors must be in the data frame.
#' @param data Data frame of complete observations. No rows are dropped.
#' @param init.rob Use robust MM regression to estimate the location slopes.
#'   A failed robust fit raises an error. If FALSE, use least squares.
#'   Set a seed for reproducible robust fitting.
#' @param k.max Positive integer giving the maximum number of S-estimate
#'   refinement steps in the robust fit. If the initial S-estimate
#'   fails to converge, a larger value can be tried with the same seed.
#'   This does not change the convergence tolerance.
#'
#' @param log.scale A one-sided formula for log scale. The default
#'   \code{~1} specifies constant scale. A different set of predictors
#'   can be specified for each regression.
#' @details
#' For both formulas, the fitted terms retain training values for
#' \code{scale}, \code{poly} and bases with a prediction method. Within
#' predictor expressions such as \code{I(t - mean(t))}, the functions
#' \code{mean}, \code{sd}, \code{median}, \code{min}, \code{max}, \code{var},
#' \code{sum}, \code{IQR}, \code{mad} and \code{quantile} from base R or
#' the stats package must return one finite number. The training value is
#' then used for new rows. The design is checked on individual training
#' rows when a transformation is used. This check cannot detect every
#' dependence on other rows in user-defined functions. Derive lagged or
#' ranked predictors explicitly from information available at prediction time.
#'
#' With covariates, location slopes are held at their regression estimates.
#' If the scale varies, the log absolute residuals from that regression
#' are regressed on the log-scale predictors by least squares.
#' Residuals indistinguishable from zero at working precision preclude
#' this step. The roundoff check accounts for the magnitude of the
#' original data before centering. Scale slopes are then held fixed.
#'
#' For constant scale, subtract the location slope terms, order the
#' residuals and rescale them to \eqn{p} in [0,1]. Write \eqn{h} for the shape times the range of
#' the Gumbel transforms. The transforms rescaled to [0,1] are
#' \eqn{-\log(1-p+p \exp(-h))/h}, with limit \eqn{p} at zero. The
#' transformed L-skewness equation determines \eqn{h}. Matching the first
#' two L-moments gives the remaining constants. The three equations in
#' Shin et al. (2025, equation 20) are checked on the original scale.
#' The maximum absolute residual must be at most \eqn{10^{-8}}. An
#' unbracketed root, an invalid endpoint or a failed check raises an
#' error. The shape uses the Hosking sign and must exceed -1.
#'
#' The search uses the limiting L-skewness for tied extremes. When
#' \eqn{|h|>8}, \code{scaled$endpoint} stores the limiting row, response,
#' standardized predictors and the natural logarithm of the distance
#' from that observation to the endpoint in the input units. For
#' a constant scale and residual range \eqn{D}, the distance is
#' \eqn{D / (\exp(|h|)-1)}. With varying scale, use the range of the
#' residuals divided by their relative scales, and multiply the distance
#' by the relative scale at the limiting row. The endpoint at a new row
#' changes by the change in location plus the change in scale divided by
#' the shape.
#' Keep the fitted object for support checks and tail probabilities.
#' Rounded coefficients alone may lose this distance.
#'
#' For varying scale, subtract a trial location intercept from the
#' detrended values and divide by the relative scales. The constant
#' scale equations must then yield location zero. A second scalar
#' search brackets the intercept by the detrended data range. The
#' returned solution is checked, without assuming uniqueness.
#'
#' The intercept-only model uses ordinary stationary GEV L-moments as
#' in Table 6. It does not match transformed Gumbel moments. Use
#' \code{\link{lme.gev11}} for the GEV11 algorithm with the modified
#' WLS starting estimates. These can give different slopes from the
#' covariate algorithm of Section 6.1 implemented here.
#' @return An object of class \code{lmegev}. The vector \code{location}
#'   has the location coefficients and \code{log.scale} the log-scale
#'   coefficients. The scale \code{sigma} is a scalar for a constant
#'   scale or a vector of fitted scales. The shape \code{xi} is constant.
#'   The vector \code{equations} contains the three residuals
#'   for a regression fit. Use \code{coef()} for all coefficients,
#'   \code{\link{predict.lmegev}} for return levels, and
#'   \code{\link{gev_support}} to check observations.
#' @references
#' Shin Y, Shin Y, Park JS (2025). Building nonstationary extreme value
#' model using L-moments. Journal of the Korean Statistical Society,
#' 54, 947-970. \doi{10.1007/s42952-025-00325-3}.
#' @examples
#' data(fremantle, package = "ismev")
#' d <- transform(fremantle, t = Year - 1896)
#' set.seed(21)
#' fit <- lme.gev(SeaLevel ~ t + SOI, data = d)
#' coef(fit)
#' predict(fit, c(20, 100), newdata = data.frame(t=93, SOI=c(-1,0,1)))
#' varying <- lme.gev(SeaLevel ~ t + SOI, d, log.scale = ~ SOI)
#' head(gev_support(varying))
#' @export
lme.gev <- function(formula,data,init.rob=TRUE,log.scale=~1,k.max=2000L) {
  if (missing(log.scale)) log.scale <- stats::as.formula("~1",env=baseenv())
  z <- .regression_design(formula,data,log.scale,init.rob,k.max)
  .lme_design_fit(z$y,z$loc,z$scl,init.rob,as.integer(k.max),z$response,match.call())
}

.regression_design <- function(formula,data,log.scale,init.rob,k.max) {
  if (!inherits(formula,"formula") || length(formula)!=3L ||
      !is.symbol(formula[[2L]]) || !is.data.frame(data) || anyDuplicated(names(data)))
    stop("Supply a location formula with a response column and a data frame.")
  if (!is.logical(init.rob) || length(init.rob)!=1L || is.na(init.rob) ||
      !is.null(dim(init.rob))) stop("init.rob must be TRUE or FALSE.")
  if (!is.numeric(k.max) || length(k.max)!=1L || !is.null(dim(k.max)) ||
      !is.finite(k.max) || k.max<1 || k.max>.Machine$integer.max || k.max!=floor(k.max))
    stop("k.max must be a positive integer.")
  k.max <- as.integer(k.max)
  response <- as.character(formula[[2L]])
  y <- data[[response]]
  .check_sample(y)
  loc <- .gev_design(formula,data,response,TRUE)
  scl <- .gev_design(log.scale,data,response,FALSE)
  list(y=y,loc=loc,scl=scl,response=response)
}

# Fixed-design refits use the same design, contrasts and basis as the
# original observations. No model call is evaluated in the user's workspace.
.lme_design_fit <- function(y,loc,scl,init.rob,k.max,response,call) {
  b <- .fit_design(y,loc$X,scl$X,init.rob,k.max)
  .design_object(b,y,loc,scl,init.rob,k.max,response,call)
}

.design_object <- function(b,y,loc,scl,init.rob,k.max,response,call) {
  mu <- .unscale_coef(b$mu,loc)
  ls <- .unscale_coef(b$logscale,scl)
  if (any(!is.finite(c(mu,ls)))) stop("Invalid coefficients on the original design.")
  sig <- if (length(ls)==1L) exp(unname(ls)) else exp(drop(scl$X%*%b$logscale))
  cf <- c(stats::setNames(mu,paste0("mu.",names(mu))),
          if (length(ls)==1L) c(sigma=sig) else
            stats::setNames(ls,paste0("log.sigma.",names(ls))),xi=b$xi)
  structure(list(call=call,coefficients=cf,location=mu,log.scale=ls,
                 sigma=sig,xi=b$xi,equations=b$equations,
                 location.design=loc,scale.design=scl,scaled=b,
                 data=y,response=response,init.rob=init.rob,k.max=k.max),class="lmegev")
}

#' Return levels for a fitted GEV location regression
#'
#' @param object A fit from \code{\link{lme.gev}}.
#' @param return.period Return periods greater than one, in blocks.
#' @param newdata Data frame of predictor values, or NULL for the observed design.
#' @param ... Reserved for other methods.
#' @return A numeric matrix with one row per design row and one column
#'   per return period. Each value is conditional on the given covariates.
#' @export
predict.lmegev <- function(object,return.period=100,newdata=NULL,...) {
  if (length(list(...))) stop("Unused argument to predict.lmegev().")
  period <- .period(return.period)
  q <- .parameters_at(object,newdata)
  ans <- q$mu + outer(q$sigma,.return_level(c(0,1,q$xi),period))
  if (!is.null(q$endpoint)) {
    g <- -log(-log1p(-1/period))
    for (j in which(q$xi*g>8))
      ans[,j] <- .endpoint_quantile(q$endpoint,g[j],q$sigma,q$xi)
  }
  dimnames(ans) <- list(if (is.null(newdata)) rownames(object$location.design$X) else rownames(newdata),
                        as.character(period))
  ans
}

#' @rdname lme.gev
#' @param x A fitted location regression.
#' @param ... Reserved for other methods.
#' @export
print.lmegev <- function(x,...) {
  cat("L-moment fit of a GEV with constant shape\n")
  print(x$coefficients)
  if (!is.null(x$equations))
    cat("Largest absolute equation residual:",format(max(abs(x$equations))),"\n")
  .print_endpoint(x)
  invisible(x)
}
