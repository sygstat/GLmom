# The initial shape for an adaptive penalty is computed before solving
# the transformed equations. Relative scales omit their common intercept.
.reg_start <- function(slopes) {
  r <- (slopes$partial-slopes$b[1L])/exp(slopes$a)
  if (any(!is.finite(r))) stop("Invalid relative scales in the initial fit.")
  b <- .lme_start(.sample_l3(r))
  if (b[2L]<=0) stop("Invalid preliminary scale.")
  c(slopes$center+slopes$unit*(slopes$b[1L]+b[1L]),
    log(slopes$unit)+log(b[2L]),b[3L])
}

# Work conditionally on the two sets of regression slopes. In particular,
# the penalty changes neither fitted slope nor the order of design rows.
.reg_penalized <- function(y,loc,scl,r,initial,spec,control,moments) {
  if (inherits(initial,"error")) stop(initial)
  bm <- r$unit*r$b[-1L]
  offset <- drop(loc$X[,-1L,drop=FALSE]%*%bm)
  P <- .support_data(y,offset,r$a,initial,spec)
  warm <- if (!inherits(moments,"error"))
    .moment_start(P,c(moments$mu[1L],moments$logscale[1L],moments$xi),moments$endpoint)
  sol <- .support_min(P,control$ntry,control$ftol,warm=warm)
  if (sol$convergence!=0L) stop("No converged solution for this penalty.")
  th <- sol$theta
  m <- c(th[1L],bm)
  h <- c(th[2L],r$h)
  mu <- drop(loc$X%*%m)
  sigma <- exp(drop(scl$X%*%h))
  if (any(!is.finite(c(mu,sigma))) || any(sigma<=0))
    stop("Invalid fitted location or scale.")
  k <- th[3L]
  edge <- sol$endpoint
  if (!is.null(edge))
    edge <- .endpoint_record(y,loc$X,edge$row,edge$log.gap,scl$X)
  z <- .reg_transform(y,mu,sigma,k,.endpoint_at(edge,loc$X,m,scl$X,h,k,sigma))
  # Check the returned parameters on the original data using the general
  # sample L-moment implementation and the scalar penalty function.
  e <- lmomco::TLmoms(z,nmom=3)$lambdas-P$target
  penalty <- P$weight*.penalty_cost(k,spec$pen,initial[3L],spec$p,spec$q,
                    spec$c0,spec$c1,spec$c2,spec$mu,spec$std,spec$strict.beta)
  objective <- .5*sum(e*(P$precision%*%e))+P$constant+penalty
  if (!is.finite(objective) || abs(objective-sol$nllh.glme)>1e-7*(1+abs(objective)))
    stop("The original-scale criterion could not be verified.")
  if (spec$pen=="beta") .beta_status(initial[3L],spec$q)
  .check_outside(.outside_beta(k,initial[3L],spec))
  list(mu=m,logscale=h,xi=k,equations=NULL,endpoint=edge,objective=unname(objective),
       initial.shape=initial[3L],weight=P$weight,penalty=unname(penalty))
}

# A supplied trend is on the original model-matrix scale. Translate
# it to the training design once, including any contrast columns.
.fixed_slopes <- function(z,slopes) {
  if (!is.list(slopes) || !length(slopes) || is.data.frame(slopes) ||
      is.null(names(slopes)) || anyDuplicated(names(slopes)) ||
      !all(names(slopes) %in% c("location","log.scale")))
    stop("Supply a named list of location and log.scale slopes.")
  take <- function(design,part) {
    id <- colnames(design$X)[-1L]
    x <- slopes[[part]]
    if (!length(id) && is.null(x)) return(numeric())
    if (!is.numeric(x) || !is.null(dim(x)) || length(x)!=length(id) ||
        anyDuplicated(names(x)) || !setequal(names(x),id) || any(!is.finite(x)))
      stop("Specify one finite ",part," slope for each non-intercept column: ",
           paste(id,collapse=", "),".")
    unname(x[id]*design$scales)
  }
  y0 <- mean(z$y)
  unit <- sd(z$y)
  bm <- take(z$loc,"location")/unit
  h <- take(z$scl,"log.scale")
  partial <- (z$y-y0)/unit-drop(z$loc$X[,-1L,drop=FALSE]%*%bm)
  a <- drop(z$scl$X[,-1L,drop=FALSE]%*%h)
  if (any(!is.finite(c(partial,a))) || any(!is.finite(exp(a)) | exp(a)==0))
    stop("Invalid residuals or relative scales at the supplied slopes.")
  list(center=y0,unit=unit,partial=partial,b=c(mean(partial),bm),h=h,a=a)
}

# The labels are also keys in bootstrap and validation output. A shape
# average is a quantile function and has no single vector of coefficients.
.reg_specs <- function(pen,average,ns=TRUE) {
  if (is.null(pen) && is.null(average))
    stop("Specify at least one penalty or 'no', or supply an average.")
  s <- if (!is.null(pen)) .settings(NULL,pen,ns=ns) else list()
  if (is.null(average)) return(s)
  id <- names(average)
  if (!is.list(average) || is.data.frame(average) || !length(average) ||
      is.null(id) || anyNA(id) || any(!nzchar(id)) || anyDuplicated(c(names(s),id)))
    stop("Supply a named list of averages with distinct method labels.")
  a <- lapply(average,function(x) {
    if (!is.list(x) || is.data.frame(x) || is.null(x[["shape"]]) ||
        anyDuplicated(names(x)) || !all(names(x) %in% c("shape","trim","aic")))
      stop("Each average requires shape and accepts only trim and aic in addition.")
    .check_ma_grid(x$shape)
    trim <- if (is.null(x$trim)) 0L else x$trim
    if (!.scalar_number(trim) || trim<0 || trim!=floor(trim) || trim>.Machine$integer.max)
      stop("Use a nonnegative integer trim.")
    rule <- if (is.null(x$aic)) "legacy" else x$aic
    if (!is.character(rule) || length(rule)!=1L || !rule %in% c("legacy","smooth"))
      stop("Use 'legacy' or 'smooth' for aic.")
    structure(list(shape=as.numeric(x$shape),trim=as.integer(trim),aic=rule),
              class="gevma_spec")
  })
  c(s,a)
}

.reg_group <- function(z,specs,control,call) {
  y <- z$y
  X <- z$loc$X
  S <- z$scl$X
  if (ncol(X)==1L && ncol(S)==1L)
    stop("Use glme.gev() for stationary estimation or specify a predictor.")
  .check_sample(y)
  r <- .select_slopes(z,control$slopes,control$init.rob,control$k.max)
  initial <- if (any(vapply(specs,function(s)!is.null(s$pen) && s$pen!="no",TRUE)))
    tryCatch(.reg_start(r),error=identity)
  if (any(!vapply(specs,inherits,TRUE,what="gevma_spec")))
    moments <- tryCatch(.fit_design(y,X,S,control$init.rob,control$k.max,r),error=identity)
  fit <- function(s) {
    if (inherits(s,"gevma_spec")) {
      mc <- list(shape=s$shape,trim=s$trim,init.rob=control$init.rob,
                 k.max=control$k.max,slopes=control$slopes,aic=s$aic)
      return(.fit_ma_reg(z,mc,call,r))
    }
    b <- if(s$pen=="no") moments else
      .reg_penalized(y,z$loc,z$scl,r,initial,s,control,moments)
    if (inherits(b,"error")) stop(b)
    m <- .design_object(b,y,z$loc,z$scl,control$init.rob,control$k.max,z$response,call)
    m$spec <- s
    m$control <- control
    if (s$pen!="no") {
      m$objective <- b$objective
      m$initial.shape <- b$initial.shape
      m$pen.weight <- b$weight
      class(m) <- c("glmegev","lmegev")
    }
    m
  }
  out <- lapply(specs,function(s)tryCatch(fit(s),error=identity))
  fail <- vapply(out,inherits,TRUE,what="error")
  info <- data.frame(method=names(specs),ok=!fail,
       detail=vapply(out,function(z) if(inherits(z,"error")) conditionMessage(z) else "",""),
       row.names=NULL,stringsAsFactors=FALSE)
  if(all(fail)) stop(paste(paste(info$method,info$detail),collapse=" / "))
  if(any(fail)) warning("Some fits failed. See status for ",paste(info$method[fail],collapse=", "),
                         ".",call.=FALSE)
  out[fail] <- list(NULL)
  structure(list(fits=out,status=info,design=z,settings=specs,control=control,call=call),
            class="gevreg")
}

#' Matched regression fits for the GEV distribution
#' @export
gev_regression <- function(formula,data,log.scale=~1,pen=c("no","ms"),
                           init.rob=TRUE,k.max=2000L,ntry=5L,ftol=1e-6,
                           slopes=NULL,average=NULL) {
  .gev11_controls(ntry,ftol)
  specs <- .reg_specs(pen,average)
  if (missing(log.scale)) log.scale <- stats::as.formula("~1",env=baseenv())
  .fit_regression(formula,data,log.scale,specs,init.rob,k.max,ntry,ftol,match.call(),slopes)
}

# Direct fitting and validation share a single design and fitting path.
.fit_regression <- function(formula,data,log.scale,specs,init.rob,k.max,ntry,ftol,call,
                            slopes=NULL) {
  z <- .regression_design(formula,data,log.scale,init.rob,k.max)
  control <- list(init.rob=init.rob,k.max=as.integer(k.max),ntry=ntry,ftol=ftol)
  if (!is.null(slopes)) control$slopes <- slopes
  .reg_group(z,specs,control,call)
}

#' @export
print.glmegev <- function(x,...) {
  cat("Generalized L-moment GEV regression with",x$spec$pen,"penalty\n")
  print(x$coefficients)
  .print_endpoint(x)
  invisible(x)
}

#' @export
coef.gevreg <- function(object,...) {
  if (length(list(...))) stop("Unused arguments.")
  if (any(vapply(object$settings,inherits,TRUE,what="gevma_spec")))
    return(lapply(object$fits,function(x) {
      if (inherits(x,"gevma")) return(x[c("location","log.scale","candidates")])
      x$coefficients
    }))
  template <- object$fits[[which(object$status$ok)[1L]]]$coefficients
  t(vapply(object$fits,function(x) if(is.null(x)) template*NA_real_ else
    x$coefficients,template))
}

#' @export
print.gevreg <- function(x,...) {
  cat("GEV regressions with common slopes\n")
  print(stats::coef(x))
  if (any(!x$status$ok)) print(x$status[!x$status$ok,,drop=FALSE],row.names=FALSE)
  invisible(x)
}

#' @export
predict.gevreg <- function(object,return.period=100,newdata=NULL,...) {
  if (length(list(...))) stop("Unused arguments.")
  first <- object$fits[[which(object$status$ok)[1L]]]
  q <- stats::predict(first,return.period=return.period,newdata=newdata)
  ans <- array(NA_real_,dim=c(dim(q),length(object$fits)),
               dimnames=c(dimnames(q),list(method=names(object$fits))))
  for(i in which(object$status$ok))
    ans[,,i] <- stats::predict(object$fits[[i]],return.period=return.period,newdata=newdata)
  ans
}
