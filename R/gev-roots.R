# Search only within retained intervals. A skipped cell cannot be
# crossed when bracketing a root. Points where the inner problem
# fails split the search into separate brackets.
.root_crossings <- function(u,v,cells) {
  at <- function(m) .gumbel_equations((u-m)/v,trial=TRUE)[1L]
  index <- which(cells[,3L]==0)
  nodes <- sort(unique(c(cells[index,1L],cells[index,2L],
                         rowMeans(cells[index,1:2,drop=FALSE]))))
  if (!length(nodes)) return(list(m=numeric(),failed=FALSE))
  d <- vapply(nodes,function(m) tryCatch(at(m),error=function(e) NA_real_),0.0)
  m <- nodes[which(d==0)]
  j <- which(sign(d[-1L])*sign(d[-length(d)])<0)
  if (length(j)) {
    add <- vapply(j,function(i) tryCatch(
      stats::uniroot(at,nodes[i+0:1],f.lower=d[i],f.upper=d[i+1L],
                     tol=1e-16,check.conv=TRUE)$root,
      error=function(e) NA_real_),0.0)
    m <- c(m,add)
  }
  list(m=sort(m[is.finite(m)]),failed=any(!is.finite(c(d,m))))
}

# Keep the location search in units of the range after removing
# location slopes. Relative scales refer to the centred design.
.root_search <- function(y,offset,a,resolution,max.cells) {
  center <- mean(y)
  r <- (y-center)-offset
  low <- min(r)
  span <- diff(range(r))
  v <- exp(a)
  if (!is.finite(span) || span<=0 || any(!is.finite(1/v)) ||
      any(!is.finite(v)) || max(1/v)>.Machine$double.xmax/4)
    stop("Cannot resolve the residuals or relative scales at working precision.")
  u <- (r-low)/span
  scan <- .root_regions(u,v,resolution,max.cells)
  z <- scan$cells
  group <- if (nrow(z)) cumsum(c(TRUE,z[-1L,1L]!=z[-nrow(z),2L])) else integer()
  ids <- split(seq_len(nrow(z)),group)
  bands <- data.frame(lower=numeric(),upper=numeric(),limited=logical(),
                      failed=logical(),monotone=logical())
  candidates <- list()
  for (i in seq_along(ids)) {
    b <- z[ids[[i]],,drop=FALSE]
    f <- .root_crossings(u,v,b)
    lower <- b[1L,1L]
    upper <- b[nrow(b),2L]
    limited <- any(b[,3L]>0)
    monotone <- !limited && !f$failed && length(f$m)==1L &&
      .root_monotone(u,v,lower,upper)
    bands[i,] <- list(lower,upper,limited,f$failed,monotone)
    candidates[[i]] <- f$m
  }
  list(bands=bands,candidates=candidates,u=u,v=v,center=center,low=low,
       span=span,evaluated=scan$evaluated)
}

.root_refit <- function(fit,x,m) {
  # Distinguish a zero outside the finite-mean domain from a
  # numerical failure to verify a candidate on the original scale.
  shape <- .gumbel_equations((x$u-m)/x$v,trial=TRUE)[3L]
  if (shape<= -1) return(NULL)
  r <- .scale_at_root(x$u,m,x$v,x$low,x$span)
  X <- fit$location.design$X
  S <- fit$scale.design$X
  edge <- r$endpoint
  if (!is.null(edge))
    edge <- .endpoint_record(fit$data,X,edge$row,edge$log.gap,S)
  bm <- fit$scaled$mu
  bs <- fit$scaled$logscale
  bm[1L] <- x$center+r$theta[1L]
  bs[1L] <- log(r$theta[2L])
  b <- .check_regression_root(fit$data,X,S,bm,bs,r$theta[3L],edge)
  .design_object(b,fit$data,fit$location.design,fit$scale.design,
                 fit$init.rob,fit$k.max,fit$response,fit$call)
}

.root_predictions <- function(fits,ids,band,period,newdata) {
  if (!length(fits)) {
    return(list(solutions=data.frame(root=character(),region=integer(),location=numeric(),
                                   log.scale=numeric(),xi=numeric(),residual=numeric()),
                levels=data.frame(root=character(),row=integer(),return.period=numeric(),
                                  estimate=numeric()),
                range=data.frame(row=integer(),return.period=numeric(),lower=numeric(),
                                 upper=numeric(),width=numeric())))
  }
  get1 <- function(f) unname(c(f$location[1L],f$log.scale[1L],f$xi,max(abs(f$equations))))
  a <- t(vapply(fits,get1,numeric(4L)))
  solutions <- data.frame(root=ids,region=band,location=a[,1L],log.scale=a[,2L],
                          xi=a[,3L],residual=a[,4L])
  pred <- lapply(fits,predict.lmegev,return.period=period,newdata=newdata)
  if (any(!is.finite(unlist(pred,use.names=FALSE))))
    stop("Non-finite return level. Check the periods and prediction design.")
  n <- nrow(pred[[1L]])
  rows <- data.frame(row=rep(seq_len(n),length(period)),return.period=rep(period,each=n))
  levels <- do.call(rbind,lapply(seq_along(ids),function(i)
    data.frame(root=ids[i],rows,estimate=as.vector(pred[[i]]))))
  low <- as.vector(Reduce(pmin,pred))
  high <- as.vector(Reduce(pmax,pred))
  limits <- data.frame(rows,lower=low,upper=high,width=high-low)
  list(solutions=solutions,levels=levels,range=limits)
}

.root_output <- function(fits,band,regions,period,newdata,evaluated,resolution,error=NULL) {
  ids <- if (length(fits)) paste0("root",seq_along(fits)) else character()
  if (is.null(error)) {
    ids[1L] <- "original"
    if (length(fits)>1L) ids[-1L] <- paste0("other",seq_len(length(fits)-1L))
  }
  predictions <- .root_predictions(fits,ids,band,period,newdata)
  regions$solutions <- tabulate(band,nbins=nrow(regions))
  checked <- regions$monotone & !regions$limited & !regions$failed
  regions$isolated <- checked & regions$solutions==1L
  regions$monotone <- NULL
  unresolved <- !nrow(regions) || anyNA(band) ||
    any(!regions$isolated & !(checked & regions$outside))
  c(predictions,list(regions=regions,unresolved=unresolved,evaluated=evaluated,
                     resolution=resolution,original.error=error))
}

# Estimate slopes only once, even if the ordinary intercept search
# fails. Keep the design and slopes without fabricating a fitted model.
.root_problem <- function(formula,data,log.scale,init.rob,k.max,slopes,call) {
  z <- .regression_design(formula,data,log.scale,init.rob,k.max)
  X <- z$loc$X
  S <- z$scl$X
  if (ncol(X)==1L && ncol(S)==1L) stop("Specify at least one covariate.")
  r <- .select_slopes(z,slopes,init.rob,k.max)
  b <- tryCatch(.fit_design(z$y,X,S,init.rob,k.max,r),error=identity)
  if (!inherits(b,"error")) {
    fit <- .design_object(b,z$y,z$loc,z$scl,init.rob,k.max,z$response,call)
    return(list(object=fit,error=NULL))
  }
  if (all(r$h==0)) stop(b)
  design <- list(location.design=z$loc,scale.design=z$scl,data=z$y,
                 scaled=list(mu=c(NA_real_,r$unit*r$b[-1L]),logscale=c(NA_real_,r$h)),
                 init.rob=init.rob,k.max=k.max,response=z$response,call=call)
  list(object=design,error=conditionMessage(b))
}

#' Alternative solutions of the transformed GEV L-moment equations
#' @export
gev_roots <- function(object,return.period=100,newdata=NULL,
                      resolution=1e-8,max.cells=16384L,data=NULL,log.scale=~1,
                      init.rob=TRUE,k.max=2000L,slopes=NULL) {
  period <- .period(return.period)
  if (!.scalar_number(resolution) || resolution<1e-10 || resolution>0.1)
    stop("resolution must be between 1e-10 and 0.1.")
  if (!.scalar_number(max.cells) || max.cells!=floor(max.cells) ||
      max.cells<1 || max.cells>100000)
    stop("max.cells must be an integer between 1 and 100000.")
  error <- NULL
  if (inherits(object,"formula")) {
    if (missing(log.scale)) log.scale <- stats::as.formula("~1",env=baseenv())
    problem <- .root_problem(object,data,log.scale,init.rob,k.max,slopes,match.call())
    error <- problem$error
    object <- problem$object
  } else if (!missing(data) || !missing(log.scale) || !missing(init.rob) ||
             !missing(k.max) || !missing(slopes))
    stop("Supply design and slope arguments only with a formula.")
  if (inherits(object,"gevreg")) {
    ok <- vapply(object$fits,function(x)
      inherits(x,"lmegev") && !inherits(x,"glmegev"),TRUE)
    if (sum(ok)!=1L) stop("Supply exactly one successful unpenalized regression.")
    object <- object$fits[[which(ok)]]
  }
  if (is.null(error) && (!inherits(object,"lmegev") || inherits(object,"glmegev") ||
                         length(object$equations)!=3L))
    stop("Supply an unpenalized GEV regression with covariates.")
  b <- object$scaled
  fits <- if (is.null(error)) list(object) else list()
  if (all(b$logscale[-1L]==0)) {
    m <- unname(object$location[1L])
    bands <- data.frame(lower=m,upper=m,limited=FALSE,failed=FALSE,outside=FALSE,monotone=TRUE)
    return(.root_output(fits,1L,bands,period,newdata,0L,resolution))
  }
  offset <- drop(object$location.design$X[,-1L,drop=FALSE]%*%b$mu[-1L])
  logv <- drop(object$scale.design$X[,-1L,drop=FALSE]%*%b$logscale[-1L])
  x <- .root_search(object$data,offset,logv,resolution,as.integer(max.cells))
  bands <- x$bands
  bands$outside <- rep(FALSE,nrow(bands))
  retained <- numeric()
  band <- integer()
  if (is.null(error)) {
    retained <- ((b$mu[1L]-x$center)-x$low)/x$span
    band <- which(bands$lower<=retained & retained<=bands$upper)[1L]
  } else {
    .design_at(object$location.design,newdata)
    .design_at(object$scale.design,newdata)
  }
  for (i in seq_len(nrow(bands))) {
    for (m in x$candidates[[i]]) {
      if (any(abs(retained-m)<=1e-10)) next
      alt <- tryCatch(.root_refit(object,x,m),error=identity)
      if (is.null(alt)) {
        bands$outside[i] <- TRUE
        next
      }
      if (inherits(alt,"error")) {
        bands$failed[i] <- TRUE
        next
      }
      fits[[length(fits)+1L]] <- alt
      retained <- c(retained,m)
      band <- c(band,i)
    }
  }
  shift <- sum(.unscale_coef(b$mu,object$location.design)[-1L]*object$location.design$center)
  for (j in c("lower","upper"))
    bands[[j]] <- (x$center-shift)+(x$low+x$span*bands[[j]])
  .root_output(fits,band,bands,period,newdata,x$evaluated,resolution,error)
}
