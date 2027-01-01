# The authors' programs used exp(-Delta AIC). NULL is an older fitted
# object. For L-moment fits these are likelihood scores at plug-in
# estimates and should not be interpreted as maximized log likelihoods.
.ma_relative <- function(score,rule) {
  delta <- score - min(score,na.rm=TRUE)
  if (identical(rule,"smooth")) delta <- delta/2
  exp(-delta)
}

.check_ma_grid <- function(shape) {
  if (!is.numeric(shape) || !is.null(dim(shape)) || length(shape)<2L ||
      any(!is.finite(shape) | shape<= -1 | shape>=0.5) || any(diff(shape)<=0))
    stop("shape must contain at least two increasing values in (-1, 0.5).")
}

# Solve L2(w + t x) = H, t > 0, with L2(x) = 1. The sum of pairwise
# absolute differences is convex. Every ordering gives a supporting
# line, whose zero on the increasing side is an upper bound on the root.
# Use a common ordering for consecutive targets whenever possible.
.ma_crossings <- function(w,x,H,ranks) {
  b <- w-1
  value <- function(t) sum(ranks*sort.int(b+t*x))
  start <- value(0)
  if (start==0) return(as.list(H))
  eps <- 64*.Machine$double.eps
  cross <- function(h,lo,hi) {
    stats::uniroot(function(t) value(t)-h, c(lo,hi),tol=2e-14,
                   check.conv=TRUE)$root
  }
  out <- vector("list",length(H))
  # For H <= L2(w), there may be zero, one or two positive crossings.
  # Ambiguous flat minima must not be resolved by a starting value.
  low <- which(H<=start+eps)
  if (length(low)) {
    end <- 2*start+4*eps
    opt <- stats::optimize(value,c(0,end),tol=eps)
    minval <- min(start,opt$objective)
    for (j in low) {
      h <- H[j]
      if (h<minval-eps) next
      if (abs(h-minval)<=eps || abs(h-start)<=eps)
        stop("Indeterminate crossing at the minimum or boundary in the moment equations.")
      # The optimizer supplies an interior point, not the reported roots.
      if (opt$objective>=h)
        stop("Could not separate two moment solutions.")
      out[[j]] <- c(cross(h,0,opt$minimum),cross(h,opt$minimum,end))
    }
  }
  left <- start
  slope <- 0
  for (j in order(H,decreasing=TRUE)) {
    h <- H[j]
    if (h<=start+eps) next
    hi <- h+start+eps*max(1,h)
    t <- if (slope>0) min(hi,(h-left)/slope) else hi
    for (it in seq_len(12L)) {
      v <- b+t*x
      idx <- order(v)
      left <- sum(ranks*b[idx])
      slope <- sum(ranks*x[idx])
      gap <- sum(ranks*v[idx])-h
      if (t>0 && abs(gap)<=eps*max(1,h)) break
      if (it==12L || gap<0 || slope<=0) {
        t <- cross(h,0,hi)
        break
      }
      t <- (h-left)/slope
    }
    out[[j]] <- t
  }
  out
}

# y is the response after subtracting the non-intercept location terms,
# and exp(a) the relative scale. Use a single sorted-rank curve for the
# entire grid. Check the equations again in the observation coordinates.
.ma_submodels <- function(y,a,shape) {
  n <- length(y)
  ranks <- ((2*seq_len(n)-n-1)/(n-1))/n
  inv <- exp(-a)
  B <- mean(inv)
  w <- inv/B
  if (!all(is.finite(w) & w>0)) stop("Invalid relative scales in model averaging.")
  d <- mean(w*y)
  r <- w*(y-d)
  A <- sum(ranks*sort.int(r))
  if (!is.finite(A) || A<=0 || diff(range(y))==0)
    stop("No residual variation in the retained observations.")
  f <- .gev_factors(shape)
  C <- -f$delta
  H <- f$factor/C
  roots <- .ma_crossings(w,r/A,H,ranks)
  nc <- length(shape)
  mu <- sigma <- rep(NA_real_,nc)
  score <- rep(Inf,nc)
  status <- rep("no solution",nc)
  for (j in seq_along(shape)) {
    for (t in roots[[j]]) {
      m <- d-A/t
      s <- (A/t)*B/C[j]
      z <- (y-m)*inv
      if (!is.finite(m) || !is.finite(s) || s<=0 || any(!is.finite(z)) ||
          abs(mean(z)/s-C[j])>1e-9*C[j] ||
          abs(sum(ranks*sort.int(z))/s-f$factor[j])>1e-9*f$factor[j])
        stop("Inaccurate moment solution for shape ",shape[j],".")
      if (any(shape[j]*(z/s)>=1)) {
        if (!is.finite(score[j])) status[j] <- "outside support"
        next
      }
      if (is.finite(score[j]))
        stop("Two admissible moment solutions for shape ",shape[j],".")
      mu[j] <- m
      sigma[j] <- s
      score[j] <- .gev_nll(c(0,s),shape[j],z)
      if (!is.finite(score[j])) stop("Non-finite likelihood within support.")
      status[j] <- "ok"
    }
  }
  if (!any(is.finite(score))) stop("No candidate supports all retained observations.")
  list(mu=mu,sigma=sigma,nll=score+sum(a),status=status,roots=lengths(roots))
}

.fit_ma_reg <- function(z,control,call,r=NULL) {
  if (control$trim>length(z$y)-3L)
    stop("Use a trim leaving at least three observations.")
  .check_sample(z$y)
  loc <- z$loc
  scl <- z$scl
  constant <- ncol(loc$X)==1L && ncol(scl$X)==1L
  if (is.null(r))
    r <- .select_slopes(z,control$slopes,control$init.rob && !constant,control$k.max)
  keep <- rep(TRUE,length(z$y))
  if (control$trim>0) {
    # Keep the same rows for all likelihoods. Break ties by scale, so
    # permuting the input cannot select a different moment equation.
    v <- (r$partial-r$b[1L])*exp(-r$a)
    if (any(!is.finite(v))) stop("Invalid preliminary residuals.")
    keep[order(v,r$a,r$partial)[seq_len(control$trim)]] <- FALSE
  }
  shape <- control$shape
  b <- .ma_submodels(r$partial[keep],r$a[keep],shape)
  rel <- .ma_relative(2*b$nll,control$aic)
  bm <- r$unit*r$b[-1L]
  h <- r$h
  location <- .unscale_coef(c(0,bm),loc)
  log.scale <- .unscale_coef(c(0,h),scl)
  mu <- r$center+r$unit*b$mu
  sigma <- r$unit*b$sigma
  candidates <- data.frame(xi=shape,location=mu+unname(location[1L]),
    log.scale=log(sigma)+unname(log.scale[1L]),nll=b$nll+sum(keep)*log(r$unit),
    weight=rel/sum(rel),roots=b$roots,status=b$status,stringsAsFactors=FALSE)
  if (any(!is.finite(as.matrix(candidates[candidates$weight>0,1:5]))))
    stop("Invalid submodel parameters on the response scale.")
  structure(list(call=call,control=control,candidates=candidates,retained=keep,
    working=r$working,
    location=location[-1L],log.scale=log.scale[-1L],constant=constant,
    centered=list(mu=mu,sigma=sigma,b=bm,h=h),data=z$y,response=z$response,
    location.design=loc,scale.design=scl),class="gevma")
}

#' Average fixed-shape GEV quantiles with common regression slopes
#' @export
gev_ma <- function(formula,data,log.scale=~1,shape,trim=0L,init.rob=TRUE,
                   k.max=2000L,slopes=NULL,aic=c("legacy","smooth")) {
  .check_ma_grid(shape)
  z <- .regression_design(formula,data,log.scale,init.rob,k.max)
  if (!.scalar_number(trim) || trim<0 || trim!=floor(trim) || trim>length(z$y)-3L)
    stop("Use a nonnegative integer trim leaving at least three observations.")
  control <- list(shape=as.numeric(shape),trim=as.integer(trim),init.rob=init.rob,
                  k.max=as.integer(k.max),slopes=slopes,aic=match.arg(aic))
  .fit_ma_reg(z,control,match.call())
}

#' @export
print.gevma <- function(x,...) {
  cat("GEV quantile average with common slopes (",x$control$aic,
      " weights)\n",sep="")
  cat(sum(x$retained),"observations retained,",sum(x$candidates$weight>0),
      "of",nrow(x$candidates),"shapes with positive weight\n")
  if (length(x$location)) {
    cat("Location slopes\n")
    print(x$location)
  }
  if (length(x$log.scale)) {
    cat("Log-scale slopes\n")
    print(x$log.scale)
  }
  print(x$candidates,row.names=FALSE)
  invisible(x)
}

# With common slopes the entire average has the form u_i + v_i Q(g).
# Keep one quantile function irrespective of the number of future rows.
.ma_path <- function(object,newdata=NULL,blocks=NULL) {
  b <- object$centered
  X <- .design_at(object$location.design,newdata)
  S <- .design_at(object$scale.design,newdata)
  w <- object$candidates$weight
  if (any(!is.finite(w) | w<0) || abs(sum(w)-1)>1e-8)
    stop("Invalid model averaging weights.")
  j <- which(w>0)
  u <- sum(w[j]*b$mu[j])
  coeff <- w[j]*b$sigma[j]
  v <- sum(coeff)
  mu <- u+drop(X[,-1L,drop=FALSE]%*%b$b)
  sigma <- v*exp(drop(S[,-1L,drop=FALSE]%*%b$h))
  if (any(!is.finite(c(mu,sigma))) || any(sigma<=0) || any(b$sigma[j]<=0))
    stop("Invalid location or scale in the quantile average.")
  # w and sigma may be positive even when their product underflows.
  # Retain the log coefficient for the upper tail of a heavy component.
  logcoef <- log(w[j])+log(b$sigma[j])-log(v)
  small <- logcoef < -640
  n <- if (is.null(blocks)) length(mu) else blocks
  same <- all(mu==mu[1L]) && all(sigma==sigma[1L])
  if (same) {
    mu <- mu[1L]
    sigma <- sigma[1L]
  }
  list(mu=unname(mu),sigma=unname(sigma),constant=same,n=as.double(n),
       average=list(k=object$candidates$xi[j],coeff=coeff/v,
                    logcoef=logcoef,small=small))
}

.ma_curve <- function(a,g) {
  # Multiply before exponentiation in the far upper tail to avoid
  # overflow of a component with a very small weight.
  k <- a$k
  k[abs(k)<1e-280] <- 0
  z <- -outer(g,k)
  b <- .exp_delta(z)
  extreme <- z>700
  if (any(a$small)) extreme[,a$small] <- z[,a$small,drop=FALSE]>1
  if (any(extreme)) {
    ij <- which(extreme,arr.ind=TRUE)
    zz <- z[extreme]
    b[extreme] <- exp(zz+a$logcoef[ij[,2L]])*(-expm1(-zz))
  }
  zero <- k==0
  if (any(zero)) b[,zero] <- g
  if (!any(extreme)) return(drop(b %*% (a$coeff/ifelse(zero,1,-k))))
  other <- !extreme
  b[other] <- b[other]*rep(a$coeff,each=length(g))[other]
  drop(b %*% (1/ifelse(zero,1,-k)))
}

.ma_inverse <- function(a,x) {
  # All positive weights give a strictly increasing curve. Bracket on
  # the Gumbel scale to retain small exceedance probabilities. Bisect
  # all blocks together, including repeated and extreme covariates.
  lim <- .ma_curve(a,c(-7,746))
  out <- rep(Inf,length(x))
  out[x<=lim[1L]] <- -Inf
  i <- which(x>lim[1L] & x<lim[2L])
  if (length(i)) {
    lo <- rep(-7,length(i))
    hi <- rep(746,length(i))
    for (it in seq_len(56L)) {
      mid <- (hi+lo)/2
      below <- .ma_curve(a,mid)<x[i]
      lo[below] <- mid[below]
      hi[!below] <- mid[!below]
    }
    out[i] <- (lo+hi)/2
  }
  out
}

#' @export
predict.gevma <- function(object,return.period=100,newdata=NULL,...) {
  if (length(list(...))) stop("Unused argument to predict.gevma().")
  period <- .period(return.period)
  path <- .ma_path(object,newdata)
  g <- -log(-log1p(-1/period))
  result <- path$mu+outer(rep_len(path$sigma,path$n),.ma_curve(path$average,g))
  if (any(!is.finite(result))) stop("Non-finite predicted quantile.")
  dimnames(result) <- list(if (is.null(newdata)) rownames(object$location.design$X)
                           else rownames(newdata),as.character(period))
  result
}

# A positive-weight quantile average has a finite upper (lower) end
# exactly when every active shape is positive (negative). In particular,
# neither the most restrictive candidate nor the average shape suffices.
.ma_prediction <- function(m,dat,y,weights,period) {
  z <- .ma_path(m,dat)
  a <- z$average
  k <- a$k
  k[abs(k)<1e-280] <- 0
  n <- length(y)
  count <- if (is.null(weights)) 1L else length(weights)
  mu <- rep_len(z$mu,n*count)
  sigma <- rep_len(z$sigma,n*count)
  lower <- rep(-Inf,n)
  upper <- rep(Inf,n)
  if (all(k>0) || all(k<0)) {
    edge <- matrix(mu+sigma*sum(a$coeff/k),nrow=n)
    if (k[1L]>0) upper <- apply(edge,1L,max) else lower <- apply(edge,1L,min)
  }
  if (count==1L) {
    q <- mu+outer(sigma,.ma_curve(a,-log(-log1p(-1/period))))
  } else {
    # For each test row invert the mixture of scenario CDFs. Each CDF
    # already represents a weighted average on the quantile scale.
    rows <- matrix(seq_along(mu),nrow=n)
    q <- matrix(NA_real_,n,length(period))
    for (i in seq_len(n)) {
      z$mu <- mu[rows[i,]]
      z$sigma <- sigma[rows[i,]]
      q[i,] <- vapply(period,function(t).marginal_level(z,weights,1/t),0)
    }
  }
  list(estimate=as.vector(q),lower=lower,upper=upper,inside=y>lower & y<upper)
}
