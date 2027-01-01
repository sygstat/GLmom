# Store the distance at the observation closest to its endpoint in
# standardized units. Move from that row by the differences in location
# and scale / shape. Rebuilding the endpoint can round away the distance.
.endpoint_record <- function(y,X,j,log.gap,S=NULL) {
  if (!is.finite(log.gap)) stop("Invalid log distance to the fitted endpoint.")
  edge <- list(row=j,y=unname(y[j]),x=X[j,-1L],log.gap=unname(log.gap))
  if (!is.null(S) && ncol(S)>1L) edge$s <- S[j,-1L]
  edge
}

.endpoint_at <- function(edge,X,b,S=NULL,h=NULL,k=NULL,sigma=NULL) {
  if (is.null(edge)) return(NULL)
  difference <- function(A,ref,coef) {
    if (length(coef)==1L) return(numeric(nrow(A)))
    unname(drop(sweep(A[,-1L,drop=FALSE],2,ref)%*%coef[-1L]))
  }
  shift <- difference(X,edge$x,b)
  if (length(edge$s)) {
    delta <- difference(S,edge$s,h)
    scale0 <- exp(h[1L]+sum(edge$s*h[-1L]))
    change <- sigma-scale0
    small <- abs(delta)<.5
    change[small] <- scale0*.exp_delta(delta[small])
    shift <- shift+change/k
  }
  if (any(!is.finite(shift))) stop("Invalid change in the fitted endpoint.")
  list(y=edge$y,shift=shift,log.gap=edge$log.gap)
}

.trend_endpoint <- function(edge,time,b) {
  if (is.null(edge)) return(NULL)
  A <- cbind(1,time)
  .endpoint_at(edge,A,b[1:2],A,b[3:4],b[5L],exp(b[3L]+b[4L]*time))
}

# The original GEV11 functions use time directly in both predictors.
.record11 <- function(edge,y,time) {
  if (is.null(edge)) return(NULL)
  A <- cbind(1,time)
  .endpoint_record(y,A,edge$row,edge$log.gap,A)
}

.transform11 <- function(y,b,time,edge=NULL) {
  if (is.null(edge)) return(trans.gum01(y,b,na.ok=TRUE,time=time))
  .endpoint_transform(.trend_endpoint(edge,time,b),y,
                      exp(b[3L]+b[4L]*time),b[5L])
}

.endpoint_value <- function(edge,k) {
  edge$y+(edge$shift+sign(k)*exp(edge$log.gap))
}

# Compute log(gap+d) directly, including the case gap is too small
# to represent on its own. NA denotes an observation outside support.
.endpoint_transform <- function(edge,x,sigma,k) {
  d <- sign(k)*((edge$y-x)+edge$shift)
  a <- edge$log.gap
  b <- log(abs(d))
  z <- rep(NA_real_,length(d))
  i <- d>=0
  z[i] <- pmax(a,b[i])+log1p(exp(-abs(b[i]-a)))
  j <- !i & b<a
  z[j] <- a+log(-.exp_delta(b[j]-a))
  -(z+log(abs(k))-log(sigma))/k
}

# Far into a bounded tail, express the quantile as two displacements
# from the anchor. The final value may still round to the endpoint.
.endpoint_quantile <- function(edge,g,sigma,k) {
  delta <- log(sigma)-log(abs(k))-k*g-edge$log.gap
  offset <- exp(edge$log.gap)-exp(log(sigma)-log(abs(k))-k*g)
  j <- abs(delta)<0.5
  offset[j] <- -exp(edge$log.gap)*.exp_delta(delta[j])
  edge$y+(edge$shift+sign(k)*offset)
}

.reg_transform <- function(y,mu,sigma,k,edge) {
  if (!is.null(edge)) {
    z <- .endpoint_transform(edge,y,sigma,k)
  } else {
    z <- (y-mu)/sigma
    if (k!=0) {
      i <- is.finite(z) & k*z<1
      z[i] <- -log1p(-k*z[i])/k
      z[!i] <- NA_real_
    }
  }
  if (any(!is.finite(z)))
    stop("The fitted endpoint does not admit all observations at working precision.")
  z
}

.print_endpoint <- function(x) {
  edge <- if (inherits(x,"lmegev")) x$scaled$endpoint else x$endpoint
  if (!is.null(edge))
    cat("Log distance to the finite endpoint at row",edge$row,"is",
        format(edge$log.gap),"\n")
}
