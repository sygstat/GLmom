# Project the origin onto the convex hull of the shifted design rows.
# Every convex combination provides a distance upper bound. Projecting
# all rows onto a unit vector gives a lower bound. Tests use the bounds,
# even if the active set is numerically singular or reaches its limit.
.hull_projection <- function(D,tol,maxit) {
  n <- nrow(D)
  s <- which.min(rowSums(D^2))
  weights <- 1
  best <- Inf
  lower <- 0
  normal <- numeric(ncol(D))
  mix <- numeric(n)
  repeat {
    delta <- drop(crossprod(weights,D[s,,drop=FALSE]))
    r <- sqrt(sum(delta^2))
    if (!is.finite(r)) stop("The supplied design is outside numerical range.")
    if (r<best) {
      best <- r
      mix[] <- 0
      mix[s] <- weights
    }
    if (r<=tol) break
    u <- delta/r
    z <- drop(D%*%u)
    j <- which.min(z)
    if (z[j]>lower) {
      normal <- u
      lower <- z[j]
    }
    if (best-lower<=tol || j %in% s || maxit<=0L) break
    s <- c(s,j)
    weights <- c(weights,0)
    repeat {
      maxit <- maxit-1L
      if (length(s)==1L) { weights <- 1; break }
      A <- t(sweep(D[s[-1L],,drop=FALSE],2L,D[s[1L],]))
      # Solve in the affine span of the active rows, then shorten the
      # step whenever an active coefficient would become negative.
      v <- tryCatch(qr.solve(A,-D[s[1L],],tol=1e-12),error=function(e) NULL)
      if (is.null(v) || any(!is.finite(v))) { maxit <- 0L; break }
      v <- c(1-sum(v),v)
      neg <- v<0
      if (!any(neg)) { weights <- v/sum(v); break }
      step <- min(weights[neg]/(weights[neg]-v[neg]))
      weights <- (1-step)*weights + step*v
      keep <- weights>16*.Machine$double.eps
      weights <- weights[keep]/sum(weights[keep])
      s <- s[keep]
      if (maxit<=0L) break
    }
  }
  list(lower=lower,upper=best,weights=mix,normal=normal)
}

#' Check whether prediction rows lie in the observed regression design
#'
#' @param object A regression fitted with \code{\link{lme.gev}} or \code{\link{gev_ma}}.
#' @param newdata A data frame of prediction covariates.
#' @param tolerance Positive distance tolerance in standardized design units.
#' @param maxit Maximum number of affine projections for each new row.
#' @param details If TRUE, also return the design matrices, convex weights
#'   and separating directions.
#' @details
#' The joint design contains the nonconstant columns of the location and
#' log-scale regressions, using training contrasts, bases and column
#' standard deviations. Repeated terms with identical columns are used
#' only once. This checks the model matrix, which may contain interactions
#' or nonlinear terms. A point inside every coordinate range can lie
#' outside the convex hull of the observed combinations.
#'
#' For an observed matrix X and proposed row x, any convex combination
#' of X gives an upper bound on the distance to the hull. The minimum
#' projection of the rows of X - x on a unit direction gives a lower
#' bound. An active set of observed rows is used to narrow this gap.
#' An upper bound at most \code{tolerance} indicates interpolation
#' within this tolerance. A lower bound greater than the tolerance
#' establishes extrapolation. Inconclusive cases are recorded as NA.
#'
#' Distance measures design geometry only. It is not a prediction
#' interval. Use \code{\link{gev_support}} to assess the range of the
#' response distribution at a given design row.
#' @return A data frame with logical columns \code{in.range} and
#'   \code{in.hull} and the two distance bounds \code{lower} and
#'   \code{upper}. With \code{details = TRUE}, a list containing this
#'   \code{summary}, the \code{training} and \code{proposed} designs,
#'   and matrices of \code{weights} and \code{directions}, one row per
#'   proposed combination. A direction is zero when no separating
#'   direction was found.
#' @examples
#' data(fremantle, package = "ismev")
#' d <- transform(fremantle, t = Year - 1896)
#' f <- lme.gev(SeaLevel ~ t + SOI, d, init.rob = FALSE)
#' gev_extrapolation(f, data.frame(t = c(1, 50, 100), SOI = 0))
#' @export
gev_extrapolation <- function(object,newdata,tolerance=1e-8,maxit=1000L,details=FALSE) {
  if (!inherits(object,c("lmegev","gevma")) || !is.data.frame(newdata) || !nrow(newdata))
    stop("Provide a fitted GEV regression and a nonempty newdata frame.")
  if (!.scalar_number(tolerance) || tolerance<=0 || !.scalar_number(maxit) ||
      maxit<1 || maxit!=floor(maxit) || maxit>.Machine$integer.max ||
      !is.logical(details) || length(details)!=1L || is.na(details) || !is.null(dim(details)))
    stop("Check tolerance, maxit and details.")
  loc <- object$location.design
  scl <- object$scale.design
  combine <- function(x,s) cbind(x[,-1L,drop=FALSE],s[,-1L,drop=FALSE])
  X <- combine(loc$X,scl$X)
  V <- combine(.design_at(loc,newdata),.design_at(scl,newdata))
  keep <- rep(TRUE,ncol(X))
  for (i in which(duplicated(colnames(X)))) {
    j <- match(colnames(X)[i],colnames(X))
    if (all(X[,j]==X[,i]) && all(V[,j]==V[,i])) keep[i] <- FALSE
  }
  X <- X[,keep,drop=FALSE]
  V <- V[,keep,drop=FALSE]
  if (any(!is.finite(V))) stop("Invalid standardized covariates.")
  if (ncol(X)>0) colnames(X) <- colnames(V) <- make.unique(colnames(X))
  m <- nrow(V)
  out <- data.frame(in.range=rep(TRUE,m),in.hull=rep(TRUE,m),lower=numeric(m),
                    upper=numeric(m),row.names=rownames(newdata))
  if (details) {
    w <- matrix(0,m,nrow(X),dimnames=list(rownames(V),rownames(X)))
    w[,1L] <- 1
    normals <- V*0
  }
  if (ncol(X)) for (i in seq_len(m)) {
    D <- sweep(X,2L,V[i,])
    z <- .hull_projection(D,tolerance,maxit)
    out$in.range[i] <- all(colSums(D<=tolerance)>0 & colSums(D>= -tolerance)>0)
    out$lower[i] <- z$lower
    out$upper[i] <- z$upper
    out$in.hull[i] <- if (z$upper<=tolerance) TRUE else if (z$lower>tolerance) FALSE else NA
    if (details) {
      w[i,] <- z$weights
      normals[i,] <- z$normal
    }
  }
  if (!details) return(out)
  list(summary=out,training=X,proposed=V,weights=w,directions=normals)
}
