# Hazards are calculated for block maxima. The Hosking shape is positive
# for a finite upper endpoint. Keep both tails to avoid subtracting a
# very small exceedance (or non-exceedance) probability from one.
.path_values <- function(mu,sigma,xi,n=length(mu),endpoint=NULL) {
  force(n)
  if (any(!is.finite(c(mu,sigma,xi))) || any(sigma<=0))
    stop("All locations and shapes must be finite and scales positive and finite.")
  if (is.null(endpoint) && length(mu)>1L && all(mu==mu[1L]) && all(sigma==sigma[1L]) && all(xi==xi[1L])) {
    mu <- mu[1L]
    sigma <- sigma[1L]
    xi <- xi[1L]
  }
  list(mu=unname(mu),sigma=unname(sigma),xi=rep_len(unname(xi),length(mu)),
       n=as.double(n),constant=length(mu)==1L,endpoint=endpoint)
}

.risk_path <- function(object,newdata,time,blocks) {
  stationary <- inherits(object,c("glme","magev")) ||
    (inherits(object,"gevma") && object$constant && is.null(newdata)) ||
    (inherits(object,"lmegev") && length(object$location)==1L &&
       length(object$log.scale)==1L && is.null(newdata))
  if (is.data.frame(object)) {
    if (!is.null(newdata) || !is.null(time) || !is.null(blocks))
      stop("A parameter data frame already gives the complete sequence.")
    req <- c("mu","sigma","xi")
    valid <- function(x) is.numeric(x) && is.null(dim(x))
    if (!nrow(object) || anyDuplicated(names(object)) || !all(req %in% names(object)) ||
        !all(vapply(object[req],valid,logical(1L))))
      stop("Provide numeric columns mu, sigma and xi in the Hosking convention.")
    return(.path_values(object$mu,object$sigma,object$xi))
  }
  if (!inherits(object,c("glme","magev","lmegev","lme11","glme11","gevma")))
    stop("Use a fitted model or a data frame of GEV parameters.")
  .fitted_ok(object)
  if (stationary) {
    if (!is.null(newdata) || !is.null(time))
      stop("Use blocks for a stationary fit.")
    if (!.scalar_number(blocks) || blocks<1 || blocks!=floor(blocks) ||
        blocks>.Machine$integer.max) stop("Supply a positive integer number of blocks.")
    if (inherits(object,"gevma")) return(.ma_path(object,blocks=blocks))
    if (inherits(object,"magev")) {
      w <- if (is.null(object$w.bma)) object$w.ma else object$w.bma
      b <- object$candidates
      if (!is.matrix(b) || ncol(b)!=3L || length(w)!=nrow(b) || any(!is.finite(w)) ||
          any(w<0) || abs(sum(w)-1)>1e-8) stop("Refit to obtain valid candidate weights.")
      keep <- w>0
      z <- .path_values(b[keep,1],b[keep,2],b[keep,3],blocks)
      if (!z$constant) z$weights <- unname(w[keep])
      z$constant <- TRUE
      return(z)
    }
    par <- if (inherits(object,"glme")) object$para.glme else object$coefficients
    return(.path_values(par[1L],par[2L],par[3L],blocks))
  }
  if (!is.null(blocks)) stop("The number of rows or times determines the horizon.")
  if (inherits(object,c("lmegev","gevma"))) {
    if (is.null(newdata) || !is.null(time))
      stop("Supply newdata with one row per block for a regression.")
    if (inherits(object,"gevma")) return(.ma_path(object,newdata))
    v <- .parameters_at(object,newdata)
    return(.path_values(v$mu,v$sigma,v$xi,endpoint=v$endpoint))
  }
  if (!is.null(newdata) || !is.numeric(time) || !is.null(dim(time)) || !length(time) ||
      any(!is.finite(time)) || is.unsorted(time,strictly=TRUE))
    stop("Supply the finite, strictly increasing time points of the GEV11 horizon.")
  b <- if (inherits(object,"glme11")) object$para.glme else object$lme.gev11
  .path_values(b[1L]+b[2L]*time,exp(b[3L]+b[4L]*time),b[5L],
               endpoint=.trend_endpoint(object$endpoint,time,b))
}

# Quantile as a function of the standard Gumbel variate.
.path_quantile <- function(path,g) {
  if (!is.null(path$average))
    return(path$mu + path$sigma*.ma_curve(path$average,g))
  k <- path$xi
  z <- rep_len(g,length(k))
  i <- k!=0
  z[i] <- -.exp_delta(-k[i]*z[i])/k[i]
  value <- path$mu + path$sigma*z
  if (!is.null(path$endpoint) && k[1L]*g>8)
    value <- .endpoint_quantile(path$endpoint,g,path$sigma,k)
  if (!is.null(path$weights)) sum(path$weights*value) else value
}

.block_probs <- function(path,x) {
  if (!is.null(path$average)) {
    g <- .ma_inverse(path$average,(x-path$mu)/path$sigma)
  } else if (!is.null(path$weights)) {
    # The model average is a weighted quantile, not a mixture CDF.
    f <- function(g) .path_quantile(path,g) - x
    g <- if (f(-7)>=0) -Inf else if (f(746)<=0) Inf else
      stats::uniroot(f,c(-7,746),tol=1e-13,check.conv=TRUE)$root
  } else if (!is.null(path$endpoint)) {
    g <- .endpoint_transform(path$endpoint,x,path$sigma,path$xi)
    j <- is.na(g)
    g[j] <- sign(path$xi[j])*Inf
  } else {
    k <- path$xi
    g <- (x-path$mu)/path$sigma
    nz <- k!=0
    h <- k[nz]*g[nz]
    j <- which(nz)
    ok <- h<1
    g[j[ok]] <- -log1p(-h[ok])/k[j[ok]]
    g[j[!ok]] <- sign(k[j[!ok]])*Inf
    # Include equality at a representable endpoint, even if forming
    # k * (x - mu) / sigma rounds toward the interior.
    if (length(j)) {
      end <- path$mu[nz]+path$sigma[nz]/k[nz]
      at <- x==end
      if (any(at)) g[j[at]] <- sign(k[j[at]])*Inf
    }
  }
  h <- exp(-g)
  list(p=-.exp_delta(-h),q=exp(-h))
}

# Direct tail recursion. Store either 0,...,k-1 successes with an
# absorbing tail or 0,...,n-k failures, whichever uses less memory.
.poisson_tail <- function(p,q,k) {
  n <- length(p)
  if (k==1L) return(-.exp_delta(sum(log1p(-p))))
  if (k==n) return(prod(p))
  use.tail <- k<=n-k+1
  size <- if (use.tail) k else n-k+1
  if (!use.tail) { tmp <- p; p <- q; q <- tmp }
  a <- numeric(size)
  a[1L] <- 1
  tail <- 0
  for (i in seq_len(n)) {
    if (use.tail) tail <- tail + p[i]*a[size]
    a <- q[i]*a + p[i]*c(0,a[-size])
  }
  if (use.tail) tail else sum(a)
}

# Sharp pointwise bounds from ordered Bernoulli marginals. In descending
# order the lower bound is max_r (sum_{i<=r} p_i - k + 1)/(r - k + 1).
# Subtract only the non-exceedance probabilities in the first k-1 rows.
.count_risk <- function(pr,n,k) {
  p <- pr$p
  q <- pr$q
  if (length(p)==1L) {
    low <- max(0,p-(k-1)*q/(n-k+1))
    high <- min(1,n*p/k)
    mid <- if (p>.5) stats::pbinom(n-k,n,q) else
      stats::pbinom(k-1,n,p,lower.tail=FALSE)
  } else {
    if (k==1L) {
      low <- max(p)
      high <- min(1,sum(p))
    } else if (k==n) {
      i <- which.min(p)
      low <- max(0,p[i]-sum(q[-i]))
      high <- p[i]
    } else {
      idx <- order(-p,q)
      v <- p[idx]
      low <- max(0,(cumsum(v[k:n])-sum(q[idx[seq_len(k-1L)]]))/seq_len(n-k+1))
      high <- min(1,cumsum(rev(v))[(n-k+1):n]/seq_len(k))
    }
    mid <- .poisson_tail(p,q,k)
  }
  c(lower=low,independent=min(1,mid),upper=high)
}

# The marginal tail giving risk alpha under identical margins brackets
# the inverse on a heterogeneous path by monotonicity in each margin.
.equal_tail <- function(n,k,alpha,j) {
  switch(j,
    (k-1+alpha*(n-k+1))/n,
    stats::qbeta(alpha,k,n-k+1),
    alpha*(k/n))
}

.risk_inverse <- function(path,alpha,k,j) {
  p <- .equal_tail(path$n,k,alpha,j)
  if (!is.finite(p) || p<=0 || p>=1)
    stop("The required marginal probability is outside working precision.")
  q <- .path_quantile(path,-log(-log1p(-p)))
  if (any(!is.finite(q))) stop("Non-finite design level at the requested risk.")
  evaluate <- function(x) .count_risk(.block_probs(path,x),path$n,k)[j]
  if (path$constant || min(q)==max(q)) {
    x <- q[1L]
  } else if (k==1L && j==1L) {
    x <- max(q)
  } else if (k==path$n && j==3L) {
    x <- min(q)
  } else {
    lo <- min(q)
    hi <- max(q)
    value <- function(t) (1-t)*lo+t*hi
    # Use a bounded relative residual to retain small upper tails.
    f <- function(t) {
      a <- evaluate(value(t))
      (a-alpha)/(a+alpha)
    }
    left <- f(0)
    right <- f(1)
    t <- if (left<=0) 0 else if (right>=0) 1 else
      stats::uniroot(f,c(0,1),f.lower=left,f.upper=right,tol=1e-14,check.conv=TRUE)$root
    x <- value(t)
  }
  if (abs(evaluate(x)-alpha)>1e-7*min(alpha,1-alpha))
    stop("Cannot verify the requested risk at working precision.")
  unname(x)
}

.risk_table <- function(object,values,at.least,newdata,time,blocks,inverse,history=NULL) {
  mix <- inherits(object,"gevscenarios")
  if (mix && (!is.null(newdata) || !is.null(time) || !is.null(blocks)))
    stop("The scenario paths already specify the complete horizon.")
  path <- if (mix) object else .risk_path(object,newdata,time,blocks)
  if (!is.numeric(values) || !length(values) || !is.null(dim(values)) ||
      any(!is.finite(values))) stop("Supply a finite numeric vector.")
  if (inverse && any(values<=0 | values>=1))
    stop("Risk must be strictly between zero and one.")
  if (!is.numeric(at.least) || !length(at.least) || !is.null(dim(at.least)) ||
      any(!is.finite(at.least)) || any(at.least!=floor(at.least)) ||
      any(at.least<1 | at.least>path$n))
    stop("at.least must contain integers between one and the number of blocks.")
  h <- .checker_history(history,path$n)
  k <- as.integer(at.least)
  out <- lapply(unname(values), function(v) {
    tab <- data.frame(blocks=path$n,at.least=k)
    if (mix && !inverse) {
      tab$level <- v
      scores <- vapply(k,function(i).scenario_risk(path,v,i),numeric(4L))
      tab$expected <- scores[1L,]
      f <- NULL
    } else if (mix) {
      tab$risk <- v
      f <- function(i) .scenario_design(path,v,i)
    } else if (!inverse) {
      pr <- .block_probs(path,v)
      tab$level <- v
      tab$expected <- if (path$constant) path$n*pr$p else sum(pr$p)
      f <- function(i) .count_risk(pr,path$n,i)
    } else {
      tab$risk <- v
      f <- function(i) vapply(1:3,function(j) .risk_inverse(path,v,i,j),numeric(1L))
    }
    ans <- if (is.null(f)) t(scores[-1L,,drop=FALSE]) else
      t(vapply(k,f,numeric(3L)))
    colnames(ans) <- c("lower","independent","upper")
    tab <- cbind(tab,ans)
    if (!is.null(h)) tab$checkerboard <- vapply(seq_along(k),function(i)
      .checker_value(path,h,v,k[i],inverse,ans[i,c(1L,3L)]),0)
    tab
  })
  z <- do.call(rbind,out)
  rownames(z) <- NULL
  z
}

#' Exceedance counts and design levels over a sequence of blocks
#'
#' @param object A fitted \code{glme}, \code{lmegev}, \code{lme11},
#'   \code{glme11}, \code{magev} or \code{\link{gev_ma}} object. Alternatively supply one row
#'   per block in a data frame with numeric columns \code{mu}, \code{sigma}
#'   and \code{xi}. Use the Hosking shape sign (positive for a finite
#'   upper endpoint). Negate the shape reported by extRemes.
#' @param level One or more common thresholds, in the response units.
#' @param risk One or more probabilities strictly between zero and one.
#' @param at.least One or more positive counts up to the number of blocks.
#' @param newdata For \code{lme.gev} or \code{gev_ma}, a data frame with one row per block.
#'   Covariates are fixed at these values throughout the calculation.
#' @param time For GEV11, the strictly increasing time indices to include.
#'   Missing indices do not add blocks.
#' @param blocks Number of blocks for stationary fits, including stationary averages.
#' @param history Optional finite numeric matrix with at least two complete
#' rows and one column per block in forecast order. The rows are historical
#' sequences, for example, previous forecast errors at the same leads.
#' @details
#' A \code{\link{gev_scenarios}} object can also be used as \code{object}.
#' In that case omit \code{blocks}, \code{time} and \code{newdata}.
#' The probabilities and bounds are averaged over complete paths. The
#' independence assumption applies conditionally on the path. Design levels
#' are computed after averaging the probability curves.
#' For a common level, let N count the blocks whose maximum exceeds that
#' level. With k equal to \code{at.least}, \code{gev_risk} evaluates
#' \eqn{P(N \ge k)}. Under independence this is a Poisson binomial tail.
#' The lower and upper bounds allow arbitrary dependence among the blocks
#' with the given marginal distributions. They are pointwise bounds, not
#' confidence intervals. A single dependence structure need not attain
#' the bounds at several thresholds or counts simultaneously.
#'
#' With \code{history}, the empirical checkerboard copula of Genest
#' et al. (2017) supplies an additional dependence model. Select a history
#' row uniformly. In each column the rank interval extends from the fraction
#' of values strictly below the selected value to the fraction at or below
#' it. This includes the full interval for tied values. The ranks are
#' conditionally independent uniforms within these intervals. Each
#' unconditional rank is uniform, so the supplied marginal GEV distributions
#' are retained.
#'
#' The calculation averages conditional count probabilities over the rows
#' without simulation. The same rank intervals apply within each future
#' scenario. The design level is the first crossing of the resulting
#' averaged probability curve at the requested risk. The column order
#' determines alignment. Only past observations available at the forecast
#' origin should enter the history. Check whether the pattern of dependence
#' is transferable to the forecast period. Short records give limited
#' information about joint extremes. These calculations condition on the
#' supplied history and do not quantify its sampling uncertainty.
#'
#' With exceedance probabilities sorted from smallest to largest, the
#' upper bound is the minimum of one and the sums of the smallest n-j
#' probabilities divided by k-j, for j from zero through k-1. The lower
#' bound follows by complementing the indicators. For an averaged fit
#' the weighted quantile function is inverted, without assuming a mixture
#' of the candidate distribution functions.
#'
#' \code{gev_design} inverts each probability curve at the given risk.
#' For k=1 the independence column gives a design life level. The upper
#' column is the level needed to keep the exceedance probability at most
#' the target under any dependence, conditional on the supplied marginals.
#' An inverse that cannot be verified at working precision raises an error.
#' Propagate estimation uncertainty separately, for example with
#' \code{\link{gev_bootstrap}} for a single fitted GEV.
#' @return A data frame with one row per input value and count,
#'   the horizon, and columns \code{lower}, \code{independent} and
#'   \code{upper} in probability units for \code{gev_risk} or response
#'   units for \code{gev_design}. The column \code{expected} gives the
#'   expected number of exceedances, regardless of dependence.
#'   With \code{history}, \code{checkerboard} gives the probability or
#' design level for the empirical checkerboard copula.
#' @references
#' Genest C, Neslehova JG, Remillard B (2017). Asymptotic Behavior of
#' the Empirical Multilinear Copula Process under Broad Conditions.
#' Journal of Multivariate Analysis, 159, 82--110.
#' \doi{10.1016/j.jmva.2017.04.002}.
#'
#' Rootzen H, Katz RW (2013). Design Life Level: Quantifying risk in a
#' changing climate. Water Resources Research. \doi{10.1002/wrcr.20425}.
#'
#' Ramachandra AK (2021). Towards tightness with pairwise independence,
#' extremal dependence and robust satisficing using linear and conic
#' duality. PhD thesis, Singapore University of Technology and Design,
#' Theorem 9 (Ruger bound).
#' @examples
#' data(fremantle, package = "ismev")
#' d <- transform(fremantle, t = Year - 1896)
#' fit <- lme.gev(SeaLevel ~ t + SOI, d, init.rob = FALSE)
#' path <- data.frame(t = 94:113, SOI = 0)
#' gev_risk(fit, level = 1.9, at.least = 1:2, newdata = path)
#' gev_design(fit, risk = 0.1, at.least = 1:2, newdata = path)
#' @export
gev_risk <- function(object,level,at.least=1L,newdata=NULL,time=NULL,blocks=NULL,
                     history=NULL) {
  .risk_table(object,level,at.least,newdata,time,blocks,FALSE,history)
}

#' @rdname gev_risk
#' @export
gev_design <- function(object,risk,at.least=1L,newdata=NULL,time=NULL,blocks=NULL,
                       history=NULL) {
  .risk_table(object,risk,at.least,newdata,time,blocks,TRUE,history)
}
