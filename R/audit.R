# For positive projected scale the sign of the derivative of D with
# respect to tau is the sign of tau*l2-l3. Off this region the infimum
# over positive scales is approached at zero scale. The feasible region
# is an interval because the numerator of projected l2 is affine in tau.
.distance_bound <- function(P, left, right) {
  l <- P$l[2:3]
  limit <- drop(crossprod(l, solve(P$V[2:3,2:3], l))) / 2
  endpoints <- function(k) {
    d <- .conditional_gev(P,k)$distance
    d[!is.finite(d)] <- limit
    d
  }
  target <- l[2] / l[1]
  inside <- .gev_factors(left)$tau >= target & .gev_factors(right)$tau <= target
  ifelse(inside, 0, pmin(endpoints(left), endpoints(right)))
}

# The cost of every built-in preference attains its minimum at the
# mode or the nearer endpoint of the interval. For beta preferences
# also account for the finite cost assigned beyond the support.
.cost_bound <- function(P, spec, left, right) {
  pen <- spec$pen
  if (is.function(pen)) stop("No interval bound for a user-supplied penalty.")
  if (pen %in% c("no","cd")) return(.cost(right,P,spec))
  if (pen == "norm") return(.cost(pmax(left,pmin(spec$mu,right)),P,spec))
  b <- .beta_spec(P$lme[3],spec)
  weight <- .spec_weight(spec, P)
  if (!b$active) return(rep(-log(1e-100) * weight,length(left)))
  outer.cost <- if (isTRUE(spec$strict.beta)) Inf else -log(1e-100)
  if (b$p < 1 || b$q < 1) stop("The beta density must be bounded.")
  w <- b$hi - b$lo
  mode <- if (b$p == 1 && b$q == 1) 0.5 else (b$p - 1)/(b$p + b$q - 2)
  lo <- pmax((left - b$lo) / w, 0)
  hi <- pmin((right - b$lo) / w, 1)
  val <- rep(Inf, length(left))
  j <- lo <= hi
  z <- pmax(lo[j], pmin(mode,hi[j]))
  val[j] <- log(w) - stats::dbeta(z,b$p,b$q,log=TRUE)
  outside <- left <= b$lo | right >= b$hi
  val[outside] <- pmin(val[outside],outer.cost)
  weight * val
}

#' Check a stationary GLME fit by bounding the objective
#'
#' @description Search for an improvement to an existing fit and bound
#'   how much the penalized criterion could decrease on a finite interval.
#' @param object A converged stationary fit with a built-in penalty.
#' @param tolerance Absolute tolerance on the penalized criterion.
#' @param max.intervals Maximum number of intervals evaluated.
#' @details The domain is [-1 + 1e-7, 1 - 1e-7] in the Hosking convention.
#'   On each interval the procedure bounds the distance and the penalty
#'   separately, adds the lower bounds, and bisects the intervals that can
#'   improve the best value. The distance decreases toward equality of
#'   theoretical and sample L-skewness and increases away from it.
#'   Where the projected scale is nonpositive the limiting value at zero
#'   scale is used as a lower bound. The procedure does not use the local
#'   minimizer from the profile solver. It uses ordinary floating-point
#'   arithmetic. Bounds are numerical diagnostics for the objective and
#'   do not bound the error in a return level or establish statistical fit.
#' @return A one-row data frame. The possible improvement in the original
#'   objective lies between improvement.min and improvement.max up to
#'   numerical precision. Status is "within tolerance", "better point"
#'   or "unresolved". The candidate shape, location, scale and objective
#'   describe the best point evaluated, including the original fit.
#' @examples
#' data(haenam)
#' fit <- glme.gev(haenam$X1, method = "profile")
#' audit_glme(fit)
#' @export
audit_glme <- function(object, tolerance = 1e-5, max.intervals = 100000L) {
  if (!inherits(object,"glme") || is.null(object$sample))
    stop("Use a stationary fit from glme.gev().")
  .fitted_ok(object)
  if (!.scalar_number(tolerance) || tolerance <= 0 ||
      !.scalar_number(max.intervals) || max.intervals < 64 ||
      max.intervals != floor(max.intervals)) stop("Invalid tolerance or interval budget.")
  P <- object$sample
  spec <- object$spec
  bounds <- c(-1+1e-7,1-1e-7)
  par <- unname(object$para.glme)
  if (par[3] < bounds[1] || par[3] > bounds[2])
    stop("The fitted shape is outside the audit interval.")
  init <- object$nllh.glme - P$constant
  best <- init
  n <- 0L
  nodes <- seq(bounds[1], bounds[2], length.out=65L)
  left <- nodes[-65L]
  right <- nodes[-1L]
  lower <- -Inf
  repeat {
    mid <- (left + right) / 2
    k <- if (n == 0L) c(mid, nodes, par[3]) else mid
    n <- n + length(mid)
    val <- .conditional_gev(P,k)
    target <- val$distance + .cost(k,P,spec)
    i <- which.min(target)
    if (target[i] < best) {
      best <- target[i]
      par <- c(val$mu[i], val$sigma[i], k[i])
    }
    lb <- .distance_bound(P,left,right) + .cost_bound(P,spec,left,right)
    lower <- min(best, lb)
    keep <- lb < best
    if (best - lower <= tolerance || n + 2*sum(keep) > max.intervals ||
        any(mid[keep] == left[keep] | mid[keep] == right[keep])) break
    left <- c(left[keep],mid[keep])
    right <- c(mid[keep],right[keep])
  }
  status <- if (init - best > tolerance) "better point" else if
    (init - lower <= tolerance) "within tolerance" else "unresolved"
  data.frame(status=status, improvement.min=init-best, improvement.max=init-lower,
             mu=par[1], sigma=par[2], xi=par[3], objective=best+P$constant,
             intervals=n, stringsAsFactors=FALSE)
}
