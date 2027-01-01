# Within each block use one uniform rank for the two fitted margins.
# Each pair of binary indicators is ordered, possibly in a different
# direction in each block. The indicators in different blocks need not
# be independent. Group outcomes by the two count events (00,10,01,11).
#
# Conditional on a group, the constraints below are sufficient as well
# as necessary. With mass one, each indicator is in [0,1], each pair
# is ordered and each of two sums is bounded by k-1 or k. Ignoring
# unit rows, change row signs to get a node-arc incidence matrix:
# the two count rows have opposite signs and each pair row links them.
# Thus all vertices are integral. Scale the group by its unknown mass.
.rank_program <- function(a,b,k,weight) {
  n <- length(a)
  # First four variables are the group masses. For each group store
  # the joint probabilities of group membership and each indicator.
  i <- seq_len(n)
  add <- function(row,col,value) cbind(row,col,value)
  marginal <- list(add(1L,1:4,1))
  lo <- pmin(a,b)
  hi <- pmax(a,b)
  rows <- 1L+2L*n
  by.group <- lapply(1:4,function(j) {
    u <- 4L+2L*n*(j-1L)+i
    v <- u+n
    left <- ifelse(a<=b,u,v)
    right <- ifelse(a<=b,v,u)
    start <- rows+(j-1L)*(2L*n+2L)
    threshold <- function(col,yes,row) {
      if (yes) rbind(add(row,col,-weight),add(row,j,k)) else
        rbind(add(row,col,weight),add(row,j,1-k))
    }
    rbind(add(1L+i,left,1),add(1L+n+i,right,1),
          add(start+i,left,1),add(start+i,right,-1),
          add(start+n+i,right,1),add(start+n+i,j,-1),
          threshold(u,j %in% c(2L,4L),start+2L*n+1L),
          threshold(v,j %in% c(3L,4L),start+2L*n+2L))
  })
  A <- do.call(rbind,c(marginal,by.group))
  list(A=A,eq=rows,b=c(1,lo,hi,numeric(8L*n+8L)),
       cost=c(0,1,-1,0,numeric(8L*n)))
}

# Check primal feasibility and the dual bound in the original units.
# Each variable is at most one. Even a slightly negative reduced cost
# therefore has a known worst-case contribution to the lower bound.
.rank_min <- function(P,sign) {
  A <- P$A
  rhs <- P$b
  cost <- sign*P$cost
  eq <- seq_along(rhs)<=P$eq
  z <- lpSolve::lp("min",cost,const.dir=ifelse(eq,"=","<="),
       const.rhs=rhs,dense.const=A,scale=0,compute.sens=1)
  if (z$status!=0L) stop("Unable to solve the paired probability problem.")
  x <- z$solution
  y <- z$duals[seq_along(rhs)]
  y[!eq] <- pmin(0,y[!eq])
  mult <- function(x,i,j) as.numeric(rowsum(A[,3L]*x[A[,j]],A[,i]))
  r <- mult(x,1L,2L)-rhs
  dual <- sum(rhs*y)+sum(pmin(0,cost-mult(y,2L,1L)))
  gap <- abs(sum(x*cost)-dual)
  if (any(!is.finite(c(x,y,r,dual,gap))) ||
      max(abs(r[eq]),r[!eq],-x,x-1,gap)>1e-8)
    stop("The paired probability solution could not be verified.")
  dual
}

.paired_risk <- function(a,b,n,k) {
  pa <- .count_risk(a,n,k)
  pb <- .count_risk(b,n,k)
  mid <- unname(pa[2L]-pb[2L])
  low <- unname(pa[1L]-pb[3L])
  high <- unname(pa[3L]-pb[1L])
  if (n==1L) {
    if (a$p>.5 && b$p>.5) mid <- b$q-a$q
    return(rep(mid,5L))
  }
  # Complement both events and reverse the subtraction when upper-tail
  # probabilities are close to one. This preserves small lower tails.
  flip <- all(a$p>.5) && all(b$p>.5)
  x <- if (flip) b$q else a$p
  y <- if (flip) a$q else b$p
  if (flip) {
    k <- n-k+1
    ca <- .count_risk(list(p=x,q=b$p),n,k)
    cb <- .count_risk(list(p=y,q=a$p),n,k)
    mid <- unname(ca[2L]-cb[2L])
    low <- unname(ca[1L]-cb[3L])
    high <- unname(ca[3L]-cb[1L])
  }
  # Permutations of blocks with identical paired margins preserve the
  # objective. Average over these permutations before solving the LP.
  if (length(x)==1L && length(y)==1L) {
    weight <- n
  } else {
    x <- rep_len(x,n)
    y <- rep_len(y,n)
    j <- order(x,y)
    x <- x[j]
    y <- y[j]
    take <- which(c(TRUE,diff(x)!=0 | diff(y)!=0))
    weight <- diff(c(take,n+1))
    x <- x[take]
    y <- y[take]
  }
  if (all(x==y)) return(c(0,0,0,low,high))
  if (length(x)>.Machine$integer.max/40) stop("Too many distinct marginal pairs.")
  P <- .rank_program(x,y,k,weight)
  # A positive change requires at least one additional exceedance.
  lower <- max(low,-sum(weight*pmax(0,y-x)),.rank_min(P,1))
  upper <- min(high,sum(weight*pmax(0,x-y)),-.rank_min(P,-1))
  if (lower>mid+1e-8 || upper<mid-1e-8)
    stop("The independent-block calculation is outside the paired bounds.")
  c(min(lower,mid),mid,max(upper,mid),low,high)
}

#' Bound the difference of two exceedance count probabilities
#' @export
gev_risk_difference <- function(object,reference,level=NULL,at.least=1L,
                                newdata=NULL,time=NULL,blocks=NULL) {
  if (!requireNamespace("lpSolve",quietly=TRUE))
    stop("Install lpSolve to compute paired probability bounds.")
  if (is.numeric(object) || is.numeric(reference)) {
    valid <- function(x) is.numeric(x) && is.null(dim(x)) && length(x)>0L &&
      all(is.finite(x) & x>=0 & x<=1)
    if (!valid(object) || !valid(reference) || length(object)!=length(reference) ||
        !identical(names(object),names(reference)) || !is.null(level) ||
        !is.null(newdata) || !is.null(time) || !is.null(blocks))
      stop("Supply two aligned probability vectors without level or design arguments.")
    n <- length(object)
    a <- list(p=unname(object),q=unname(1-object))
    b <- list(p=unname(reference),q=unname(1-reference))
  } else {
    if (!.scalar_number(level)) stop("Specify one finite level for both models.")
    get.path <- function(f) .risk_path(f,newdata,time,blocks)
    x <- get.path(object)
    y <- get.path(reference)
    n <- x$n
    if (n!=y$n || (is.data.frame(object) && is.data.frame(reference) &&
        !identical(rownames(object),rownames(reference))))
      stop("Align the two paths by block before comparing them.")
    a <- .block_probs(x,level)
    b <- .block_probs(y,level)
  }
  if (!is.numeric(at.least) || !is.null(dim(at.least)) || !length(at.least) ||
      any(!is.finite(at.least) | at.least<1 | at.least>n | at.least!=floor(at.least)))
    stop("Specify integer counts from one to the number of blocks.")
  z <- t(vapply(as.integer(at.least),function(k).paired_risk(a,b,n,k),numeric(5L)))
  data.frame(blocks=n,at.least=as.integer(at.least),
             lower=z[,1L],independent=z[,2L],upper=z[,3L],
             separate.lower=z[,4L],separate.upper=z[,5L],row.names=NULL)
}
