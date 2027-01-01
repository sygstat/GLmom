# Linear coefficients for F = L3 - tau L2 and G = L1 - gamma/log(2) L2.
.root_weights <- function(n) {
  j <- seq_len(n)-1
  u <- 2*j/(n-1)-1
  v <- 6*j*(j-1)/(n-1)/(n-2)-6*j/(n-1)+1
  b <- (v-(2*log(3)/log(2)-3)*u)/n
  a <- (1-.57721566490153286/log(2)*u)/n
  list(low=c(pmax(0,b),pmin(0,b)),high=c(pmin(0,b),pmax(0,b)),
       g1=c(a,rep(0,n)),g2=c(rep(0,n),a),j=seq_len(2*n))
}

# For r_i(m)=(y_i-m)/v_i the minimum and maximum are affine over
# the whole interval if their indices agree at its two ends. Then
# each normalized p_i, including the position of zero, is fractional
# linear, with both extrema at the ends. Otherwise enclose using a
# common, wider pair of endpoints. Bound the ordered coordinates
# by ordering the bounds. Retain both p and its complement.
.root_box <- function(r,s) {
  a <- which.min(r); b <- which.max(r)
  l <- r[a]; h <- r[b]
  if (a==which.min(s) && b==which.max(s)) {
    d <- h-l; e <- s[b]-s[a]
    if (min(d,e)<=0) return(NULL)
    x <- c(r,0); y <- c(s,0)
    p <- (x-l)/d; q <- (h-x)/d
    u <- (y-s[a])/e; v <- (s[b]-y)/e
    n <- length(x)
    bounds <- function(x,y)
      c(sort.int(pmin(x[-n],y[-n])),sort.int(pmax(x[-n],y[-n])),
        min(x[n],y[n]),max(x[n],y[n]))
    lo <- bounds(p,u)
    hi <- bounds(-q,-v)
    return(list(p=lo,q= -hi))
  }
  l <- min(s)
  if (h<=l) return(NULL)
  x <- c(sort.int(s),sort.int(r),0,0)
  list(p=(x-l)/(h-l),q=(h-x)/(h-l))
}

# At a trial h, the skewness difference and the transformed mean
# discrepancy must cross zero in the same direction. An interval
# whose ranges have strictly opposite signs cannot contain a root.
.root_exclude <- function(box,w,h) {
  if (is.null(box)) return(c(0,h))
  p <- box$p; q <- box$q
  n <- length(p)
  step <- 1
  left <- -Inf; right <- Inf
  for (k in 1:48) {
    t <- abs(h)
    if(t==0) z <- p else if(t<.5) z <- -log1p(p*expm1(-h))/h else
      if(h>0) z <- -log(q+p*exp(-t))/t else z <- 1+log(p+q*exp(-t))/t
    y <- z[w$j]
    flo <- sum(w$low*y); fhi <- sum(w$high*y)
    glo <- sum(w$g1*y)-z[n]; ghi <- sum(w$g2*y)-z[n-1L]
    guard <- 1e-11
    if(flo>guard && ghi< -guard) return(c(-1,h))
    if(fhi< -guard && glo>guard) return(c(1,h))
    if(flo>guard || glo>guard) right <- h else
      if(fhi< -guard || ghi< -guard) left <- h else break
    if (k<48) {
      if(is.finite(left) && is.finite(right)) h <- (left+right)/2 else {
        h <- if(is.finite(left)) h+step else h-step
        step <- step*2
      }
      if(abs(h)>80) return(c(0,sign(h)*80))
    }
  }
  c(0,h)
}

.root_regions <- function(y,v,tol=1e-5,max.cells=4096L) {
  w <- .root_weights(length(y))
  edges <- matrix(0,nrow=max.cells+1L,ncol=3L)
  used <- 0L; leaves <- 0L
  visit <- function(l,u,r,s,h) {
    limited <- used>=max.cells
    if (!limited) {
      used <<- used+1L
      test <- .root_exclude(.root_box(r,s),w,h)
      if(test[1L]!=0) return(invisible(NULL))
    }
    if (u-l<=tol || limited) {
      leaves <<- leaves+1L
      edges[leaves,] <<- c(l,u,as.numeric(limited))
    } else {
      m <- (l+u)/2
      t <- (y-m)/v
      visit(l,m,r,t,test[2L])
      visit(m,u,t,s,test[2L])
    }
    invisible(NULL)
  }
  visit(0,1,y/v,(y-1)/v,0)
  list(cells=edges[seq_len(leaves),,drop=FALSE],evaluated=used)
}
