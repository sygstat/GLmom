# Test the exported nonstationary quantile and internal return-level path.
# Source-mode replay: Rscript -e 'source("R/ran.gev.R"); source("tests/regression-gev-zero-shape.R")'
if (!exists("quagev.NS", mode="function")) {
  library(GLmom)
  qns.gev_all <- getFromNamespace("qns.gev_all", "GLmom")
  qns.gev11 <- getFromNamespace("qns.gev11", "GLmom")
}
checks <- list()
check <- function(name, expr) {
  ok <- tryCatch({ force(expr); TRUE }, error=function(e) { message(conditionMessage(e)); FALSE })
  checks[[name]] <<- ok
  cat(if(ok) "PASS " else "FAIL ", name, "\n", sep="")
}
same <- function(x,y,tol=1e-12) isTRUE(all.equal(x,y,tolerance=tol,check.attributes=FALSE))
p <- c(.01,.2,.5,.9,.99)
t <- 1:4
mu <- 3+.4*t
scale <- exp(.2+.03*t)
z <- -log(-log(p))
reference <- function(shape) {
  # Taylor expansion, including the exact zero-shape limit; used only for tiny shapes.
  outer(mu,rep(1,length(p))) + outer(scale,z-shape*z^2/2+shape^2*z^3/6)
}
check("zero shape: finite time-varying Gumbel quantile matrix", {
  a <- quagev.NS(p,c(3,.4,.2,.03,0),4,"gev11")
  stopifnot(identical(dim(a),c(4L,5L)),all(is.finite(a)),same(a,reference(0)))
})
check("near-zero shapes: both signs", {
  for (xi in c(-1e-15,1e-15,-1e-9,1e-9)) {
    a <- quagev.NS(p,c(3,.4,.2,.03,xi),4,"gev11")
    stopifnot(same(a,reference(xi)))
  }
})
check("moderate finite nonzero shapes preserve the GEV CDF", {
  for (xi in c(-.4,-.1,.1,.4)) {
    a <- quagev.NS(p,c(3,.4,.2,.03,xi),4,"gev11")
    std <- sweep(sweep(a,1,mu,"-"),1,scale,"/")
    cdf <- exp(-(1-xi*std)^(1/xi))
    stopifnot(same(cdf,matrix(rep(p,each=4),4),1e-11))
  }
})
check("other nonstationary models and scalar shape", {
  for (model in c("gev01","gev10","gev20")) {
    par <- switch(model,gev01=c(3,.2,.03,0),gev10=c(3,.4,.2,0),gev20=c(3,.4,.05,.2,0))
    loc <- switch(model,gev01=rep(3,4),gev10=mu,gev20=mu+.05*t^2)
    sc <- if(model=="gev01") scale else rep(exp(.2),4)
    a <- quagev.NS(.9,par,4,model)
    stopifnot(is.null(dim(a)),same(a,loc+sc*(-log(-log(.9)))))
  }
})
check("return levels at arbitrary and consecutive years", {
  years <- c(2,4,9)
  Tp <- 20
  q <- qns.gev_all(Tp,c(3,.4,.2,.03,0),years,"gev11")
  stopifnot(same(q,3+.4*years+exp(.2+.03*years)*(-log(-log(1-1/Tp)))))
  stopifnot(same(qns.gev11(Tp,c(3,.4,.2,.03,0),t),quagev.NS(1-1/Tp,c(3,.4,.2,.03,0),4,"gev11")))
})
cat(sum(unlist(checks)),"/",length(checks)," checks passed\n",sep="")
if(!all(unlist(checks))) stop("GEV regression failed")
