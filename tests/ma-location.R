library(GLmom)
data(haenam)
x <- haenam$X1
# Zero mean used to collapse both location bounds to zero.
check <- function(x) {
  set.seed(11)
  m <- ma.gev(x,quant=c(.95,.99),B=40,numk=12,CD=TRUE,remle=TRUE)
  stopifnot(all(is.finite(c(m$qua.CD,m$qua.remle1,m$qua.remle2))),
    abs(lmomco::lmomgev(lmomco::vec2par(m$remle1,"gev"))$lambdas[1]-mean(x))<
      1e-4*sd(x))
  m
}
a <- check(x)
for (shift in c(-mean(x),1e5)) {
  b <- check(x+shift)
  for (key in c("qua.CD","qua.remle1","qua.remle2","qua.mle","qua.ma","zp"))
    stopifnot(max(abs(b[[key]]-shift-a[[key]]))<.02)
  stopifnot(max(abs(b$fixw.se.ma-a$fixw.se.ma))<.01)
}
# A constrained solution must pass independent checks at the returned point.
fit <- getFromNamespace("bounded.solnp","GLmom")
environment(fit) <- new.env(parent=environment(fit))
environment(fit)$solnp <- function(pars,...)
  list(convergence=0L,pars=pars,values=if(pars[1]==1) -100 else 1e6)
q <- fit(rbind(c(1,2),c(2,2)),sum,c(0,0),c(3,3),
         verify=function(a) if(a[1]==1) Inf else 1e6)
stopifnot(q$pars[1]==2,q$value==1e6)
# No clipped shape paired with the covariance of another fit.
delta <- getFromNamespace("gev.rl.delta","GLmom")
environment(delta) <- new.env(parent=environment(delta))
environment(delta)$gev.max <- function(...)list(nllh=Inf)
environment(delta)$gev.fit <- function(...)list(conv=0L,mle=c(0,1,1.2),cov=diag(3))
res <- delta(1:10,quant=.99)
stopifnot(all(is.na(res$mle)),is.null(res$cov),!is.finite(res$nllh))
