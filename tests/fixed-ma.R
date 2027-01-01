library(GLmom)
data(haenam)
x <- haenam$X1
set.seed(11)
k <- c(-.4,-.2,-.1,0,1e-9,.1,.2)
a <- ma.gev(x,weight="like0",shape=k,B=30)
b <- ma.gev(x,weight="like1",shape=k,B=30)
for (m in list(a,b)) {
  stopifnot(identical(m$pick_xi,k),m$run_kpar==1,all(m$candidates[,3]==k),
            max(abs(predict(m,c(50,100,200))-m$qua.ma))<1e-6,
            all(is.finite(m$fixw.se.ma)),all(is.finite(m$ranw.se.ma)))
}
# Independent Gumbel candidate and constant likelihood offset.
y <- sort(x)
l2 <- sum((2*seq_along(y)-length(y)-1)*y)/(length(y)*(length(y)-1))
sc <- l2/log(2)
mu <- mean(y)-0.5772156649015329*sc
z <- (y-mu)/sc
nll <- getFromNamespace(".gev_nll","GLmom")
stopifnot(max(abs(a$candidates[4,]-c(mu,sc,0))) < 1e-8,
          abs(nll(c(mu,sc),0,y) - sum(log(sc)+z+exp(-z))) < 1e-8,
          abs(nll(c(mu,sc),1e-10,y)-nll(c(mu,sc),0,y)) < 1e-6)
parts <- compare_ma(a,b)
stopifnot(max(abs(parts$candidates))<1e-8,
          max(abs(parts$total-parts$quantiles-parts$weights))<1e-8)
other <- ma.gev(x,shape=c(-.35,-.25,-.1),B=30,varcom=FALSE)
parts <- compare_ma(a,other)
stopifnot(any(abs(parts$candidates)>1),
          max(abs(parts$total-parts$candidates-parts$quantiles-parts$weights))<1e-8)
bayes <- ma.gev(x,shape=c(-.35,-.25,-.1),B=30,varcom=FALSE,bma=TRUE)
stopifnot(max(abs(predict(bayes,c(50,100,200))-bayes$qua.bma))<1e-6,
          inherits(try(compare_ma(a,bayes),silent=TRUE),"try-error"))
for (invalid in list(c(0,0),c(-1,.2),c(0,NA_real_),c(.2,.1))) {
  stopifnot(inherits(try(ma.gev(x,shape=invalid),silent=TRUE),"try-error"))
}
# Check dimensions and covariance in the original units.
set.seed(11)
scaled <- ma.gev(x/1000,weight="like0",shape=k,B=30)
units <- c(1000,1000,1)
stopifnot(identical(scaled$data,x/1000),max(abs(scaled$qua.ma*1000-a$qua.ma))<1e-5,
          max(abs(scaled$fixw.se.ma*1000-a$fixw.se.ma))<1e-6,
          max(abs(scaled$lme.cov3*outer(units,units)-a$lme.cov3))<1e-5,
          max(abs(scaled$candidates[,1:2]*1000-a$candidates[,1:2]))<1e-5)
