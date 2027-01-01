library(GLmom)
fail <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
same <- function(a,b,tol=2e-9)
  stopifnot(length(a)==length(b),max(abs(a-b))<tol)
data(haenam)
d <- data.frame(y=haenam$X1,t=seq(-1,1,length.out=nrow(haenam)))
k <- c(-.4,-.25,-.1,0,1e-12,.12,.26,.45)
P <- c(10,50,100)
set.seed(290)
# Compare the two independent paths to the same stationary estimate.
for (j in 0:1) {
  old <- ma.gev(d$y,quant=1-1/P,weight=paste0("like",j),shape=k,varcom=FALSE)
  new <- ma.gev(d$y,quant=1-1/P,weight=paste0("like",j),shape=k,
                varcom=FALSE,aic="smooth")
  same(new$w.ma,sqrt(old$w.ma)/sum(sqrt(old$w.ma)))
  old$aic.rule <- NULL
  diff <- compare_ma(old,new)
  same(diff$total,diff$weights)
  for (rule in c("legacy","smooth")) {
    m <- gev_ma(y~1,d,shape=k,trim=j,aic=rule)
    a <- if (rule=="legacy") old else new
    same(m$candidates$weight,a$w.ma)
    same(predict(m,P)[1,],a$qua.ma)
    same(gev_risk(m,a$qua.ma,blocks=3)$independent,1-(1-1/P)^3)
    stopifnot(nrow(predict(m))==nrow(d),sum(!m$retained)==j)
  }
}
stopifnot(fail(ma.gev(d$y,weight="med",aic="smooth")),
          fail(gev_ma(y~t,d,shape=0)),fail(gev_ma(y~t,d,shape=rev(k))),
          fail(gev_ma(y~t,d,shape=k,trim=nrow(d)-2L)))
# Direct check from the reported coefficients in observation units.
sl <- list(location=c(t=8),log.scale=c(t=.34))
m <- gev_ma(y~t,d,~t,k,trim=1,slopes=sl,aic="smooth")
nd <- data.frame(t=c(0,1,1.5))
v <- m$candidates
ok <- which(v$weight>0)
stopifnot(any(v$status=="outside support"),sum(v$weight)>0.99999999)
same(m$location,8)
same(m$log.scale,.34)
i <- m$retained
r <- d$y-8*d$t
stopifnot(which(!i)==which.min((r-mean(r))*exp(-.34*d$t)))
for (a in ok) {
  z <- ((r-v$location[a])*exp(-v$log.scale[a]-.34*d$t))[i]
  xi <- k[a]
  mid <- if (abs(xi)<1e-10) .5772156649015329 else -expm1(lgamma(1+xi))/xi
  spread <- if (xi==0) log(2) else -gamma(1+xi)*expm1(-xi*log(2))/xi
  same(c(mean(z),mean(stats::dist(z))/2),c(mid,spread))
  u <- if (xi==0) -z else log1p(-xi*z)/xi
  same(v$nll[a],sum(v$log.scale[a]+.34*d$t[i]+(xi-1)*u+exp(u)))
}
w <- exp(min(v$nll)-v$nll)
same(v$weight,w/sum(w))
q <- function(g,t) {
  zz <- vapply(k[ok],function(xi) if (xi==0) g else -expm1(-xi*g)/xi,0)
  8*t+sum(v$weight[ok]*v$location[ok])+exp(.34*t)*sum(v$weight[ok]*exp(v$log.scale[ok])*zz)
}
pred <- predict(m,P,nd)
for (j in seq_along(P)) same(pred[,j],q(-log(-log1p(-1/P[j])),nd$t))
prob <- vapply(nd$t,function(t) {
  g <- uniroot(function(g) q(g,t)-350,c(-5,15),tol=1e-12)$root
  -expm1(-exp(-g))
},0)
same(gev_risk(m,350,newdata=nd)$independent,1-prod(1-prob))
r2 <- gev_design(m,.12,2,newdata=nd)$independent
same(gev_risk(m,r2,2,newdata=nd)$independent,.12)
stopifnot(fail(gev_risk(m,350,blocks=1)),fail(predict(m,10,data.frame(x=1))),
          identical(gev_extrapolation(m,nd)$in.hull,c(TRUE,TRUE,FALSE)))
g <- gev_scenarios(list(a=list(object=m,newdata=nd),b=list(object=m,newdata=nd[3:1,,drop=FALSE])),
                   c(a=.35,b=.65))
same(gev_risk(g,350)$independent,1-prod(1-prob))
# Changing the response unit or the order of observations preserves the result.
s <- transform(d,y=17+y/1000)[sample(nrow(d)),]
sl$location <- sl$location/1000
b <- gev_ma(y~t,s,~t,k,trim=1,slopes=sl,aic="smooth")
same(1000*(predict(b,P,nd)-17),pred,1e-7)
# Two mathematical roots, with two, one, or no admissible solutions.
rare <- function(y) gev_ma(y~1,data.frame(y=y,s=c(1,rep(0,5))),~s,c(-.6,0),
                           slopes=list(log.scale=c(s=-log(1000))))
a <- try(rare(c(0,1,0,0,0,0)),silent=TRUE)
stopifnot(inherits(a,"try-error"),grepl("Two admissible",a))
one <- rare(c(0,1,1.01,.99,1.02,.98))
none <- rare(c(1,0,.01,-.01,.02,-.02))
stopifnot(one$candidates$roots[1]==2,one$candidates$weight[1]>0,
          none$candidates$roots[1]==0,none$candidates$weight[1]==0)
# Inversion near Gumbel and under a very heavy tail.
edge <- gev_ma(y~1,d,shape=c(-.99,-1e-300,0,1e-20))
same(gev_risk(edge,predict(edge,1e5)[1,1],blocks=1)$independent,1e-5)
# A positive weight times the component scale can round to zero.
# It must not disable prediction from the other components.
set.seed(76572498)
t <- seq(-1,1,length.out=30)
g <- -log(-log(runif(30)))
y <- .5*t-exp(log(3)/2*t)*expm1(-.35*g)/.35
a <- gev_ma(y~t,data.frame(y=y,t=t),shape=seq(-.4,.3,.05),init.rob=FALSE)
q <- predict(a,100,data.frame(t=1.25))[1,1]
same(gev_risk(a,q,newdata=data.frame(t=1.25))$independent,.01)
