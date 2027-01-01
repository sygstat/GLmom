library(GLmom)
data(fremantle,package="ismev")
d <- transform(fremantle,grp=factor(Year%%2L,labels=c("a","b")))
bad <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
same <- function(a,b,tol=1e-8)
  stopifnot(length(a)==length(b),max(abs(a-b))<tol)
x <- gev_regression(SeaLevel~Year+grp,d,~SOI,init.rob=FALSE)
b <- x$fits$no
sl <- list(log.scale=b$log.scale[-1],location=rev(b$location[-1]))
fit <- function(s) gev_regression(SeaLevel~Year+grp,d,~SOI,slopes=s)
m <- fit(sl)
stopifnot(all(m$status$ok),all(x$status$ok))
same(coef(m)[1,],coef(x)[1,])
same(predict(m,10,d)[,,1L],predict(x,10,d)[,,1L])
for (z in m$fits) {
  same(z$location[names(sl$location)],sl$location)
  same(z$log.scale["SOI"],sl$log.scale)
}
for (s in list(list(),1,sl[1],sl[2],c(sl,sl[1]),
   c(sl,list(missing=1)),list(location=c(1,2),log.scale=c(SOI=0)),
   list(location=c(Year=1,grpb=Inf),log.scale=c(SOI=0)),
   list(location=c(Year=1,grpb=0),log.scale=c(x=0)),
   list(location=c(Year=1,Year=2),log.scale=c(SOI=0)),
   list(location=c(Year=1,grpb=0),log.scale=c(SOI=1000))))
  stopifnot(bad(fit(s)))
fixed <- gev_regression(SeaLevel~Year,d,slopes=list(location=c(Year=.001)))
same(coef(fixed)[,"mu.Year"],rep(.001,2))
scale <- gev_regression(SeaLevel~1,d,~SOI,slopes=list(log.scale=c(SOI=0)))
same(coef(scale)[,"log.sigma.SOI"],c(0,0))
annual <- gev_regression(SeaLevel~Year,d,slopes=list(location=c(Year=0)))$fits$no
same(predict(scale,50,d)[,,1L],predict(annual,50,d))
set.seed(1202)
for (z in fixed$fits) {
  boot <- gev_bootstrap(z,function(f) f$location["Year"],B=4)
  stopifnot(all(boot$ok))
  same(boot$draws,rep(.001,4))
}
boot <- gev_bootstrap(fixed,function(f)coef(f)[,"mu.Year"],B=3,generate="no")
stopifnot(all(boot$ok))
same(boot$draws,rep(.001,6))
