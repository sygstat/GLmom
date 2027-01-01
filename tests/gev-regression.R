library(GLmom)
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
fail <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
same <- function(x,y,tol=1e-7) stopifnot(length(x)==length(y),max(abs(x-y))<tol)
pen <- c(LME="no",MS="ms",Beta="beta")
set.seed(101)
m <- gev_regression(SeaLevel~t+SOI,d,~SOI,pen)
stopifnot(all(m$status$ok))
set.seed(101)
l <- lme.gev(SeaLevel~t+SOI,d,log.scale=~SOI)
same(coef(m)[1,],coef(l),1e-12)
s <- data.frame(t=40,SOI=c(-1,0,1))
q <- predict(m,c(10,100),s)
stopifnot(identical(dim(q),c(3L,2L,3L)))
same(q[,,1],predict(l,c(10,100),s))
for(k in c("mu.t","mu.SOI","log.sigma.SOI"))
  stopifnot(length(unique(coef(m)[,k]))==1L)
set.seed(101)
reverse <- gev_regression(SeaLevel~t+SOI,d,~SOI,rev(pen))
same(predict(reverse,100,s)[,1,3:1],q[,2,],1e-12)
ms <- m$fits$MS
stopifnot(all(gev_support(ms)$inside),all(gev_extrapolation(ms,s)$in.hull))
same(predict(ms,100,s),q[,2,2])
r <- gev_risk(ms,1.9,newdata=s)
w <- gev_design(ms,r$independent,newdata=s)
same(w$independent,1.9,1e-6)
# Compare an independently evaluated fixed-weight criterion.
k <- ms$xi
u <- coef(ms)
z <- (d$SeaLevel-u[1]-u[2]*d$t-u[3]*d$SOI)/exp(u[4]+u[5]*d$SOI)
g <- -log1p(-k*z)/k
e <- lmomco::TLmoms(g,nmom=3)$lambdas-c(.57721566,.69314718,.11778304)
V <- matrix(c(.0053986209,.0015941445,.0004516406,.0015941445,.0012886186,
   .0005222434,.0004516406,.0005222434,.0005117520),3,3)*300/86
value <- sum(e*solve(V,e))/2+log(det(V))/2+1.5*log(2*pi)-dbeta(k+.5,6,9,log=TRUE)
same(ms$objective,value,1e-9)
# Change the units and shift the time origin.
set.seed(101)
v <- gev_regression(mm~Year+SOI,transform(d,mm=1000*SeaLevel),~SOI,pen)
same(predict(v,c(10,100),transform(s,Year=t+1896))/1000,q,1e-6)
# A failed LME must not remove a valid penalized fit.
set.seed(2)
z <- data.frame(y=c(rnorm(13),100),x=rnorm(14))
a <- suppressWarnings(gev_regression(y~x,z,init.rob=FALSE))
stopifnot(identical(a$status$ok,c(FALSE,TRUE)),is.null(a$fits$no),
          all(is.na(predict(a)[,,1])),all(is.finite(predict(a)[,,2])),
          fail(gev_bootstrap(a,function(x)1,B=2,generate="ms")))
# Paired parametric draws can be reconstructed with the same random stream.
stat <- function(x) {
  pre <- predict(x,100,s)[,1,]
  pre[,"MS"]-pre[,"LME"]
}
set.seed(66)
bb <- gev_bootstrap(m,stat,B=4L,generate="MS")
stopifnot(all(bb$ok),fail(gev_bootstrap(m,stat,2)),
          fail(gev_bootstrap(m,stat,2,generate="ms")),
          fail(gev_bootstrap(ms,stat,2,generate="MS")))
set.seed(66)
f <- gev_support(ms)
g <- -log(-log(runif(nrow(f))))
# Check the inverse independently, then refit the very same simulation
# as the bootstrap. A different math library can change an optimizer path.
inverse <- getFromNamespace(".exp_delta","GLmom")
h <- -inverse(-ms$xi*g)/ms$xi
stopifnot(max(abs(-log1p(-ms$xi*h)/ms$xi-g))<1e-12)
y <- f$mu+f$sigma*h
again <- gev_regression(SeaLevel~t+SOI,transform(d,SeaLevel=y),~SOI,pen)
same(stat(again),bb$draws[1,],1e-9)
set.seed(66)
single <- gev_bootstrap(ms,B=2L)
same(single$draws[1,],coef(again$fits$MS))
stopifnot(fail(gev_regression(SeaLevel~1,d)),
          fail(gev_regression(SeaLevel~t,d,~SeaLevel)),
          fail(gev_regression(SeaLevel~t,d,pen=c("bad"))))
for(ps in list(c("park","norm","cd","cannon"),
               list(strict=list(pen="ms",strict.beta=TRUE,pen.weight="3/n")))) {
  z <- gev_regression(SeaLevel~1,d,~SOI,pen=ps,init.rob=FALSE)
  stopifnot(all(z$status$ok))
}
same(z$fits$strict$pen.weight,3/86)
