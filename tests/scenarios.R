library(GLmom)
bad <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
eq <- function(x,y,tol=1e-10) stopifnot(length(x)==length(y),max(abs(x-y))<tol)
# Choose Gumbel locations from known exceedance probabilities at zero.
params <- function(p) data.frame(mu=log(-log1p(-p)),sigma=1,xi=0)
a <- params(c(.1,.1))
b <- params(c(.9,.9))
m <- gev_scenarios(list(low=a,high=b),c(high=3,low=1))
z <- gev_risk(m,0,1:2)
eq(z$expected,c(1.4,1.4))
eq(z$independent,c(.25*.19+.75*.99,.25*.01+.75*.81))
eq(z$lower,c(.7,.6))
eq(z$upper,c(.8,.7))
stopifnot(abs(z$independent[1]-(1-.3^2))>.1)
# Exhaustive small Poisson-binomial oracle for varying margins.
p <- c(.2,.1,.6,.3)
u <- c(.05,.9,.7,.85)
prob <- function(p) {
  events <- as.matrix(expand.grid(rep(list(0:1),length(p))))
  mass <- apply(events,1,function(y)prod(p^y*(1-p)^(1-y)))
  vapply(seq_along(p),function(k)sum(mass[rowSums(events)>=k]),0)
}
w <- gev_scenarios(list(x=params(p),y=params(u)),c(x=1,y=2))
eq(gev_risk(w,0,1:4)$independent,(prob(p)+2*prob(u))/3)
for (k in 1:4) {
  q <- gev_design(w,c(.15,.35),k)
  for(nm in c("lower","independent","upper"))
    eq(gev_risk(w,q[[nm]],k)[[nm]],q$risk)
}
# Inversion of a mixture differs from averaging its quantiles.
one <- gev_scenarios(list(x=a[1,],y=b[1,]),c(x=1,y=1))
q <- gev_design(one,.01)
stopifnot(q$lower==q$upper,abs(q$independent-
        mean(c(a$mu,b$mu))-(-log(-log(.99))))>.2)
eq(gev_risk(one,q$independent)$independent,.01)
# Disjoint supports give a plateau. Choose its left end.
two <- gev_scenarios(list(x=data.frame(mu=0,sigma=1,xi=.5),
                          y=data.frame(mu=12,sigma=1,xi=-.5)),c(x=1,y=1))
eq(gev_design(two,.5)$independent,2,1e-6)
stopifnot(bad(gev_scenarios(list(x=a,y=b[1,]),c(x=1,y=2))),
          bad(gev_scenarios(list(x=a,y=b),c(x=0,y=2))),
          bad(gev_scenarios(list(x=a,y=b),c(1,2))),
          bad(gev_scenarios(list(x=a,y=b),c(x=1,z=2))),
          bad(gev_scenarios(list(x=a,x=b),c(x=1,y=2))),
          bad(gev_risk(m,0,blocks=2)),bad(gev_design(w,.2,5)))
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
f <- glme.gev(d$SeaLevel,method="profile",pen="no")
r <- lme.gev(SeaLevel~t+SOI,d,init.rob=FALSE)
nd <- data.frame(t=94:96,SOI=c(1,-1,0))
both <- gev_scenarios(list(fixed=list(object=f,blocks=3),
                      trend=list(object=r,newdata=nd)),c(fixed=.4,trend=.6))
eq(gev_risk(both,1.9,1:3)$independent,
  .4*gev_risk(f,1.9,1:3,blocks=3)$independent+
  .6*gev_risk(r,1.9,1:3,newdata=nd)$independent)
