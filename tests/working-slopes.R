library(GLmom)
same <- function(a,b,tol=1e-8)
  stopifnot(length(a)==length(b),max(abs(a-b))<tol)
fail <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
for (s in list(NULL,NA_real_,c(.1,.2),0,-.1,"x",NaN))
  stopifnot(fail(gumbel_slopes(s)))
set.seed(92)
d <- data.frame(t=seq(-1,1,length.out=44),u=sin(1:44),group=factor(rep(1:2,22)))
d$y <- 2+d$t+d$u-exp(.3*d$t)*log(-log(runif(44)))
nd <- data.frame(t=c(.5,1,1.1),u=c(.4,.2,0),group=factor(c(1,2,1)))
k <- c(-.3,-.1,0,.2)
sp <- gumbel_slopes(.2)
fit <- function(z,slopes=sp) gev_ma(y~t+u,z,~t+group,shape=k,slopes=slopes,
                                    trim=1,aic="smooth")
m <- fit(d)
a <- m$working
X <- model.matrix(y~t+u,d)
S <- model.matrix(~t+group,d)
# Numerical gradient of the independent, unstandardized criterion.
objective <- function(p) {
  logscale <- drop(S%*%p[4:6])
  r <- (d$y-drop(X%*%p[1:3]))*exp(-logscale)
  sum(logscale+r+exp(-r))+var(logscale)/(2*.2^2)
}
p <- c(a$location,a$log.scale)
J <- diag(1e-5,6)
grad <- apply(J,2,function(h) (objective(p+h)-objective(p-h))/2e-5)
stopifnot(max(abs(grad))<1e-6)
# A change of basis and factor coding must not change the penalty.
recode <- function(x) transform(x,v=10+2*t,w=t-u,group=relevel(group,"2"),y=5+3*y)
b <- gev_ma(y~v+w,recode(d),~v+group,k,slopes=sp,trim=1,aic="smooth")
same(predict(b,100,recode(transform(nd,y=0))),5+3*predict(m,100,nd))
same(m$candidates$weight,b$candidates$weight)
f <- gev_regression(y~t+u,d,~t+group,slopes=sp)
stopifnot(all(f$status$ok))
for (g in f$fits) {
  same(g$location[-1L],m$location)
  same(g$log.scale[-1L],m$log.scale)
}
# A working fit is refitted even when supplied through 'slopes'.
stat <- function(x) c(x$location,x$log.scale,drop(predict(x,100,nd)))
set.seed(21)
boot <- gev_bootstrap(m,stat,B=4)
stopifnot(all(boot$ok),sd(boot$draws[,1])>0,fail(gev_bootstrap(m,B=4)))
set.seed(21)
for (i in 1:4) {
  z <- -log(-log(runif(nrow(d))))
  v <- m$candidates
  y <- d$y*0
  for (j in which(v$weight>0)) {
    g <- if (k[j]==0) z else -expm1(-k[j]*z)/k[j]
    y <- y+v$weight[j]*(X%*%c(v$location[j],m$location)+
                    exp(S%*%c(v$log.scale[j],m$log.scale))*g)
  }
  draw <- d
  draw$y <- drop(y)
  same(boot$draws[i,],stat(fit(draw)),1e-7)
}
fixed <- fit(d,list(location=m$location,log.scale=m$log.scale))
b <- gev_bootstrap(fixed,stat,B=3)
stopifnot(all(b$ok),max(abs(b$draws[,1]-m$location[1]))<1e-12)
# The training and forecast paths are kept separate.
mods <- list(trend=function(x) gev_ma(y~t,x,~t,k,slopes=sp),
             fixed=function(x) gev_ma(y~1,x,shape=k))
spl <- list(last=list(train=1:40,test=41:44))
h <- gev_horizon(mods,d,spl,"y",level=4,time="t")
stopifnot(all(h$fixed$ok))
same(h$fixed$estimate[1],gev_risk(mods$trend(d[1:40,]),4,
                                 newdata=d[41:44,"t",drop=FALSE])$independent)
same(h$fixed$estimate[2],gev_risk(mods$fixed(d[1:40,]),4,blocks=4)$independent)
# A location-only working fit and an intercept-only model also work.
a <- gev_ma(y~t,d,shape=k,slopes=gumbel_slopes())
b <- gev_ma(y~1,d,shape=k,slopes=gumbel_slopes())
stopifnot(!length(a$log.scale),!length(b$log.scale),!length(b$location))
same(predict(b,100),predict(gev_ma(y~1,d,shape=k),100))
