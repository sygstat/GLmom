library(GLmom)
fails <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
# Training design is a triangle. One new row is inside each range but
# above the diagonal. Check the primal and separating certificates.
set.seed(31)
d <- data.frame(x=rep(c(0,1,0),15),s=rep(c(0,0,1),15),y=rnorm(45))
fit <- lme.gev(y~x,d,init.rob=FALSE,log.scale=~s)
new <- data.frame(x=c(0,.25,.5,.8,2),s=c(1,.25,.5,.8,.5))
z <- gev_extrapolation(fit,new,details=TRUE)
stopifnot(identical(z$summary$in.range,c(TRUE,TRUE,TRUE,TRUE,FALSE)),
          identical(z$summary$in.hull,c(TRUE,TRUE,TRUE,FALSE,FALSE)),
          all(z$weights>=0),max(abs(rowSums(z$weights)-1))<1e-10,
          max(abs(z$summary$upper-sqrt(rowSums((z$weights%*%z$training-z$proposed)^2))))<1e-9)
for (i in 4:5) {
  gap <- sweep(z$training,2,z$proposed[i,])%*%z$directions[i,]
  stopifnot(min(gap)>0,abs(min(gap)-z$summary$lower[i])<1e-9)
}
f <- lme.gev(y~x+s,d,init.rob=FALSE)
stopifnot(all(gev_extrapolation(f,d)$in.hull),fails(gev_extrapolation(f,new["x"])),
    all(gev_extrapolation(lme.gev(y~1,d),new)$in.hull),
    fails(gev_extrapolation(f,new,maxit=0)),fails(gev_risk(f,1)),
    abs(gev_design(f,.01,newdata=new[1,])$independent-predict(f,100,newdata=new[1,]))<1e-8)
stat <- function(m) {
  q <- as.vector(predict(m,100,newdata=new[1:2,]))
  c(q,q[2]-q[1])
}
set.seed(32)
b <- gev_bootstrap(f,stat,B=12)
set.seed(32)
v <- gev_support(f)
g <- -log(-log(runif(nrow(d))))
# Check the inverse independently, then refit the very same simulation
# as the bootstrap. A different math library can change an optimizer path.
inverse <- getFromNamespace(".exp_delta","GLmom")
h <- -inverse(-v$xi*g)/v$xi
stopifnot(max(abs(-log1p(-v$xi*h)/v$xi-g))<1e-12)
ds <- transform(d,y=v$mu+v$sigma*h)
check <- stat(lme.gev(y~x+s,ds,init.rob=FALSE))
stopifnot(all(b$ok),max(abs(b$draws[1,]-check))<1e-8,
    max(abs(b$draws[,2]-b$draws[,1]-b$draws[,3]))<1e-12,
    fails(gev_bootstrap(f,B=0)),fails(gev_bootstrap(f,function(m) NA_real_,B=1)))
bad <- gev_bootstrap(f,function(m) {
  if (!identical(m$data,f$data)) stop("simulation failed")
  1
},B=4)
stopifnot(!any(bad$ok),all(is.na(bad$draws)),all(bad$error=="simulation failed"))
data(haenam)
a <- glme.gev(haenam$X1,method="profile",pen.weight="3/n",strict.beta=TRUE)
set.seed(891)
z <- gev_bootstrap(a,B=5)
stopifnot(length(z$ok)==5,any(z$ok),ncol(z$draws)==3)
