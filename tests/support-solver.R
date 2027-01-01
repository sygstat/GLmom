library(GLmom)
fails <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
data(PhliuAgromet)
x <- PhliuAgromet$prec
set.seed(42)
a <- glme.gev11(x,ntry=3,method="support",strict.beta=TRUE)
set.seed(42)
b <- glme.gev11(x,ntry=3)
stopifnot(a$convergence==0,max(abs(a$para.glme-b$para.glme))<1e-3,
  abs(a$nllh.glme-b$nllh.glme)<1e-6,all(gev_support(a)$inside),
  !a$beta.outside,fails(glme.gev11(x,opt.choose="gof",method="support")))
set.seed(42)
f <- glme.gev11(x/1000,ntry=3,method="support")
stopifnot(max(abs(1000*predict(f)-predict(a)))<1e-3)
s <- sensitivity(a,pen=c("beta","ms"),return.period=50,delete=1)
stopifnot(nrow(s)==4L,all(s$status=="ok"))
set.seed(712)
z <- gev_bootstrap(a,function(m) {
  stopifnot(m$control$method=="support",m$spec$strict.beta)
  as.vector(predict(m,50,time=40))
},B=3)
stopifnot(any(z$ok))
# Recover a strict-beta estimate for a small sample with declining scale.
set.seed(762000L+2L)
n <- 60
t <- sort(sample.int(n+5,n))
g <- -log(-log(runif(n)))
y <- 100+20*t/n+15*exp(-t/n)*expm1(.45*g)/.45
z <- glme.gev11(y,init.rob=FALSE,method="support",strict.beta=TRUE,time=t)
stopifnot(!z$beta.outside,all(gev_support(z)$inside),
          abs(z$nllh.glme+6.341618)<1e-4)
# Compare analytic and finite-difference derivatives away from a kink.
prep <- getFromNamespace(".support_data","GLmom")
ev <- getFromNamespace(".support_eval","GLmom")
penalty <- getFromNamespace(".stationary_penalty","GLmom")
p <- a$para.wls
for (pen in c("beta","cd","ms","norm")) {
  P <- prep(x,p[2]*a$time,p[4]*a$time,p[c(1,3,5)],penalty(pen))
  for(k in c(-.13,1e-5,.18)) {
    v <- c(-.2,.1,k)
    E <- ev(v,P)
    h <- 1e-6
    deriv <- apply(diag(3)*h,1,function(d) (ev(v+d,P)$value-ev(v-d,P)$value)/(2*h))
    stopifnot(max(abs(deriv-E$gradient)/(1+abs(deriv)))<1e-5)
  }
}
# Check untrimmed ranks against the general lmomco implementation,
# including ties, large offsets, and a long series.
rank3 <- getFromNamespace(".rank_l3","GLmom")
set.seed(44)
for(n in c(6L,10L,101L,500L)) {
  for (y in list(rnorm(n),round(rnorm(n),1),1e5+rnorm(n))) {
    ref <- lmomco::TLmoms(y,nmom=3)$lambdas
    stopifnot(max(abs(rank3(y)-ref))<1e-9)
  }
}
