library(GLmom)
data(haenam)
x <- haenam$X1
n <- length(x)
error <- function(e) inherits(try(force(e),silent=TRUE),"try-error")
fit <- function(...) glme.gev(x,method="profile",...)
for (bad in list(0,-1,NA,Inf,NaN,TRUE,c(.2,.3),"3/N",NULL,matrix(1)))
  stopifnot(error(fit(pen.weight=bad)))
for (bad in list(1,NA,matrix(TRUE),c(TRUE,FALSE)))
  stopifnot(error(fit(strict.beta=bad)))
stopifnot(error(fit(pen="norm",strict.beta=TRUE)),
          error(fit(pen=function(k) k^2,strict.beta=TRUE)))
a <- fit()
old <- a
old$spec$pen.weight <- old$spec$strict.beta <- old$sample$n <- NULL
b <- fit(pen.weight=1,strict.beta=FALSE)
stopifnot(identical(a$para.glme,b$para.glme),identical(a$nllh.glme,b$nllh.glme),
          identical(profile(old),profile(b)),
          identical(sensitivity(old),sensitivity(b)))
# Compare the public likelihood, the profile criterion and the explicit
# weighted log density independently at the fitted shape.
c1 <- fit(pen.weight="3/n",strict.beta=TRUE)
p <- c1$para.glme
l <- lmomco::lmoms(x,nmom=3)
k0 <- c1$para.lme[3]
lo <- max(-1,k0-.35)
hi <- min(.3,k0+.35)
cost <- log(hi-lo)-dbeta((p[3]-lo)/(hi-lo),6,6+min(3*abs(k0),1),log=TRUE)
z <- profile(c1,xi=p[3])
v <- glme.like(p,x,l,c1$covinv.lmom,c1$lcovdet,mu=-.5,std=.2,lme=c1$para.lme,
               pen="beta",p=6,c1=3,c2=1,pen.weight="3/n",strict.beta=TRUE)
stopifnot(abs(z$penalty-3*cost/n)<1e-12,abs(v-c1$nllh.glme)<1e-9,
          abs(v-z$objective)<1e-9, audit_glme(c1)$status=="within tolerance")
set.seed(211)
opt <- glme.gev(x,pen.weight="3/n",strict.beta=TRUE)
stopifnot(opt$convergence==0,abs(predict(c1)-predict(opt))<1e-3)
cu <- fit(pen=function(k) 5*k^2,pen.weight=.4)
stopifnot(abs(profile(cu,xi=.2)$penalty-.08)<1e-12)
# Only a rule adapts on deletion. The penalty component accounts for
# the changing weight even for a fixed Martins-Stedinger preference.
many <- sensitivity(c1,return.period=c(10,50,100,200,500))
stopifnot(all(many$status=="ok"),all(!many$beta.outside),
          max(abs(many$estimate-predict(c1,many$return.period)))<1e-7)
s <- sensitivity(c1,delete=c(2,4),decompose=TRUE)
ms <- sensitivity(c1,list(rule=list(pen="ms",pen.weight="3/n"),
    fixed=list(pen="ms",pen.weight=3/n)),delete=c(2,4),decompose=TRUE)
stopifnot(all(s$status=="ok"),all(s$strict.beta),
  all(s$pen.weight==3/c(n,n-1,n-1)),all(ms$status=="ok"),
  all(ms$penalty[ms$setting=="fixed"]==0),
  any(abs(ms$penalty[ms$setting=="rule"])>1e-5),
  max(abs(ms$moments+ms$covariance+ms$penalty-ms$change))<1e-8)
for(j in 2:3) {
  red <- glme.gev(x[-s$deleted[j]],method="profile",pen.weight="3/n",strict.beta=TRUE)
  stopifnot(abs(predict(red)-s$estimate[j])<1e-5)
}
# Test the weight on the *outside* cost, not only the continuous part.
x0 <- 100+20*(1-(-log(ppoints(240)))^.45)/.45
warned <- FALSE
floorfit <- withCallingHandlers(glme.gev(x0,method="profile",pen.weight="3/n"),
  warning=function(w) {
    if (grepl("outside active beta support",conditionMessage(w),fixed=TRUE)) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    }
  })
strict <- glme.gev(x0,method="profile",pen.weight="3/n",strict.beta=TRUE)
stopifnot(warned, floorfit$beta.outside, !strict$beta.outside,
  floorfit$para.glme[3]>.4, strict$para.glme[3]<.3,
  is.infinite(profile(strict,xi=.45)$penalty),
  abs(profile(floorfit,xi=.45)$penalty+3*log(1e-100)/240)<1e-12,
  audit_glme(strict)$status=="within tolerance",
  audit_glme(floorfit)$status=="within tolerance")
for (type in c("norm","cd","no","ms","park","cannon")) {
  obj <- fit(pen=type,pen.weight=.3)
  stopifnot(audit_glme(obj)$status=="within tolerance")
}
# An omitted case retains its original time index and changes n.
data(PhliuAgromet)
y <- PhliuAgromet$prec
tt <- seq_along(y)
set.seed(123)
m <- glme.gev11(y,ntry=3,pen.weight="3/n",strict.beta=TRUE)
set.seed(1)
r <- sensitivity(m,delete=12)
set.seed(1)
direct <- glme.gev11(y[-12],ntry=3,time=tt[-12],pen.weight=3/(length(y)-1),strict.beta=TRUE)
stopifnot(m$convergence==0,direct$convergence==0,
  all(r$status=="ok"),all(r$strict.beta),all(r$pen.weight==3/c(40,39)),
  abs(r$estimate[2]-predict(direct,time=40))<1e-5)
# Exact support is defined only for an active beta. Inactive penalties
# must not turn an entire sample into an infeasible problem.
x1 <- 100+20*(1-(-log(ppoints(120)))^.65)/.65
inactive <- suppressWarnings(glme.gev(x1,method="profile",pen.weight="3/n",strict.beta=TRUE))
stopifnot(inactive$beta.status=="constant",is.na(inactive$beta.outside),
          audit_glme(inactive)$status=="within tolerance",
          max(abs(inactive$para.glme-inactive$para.lme))<1e-4)
