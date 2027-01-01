library(GLmom)
data(haenam)
x <- haenam$X1
errors <- function(expr) inherits(try(force(expr), silent=TRUE), "try-error")
set.seed(1)
a <- glme.gev(x)
b <- glme.gev(x, method="profile")
c0 <- glme.gev(x, method="profile", covariance="lmoms.cov")
stopifnot(abs(predict(a)-predict(b)) < 1e-4,
          max(abs(c0$sample$V-b$sample$V)) < 1e-12,
          abs(b$nllh.glme - c0$nllh.glme) < 1e-9,
          abs(profile(b, xi=b$para.glme[3])$objective - b$nllh.glme) < 1e-10,
          audit_glme(b)$status == "within tolerance",
          audit_glme(b,max.intervals=64L,tolerance=1e-12)$status=="unresolved")
# A narrow preference can be missed by every conventional starting point.
fit <- function(n,method="BFGS") glme.gev(x, ntry=n, method=method,
              pen="norm",pen.choice=NULL,mu=-.38117,std=.001)
weak <- suppressWarnings(fit(1))
strong <- fit(5)
check <- fit(1,"profile")
stopifnot(weak$convergence==0, audit_glme(weak)$improvement.min > 5,
          audit_glme(strong)$status=="within tolerance",
          abs(predict(strong)-predict(check)) < 0.01,
          abs(predict(check)-561.37)<0.01)
for (p in c("beta","cd","ms","park","cannon","norm","no")) {
  m <- glme.gev(x,pen=p,method="profile")
  audit <- audit_glme(m)
  stopifnot(audit$status=="within tolerance", audit$improvement.max<=1e-5)
}
# Scalar and profiled objectives agree even at and very near the Gumbel limit.
r <- profile(b,xi=c(-1e-10,0,1e-10))
ll <- lmomco::lmoms(x,nmom=3)
for (i in seq_len(nrow(r))) {
  value <- glme.like(c(r$mu[i],r$sigma[i],r$xi[i]),x,ll,b$covinv.lmom,
                     b$lcovdet,-.5,.2,b$para.lme,"beta",6,3,1)
  stopifnot(abs(value-r$objective[i])<1e-8)
}
g <- pargev.kfix(ll,0)$para
stopifnot(all(is.finite(g)),abs(g[2]-ll$lambdas[2]/log(2))<1e-10)
plain <- glme.gev(x,method="profile",pen=function(k) k*0)
fixed <- glme.gev(x,method="profile",pen=function(k) ifelse(k==0,0,Inf))
stopifnot(abs(plain$para.glme[3]-plain$para.lme[3]) < 1e-6, fixed$para.glme[3]==0,
          errors(audit_glme(plain)),errors(glme.gev(x,pen="betta")),
          errors(glme.gev(x,pen="norm",pen.choice=NULL,std=0)),
          errors(glme.gev(x,c0=-1)),errors(glme.gev(x,method="profile",gridsize=3)),
          errors(glme.gev(x,method="profile",pen=function(k) rep(Inf,length(k)))),
          errors(glme.gev(x,method="profile",pen=function(k) 1)),
          errors(predict(b,1)),errors(profile(b,xi=1)))
failed <- suppressMessages(glme.gev(x,ntry=1,maxit=1))
stopifnot(errors(predict(failed)))
# All deletion ranks including ties and a large cross-product calculation.
tabulate_deletions <- getFromNamespace(".deletion_statistics","GLmom")
prefix <- getFromNamespace(".cov3_prefix","GLmom")
for (y in list(c(1,2,2,2,4,5,6,7),c(-2,3,1,5,7,8,9),rnorm(37))) {
  y <- as.numeric(scale(y))
  res <- tabulate_deletions(y)
  for (i in seq_along(y)) {
    j <- res$rank[i]
    V <- res$A %*% res$W[,,j] %*% t(res$A)
    stopifnot(max(abs(V-lmomco::lmoms.cov(y[-i],nmom=3)))<1e-11,
              max(abs(res$l[j,]-lmomco::lmoms(y[-i],nmom=3)$lambdas))<1e-11)
  }
}
stopifnot(all(is.finite(prefix(seq_len(50001L)/50001))))
