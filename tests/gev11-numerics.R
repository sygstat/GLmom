library(GLmom)
# The errors sum to zero and have zero inner product with t.
# The fitted residual in the first row is mathematically zero.
t <- seq_len(13)
e <- c(0,1,-2,1,-1,2,-1,2,-4,2,1,-2,1)
stopifnot(sum(e)==0,sum(e*t)==0)
reject <- function(expr) {
  msg <- tryCatch({ force(expr); "" },error=conditionMessage)
  stopifnot(grepl("zero residual",msg,fixed=TRUE),grepl("row 1",msg,fixed=TRUE))
}
for (unit in c(.001,.1,1,10,1000)) for (offset in c(0,10)) {
  y <- (10+t+e)*unit+offset
  reject(strup.gev11(y,init.rob=FALSE))
  reject(glme.gev11(y,init.rob=FALSE,method="support",pen="ms"))
  reject(lme.gev11(y,init.rob=FALSE))
  reject(GN16.gev11(y))
  reject(lme.gev(y~t,data.frame(y,t),log.scale=~t,init.rob=FALSE))
  # A constant scale does not use a log absolute residual.
  ok <- lme.gev(y~t,data.frame(y,t),init.rob=FALSE)
  stopifnot(all(is.finite(predict(ok))))
}
logres <- getFromNamespace(".log_abs_residual","GLmom")
stopifnot(identical(logres(c(-1e-8,2),c(1,3)),log(c(1e-8,2))))
check <- getFromNamespace(".checked_robust","GLmom")
stopifnot(inherits(try(check(list(converged=FALSE,coefficients=c(0,1))),
                       silent=TRUE),"try-error"))
# Independently verify the coefficients under unequal spacings.
scalar <- getFromNamespace(".scalar11","GLmom")
set.seed(5)
t <- sort(sample(1:27,20))
y <- 10+2*t/20+exp(t/20)*rnorm(20)
w <- strup.gev11(y,time=t,init.rob=FALSE)$strup.mdfy
test <- function(y,t,w) {
  a <- scalar(y,t,w,1e-5)
  p <- a$para
  stopifnot(identical(p[c(2,4)],unname(w[c(2,4)])))
  z <- (y-p[1]-p[2]*t)/exp(p[3]+p[4]*t)
  k <- p[5]
  stopifnot(all(1-k*z>0),abs(k)<1)
  g <- if(k==0)z else -log1p(-k*z)/k
  l <- lmomco::TLmoms(g,nmom=3)$lambdas
  stopifnot(max(abs(l-c(.57721566490153286,log(2),2*log(3)-3*log(2))))<1e-8)
  p
}
u <- test(y,t,w)
z <- w
z[1:2] <- z[1:2]/1000
z[3] <- z[3]-log(1000)
v <- test(y/1000,t,z)
v[1:2] <- 1000*v[1:2]
v[3] <- v[3]+log(1000)
stopifnot(max(abs(u-v))<1e-7)
# Unpenalized GLME follows the same path including any scalar recovery.
set.seed(202)
a <- lme.gev11(y,ntry=1,time=t,init.rob=FALSE)
set.seed(202)
b <- glme.gev11(y,ntry=1,time=t,init.rob=FALSE,pen="no",ftol=1e-5)
stopifnot(a$convergence==0,b$convergence==0,all(gev_support(a)$inside),
          identical(a$solver,b$solver),a$solver %in% c("Broyden","scalar"),
          max(abs(a$lme.gev11-b$para.glme))<1e-8)
if (a$solver=="scalar") stopifnot(max(abs(u-a$lme.gev11))<1e-7)
# A solver must not report success when the sample is degenerate.
stopifnot(inherits(try(scalar(rep(2,5),1:5,rep(0,5),1e-5),silent=TRUE),"try-error"))
