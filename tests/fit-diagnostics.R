library(GLmom)
capture_fit <- function(expr,expected=1L) {
  count <- 0L
  fit <- withCallingHandlers(expr,warning=function(w) {
    if (!grepl("adaptive beta penalty is constant",conditionMessage(w))) return()
    count <<- count+1L
    invokeRestart("muffleWarning")
  })
  stopifnot(count==expected)
  fit
}
x <- 2 - (1-(1:20)/21)^2
set.seed(1)
a <- capture_fit(glme.gev(x))
set.seed(1)
b <- capture_fit(glme.gev(x,pen="no"),0L)
stopifnot(a$para.lme[3] >= .5, identical(a$beta.status,"constant"),
          a$convergence==0, abs(a$para.glme[3]-b$para.glme[3])<1e-5,
          is.null(b$beta.status), any(grepl("inactive",capture.output(print(a)))))
set.seed(1)
f <- capture_fit(glme.gev(x,q=6),0L)
stopifnot(identical(f$beta.status,"fixed"),any(grepl("fixed beta",capture.output(summary(f)))))
y <- x[c(9,20,18,3,14,7,6,17,4,19,2,5,11,10,8,12,1,15,13,16)]
set.seed(1)
g <- capture_fit(glme.gev11(y,init.rob=FALSE))
stopifnot(g$para.wls[5]>=.5,identical(g$beta.status,"constant"),
          any(grepl("inactive",capture.output(print(g)))))
data(haenam)
set.seed(1)
h <- capture_fit(glme.gev(haenam$X1),0L)
stopifnot(identical(h$beta.status,"adaptive"),identical(h$cov.method,"prefix"))
set.seed(1)
bad <- suppressMessages(glme.gev(haenam$X1,ntry=1,maxit=1))
stopifnot(bad$convergence==5, any(grepl("Optimization failed",capture.output(print(bad)))),
          identical(names(bad$para.glme),c("mu","sig","xi")))
set.seed(123)
fb <- glme.gev(c(-2,1,2,5,7,8),pen="no")
stopifnot(identical(fb$cov.method,"bootstrap"))
