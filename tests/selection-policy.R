library(GLmom)
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
n <- nrow(d)
ids <- seq_len(n)
d$fc <- d$SOI
mask <- ids%%3!=0
d$fc[!mask] <- NA_real_
spec <- function(when) list(A=list(formula=SeaLevel~t+fc,available=when,fallback="T"),
                S=SeaLevel~1,T=SeaLevel~t)
outer <- list(a=list(train=1:61,test=c(69L,62L,66L,68L)),b=list(train=1:72,test=73:77))
inner <- function(x) list(k=list(train=1:39,test=c(45L,44L,43L)),
     r=list(train=1:42,test=43:48))
pen <- c(L="no",M="ms")
go <- function(dat=d,sp=spec(mask),reuse=TRUE,weights=NULL)
  gev_selection(sp,dat,outer,inner,c(100,10),pen=pen,init.rob=FALSE,
                reuse=reuse,period.weights=weights)
bad <- function(z) inherits(try(force(z),silent=TRUE),"try-error")
a <- go()
stopifnot(identical(a,go(reuse=FALSE)),all(a$selected$ok))
x <- a$fixed$A
off <- !mask[x$index]
stopifnot(all(x$source[off]=="T"),all(x$source[!off]=="A"),
          all(x$estimate[off]==a$fixed$T$estimate[off]))
for(k in names(outer)) {
  s <- outer[[k]]
  eligible <- s$train[mask[s$train]]
  val <- s$test[mask[s$test]]
  fit <- gev_regression(SeaLevel~t+fc,d[eligible,],pen=pen,init.rob=FALSE)
  exact <- predict(fit,c(100,10),d[val,])
  z <- x[x$split==k & !off,]
  stopifnot(all(z$train.n==length(eligible)),identical(z$estimate,as.vector(exact)))
}
# Out-of-time values are not consulted. An error or a support violation
# at an eligible row never triggers a change of model.
d1 <- d
d1$fc[!mask] <- 1e8
stopifnot(identical(a,go(d1)))
d1$fc[62] <- NA_real_
broken <- suppressWarnings(go(d1))
r <- broken$fixed$A
stopifnot(all(!r$ok[r$index==62]),all(r$source[r$index==62]=="A"),
          identical(a$choices,broken$choices))
rare <- mask & ids>50
r <- suppressWarnings(go(sp=spec(rare)))
stopifnot(all(r$fixed$A$ok),all(r$selected$ok),all(r$scores$failed==0L),
          all(r$scores$mean.loss[r$scores$model=="A"]==r$scores$mean.loss[r$scores$model=="T"]))
rare <- ids %in% c(39,44,62,76)
r <- suppressWarnings(go(sp=spec(rare)))
stopifnot(all(is.na(r$choices$model)),all(!r$selected$ok),all(is.na(r$selected$source)),
          any(!r$fixed$A$ok),all(r$fixed$T$ok))
r <- go(sp=spec(rep(FALSE,n)))
stopifnot(identical(r$fixed$T$estimate,r$fixed$A$estimate))
sp <- spec(mask)
sp$A$fallback <- "A"
stopifnot(bad(go(sp=sp)),bad(go(sp=spec(mask[-1]))),bad(go(sp=spec(c(NA,mask[-1])))))
# Check equal and nonuniform weights, unsorted periods and joint ties.
b <- go(weights=c("10"=3,"100"=1))
stopifnot(identical(b,go(weights=c(2,6))),identical(a$scores,b$scores),
          identical(a$fixed,b$fixed))
for(k in names(outer)) {
  u <- subset(b$scores,split==k)
  w <- ifelse(u$return.period==100,.25,.75)
  labels <- paste(u$model,u$method)
  risk <- vapply(unique(labels),function(j)sum((u$mean.loss*w)[labels==j]),0)
  p <- subset(b$choices,split==k)
  stopifnot(all(paste(p$model,p$method)==unique(labels)[which.min(risk)]),
            max(abs(p$joint.loss-min(risk)))<1e-12)
  q <- subset(b$selected,split==k)
  stopifnot(all(q$estimate[q$return.period==100]>=q$estimate[q$return.period==10]))
}
stopifnot(bad(go(weights=c(1,NA))),bad(go(weights=c(0,1))),
          bad(go(weights=c("1"=1,"100"=1))),bad(go(weights=1)))
same <- go(sp=list(first=SeaLevel~t,second=SeaLevel~t),weights=c(1,1))
stopifnot(all(same$choices$model=="first"),all(same$choices$ties==2L))
