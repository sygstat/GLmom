library(GLmom)
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
bad <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
eq <- function(x,y) stopifnot(length(x)==length(y),max(abs(x-y))<1e-9)
calendar <- d$t
g <- list(first=list(train=c(1:34,41:64),test=c(69L,67L,68L)))
period <- c(10,100)
calls <- 0L
forecast <- function(train,test) {
  calls <<- calls+1L
  stopifnot(max(train$t)<min(calendar[test]))
  list(paths=list(one=data.frame(t=calendar[test],SOI=-1),
                  two=data.frame(t=calendar[test],SOI=1)),weights=c(two=4,one=1))
}
cv <- function(dat,f=forecast) gev_validate(SeaLevel~t+SOI,dat,g,period,~SOI,
                                            init.rob=FALSE,future=f)
z <- cv(d)
stopifnot(calls==1L,all(z$ok),attr(z,"prediction")=="mixture")
fit <- gev_regression(SeaLevel~t+SOI,d[g$first$train,],~SOI,init.rob=FALSE)
for (i in g$first$test) for (k in names(fit$fits)) {
  x <- forecast(d[g$first$train,],i)
  m <- fit$fits[[k]]
  s <- gev_scenarios(lapply(x$paths,function(nd)list(object=m,newdata=nd)),x$weights)
  eq(z$estimate[z$index==i & z$method==k],gev_design(s,1/period)$independent)
}
# Neither a withheld response nor an unobserved future predictor may
# enter the estimation or the predictive mixture.
other <- d
other$SOI[g$first$test] <- NA
other$SeaLevel[g$first$test] <- 9
changed <- cv(other)
eq(z$estimate,changed$estimate)
stopifnot(all(changed$loss>z$loss))
# A bad branch is not silently dropped or reweighted.
partial <- function(train,test) {
  x <- forecast(train,test)
  x$paths$two$SOI[2] <- NA
  x
}
q <- suppressWarnings(cv(d,partial))
stopifnot(all(q$ok==(q$index!=67)),all(nzchar(q$detail[!q$ok])))
eq(q$estimate[q$ok],z$estimate[q$ok])
missing <- suppressWarnings(cv(d,function(train,test)list()))
stopifnot(!any(missing$ok),all(nzchar(missing$detail)))
a <- suppressWarnings(compare_validation(missing,"ms","no",z))
stopifnot(all(a$diagnostics$paired==0),all(is.na(a$diagnostics$rate)),
          all(is.na(a$diagnostics$loss.above)))
inner <- function(ids) list(a=list(train=ids[1:38],test=ids[39:42]),
                            b=list(train=ids[1:40],test=ids[41:44]))
models <- list(S=SeaLevel~1,T=SeaLevel~t,
               F=list(formula=SeaLevel~t+SOI,log.scale=~SOI,future=forecast))
run <- function(data) gev_selection(models,data,g,inner,period,init.rob=FALSE)
s <- run(d)
s1 <- run(other)
stopifnot(identical(s$scores,s1$scores),identical(s$choices,s1$choices),
          all(s$scores$observations==6L),all(s$scores$scheduled==8L),
          all(s$selected$ok),all(s$selected$method=="selected"))
eq(s$selected$estimate,s1$selected$estimate)
eq(s$fixed$F$estimate,z$estimate)
b <- compare_validation(s$selected,"selected","no",s$fixed$T)
stopifnot(all(b$summary$paired==3L))
for (i in seq_len(nrow(s$choices))) {
  u <- s$choices[i,]
  tr <- u$return.period
  stopifnot(u$mean.loss==min(s$scores$mean.loss[s$scores$return.period==tr]))
  x <- s$fixed[[u$model]]
  eq(s$selected$estimate[s$selected$return.period==tr],
     x$estimate[x$method==u$method & x$return.period==tr])
}
# Reconstruct the inner scores on original indices, including overlap.
f <- gev_validate(SeaLevel~t+SOI,d,inner(g$first$train),period,~SOI,
                  init.rob=FALSE,future=forecast)
for (k in c("no","ms")) for (tr in period) {
  r <- f[f$method==k & f$return.period==tr,]
  value <- mean(tapply(r$loss,r$index,mean))
  eq(value,with(s$scores,mean.loss[model=="F" & method==k & return.period==tr]))
}
# Stop on leakage. Leave incomplete inner comparisons undecided.
leak <- function(ids) list(list(train=ids[1:20],test=67L))
stopifnot(bad(gev_selection(models,d,g,leak,period)),
          bad(gev_selection(list(a=SeaLevel~1,b=SOI~t),d,g,inner,10)))
ties <- gev_selection(list(first=SeaLevel~1,second=SeaLevel~1),d,g,inner,10,pen="no")
stopifnot(ties$choices$model=="first",ties$choices$ties==2,ties$choices$gap==0)
d$phase <- factor(ifelse(seq_len(nrow(d))==g$first$train[41],"new",
                         ifelse(d$t%%2==0,"A","B")))
inc <- suppressWarnings(gev_selection(list(S=SeaLevel~1,R=SeaLevel~t+phase),
              d,g,inner,10,pen="no",init.rob=FALSE))
stopifnot(any(inc$scores$failed>0),is.na(inc$choices$model),!any(inc$selected$ok),
          all(is.na(inc$selected$estimate)),all(nzchar(inc$selected$detail)))
constant <- d
constant$SeaLevel[g$first$train] <- 1
cc <- suppressWarnings(gev_selection(list(S=SeaLevel~1,T=SeaLevel~t),
              constant,g,inner,10,pen="no",init.rob=FALSE))
stopifnot(!any(cc$selected$ok),is.na(cc$choices$model),
          all(cc$scores$failed==cc$scores$scheduled))
