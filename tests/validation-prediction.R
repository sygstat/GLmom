library(GLmom)
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
j <- which(d$Year==1909)
bad <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
eq <- function(x,y,tol=1e-7) stopifnot(length(x)==length(y),max(abs(as.numeric(x)-as.numeric(y)))<tol)
# The single-row prediction formerly recomputed mean(t) at the held year.
g <- list(one=list(train=seq_len(nrow(d))[-j],test=j))
set.seed(301)
x <- gev_validate(SeaLevel~I(t-mean(t))+SOI,d,g,100)
set.seed(301)
a <- gev_validate(SeaLevel~t+SOI,d,g,100)
eq(x$estimate,a$estimate)
stopifnot(all(x$ok),!x$inside[1],x$inside[2],x$upper[1]<1.92)
f <- gev_regression(SeaLevel~I((t-base::mean(t))/stats::sd(t))+SOI,
  d[-j,],~I(SOI-stats::median(SOI)),init.rob=FALSE)
ff <- gev_regression(SeaLevel~t+SOI,d[-j,],~SOI,init.rob=FALSE)
for (i in c(1L,j,40L,86L)) {
  eq(predict(f,c(10,100),d[i,]),predict(f,c(10,100),d)[i,,],1e-12)
  eq(predict(f,c(10,100),d[i,]),predict(ff,c(10,100),d[i,]),1e-6)
}
for (form in list(SeaLevel~poly(t,2)+SOI,SeaLevel~scale(t)+SOI,
                  SeaLevel~I(t-min(t))+SOI,SeaLevel~I(t/max(t))+SOI)) {
  m <- lme.gev(form,d[-j,],init.rob=FALSE)
  eq(predict(m,100,d[j,]),predict(m,100,d)[j,],1e-10)
}
stopifnot(bad(lme.gev(SeaLevel~rank(t),d,init.rob=FALSE)),
          bad(lme.gev(SeaLevel~t,d,log.scale=~I(SOI-mean(rank(t))+rank(t)),
                      init.rob=FALSE)))
# Stationary estimates follow glme.gev() using the profile solver.
h <- list(a=list(train=1:60,test=c(61,62,63)),b=list(train=2:61,test=62:64))
tr <- c(10,100)
pen <- list(LME="no",MS=list(pen="ms",strict.beta=TRUE),Beta="beta")
s <- gev_validate(SeaLevel~1,d,h,tr,pen=pen)
stopifnot(all(s$ok),all(is.na(s$in.hull)),attr(s,"estimation")=="stationary")
for (k in names(h)) for (id in names(pen)) {
  spec <- pen[[id]]
  if (is.character(spec)) spec <- list(pen=spec)
  m <- do.call(glme.gev,c(list(xdat=d$SeaLevel[h[[k]]$train],method="profile"),spec))
  r <- s[s$method==id & s$split==k,]
  eq(r$estimate,rep(predict(m,tr),each=3),1e-12)
  stopifnot(all(r$inside==gev_support(m,xdat=r$observed)$inside))
}
v <- gev_validate(SeaLevel~1,d,h,tr,log.scale=~SOI,init.rob=FALSE)
stopifnot(all(v$ok),attr(v,"estimation")=="regression")
a <- compare_validation(s,"LME","ms",v)
stopifnot(all(a$summary$observations==4L),all(a$summary$paired==6L))
for (t in tr) {
  r <- a$diagnostics[a$diagnostics$return.period==t,]
  b <- s[s$method=="LME" & s$return.period==t,]
  over <- b$observed>b$estimate
  avg <- function(x) mean(tapply(x,b$index,mean))
  eq(r$rate[1],avg(over))
  eq(r$loss.above[1],avg((1-1/t)*pmax(0,b$observed-b$estimate)))
  eq(r$loss.below[1],avg(pmax(0,b$estimate-b$observed)/t))
  eq(r$loss.above[1]+r$loss.below[1],avg(b$loss))
  stopifnot(r$exceedances[1]==sum(over))
}
s$loss[1] <- s$loss[1]+1
stopifnot(bad(compare_validation(s,"LME","MS")))
