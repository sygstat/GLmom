library(GLmom)
bad <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
eq <- function(x,y) stopifnot(length(x)==length(y),all(abs(x-y)<1e-10))
d <- data.frame(t=1:12,y=c(1,2,0,1,2,1,2,0,4,4,1,9))
s <- list(nextweek=list(train=1:10,test=11:12))
h <- rbind(c(1,1),c(5,5),c(2,2),c(3,3))
joint <- function(a)function(b)gev_ensemble(h)
ind <- function(a)function(b)gev_ensemble(h,independent=TRUE)
direct <- function(a)function(b)gev_ensemble(matrix(c(1,9),1L))
fit <- function(a)function(b)data.frame(mu=c(0,0),sigma=1,xi=0)
m <- list(j=joint,i=ind,direct=direct,G=fit)
applyset <- function(mods=m,history=NULL,inner=NULL)
  gev_horizon(mods,d,s,"y",2,.25,1:2,stress=c(0,1),history=history,
              inner=inner,criterion=if(!is.null(inner))"brier")
r <- applyset()
a <- r$fixed
stopifnot(all(a$ok),all(is.na(a$lower[1:12])),all(is.na(a$shared[1:12])))
eq(a$estimate[1:12],c(.5,.5,3,3,.75,.25,5,2,1,0,9,1))
eq(a$observed[1:4],c(1,0,9,1))
eq(a$loss[1:4],c(.25,.25,4.5,.5))
eq(r$stress$fixed$estimate[1:6],r$stress$fixed$estimate[9:14])
for (x in list(matrix(NA_real_,3,2),matrix(Inf,2,2),2,1:5,matrix(1,0,2)))
  stopifnot(bad(gev_ensemble(x)))
stopifnot(bad(gev_ensemble(h,type=4)),bad(gev_ensemble(h,type=8,independent=TRUE)))
unbalanced <- function(tr,test)list(paths=list(a=data.frame(value=c(0,1)),
   b=data.frame(value=c(10,12))),weights=c(b=1,a=3))
both <- function(type)function(a)function(b)gev_ensemble(matrix(b$value,nrow=1L),type)
u <- suppressWarnings(gev_horizon(list(first=both(1),smooth=both(8)),d,s,"y",
   2,.25,1:2,future=unbalanced))$fixed
eq(u$estimate[1:4],c(.25,.25,1,0))
stopifnot(all(u$ok==c(rep(TRUE,6),FALSE,FALSE)),all(is.na(u$loss[7:8])))
smooth <- function(a)function(b)gev_ensemble(h,type=8)
eq(applyset(list(a=smooth))$fixed$estimate[3:4],
    rep(quantile(h[,1],.75,type=8),2))
# Eight possible outcomes in the independent product of three columns.
b <- rbind(c(1,5,2),c(7,1,9))
z <- as.matrix(expand.grid(as.data.frame(b)))
cand <- function(a)function(nd)gev_ensemble(b,independent=TRUE)
for (risk in c(.25,.5,.125)) {
 v <- gev_horizon(list(a=cand),d,list(list(train=1:9,test=10:12)),"y",4,risk,1:3)$fixed
 for(k in 1:3) {
    stats <- apply(z,1,function(x)sort(x,decreasing=TRUE)[k])
    eq(v$estimate[k],mean(stats>4))
    eq(v$estimate[k+3],quantile(stats,1-risk,type=1))
 }
}
# A broken history cannot invalidate an empirical forecast, or turn a
# failed GEV into the independent model. Test per-branch failures too.
short <- function(tr)function(b)gev_ensemble(matrix(1,nrow=1L))
mixed <- function(tr)function(b)if(b$value[1]==0)gev_ensemble(h) else fit(tr)(b)
u <- suppressWarnings(gev_horizon(list(j=joint,short=short,mixed=mixed),d,s,"y",
                             2,future=unbalanced))$fixed
stopifnot(identical(u$ok,c(TRUE,FALSE,FALSE)),grepl("column",u$detail[2]))
for (fun in list(function(x)NULL,function(x)stop("no history"),function(x)matrix(0,2,1))) {
 v <- suppressWarnings(applyset(history=fun))$fixed
 stopifnot(all(v$ok[1:12]),all(!v$ok[13:16]))
}
calls <- 0L
tpl <- function(train) {
 calls <<- calls+1L
 stopifnot(max(train$t)<=10)
 h
}
inner <- function(ids)list(first=list(train=1:6,test=7:8),second=list(train=1:8,test=9:10))
r <- applyset(history=tpl,inner=inner)
stopifnot(calls==3L,all(r$fixed$ok),all(r$selected$ok),is.na(r$choices$separated))
eq(r$fixed$estimate[13:14],gev_risk(fit(d)(d),2,1:2,history=h)$checkerboard)
stopifnot(bad(applyset(history=h)))

# The first support point with risk no larger than 0.3. Two of the
# scenario probabilities sum to 0.3 at that point.
three <- function(train,test) list(paths=list(a=data.frame(value=c(1,1)),
     b=data.frame(value=c(3,3)),c=data.frame(value=c(2,2))),
     weights=c(a=.7,b=.2,c=.1))
r <- gev_horizon(list(a=both(1)),d,s,"y",risk=.30,future=three)
eq(r$fixed$estimate,1)
