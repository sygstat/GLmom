library(GLmom)
bad <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
eq <- function(a,b,tol=1e-9) stopifnot(length(a)==length(b),max(abs(a-b))<tol)
# Forecast a two-year horizon with explicitly known Gumbel tails.
d <- data.frame(t=c(1:12,15,19),y=c(3,2,5,1,8,4,6,7,2,5,1,1,0,2),unused=100)
s <- list(a=list(train=1:12,test=13:14))
freq <- function(p) data.frame(mu=log(-log1p(-p)),sigma=1,xi=0)
fits <- levels <- paths <- 0L
one <- function(tr) {
  fits <<- fits+1L
  function(x) {
    stopifnot(identical(names(x),"t"),all(x$t==c(15,19)))
    freq(c(.2,.4))
  }
}
lev <- function(tr) {levels <<- levels+1L;0}
v <- gev_horizon(list(a=one),d,s,"y",lev,.1,1:2,"t",stress=c(0,.2,1))
stopifnot(fits==1L,levels==1L,all(v$fixed$ok),is.null(v$selected))
a <- v$fixed
eq(a$estimate[1:2],c(.52,.08))
eq(a$observed,c(1,0,2,0))
eq(a$shared[1:2],c(.4,.2))
eq(a$loss[1:2],c(.48,.08)^2)
eq(a$loss.lower[1:2],c(.4^2,0))
eq(a$loss.upper[1:2],c(.6^2,.2^2))
eq(v$stress$fixed$estimate,c(.52,.08,.496,.104,.4,.2))
for (i in 3:4) {
  z <- a$estimate[i]
  p <- -expm1(-exp(freq(c(.2,.4))$mu-z))
  eq(if(i==3L)1-prod(1-p) else prod(p),.10)
  eq(a$loss[i],max(.90*(a$observed[i]-z),.10*(z-a$observed[i])))
}
stopifnot(all(a$loss<=a$loss.upper),all(a$loss>=a$loss.lower))
# Identical single-year margins, different paths. The order of the
# named weights and path entries must not affect the result.
provider <- function(tr,test) {
  paths <<- paths+1L
  list(paths=list(a=data.frame(p=c(.8,.2)),b=data.frame(p=c(.2,.8))),
       weights=c(b=1,a=1))
}
models <- list(alternate=function(tr)function(x)freq(x$p),
    steady=function(tr)function(x)freq(rep(x$p[1],2)))
z <- gev_horizon(models,d,s,"y",0,at.least=1:2,time="t",future=provider,stress=1)
stopifnot(paths==1L)
eq(z$fixed$estimate,c(.84,.16,.66,.34))
eq(z$stress$fixed$estimate,c(.8,.2,.5,.5))
broken <- function(tr,test) {
  a <- provider(tr,test)
  a$paths$b$p[2] <- NA_real_
  a
}
mixed <- c(models[1],list(stationary=function(x)glme.gev(x$y,pen="no")))
fails <- function(f) suppressWarnings(gev_horizon(mixed,d,s,"y",0,time="t",future=f))$fixed
for (f in list(broken,function(tr,test)stop("none"),function(tr,test)
       list(paths=list(a=data.frame(y=1:2)),weights=c(a=1)),function(tr,test)
       list(paths=list(a=data.frame(t=13:14)),weights=c(a=1)))) {
  v <- fails(f)
  stopifnot(all(v$ok==c(FALSE,TRUE)),is.na(v$estimate[1]),nzchar(v$detail[1]))
}
other <- list(short=function(tr) function(x)freq(.4),empty=function(tr)NULL,
   leaked=function(tr)glme.gev(rev(tr$y),pen="no"))
a <- suppressWarnings(gev_horizon(other,d,s,"y",0,.1,1:2))$fixed
stopifnot(nrow(a)==12,!any(a$ok),all(is.na(a$loss)))
a <- suppressWarnings(gev_horizon(list(a=one),d,s,"y",function(u)NA,.1,time="t"))$fixed
stopifnot(all(a$ok==c(FALSE,TRUE)))
inner <- function(ids) list(e=list(train=1:8,test=9:10),f=list(train=1:10,test=11:12))
p <- function(tr)function(x)freq(rep(.05,nrow(x)))
q <- function(tr)function(x)freq(rep(.85,nrow(x)))
run <- function(x,mods=list(p=p,q=q),criterion="brier",stress=NULL)
  gev_horizon(mods,x,s,"y",0,.1,1:2,"t",inner=inner,criterion=criterion,stress=stress)
r <- run(d,stress=c(0,.3,1))
stopifnot(r$choices$model=="q",r$choices$separated,all(r$stress$choices$model=="q"),
          all(r$selected$model=="q"),nrow(r$inner$a)==8,all(r$scores$scheduled==4))
eq(r$stress$selected$estimate[1:2],r$selected$estimate[1:2])
d2 <- d
d2$y[13:14] <- -300
r2 <- run(d2,stress=c(0,.3,1))
stopifnot(identical(r$choices,r2$choices),identical(r$stress$choices,r2$stress$choices),
          identical(r$inner,r2$inner),any(r$selected$loss!=r2$selected$loss))
tie <- run(d,list(first=p,second=p))
stopifnot(tie$choices$tie,tie$choices$model=="first",!tie$choices$separated)
badinner <- function(tr) if(nrow(tr)==8L)stop("missing") else q(tr)
u <- suppressWarnings(run(d,list(a=p,b=badinner),stress=1))
stopifnot(all(u$fixed$ok),all(!u$selected$ok),all(is.na(u$selected$estimate)),
          is.na(u$choices$model),is.na(u$stress$choices$model),u$scores$failed[2]==2L)
badouter <- function(tr)if(nrow(tr)==12L)stop("missing") else q(tr)
u <- suppressWarnings(run(d,list(a=p,b=badouter)))
stopifnot(all(!u$selected$ok),all(u$selected$model=="b"),all(u$fixed$ok[1:4]))
qu <- run(d,criterion="quantile")
stopifnot(all(qu$inner$a$target=="quantile"),nrow(qu$selected)==4)
wrong <- function(ids)list(list(train=1:10,test=12:13))
stopifnot(bad(gev_horizon(models,d,s,"y",level=0,inner=wrong)),
  bad(gev_horizon(models,d,s,"y",risk=1)),bad(gev_horizon(models,d,s,"y",level=1,stress=2)),
  bad(gev_horizon(models,d,s,"y",0,at.least=3)),bad(gev_horizon(models,d,s,"y",0,time="y")),
  bad(gev_horizon(models,d,list(list(train=1:10,test=12:11)),"y",0)),
  bad(gev_horizon(models,d,list(list(train=2:12,test=1)),"y",0)),
  bad(gev_horizon(models,d,c(s,list(b=list(train=1:10,test=11))),"y",0)),
  bad(run(d,criterion=NULL)),bad(run(d,criterion="quantile",stress=1)))
# A declared clock is used even if indices and calendar times differ.
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
g <- gev_forward(d$t,d$t-1,d$t,15,block=ceiling(seq_len(nrow(d))/5),inner=2)
sp <- list(reg=function(tr)gev_regression(SeaLevel~t,tr,pen="no",init.rob=FALSE),
    trend=function(tr){set.seed(35);lme.gev11(tr$SeaLevel,time=tr$t,init.rob=FALSE)})
r <- gev_horizon(sp,d,g$splits,"SeaLevel",1.6,time="t",inner=g$inner)
stopifnot(all(r$fixed$ok),all(r$selected$ok))
for (i in seq_along(sp)) {
  b <- g$splits[[1]]
  fit <- sp[[i]](d[b$train,])
  z <- if(i==1) gev_risk(fit$fits$no,1.6,newdata=d[b$test,]) else
    gev_risk(fit,1.6,time=d$t[b$test])
  eq(r$fixed$estimate[i],z$independent)
}
u <- suppressWarnings(gev_horizon(sp[2],d,g$splits,"SeaLevel",1.6))
stopifnot(!u$fixed$ok,grepl("time",u$fixed$detail))
