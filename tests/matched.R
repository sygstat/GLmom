library(GLmom)
data(PhliuAgromet)
d <- data.frame(y=PhliuAgromet$prec,t=(PhliuAgromet$year-2000)/10)
k <- seq(-.4,.3,.05)
a <- list(MA=list(shape=k),SM=list(shape=k,trim=1,aic="smooth"))
r <- c(10,100)
nd <- data.frame(t=c(0,2.3))
eq <- function(x,y,tol=1e-8) isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=tol))
bad <- function(x) inherits(try(x,silent=TRUE),"try-error")
g <- function(avg=a,pen=c("no","ms"),...) gev_regression(y~t,d,~t,pen,average=avg,...)
for (b in list(list(),list(MA=k),list(no=list(shape=k)),list(list(shape=k)),
               list(m=list(shape=rev(k))),list(m=list(shape=k,trim=-1)),
               list(m=list(shape=k,aic="leg")),list(m=list(shape=k,slope=2))))
  stopifnot(bad(g(b)))
stopifnot(bad(g(NULL,NULL)))
set.seed(201)
m <- g()
rng <- .Random.seed
set.seed(201)
z <- g(NULL)
stopifnot(identical(rng,.Random.seed),is.matrix(coef(z)),is.list(coef(m)),
          identical(coef(m)$MA$candidates,m$fits$MA$candidates),
          identical(coef(m)$ms,coef(z)["ms",]),all(m$status$ok),
          eq(predict(m,r,nd)[,,1:2],predict(z,r,nd)))
set.seed(201)
single <- gev_ma(y~t,d,~t,k,trim=1,aic="smooth")
stopifnot(identical(single$candidates,m$fits$SM$candidates),
          eq(single$location,m$fits$no$location[-1]),
          eq(single$log.scale,m$fits$ms$log.scale[-1]))
sl <- list(location=c(t=6),log.scale=c(t=.1))
for (v in list(NULL,sl,gumbel_slopes(.2))) {
  f <- g(a[1],init.rob=FALSE,slopes=v)
  sa <- gev_ma(y~t,d,~t,k,slopes=v,init.rob=FALSE)
  stopifnot(identical(f$fits$MA$candidates,sa$candidates))
  stat <- function(x) as.numeric(predict(x,r,nd))
  set.seed(812)
  b <- gev_bootstrap(f,function(x) stat(x$fits$MA),3,generate="MA")
  set.seed(812)
  bs <- gev_bootstrap(sa,stat,3)
  stopifnot(all(b$ok),identical(b$draws,bs$draws))
}
# Check the generating curve by direct summation and public refitting.
set.seed(12)
t0 <- -log(-log(runif(nrow(d))))
tab <- subset(sa$candidates,weight>0)
yy <- sa$location*d$t
for (j in seq_len(nrow(tab))) {
  h <- tab$xi[j]
  yy <- yy+tab$weight[j]*(tab$location[j]+exp(tab$log.scale[j]+d$t*sa$log.scale)*
                          if (h==0) t0 else -expm1(-h*t0)/h)
}
ref <- gev_regression(y~t,transform(d,y=yy),~t,init.rob=FALSE,slopes=v,average=a[1])
set.seed(12)
b <- gev_bootstrap(f,stat,1,generate="MA")
stopifnot(b$ok,eq(b$draws,stat(ref),1e-6))
# Never condition a joint bootstrap silently on the subset that fitted.
too <- list(fail=list(shape=k,trim=nrow(d)-2))
u <- suppressWarnings(g(too,"no",init.rob=FALSE))
stopifnot(is.null(coef(u)$fail),!u$status$ok[2],all(is.na(predict(u,r,nd)[,,2])),
          bad(gev_bootstrap(u,stat,1,generate="no")))
idx <- list(one=list(train=1:30,test=c(33,31,32)))
ix <- idx$one$test
tr <- d[1:30,]
val <- function(loc=y~t,scale=~t,avg=a[1],...) gev_validate(loc,d,idx,r,
  scale,pen=NULL,average=avg,init.rob=FALSE,...)
stopifnot(eq(val(slopes=sl)$estimate,predict(gev_ma(y~t,tr,~t,k,slopes=sl),r,d[ix,])),
          eq(val(y~1,~1)$estimate,rep(predict(gev_ma(y~1,tr,shape=k),r)[1,],each=3)),
          bad(val(y~1,~1,slopes=sl)))
# Compute the open ends directly from the active submodels.
for (grid in list(c(.1,.2),c(-.2,-.1),k)) {
  s <- gev_ma(y~t,tr,~t,shape=grid,init.rob=FALSE)
  u <- val(avg=list(A=list(shape=grid)))
  tab <- subset(s$candidates,weight>0)
  edge <- function(tt) sum(tab$weight*(tab$location+tt*s$location+
                                 exp(tab$log.scale+tt*s$log.scale)/tab$xi))
  e <- if (all(grid>0) || all(grid<0)) rep(vapply(d$t[ix],edge,0),2)
  stopifnot(all(u$ok),eq(u$lower,if(all(grid<0)) e else rep(-Inf,6)),
            eq(u$upper,if(all(grid>0)) e else rep(Inf,6)),
            identical(u$inside,u$observed>u$lower & u$observed<u$upper))
}
future <- function(train,test)
  list(paths=list(a=data.frame(t=c(1,0,2)),b=data.frame(t=c(-.5,0,.4))),weights=c(b=3,a=1))
u <- val(future=future)
sa <- gev_ma(y~t,tr,~t,k,init.rob=FALSE)
ref <- function(i) {
  p <- lapply(future()$paths,function(x) list(object=sa,newdata=x[i,,drop=FALSE]))
  gev_design(gev_scenarios(p,future()$weights),1/r)$independent
}
stopifnot(all(u$ok),eq(u$estimate,t(vapply(1:3,ref,numeric(2)))))
# No test response may alter a fit, the pilot slopes or inner selection.
inner <- function(id) list(list(train=id[1:23],test=id[24:30]))
run <- function(dat,reuse) gev_selection(list(S=y~1,
  W=list(formula=y~t,log.scale=~t,slopes=gumbel_slopes(.2))),dat,idx,inner,r,
  init.rob=FALSE,average=a[1],reuse=reuse)
z <- run(d,TRUE)
d2 <- d
d2$y[ix] <- d2$y[ix]*10
z2 <- run(d2,FALSE)
stopifnot(identical(z,run(d,FALSE)),identical(z$choices,z2$choices),
          identical(z$scores,z2$scores),all(z$selected$ok),
          identical(z$selected$estimate,z2$selected$estimate),
          !identical(z$selected$loss,z2$selected$loss),nrow(z$scores)==12)
