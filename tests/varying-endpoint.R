library(GLmom)
# A changing scale moves the finite endpoint with both predictors.
for (sgn in c(1,-1)) {
  set.seed(311)
  n <- if(sgn>0) 2000L else 5000L
  t <- seq_len(n)
  x <- t/n
  y <- 5+2*x+exp(.4*x)*log(-log(runif(n)))
  if (sgn<0) y <- 5+2*x+exp(.3*x)*c(-2,runif(n-1)^4)
  d <- data.frame(x=x,y=y)
  m <- gev_regression(y~x,d,~x,init.rob=FALSE,ntry=1)
  ms <- gev_regression(y~x,d,~x,pen="ms",init.rob=FALSE,ntry=1)
  stopifnot(all(m$status$ok),max(abs(m$fits$no$equations))<1e-8,
            identical(ms$fits$ms$objective,m$fits$ms$objective))
  for (b in m$fits) {
    e <- b$scaled$endpoint
    j <- e$row
    a <- gev_support(b)
    stopifnot(length(e$s)==1L,e$log.gap< -36,b$xi*sgn>0,all(a$inside),
              all(is.finite(a$gumbel)),a$observed[j]==y[j])
    new <- d[rep(j,3),]
    new$y <- new$y+c(0,1,-1)*sgn*1e-10
    at <- gev_support(b,newdata=new)
    stopifnot(identical(at$inside,c(TRUE,FALSE,TRUE)),
              abs(at$gumbel[1]-a$gumbel[j])<1e-8)
    # Hold the response fixed and change both linear predictors.
    new$y <- y[j]
    new$x <- x[j]+c(0,1,-1)*1e-7
    v <- gev_support(b,newdata=new)
    moved <- sgn*(b$location[2]+a$sigma[j]*b$log.scale[2]/b$xi)
    stopifnot(identical(v$inside,unname(c(TRUE,moved>0,moved<0))))
    point <- new[1,,drop=FALSE]
    if (sgn>0) {
      p <- gev_risk(b,y[j],newdata=point)$independent
      stopifnot(abs(p/exp(-a$gumbel[j])-1)<1e-9,
                as.numeric(predict(b,1e12,point))<y[j])
    }
    stopifnot(abs(gev_design(b,.02,newdata=point)$independent-
                  as.numeric(predict(b,50,point)))<1e-8)
  }
  set.seed(917)
  f <- lme.gev11(y,time=t,ftol=1e-6,init.rob=FALSE,ntry=1)
  set.seed(917)
  u <- glme.gev11(y,time=t,init.rob=FALSE,ntry=1,pen="no")
  g <- glme.gev11(y,time=t,init.rob=FALSE,ntry=2,pen="ms",method="support")
  stopifnot(identical(f$endpoint,u$endpoint),identical(f$lme.gev11,u$para.glme))
  for (b in list(f,u,g)) {
    stopifnot(b$convergence==0,length(b$endpoint$s)==1L,b$endpoint$log.gap< -36)
    j <- b$endpoint$row
    s <- gev_support(b)
    v <- gev_support(b,y[j]+sgn*c(0,1,-1)*1e-10,time=rep(t[j],3))
    stopifnot(all(s$inside),all(is.finite(s$gumbel)),
              identical(v$inside,c(TRUE,FALSE,TRUE)),s$gumbel[j]==v$gumbel[1])
  }
}
# Check the gradient with unequal multipliers on both sides of zero,
# at the Gumbel limit and near both finite endpoints.
prep <- getFromNamespace(".support_data","GLmom")
ev <- getFromNamespace(".support_eval","GLmom")
spec <- getFromNamespace(".stationary_penalty","GLmom")("ms")
P <- prep(c(-2,-1.1,-.4,.2,.8,1,2,4),0,seq(-.2,.2,length.out=8),c(0,0,.2),spec)
for (k in c(-.23,0,.23)) for(t in if(k==0) .5 else c(.5,-35)) {
  a <- c(0,t,k)
  h <- if(k==0) 1e-7 else 1e-5
  diff <- apply(diag(3)*h,1,function(i)(ev(a+i,P)$value-ev(a-i,P)$value)/(2*h))
  stopifnot(max(abs(diff-ev(a,P)$gradient)/(1+abs(diff)))<1e-5)
}
