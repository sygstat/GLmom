library(GLmom)
# A single extreme residual makes the distance to the finite endpoint
# smaller than the spacing of machine numbers at the observation.
n <- 5500L
x <- sin(seq_len(n))
for (sign in c(-1,1)) {
  r <- if (sign>0) c(2,seq(-1,1,length.out=n-1)) else
    c(-2,seq(0,1,length.out=n-1)^4)
  d <- data.frame(x=x,y=3+x+r)
  m <- gev_regression(y~x,d,init.rob=FALSE,ntry=2)
  stopifnot(all(m$status$ok),max(abs(m$fits$no$equations))<1e-8)
  for (fit in m$fits) {
    j <- fit$scaled$endpoint$row
    s <- gev_support(fit)
    stopifnot(length(j)==1L,j==1L,fit$xi*sign>0,all(s$inside),
              all(is.finite(s$gumbel)),fit$scaled$endpoint$log.gap< -40,
              if(sign>0) s$upper[j]==d$y[j] else s$lower[j]==d$y[j])
    new <- d[rep(j,3),]
    new$y <- new$y+c(0,1,-1)*sign*1e-12
    a <- gev_support(fit,newdata=new)
    stopifnot(identical(a$inside,c(TRUE,FALSE,TRUE)),is.na(a$gumbel[2]),
              abs(a$gumbel[1]-s$gumbel[j])<1e-9)
    # Future paths and the direct support check must agree.
    fut <- getFromNamespace(".future_prediction","GLmom")
    q <- fut(fit,rbind(new,new),new$y,c(.25,.75),c(10,100))
    stopifnot(identical(q$inside,a$inside),
              max(abs(q$estimate-as.vector(predict(fit,c(10,100),new))))<1e-9)
    if(sign>0) {
      p <- gev_risk(fit,new$y,newdata=new[1,,drop=FALSE])$independent
      # The second term of the upper tail is negligible at this row.
      ref <- exp(-a$gumbel[1])
      stopifnot(ref<1e-20)
      stopifnot(ref>0,abs(p[1]/ref-1)<1e-9,p[2]==0,p[3]>p[1])
    }
    pred <- predict(fit,100,new[1,,drop=FALSE])
    lev <- gev_design(fit,.01,newdata=new[1,,drop=FALSE])$independent
    stopifnot(abs(lev-pred)<1e-9)
  }
}
# Check log excess derivatives on both sides of the Gumbel limit.
prep <- getFromNamespace(".support_data","GLmom")
ev <- getFromNamespace(".support_eval","GLmom")
spec <- getFromNamespace(".stationary_penalty","GLmom")("ms")
P <- prep(d$y,0,rep(0,n),c(0,0,.2),spec)
for(k in c(-.2,.2)) {
  a <- c(0,-70,k)
  diff <- apply(diag(3)*1e-5,1,function(h)(ev(a+h,P)$value-ev(a-h,P)$value)/2e-5)
  stopifnot(max(abs(diff-ev(a,P)$gradient)/(1+abs(diff)))<1e-5)
}
# A tied extreme can preclude the transformed moment root altogether.
root <- getFromNamespace(".gumbel_equations","GLmom")
stopifnot(inherits(try(root(c(0,1,rep(2,8))),silent=TRUE),"try-error"))
# Check values smaller than one ulp at 1, for either sign. Use the
# independent inverse identity for larger arguments and at the switch.
delta <- getFromNamespace(".exp_delta","GLmom")
small <- c(-1e-280,-1e-20,0,1e-20,1e-280)
v <- c(-.01001,-.01,-.00999,-1e-10,1e-10,.00999,.01,.01001)
stopifnot(identical(delta(small),small),
          max(abs(log1p(delta(v))/v-1))<5e-14,
          is.na(delta(NA_real_)),delta(-Inf)== -1,delta(Inf)==Inf)
