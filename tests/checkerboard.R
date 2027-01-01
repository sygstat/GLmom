library(GLmom)
bad <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
eq <- function(x,y,tol=1e-10) stopifnot(length(x)==length(y),all(abs(x-y)<=tol))
# For identical Gumbel margins at the median, matching ranks give
# either two hits or none. Reversing the second column gives one hit.
d <- data.frame(mu=c(0,0),sigma=1,xi=0)
x <- -log(log(2))
same <- cbind(1:4,1:4)
rev <- cbind(1:4,4:1)
a <- gev_risk(d,x,1:2,history=same)
b <- gev_risk(d,x,1:2,history=rev)
eq(a$independent,c(.75,.25))
eq(a$checkerboard,c(.5,.5))
eq(b$checkerboard,c(1,0))
stopifnot(identical(a[,names(gev_risk(d,x,1:2))],gev_risk(d,x,1:2)))
eq(gev_design(d,.5,1:2,history=same)$checkerboard,c(x,x))
eq(gev_design(d,.5,1:2,history=rev)$checkerboard,-log(-log(c(.75,.25))))
# Margins agree with the supplied probabilities including tiny tails.
tiny <- gev_risk(d,50,1:2,history=same)
eq(tiny$checkerboard[1]/exp(-50),2)
eq(tiny$checkerboard[2]/exp(-100),4)
for (h in list(same,rev,matrix(2,4,2),cbind(c(1,1,2,2),c(1,3,2,2)))) {
  v <- gev_risk(d,c(-3,0,1,10),1:2,history=h)
  eq(v$checkerboard[1:4*2-1]+v$checkerboard[1:4*2],v$expected[1:4*2])
  z <- gev_design(d,c(.1,.49,.8),1:2,history=h)
  for(i in seq_len(nrow(z)))
    eq(gev_risk(d,z$checkerboard[i],z$at.least[i],history=h)$checkerboard,z$risk[i])
}
tied <- matrix(2,6,2)
v <- gev_risk(d,c(-1,0,2),1:2,history=tied)
eq(v$independent,v$checkerboard)
for (h in list(1:2,matrix(1,1,2),matrix(1,12,3),cbind(c(NA,2),1:2),
               cbind(c(Inf,2),1:2),data.frame(a=1:4,b=1:4)))
  stopifnot(bad(gev_risk(d,0,history=h)),bad(gev_design(d,.2,history=h)))
# Independent enumeration of tied rank rectangles and indicator vectors.
q <- data.frame(mu=c(0,1,1.3,-1),sigma=c(1,2,.5,2),xi=c(0,.1,-.2,0))
h <- cbind(c(1,1,3,4,4),c(0,0,0,0,0),5:1,c(4,3,3,4,2))
outcomes <- as.matrix(expand.grid(rep(list(0:1),4L)))
oracle <- function(d,x) {
  cdf <- vapply(1:4,function(j){
    y <- (x-d$mu[j])/d$sigma[j]
    k <- d$xi[j]
    if(k==0)return(exp(-exp(-y)))
    if(k*y>=1)return(as.numeric(k>0))
    exp(-(1-k*y)^(1/k))
  },0)
  w <- sapply(1:4,function(j){
    v <- h[,j]
    vapply(v,function(r) {
       lo <- mean(v<r);hi <- mean(v<=r)
       max(0,min(1,(hi-cdf[j])/(hi-lo)))
    },0)
  })
  eq(colMeans(w),1-cdf)
  m <- apply(outcomes,1,function(bits)mean(apply(w,1,function(p)
      prod(ifelse(bits==1,p,1-p)))))
  vapply(1:4,function(k)sum(m[rowSums(outcomes)>=k]),0)
}
q2 <- transform(q,mu=mu+1)
obj <- gev_scenarios(list(left=q,right=q2),c(right=1,left=3))
for(i in c(-30,-1,0,1,3,30)) {
  a <- gev_risk(q,i,1:4,history=h)
  eq(a$checkerboard,oracle(q,i))
  eq(a$checkerboard,gev_risk(q,i,1:4,history=h[5:1,])$checkerboard)
  eq(a$checkerboard,gev_risk(q,i,1:4,history=h^3)$checkerboard)
  eq(gev_risk(obj,i,1:4,history=h)$checkerboard,.75*oracle(q,i)+.25*oracle(q2,i))
}
v <- gev_design(obj,.1,1:4,history=h)
for(k in 1:4) eq(gev_risk(obj,v$checkerboard[k],k,history=h)$checkerboard,.1)
v <- gev_risk(q[1,],1,history=matrix(1:4,4,1))
eq(v$independent,v$checkerboard)
m <- glme.gev(c(1,4,2,3,7,8,6,10),pen="no",method="profile")
m$para.glme <- unname(m$para.glme)
eq(gev_risk(m,8,1:2,blocks=2,history=same)$checkerboard,
   gev_risk(data.frame(mu=rep(m$para.glme[1],2),sigma=m$para.glme[2],xi=m$para.glme[3]),
            8,1:2,history=same)$checkerboard)
