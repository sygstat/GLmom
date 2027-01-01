library(GLmom)
fails <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
cols <- c("lower","independent","upper")
# Distinguish 100-block return level, expected exceedances and tail risk.
flat <- data.frame(mu=rep(0,30),sigma=1,xi=0)
h <- -log(-log(.99))
s <- gev_risk(flat,h,c(1,2,15,30))
stopifnot(all(s$blocks==30),max(abs(s$expected-.3))<1e-12,
   max(abs(s$independent-pbinom(s$at.least-1,30,.01,lower.tail=FALSE)))<1e-13,
   abs(s$lower[1]-.01)<1e-12,abs(s$upper[1]-.3)<1e-12,
   abs(s$upper[2]-.15)<1e-12,all(s$lower[-1]==0))
# Direct enumeration with changing shape, location and scale.
d <- data.frame(mu=c(0,2,-3,1,5),sigma=c(1,1,2,2,3),xi=c(-.4,.4,0,.5,-.2))
atoms <- as.matrix(expand.grid(rep(list(0:1),nrow(d))))
for (x in c(-5,-1,1,3,9)) {
  p <- mapply(function(m,b,k) {
    z <- (x-m)/b
    if (k==0) return(1-exp(-exp(-z)))
    if (1-k*z<=0) return(as.numeric(k<0))
    1-exp(-(1-k*z)^(1/k))
  },d$mu,d$sigma,d$xi)
  prob <- apply(atoms,1,function(a) prod(ifelse(a==1,p,1-p)))
  exact <- vapply(1:5,function(i) sum(prob[rowSums(atoms)>=i]),0)
  s <- gev_risk(d,x,1:5)
  stopifnot(max(abs(exact-s$independent))<1e-12,all(s$lower<=exact+1e-12),
            all(s$upper>=exact-1e-12),abs(s$upper[1]-min(1,sum(p)))<1e-12,
            abs(s$lower[5]-max(0,sum(p)-4))<1e-12)
}
for(v in list(flat,d,d[1,,drop=FALSE])) {
  z <- gev_design(v,c(.05,.5,.9),unique(c(1,ceiling(nrow(v)/2),nrow(v))))
  stopifnot(all(z$lower<=z$independent+1e-8),all(z$upper>=z$independent-1e-8))
  for(i in seq_len(nrow(z))) for(j in cols) {
    r <- gev_risk(v,z[[j]][i],z$at.least[i])[[j]]
    stopifnot(abs(r-z$risk[i])<1e-8)
  }
}
tiny <- gev_risk(data.frame(mu=0:3,sigma=1,xi=0),50,1:3)
stopifnot(all(tiny$independent>0),abs(tiny$independent[1]/sum(exp(0:3-50))-1)<1e-12,
          gev_risk(d[1,],-2.5)$independent==1,gev_risk(d[2,],4.5)$independent==0)
data(haenam)
a <- glme.gev(haenam$X1,method="profile")
stopifnot(
          abs(gev_risk(a,predict(a,100),blocks=30)$independent-(1-.99^30))<1e-10,
          fails(gev_risk(a,1)),fails(gev_risk(a,1,blocks=0)),fails(gev_design(a,1,blocks=30)),
          fails(gev_risk(d,1,6)),fails(gev_risk(d,NA_real_)),fails(gev_design(d,.1,time=1:5)),
          fails(gev_risk(transform(d,sigma=0),1)),fails(gev_risk(d,1,1.2)))
set.seed(12)
m <- ma.gev(haenam$X1,weight="like1",shape=c(-.4,-.1,0,.2),B=12,varcom=FALSE)
stopifnot(abs(gev_risk(m,predict(m,100),blocks=1)$independent-.01)<1e-10,
   max(abs(gev_design(m,.01,blocks=1)[1,cols]-as.numeric(predict(m,100))))<1e-7)
data(PhliuAgromet)
set.seed(755)
f <- lme.gev11(PhliuAgromet$prec,ntry=5)
times <- c(1,4,6,20,30)
stopifnot(gev_risk(f,200,time=times)$blocks==5,
    fails(gev_risk(f,200,time=c(1,1))),fails(gev_risk(f,200)))
