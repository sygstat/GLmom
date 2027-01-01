library(GLmom)
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
fails <- function(x) inherits(try(force(x),silent=TRUE),"try-error")
set.seed(211)
f <- lme.gev(SeaLevel~t+SOI,d)
stopifnot(inherits(f,"lmegev"),length(coef(f))==5L,
          max(abs(coef(f)-c(1.388838,.001999,.063521,.122305,.168542)))<2e-5,
          max(abs(f$equations))<1e-8,all(gev_support(f)$inside),
          all(dim(predict(f,c(10,20,100)))==c(86,3)))
# Validate the three moments independently of the scalar solver.
g <- lmomco::lmoms(gev_support(f)$gumbel,nmom=3)
stopifnot(max(abs(c(g$lambdas[1:2],g$ratios[3])-c(-digamma(1),
                        log(2),2*log(3)/log(2)-3)))<1e-8)
new <- d[c(3,15,60),]
p <- predict(f,c(5,100),newdata=new)
stopifnot(max(abs(p-predict(f,c(5,100))[c(3,15,60),]))<1e-10)
# Predictors are scaled internally. Their units and origin should not
# change the estimates or the conditional predictions.
d2 <- transform(d,lev=SeaLevel*1000-500,z=SOI*3+2)
set.seed(211)
f2 <- lme.gev(lev~Year+z,d2)
stopifnot(max(abs((predict(f2)+500)/1000-predict(f)))<1e-5)
m0 <- lme.gev(SeaLevel~1,d)
stopifnot(max(abs(coef(m0)-lmomco::pargev(lmomco::lmoms(d$SeaLevel))$para))<1e-7,
    identical(dim(predict(m0,c(100,200),newdata=new)),c(3L,2L)))
# Held-out year, no clipping of the observation.
set.seed(21)
left <- lme.gev(SeaLevel~t+SOI,d[d$Year!=1909,])
ck <- gev_support(left,newdata=d[d$Year==1909,])
stopifnot(!ck$inside,is.na(ck$gumbel),ck$observed==1.92,abs(ck$upper-1.90736)<1e-4)
# Exact open endpoints, including the Gumbel limit.
b <- glme.gev(d$SeaLevel,method="profile")
for(k in c(-.2,.2,0)) {
  b$para.glme <- c(100,20,k)
  if (k==0) {
    z <- gev_support(b,c(0,100,200))
    stopifnot(all(z$inside),identical(z$gumbel,c(-5,0,5)))
  } else {
    q <- 100+20/k
    z <- gev_support(b,c(q,q-sign(k),q+sign(k)))
    stopifnot(identical(z$inside,c(FALSE,TRUE,FALSE)),
              identical(is.na(z$gumbel),c(TRUE,FALSE,TRUE)))
  }
}
# An artificial ordered sample having exactly the first three Gumbel
# L-statistics. Duplicate each level to give balanced predictor groups.
levels0 <- rep(seq_len(8),each=2)
target <- 2*log(3)/log(2)-3
diff3 <- function(last) {
  z <- levels0
  z[z==8] <- last
  l <- lmomco::lmoms(z,nmom=3)$lambdas
  l[3]-target*l[2]
}
levels0[levels0==8] <- 8-diff3(8)/(diff3(9)-diff3(8))
l <- lmomco::lmoms(levels0,nmom=3)$lambdas
z <- (levels0-l[1])*log(2)/l[2]-digamma(1)
for(k in c(-.65,-1e-10,0,1e-10,.5,1.1)) {
  g <- rep(c(-1,1),8)
  # Generate the near-zero cases from the independent shape expansion.
  # The omitted term is below 1e-18 here.
  y <- 20+3*g+5*(if(abs(k)<1e-8) z-k*z^2/2 else -expm1(-k*z)/k)
  exact <- lme.gev(y~g,data.frame(y,g),init.rob=FALSE)
  stopifnot(max(abs(coef(exact)-c(20,3,5,k)))<1e-8,
            max(abs(gev_support(exact)$gumbel-z))<1e-8)
}
# Check the fitted model frame, the training basis and level matching.
d$group <- factor(ifelse(d$t<40,"early","late"))
ff <- lme.gev(SeaLevel~poly(t,2)+group,d,init.rob=FALSE)
stopifnot(max(abs(predict(ff,newdata=d[5:8,])-predict(ff)[5:8,]))<1e-10,
          fails(predict(ff,newdata=data.frame(t=4,group="unknown"))),
          fails(predict(f,newdata=data.frame(t=2))),
          fails(predict(f,1)),fails(gev_support(f,xdat=1:2)),
          fails(gev_support(f,newdata=d["t"])),fails(gev_support(f,time=1:86)),
          fails(lme.gev(SeaLevel~t-1,d)), fails(lme.gev(SeaLevel~t+Year,d)),
          fails(lme.gev(SeaLevel~t,transform(d,t=replace(t,5,NA)))),
          fails(lme.gev(SeaLevel~t+offset(SOI),d)),
          fails(lme.gev(SeaLevel~t,transform(d,SeaLevel=t+1))))
set.seed(33)
data(PhliuAgromet)
y <- PhliuAgromet$prec
for(obj in list(lme.gev11(y,ntry=3),glme.gev11(y,ntry=3))) {
  ss <- gev_support(obj)
  stopifnot(all(ss$inside),nrow(ss)==length(y),
    fails(gev_support(obj,y[1])),fails(gev_support(obj,time=1)),
    abs(gev_support(obj,y[1],time=1)$gumbel-ss$gumbel[1])<1e-9)
}
# Different designs for location and scale, including a constant location.
for (formula in list(SeaLevel~1,SeaLevel~t,SeaLevel~t+SOI)) {
  fit <- lme.gev(formula,d,init.rob=FALSE,log.scale=~SOI+I(t/100))
  means <- drop(model.matrix(formula,d)%*%fit$location)
  sig <- exp(drop(model.matrix(~SOI+I(t/100),d)%*%fit$log.scale))
  check <- gev_support(fit)
  stopifnot(max(abs(check$mu-means))<1e-10,max(abs(check$sigma-sig))<1e-10,
    all(check$inside),max(abs(fit$equations))<1e-8,
    max(abs(predict(fit,newdata=d[6:8,])-predict(fit)[6:8,]))<1e-8,
    max(abs(predict(fit)-means-sig*(1-(-log(.99))^fit$xi)/fit$xi))<1e-9)
}
set.seed(705)
r1 <- lme.gev(SeaLevel~t+SOI,d,log.scale=~SOI)
set.seed(705)
r2 <- lme.gev(lev~Year+z,d2,log.scale=~z)
stopifnot(max(abs((predict(r2)+500)/1000-predict(r1)))<1e-5,
  fails(lme.gev(SeaLevel~t,d,log.scale=~0+SOI)),
  fails(lme.gev(SeaLevel~t,d,log.scale=~SeaLevel)),
  fails(lme.gev(SeaLevel~t,d,log.scale=~t+Year)),
  fails(lme.gev(SeaLevel~t,d,log.scale=SOI~t)),
  fails(predict(r1,newdata=d["t"])))

# Training subset with slow S refinement, followed by a held-out check.
set.seed(8319085L)
size <- if (runif(1)<18/86) 18L else 17L
i <- which(d$Year==1909)
omit <- c(i,sample(setdiff(seq_len(86L),i),size-1L))
m1 <- lme.gev(SeaLevel~t,d[-omit,])
m2 <- lme.gev(SeaLevel~SOI,d[-omit,])
stopifnot(max(abs(m2$equations))<1e-8,nrow(gev_support(m0,c(1,1.4)))==2L,
          fails(gev_support(f, newdata=d[1:5,], xdat=1:3)))
# A bootstrap replication needing a longer S-estimate refinement.
# Keep the convergence tolerance fixed. Check that raising the
# iteration limit again does not alter the fit.
m <- gev_support(f)
set.seed(11360246L)
z <- -log(-log(runif(nrow(m))))
boot <- transform(d,SeaLevel=m$mu-m$sigma*expm1(-m$xi*z)/m$xi)
set.seed(12360246L)
b1 <- lme.gev(SeaLevel~t+SOI,boot)
set.seed(12360246L)
b2 <- lme.gev(SeaLevel~t+SOI,boot,k.max=5000)
stopifnot(b1$k.max==2000L,b2$k.max==5000L,
          max(abs(coef(b1)-coef(b2)))<1e-8,max(abs(b1$equations))<1e-8)
for (invalid in list(c(1,2),0,-1,Inf,.2,NA_real_,TRUE,1e12,matrix(2))) {
  stopifnot(fails(lme.gev(SeaLevel~t,d,k.max=invalid)))
}
