library(GLmom)
data(haenam)
x <- haenam$X1
fit <- glme.gev(x,method="profile")
s <- sensitivity(fit,c("beta","ms","no"),c(20,100),c(2,11),decompose=TRUE)
stopifnot(nrow(s)==18,all(s$status=="ok"),
          max(abs(s$change-s$moments-s$covariance-s$penalty))<1e-9,
          all(s$penalty[s$setting!="beta"]==0),
          max(abs(s$covariance[s$setting=="no"]))<1e-4)
b <- subset(s, deleted==11 & setting=="beta" & return.period==100)
stopifnot(abs(b$change+88.21764)<.001, abs(b$penalty+29.39401)<.001)
for(i in c(2,11)) for(p in c("beta","ms","no")) {
  z <- glme.gev(x[-i],method="profile",pen=p)
  stopifnot(max(abs(predict(z,c(20,100))-s$estimate[s$deleted==i & s$setting==p]))<.001)
}
cfg <- list(first="no",second=list(pen="beta",pen.choice=2),
            fixed=list(pen="beta",q=7),other=function(k) 3*k^2)
a <- sensitivity(fit,cfg,delete=11,decompose=TRUE)
b <- sensitivity(glme.gev(x/1000,method="profile"),cfg,delete=11,decompose=TRUE)
cols <- c("estimate","moments","covariance","penalty")
stopifnot(max(abs(a[cols]-1000*b[cols])) < .001, all(a$penalty[a$setting=="fixed"]==0))
bad <- suppressWarnings(sensitivity(fit,list(a="no",b=function(k) rep(Inf,length(k)))))
stopifnot(identical(bad$status,c("ok","failed")),is.na(bad$estimate[2]),
          inherits(try(sensitivity(fit,delete=0),silent=TRUE),"try-error"))
data(PhliuAgromet)
y <- PhliuAgromet$prec
t <- seq_along(y)
set.seed(123)
m <- glme.gev11(y,ntry=3)
set.seed(1)
r <- sensitivity(m,c("beta","no"),delete=c(12,40))
set.seed(1)
o <- sensitivity(m,c("no","beta"),delete=c(12,40))
stopifnot(all(r$status=="ok"),all(r$time==40),
          max(abs(o$estimate[c(2,1,4,3,6,5)]-r$estimate))<1e-6,
          length(unique(r$mu1))==3L,length(unique(r$sigma1))==3L)
set.seed(1)
direct <- glme.gev11(y[-12],time=t[-12],ntry=3)
stopifnot(abs(predict(direct,time=40)-r$estimate[3])<1e-5,
          max(abs(predict(direct,c(50,100))-
            quagev.NS(c(.98,.99),direct$para.glme,model="gev11",time=t[-12])))<1e-9,
          inherits(try(glme.gev11(y,time=rev(t)),silent=TRUE),"try-error"))
set.seed(8)
n <- glme.gev11(y[-12],time=t[-12],ntry=3,pen="no",init.rob=FALSE)
set.seed(8)
l <- lme.gev11(y[-12],time=t[-12],ntry=3,ftol=1e-6,init.rob=FALSE)
stopifnot(max(abs(predict(n)-predict(l)))<1e-7,
          max(abs(n$para.wls-l$para.wls))<1e-9)
