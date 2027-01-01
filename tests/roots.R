library(GLmom)
bad <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
near <- function(a,b,tol=1e-8) length(a)==length(b) && max(abs(sort(a)-sort(b)))<tol
d <- data.frame(y=c(.1712,.9128,-1.0495,1.3832,-.1191,-.6871,
                     .0505,.9645,-.1059,-.3875,-.1403,.1713),
                small=c(1,rep(0,10),1))
model <- function(x) gev_regression(y~1,x,~small,pen="no",
                                   slopes=list(log.scale=c(small=-log(9))))
g <- model(d)
before <- g$fits[[1L]]
new <- data.frame(small=0:1)
period <- c(10,100)
set.seed(245)
state <- .Random.seed
z <- gev_roots(g,period,new)
a <- z$solutions
stopifnot(identical(.Random.seed,state),identical(before,g$fits[[1L]]),
          nrow(a)==3L,a$root[1L]=="original",!z$unresolved,
          all(z$regions$isolated),all(z$regions$solutions==1L),
          max(a$residual)<1e-8,all(a$xi>0 & a$xi<.5),
          identical(z$levels$estimate[1:4],as.vector(predict(before,period,new))),
          near(a$location,c(-.0803335519,.0002253279,.0317819741)))
q <- function(x) x$levels$estimate[x$levels$row==1L & x$levels$return.period==100]
stopifnot(near(q(z),c(3.92395904,2.17815610,1.75316698),1e-6),
          z$range$lower[3L]==min(q(z)),z$range$upper[3L]==max(q(z)),
          near(z$range$width[3L],diff(range(q(z)))))
for (i in 1:3) {
  r <- (d$y-a$location[i])/exp(a$log.scale[i]-log(9)*d$small)
  u <- -log1p(-a$xi[i]*r)/a$xi[i]
  stopifnot(max(abs(lmomco::TLmoms(u,nmom=3)$lambdas-
                      c(.57721566490153286,log(2),2*log(3)-3*log(2))))<1e-8)
}
stopifnot(near(q(gev_roots(model(d[12:1,]),newdata=new)),q(z)),
          near(q(gev_roots(model(transform(d,y=20+3*y)),newdata=new)),20+3*q(z)))
# Offsets in a centred location design must not change the roots.
dt <- transform(d,time=1990+seq_len(nrow(d)))
dt$y <- dt$y+dt$time*.3
g2 <- gev_regression(y~time,dt,~small,pen="no",
                     slopes=list(location=c(time=.3),log.scale=c(small=-log(9))))
b <- gev_roots(g2,newdata=transform(new,time=2000))
stopifnot(near(b$solutions$location,a$location),near(q(b),600+q(z)),
          all(b$solutions$location>=b$regions$lower[b$solutions$region]),
          all(b$solutions$location<=b$regions$upper[b$solutions$region]))
# Two solutions only 0.000228 apart from an independent simulated sample.
narrow <- data.frame(y=c(.081032280563006778,.040600039428562808,-.12657212586658675,
                         .56475196405282446,.57194679801267856,-1.1536158370381828,
                         -2.0661344341028451,.25202820601744558,.84734952055209822,
                         -.22604767217067642,.29154069863027138,.62664099457282041),
                     small=rep(1:0,c(3,9)))
f <- gev_regression(y~1,narrow,~small,pen="no",slopes=list(log.scale=c(small=-log(10))))
b <- gev_roots(f,newdata=new)
stopifnot(!b$unresolved,near(q(b),c(1.578145389982,.872495233015,.871235030741)),
          near(b$solutions$location,c(-.076050342199,-.004260900319,-.004032744341)))
# Tight budgets must not convert an incomplete search into a unique root.
lim <- gev_roots(g,max.cells=1L)
stopifnot(lim$unresolved,lim$evaluated==1L,any(lim$regions$limited),
          !any(lim$regions$isolated),lim$solutions$root[1L]=="original")
same <- lme.gev(y~small,d,init.rob=FALSE)
s <- gev_roots(same)
stopifnot(s$evaluated==0L,!s$unresolved,s$regions$isolated,all(s$range$width==0))
tie <- data.frame(y=c(1,2,1,3,5,6,2,4,7,5,3,4),x=rep(0:1,each=6))
tt <- gev_regression(y~1,tie,~x,pen="no",slopes=list(log.scale=c(x=.2)))
st <- gev_roots(tt)
stopifnot(nrow(st$solutions)>=1L,all(is.finite(st$levels$estimate)))
p <- gev_regression(y~1,d,~small,pen="ms",slopes=list(log.scale=c(small=-log(9))))
stopifnot(bad(gev_roots(p)),bad(gev_roots(p$fits[[1L]])),
          bad(gev_roots(lme.gev(y~1,d,init.rob=FALSE))),bad(gev_roots(d)),
          bad(gev_roots(g,1)),bad(gev_roots(g,max.cells=0)),bad(gev_roots(g,max.cells=2.2)),
          bad(gev_roots(g,resolution=NA)),bad(gev_roots(g,resolution=1e-20)),
          bad(gev_roots(g,newdata=data.frame(missing=0))))

# The formula interface uses the same slopes and preserves a failed
# primary fit. Its two other finite-mean roots should both be visible.
problem <- data.frame(small=rep(1:0,c(3,9)),
  y=c(.10854675620200752,-.0040633408344681807,.10964000185322079,
      -.21839717139917617,-1.9412029098883701,1.0619904959452366,
      .54415523290624068,.34963105654862398,1.0117407748200233,
      -.73843417796428634,-.044403790753112266,1.0691339795197452))
a <- gev_roots(y~1,data=problem,log.scale=~small,init.rob=FALSE,newdata=new)
stopifnot(!is.null(a$original.error),!a$unresolved,nrow(a$solutions)==2L,
          !any(a$solutions$root=="original"),sum(a$regions$outside)==1L,
          near(q(a),c(1.0711271377,1.0708631038),1e-7))
a <- gev_roots(y~1,data=problem,log.scale=~small,init.rob=FALSE,max.cells=1L)
stopifnot(a$unresolved,!nrow(a$levels),!nrow(a$solutions),!nrow(a$range))
a <- gev_roots(y~1,data=d,log.scale=~small,slopes=list(log.scale=c(small=-log(9))),
               newdata=new,return.period=period)
stopifnot(is.null(a$original.error),identical(a$levels,z$levels),
          bad(gev_roots(g,data=d)),bad(gev_roots(y~1,data=d)),
          bad(gev_roots(y~small,data=d,slopes=list(location=c(wrong=1)))))
# Five roots in a resampled response vector.
five <- data.frame(small=rep(1:0,c(3,9)),
  y=c(-.33816820932978264,.18744570585404455,.14642989595161762,
      .61656525914672722,-2.9795499747392382,-3.4923826363817572,
      -.83966416140735967,1.3268089151346383,1.5285061824910062,
      .42758303460646674,.14709819039170119,.20882971926602908))
a <- gev_roots(y~1,data=five,log.scale=~small,newdata=new,
               slopes=list(log.scale=c(small=-log(5))))
stopifnot(nrow(a$solutions)==5L,!a$unresolved,
          near(q(a),c(1.6053205981,2.0096410649,1.8639799214,1.7789627572,1.6458478644)))
