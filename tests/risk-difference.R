library(GLmom)
if (requireNamespace("lpSolve",quietly=TRUE)) {
  bad <- function(x) inherits(try(x,silent=TRUE),"try-error")
  eq <- function(a,b) max(abs(a-b))<1e-8
  risk <- gev_risk_difference
  a <- c(.1,.4,.5)
  b <- c(.4,.2,.2)
  z <- risk(a,b,at.least=1:3)
  # Values from an independent enumeration of the 27 joint cells.
  stopifnot(eq(z$lower,c(-.3,-.3,-.2)),eq(z$upper,c(.5,.5,.1)),
            eq(z$independent,c(.114,.082,.004)))
  r <- risk(rev(b),rev(a),at.least=1:3)
  stopifnot(eq(z$lower,-r$upper),eq(z$upper,-r$lower),
            eq(z$independent,-r$independent),eq(z$separate.lower,-r$separate.upper))
  same <- risk(a,a,at.least=2)
  stopifnot(same$lower==0,same$upper==0,same$separate.lower<0)
  u <- risk(rep(.1,3),rep(.11,3),at.least=2)
  stopifnot(eq(u$lower,-.03),u$upper==0,eq(u$separate.upper,.15))
  u <- risk(rep(.99,3),rep(.93,3),at.least=2)
  stopifnot(eq(u$upper,.105),u$lower==0)
  v <- risk(c(0,1,1),c(0,0,1),at.least=1:3)
  stopifnot(eq(v$lower,c(0,1,0)),eq(v$upper,v$lower),
            eq(risk(.9,.2)$lower,.7),bad(risk(a,b[1])),bad(risk(a,b,level=0)),
            bad(risk(a,-b)),bad(risk(a,b,at.least=4)),bad(risk(a,b,at.least=1.5)),
            bad(risk(setNames(a,1:3),setNames(b,3:1))))
  params <- function(p) data.frame(mu=log(-log1p(-p)),sigma=1,xi=0)
  zz <- risk(params(a),params(b),0,1:3)
  stopifnot(eq(zz$lower,z$lower),eq(zz$upper,z$upper),
            bad(risk(params(a),params(b)[3:1,],0)),bad(risk(params(a),params(b))))
  data(PhliuAgromet)
  d <- transform(PhliuAgromet,t=(year-2000)/10)
  f <- gev_regression(prec~t,d,~t,init.rob=FALSE,
                      average=list(MA=list(shape=seq(-.4,.3,.05))))$fits
  nd <- data.frame(t=seq(2,2.4,.1))
  diff <- risk(f$MA,f$ms,280,1:5,newdata=nd)
  ana <- function(x) gev_risk(x,280,1:5,newdata=nd)
  ga <- ana(f$MA)
  gb <- ana(f$ms)
  stopifnot(eq(diff$independent,ga$independent-gb$independent),
            eq(diff$separate.lower,ga$lower-gb$upper),
            eq(diff$separate.upper,ga$upper-gb$lower),
            all(diff$lower<=diff$independent & diff$independent<=diff$upper))
  g <- glme.gev(d$prec,pen="no")
  stopifnot(risk(g,g,300,2,blocks=5)$upper==0)
}
