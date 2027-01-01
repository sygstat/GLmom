library(GLmom)
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
calendar <- d$t
calls <- 0L
provider <- function(train,test) {
  calls <<- calls+1L
  list(paths=list(x=data.frame(t=calendar[test],SOI=mean(train$SOI))),weights=c(x=1))
}
models <- list(S=SeaLevel~1,T=SeaLevel~t,C=list(formula=SeaLevel~t+SOI,future=provider))
# The inner window called k appears at different local coordinates.
# Other windows have identical test dates but different training samples.
g <- list(foo=list(train=2:55,test=56:57),bar=list(train=1:62,test=c(63L,66L)),
          again=list(train=2:55,test=56:57))
inner <- function(ids) {
  a <- list(train=2:45,test=c(51L,49L,47L))
  b <- list(train=3:45,test=a$test)
  z <- list(k=a,z=b,dup=a,reversed=list(train=2:45,test=rev(a$test)))
  if (max(ids)==62) z$outer <- g$foo
  z
}
go <- function(dat,flag,model=models,plan=g,within=inner)
  gev_selection(model,dat,plan,within,c(10,100),init.rob=FALSE,reuse=flag)
a <- go(d,FALSE)
stopifnot(calls==16L)
calls <- 0L
b <- go(d,TRUE)
stopifnot(calls==5L,identical(a,b),all(b$selected$ok))
# The cache is per call. A changed earlier response must affect later fits.
d1 <- d
d1$SeaLevel[37] <- 1.82
stopifnot(identical(go(d1,TRUE),go(d1,FALSE)),
          !identical(b$fixed$T$estimate,go(d1,TRUE)$fixed$T$estimate))
# Identical fit names do not imply identical windows.
plan <- list(b=list(train=1:60,test=61L),a=list(train=1:65,test=66L))
step <- function(ids) list(s=list(train=ids[-length(ids)],test=tail(ids,1)))
stopifnot(identical(go(d,FALSE,plan=plan,within=step),go(d,TRUE,plan=plan,within=step)))
# Multiple failed copies must retain their own original fold identifiers.
d$level <- factor(ifelse(seq_len(nrow(d))==49,"unknown",
                        ifelse(d$t%%2==0,"old","older")))
f <- list(a=SeaLevel~1,b=SeaLevel~t+level)
failed <- suppressWarnings(go(d,TRUE,f))
stopifnot(!any(failed$selected$ok),identical(failed,suppressWarnings(go(d,FALSE,f))))
# Original training sets determine the keys even for reversed order.
calls <- 0L
ord <- function(ids) list(x=list(train=2:42,test=43:45),y=list(train=42:2,test=43:45))
invisible(go(d,TRUE,within=ord))
stopifnot(calls==4L)
bad <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
noisy <- function(train,test) {
  invisible(runif(1))
  provider(train,test)
}
random <- list(a=SeaLevel~1,b=list(formula=SeaLevel~t+SOI,future=noisy))
stopifnot(bad(go(d,TRUE,random)),bad(go(d,NA)),
          bad(gev_selection(models,d,g,inner,10,reuse=TRUE)))
# Colliding hints. The lengths, first and last indices agree, but
# the samples and the order of the middle observations differ.
collide <- function(ids) list(
  a=list(train=c(2:20,22:44),test=c(45,47,48,50)),
  b=list(train=c(2:19,21:44),test=c(45,47,48,50)),
  c=list(train=c(2:20,22:44),test=c(45,48,47,50)))
calls <- 0L
first <- go(d,TRUE,within=collide)
stopifnot(calls==5L,identical(first,go(d,FALSE,within=collide)))
