library(GLmom)
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
j <- which(d$Year==1909)
train <- seq_len(nrow(d))[-j]
g <- list(y1909=list(train=train,test=j))
set.seed(92)
v <- gev_validate(SeaLevel~t+SOI,d,g,c(20,100))
stopifnot(all(v$ok),all(v$in.hull),all(!v$inside[v$method=="no"]),
          all(v$inside[v$method=="ms"]),all(v$index==j),all(is.finite(v$loss)))
# Withheld responses must not change the fit or extrapolation.
d1 <- d
d1$SeaLevel[j] <- 4
set.seed(92)
other <- gev_validate(SeaLevel~t+SOI,d1,g,c(20,100))
stopifnot(identical(v$estimate,other$estimate),all(!other$inside))
# The polynomial basis must be trained using training covariates alone.
h <- list(a=list(train=1:60,test=c(64,73)),b=list(train=1:73,test=80:86))
z <- gev_validate(SeaLevel~poly(t,2)+SOI,d,h,c(5,20),log.scale=~SOI,
                   init.rob=FALSE)
fit <- gev_regression(SeaLevel~poly(t,2)+SOI,d[1:60,],~SOI,init.rob=FALSE)
stopifnot(nrow(z)==36L,all(z$ok),all(!z$in.hull),
  max(abs(z$estimate[z$split=="a"]-as.vector(predict(fit,c(5,20),d[c(64,73),]))))<1e-8)
# New factor levels and rank deficiencies are recorded.
d$regime <- factor(ifelse(d$t<70,"A","B"))
a <- suppressWarnings(gev_validate(SeaLevel~t+regime,d,h,10))
stopifnot(nrow(a)==18L,all(!a$ok[a$split=="a"]),all(nzchar(a$detail[!a$ok])))
bad <- function(s) inherits(try(gev_validate(SeaLevel~t,d,list(s),10),silent=TRUE),"try-error")
stopifnot(bad(list(train=1:7,test=7)),bad(list(train=1:7,test=0)),
          bad(list(train=1:7,test=c(8,8))),bad(list(train=1:7,test=87)))
