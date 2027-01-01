library(GLmom)
data(fremantle,package="ismev")
d <- transform(fremantle,t=Year-1896)
g <- list(a=list(train=1:60,test=c(65L,66L,67L)),
          b=list(train=1:64,test=c(66L,67L,68L)))
run <- function(f,plan=g) gev_validate(f,d,plan,c(20,100),init.rob=FALSE)
x <- run(SeaLevel~t+SOI)
a <- compare_validation(x,"no","ms")
stopifnot(all(a$summary$paired==6),all(a$summary$observations==4))
revx <- x[nrow(x):1,]
stopifnot(identical(compare_validation(revx,"no","ms"),a))
for(t in c(20,100)) {
  z <- x[x$return.period==t,]
  delta <- sapply(65:68,function(i){
    k <- z[z$index==i,]
    mean(k$loss[k$method=="ms"]-k$loss[k$method=="no"])
  })
  tab <- a$influence[a$influence$return.period==t,]
  stopifnot(max(abs(tab$without-sapply(1:4,function(j)mean(delta[-j]))))<1e-10,
    abs(a$summary$difference[a$summary$return.period==t]-mean(delta))<1e-10)
}
# A factor level present only in assessment should affect just that row.
d$regime <- factor(ifelse(seq_len(nrow(d))==66,"new",
                         ifelse(seq_len(nrow(d))%%2==0,"old","earlier")))
y <- suppressWarnings(run(SeaLevel~t+SOI+regime))
stopifnot(all(y$ok==(y$index!=66)),all(nzchar(y$detail[!y$ok])))
b <- suppressWarnings(compare_validation(x,"no","no",y))
stopifnot(all(b$summary$paired==4),all(b$summary$observations==3),
          all(b$summary$failed.to==2),all(b$summary$failed.from==0),
          all(is.na(b$influence$without[b$influence$index==66])))
bad <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")
h <- g
h$a$train <- 2:60
stopifnot(bad(compare_validation(x,"ms","no",run(SeaLevel~t,h))),
          bad(compare_validation(x[-1,],"no","ms")),
          bad(compare_validation(x[c(1,seq_len(nrow(x))),],"no","ms")),
          bad(compare_validation(x,"missing","ms")))
j <- list(only=list(train=1:60,test=66L))
empty <- suppressWarnings(run(SeaLevel~t+regime,j))
c0 <- suppressWarnings(compare_validation(empty,"no","ms"))
single <- compare_validation(run(SeaLevel~t,j),"no","ms")
stopifnot(all(c0$summary$observations==0),all(is.na(c0$summary$difference)),
          all(is.na(single$influence$without)))
