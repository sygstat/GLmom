library(GLmom)
bad <- function(z) inherits(try(force(z),silent=TRUE),"try-error")

# Out-of-order revisions, an issue exactly at the cutoff, one record
# valid for another target, a late target and a missing target.
t <- as.Date("2025-01-01")+0:4
at <- t-1L
valid <- t[c(1,2,1,1,2,3,4,4,4)]
issued <- valid-c(2,3,1,0,2,0,3,2,0)
archive <- data.frame(x=c(7,1,3,90,5,91,6,NA,92),j=1:9)
v <- function(a=archive,j=issued,day=valid) gev_vintage(t,at,a,day,j)
z <- v()
stopifnot(identical(z$audit$record,c(3L,5L,NA_integer_,8L,NA_integer_)),
          identical(z$data$x,c(3,5,NA,NA,NA)),is.na(z$data$j[3]),z$data$j[4]==8L,
          identical(z$audit$eligible,c(2L,2L,0L,2L,0L)),
          identical(z$audit$status,c("selected","selected","late","selected","missing")))
late <- archive
late$x[issued>=valid] <- 1e7
stopifnot(identical(v(late),z))
perm <- 9:1
stopifnot(identical(z$data,v(archive[perm,],issued[perm],valid[perm])$data))
none <- v(archive[0,],issued[0],valid[0])
stopifnot(all(is.na(none$data$x)),all(none$audit$status=="missing"))
stopifnot(bad(v(rbind(archive,archive[3,]),c(issued,issued[3]),c(valid,valid[3]))),
          bad(v(j=as.numeric(issued))),bad(v(j=issued[-1])),
          bad(gev_vintage(t,t+1,archive,valid,issued)),
          bad(gev_vintage(rev(t),at,archive,valid,issued)))

# The UTC clock and a local clock represent the same instant, including
# fractional seconds just before and after a change of UTC offset.
o <- as.POSIXct("2024-10-27 00:59:59",tz="UTC")+c(.5,1.5)
st <- rep(o,each=2L)+c(0,.125)
attr(st,"tzone") <- "Europe/London"
r <- gev_vintage(o+600,o,data.frame(k=1:4),rep(o+600,each=2),st)
stopifnot(identical(r$data$k,c(1L,3L)))
# Partial blocks cannot supply inner scores. Later releases in the
# middle of the series create holes in otherwise chronological data.
t <- seq_len(60L)
release <- t+1L
release[c(16L,38L)] <- c(51,NA)
origin <- t-0.25
block <- rep(1:12,each=5)
origin[46:50] <- c(45.75,44.5,46,47,47.25)
g <- gev_forward(t,origin,release,c(10,12),block,2L)
stopifnot(identical(g$splits[["10"]]$train,setdiff(1:43,c(16L,38L))),
          identical(g$splits[["12"]]$train,setdiff(1:54,38L)),
          g$audit$cutoff[1]==44.5,g$audit$held.back[1]==4L)
inner <- g$inner(g$splits[["10"]]$train)
stopifnot(identical(names(inner),c("6","7")))
for(s in inner)
  stopifnot(all(release[s$train]<=min(origin[s$test])),all(s$test %in% g$splits[[1]]$train))
stopifnot(bad(gev_forward(t,origin,t-1,10,block)),bad(gev_forward(t,origin,t,1,block)),
          bad(gev_forward(t,origin,t,13,block)),
          bad(gev_forward(t,origin,t,12,replace(block,12,1))),
          bad(gev_forward(t,origin,t,10,block,1.5)),
          bad(g$inner(1:8)))
