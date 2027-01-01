# Ordered-sample coefficients for three untrimmed L-moments. Keep each
# signed binomial term separate, in observation order, to match the
# summation order of lmomco::TLmoms without the nested scalar loops.
.rank_l3 <- function(x) {
  n <- length(x)
  y <- sort(as.double(x))
  a <- seq_len(n)-1
  b <- n-1-a
  d2 <- lchoose(n,2)
  d3 <- lchoose(n,3)
  u <- lchoose(a,1)
  v <- lchoose(b,1)
  c(sum(y*exp(-lchoose(n,1))),
    sum(rbind(y*exp(u-d2),-y*exp(v-d2)))/2,
    sum(rbind(y*exp(lchoose(a,2)-d3),-y*exp(lchoose(2,1)+u+v-d3),
              y*exp(lchoose(b,2)-d3)))/3)
}
