# Some math libraries evaluate expm1(x) as exp(x)-1 near zero.
# There the degree-seven series has a truncation error relative to
# |x| below 3e-19 for |x| <= .01. Preserve names and dimensions.
.exp_delta <- function(x) {
  ans <- expm1(x)
  i <- is.finite(x) & abs(x)<=.01
  if (any(i)) {
    v <- x[i]
    ans[i] <- v*(1+v*(1/2+v*(1/6+v*(1/24+v*(1/120+v*(1/720+v/5040))))))
  }
  ans
}
