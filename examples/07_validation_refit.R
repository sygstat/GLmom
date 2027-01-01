# Which years affect a comparison of two estimators?
# Annual maximum sea levels in Fremantle, conditional on the observed SOI.
# All loss differences below are MS minus LME in millimetres.
library(GLmom)
data("fremantle", package = "ismev")
sea <- transform(fremantle, t = Year - 1896)

compare_years <- function(data, omit = integer(0)) {
  keep <- which(!data$Year %in% omit)
  folds <- lapply(keep, function(i) list(train = setdiff(keep, i), test = i))
  # Each training sample has its own slopes, shared by LME and MS.
  # Keep the original dates, even if the series has gaps.
  set.seed(301)
  z <- gev_validate(SeaLevel ~ t + SOI, data, folds, c(10, 100),
                    log.scale = ~ SOI, pen = c(LME = "no", MS = "ms"))
  if (!all(z$ok)) {
    print(z[!z$ok, c("split", "method", "detail")])
    stop("Some predictions failed. Inspect them before averaging losses.")
  }
  compare_validation(z, "LME", "MS")
}

# The first calculation removes a score from the average. The second
# also removes the observation from every training sample.
full <- compare_years(sea)
year <- 1909
removed <- subset(full$influence, index == match(year, sea$Year))
reduced <- compare_years(sea, omit = year)
period <- full$summary$return.period
stopifnot(identical(period, reduced$summary$return.period),
          all(full$summary$paired == nrow(sea)),
          all(reduced$summary$paired == nrow(sea) - 1))
result <- data.frame(period = period,
    all = 1000 * full$summary$difference,
    score.only = 1000 * removed$without[match(period, removed$return.period)],
    refitted = 1000 * reduced$summary$difference)
print(result, digits = 4)
print(reduced$diagnostics)

# For the 10-year level the two omissions give opposite signs. For the
# 100-year level, neither estimate was exceeded in the reduced record.
# This sensitivity check gives no reason to discard the 1909 observation.
