# Sensitivity of the harmonic climatology to a part of the year that is never observed
# (the numbers quoted in ?climatology_fit and in NEWS.md). Run from the package source folder
# after installing the package.
library(awsgap)
d <- doy365(ross_aws$dates); ok <- !is.na(d)
x <- ross_aws$daily[ok, "Arelis"]; d <- d[ok]
full <- climatology_fit(x, d, max_gap = Inf)
for (L in c(61, 92, 122, 153)) {
  dev <- vapply(0:364, function(s) {
    w <- (0:(L - 1) + s) %% 365
    cl <- climatology_fit(ifelse(d %in% w, NA, x), d, max_gap = Inf)
    max(abs(cl[w + 1] - full[w + 1]))
  }, 1)
  cat(sprintf("window %3d days: largest change %.3f deg C, median over the 365 start days %.3f deg C\n",
              L, max(dev), stats::median(dev)))
}
# a station that reports only from October to March
mo <- as.integer(format(ross_aws$dates[ok], "%m"))
cl <- climatology_fit(ifelse(mo %in% c(10:12, 1:3), x, NA), d, max_gap = Inf)
cat(sprintf("Arelis, October to March only: climatology up to %.1f deg C\n", max(cl)))
