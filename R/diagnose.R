#' Does missingness depend on a condition, beyond season?
#'
#' Linear probability model of a missingness indicator on a standardized
#' covariate, with fixed effects absorbed by demeaning within groups and
#' standard errors clustered by station. Comparing the fixed-effect
#' definitions separates seasonal loss (explained by calendar month) from
#' condition-dependent loss within the same month.
#'
#' The coefficient is the within-group least-squares slope. The standard
#' error is the cluster-robust sandwich estimator with the factor
#' `G / (G - 1)` for `G` stations; it equals
#' `sandwich::vcovCL(type = "HC0", cadjust = TRUE)` for the same model fitted
#' with group dummies. The interval uses the normal value 1.96 by default.
#' With few stations that is too narrow (for 12 stations the t quantile with
#' 11 degrees of freedom is 2.20 instead of 1.96); `reference = "t"` uses
#' Student's t with `G - 1` degrees of freedom. With fewer than two stations
#' with a usable slope no standard error exists and `NA` is returned with a
#' warning.
#'
#' Rows with a missing value in `missing`, `x`, `station` or `time` are
#' dropped. Stations at which `x` does not vary do not contribute.
#'
#' @param missing Logical or 0/1 vector: is the variable missing?
#' @param x Covariate (for example a pressure anomaly or a storm indicator).
#' @param station Station identifier for each row (also the cluster).
#' @param time `POSIXct` or `Date` of each row. Months and years are those of
#'   the time zone of a `POSIXct` vector.
#' @param fe Fixed-effect groups: `"station"`, `"station_month"` (station by
#'   calendar month) or `"station_yearmonth"` (station by year and month).
#' @param standardize Standardize `x` within station before fitting.
#' @param reference Reference distribution of the 95% interval: `"normal"` or
#'   `"t"`.
#' @return A one-row data frame: effect in percentage points per unit of `x`
#'   (per standard deviation when standardized), cluster-robust standard
#'   error, 95% interval, number of stations, and how many stations have a
#'   positive or negative within-station slope.
#' @export
#' @examples
#' # Is the daily temperature of a station missing more often on days that are
#' # cold at Marble Point, beyond what the calendar month explains?
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' st <- c("Arelis", "Linda", "Marble Point II")
#' d <- do.call(rbind, lapply(st, function(s) {
#'   act <- range(which(is.finite(net$daily[, s])))          # active span of the station
#'   i <- act[1]:act[2]
#'   data.frame(station = s, time = net$dates[i], missing = !is.finite(net$daily[i, s]),
#'              cold = -net$anom[i, "Marble Point"])
#' }))
#' gap_diagnose(d$missing, d$cold, d$station, d$time, fe = "station_month", reference = "t")
gap_diagnose <- function(missing, x, station, time, fe = c("station_yearmonth", "station_month", "station"),
                         standardize = TRUE, reference = c("normal", "t")) {
  fe <- match.arg(fe); reference <- match.arg(reference)
  n <- length(missing)
  if (length(x) != n || length(station) != n || length(time) != n) stop("`missing`, `x`, `station` and `time` must have the same length")
  y <- as.numeric(missing) * 100
  lt <- as.POSIXlt(time)
  keep <- is.finite(x) & !is.na(y) & !is.na(station) & !is.na(lt$mon)
  if (!any(keep)) stop("no usable row: every row has a missing value in `missing`, `x`, `station` or `time`")
  y <- y[keep]; x <- x[keep]; station <- as.character(station[keep]); lt <- lt[keep]
  grp <- switch(fe,
    station = station,
    station_month = paste(station, lt$mon),
    station_yearmonth = paste(station, lt$year, lt$mon))
  if (standardize) {
    mu <- stats::ave(x, station); s <- stats::ave(x, station, FUN = stats::sd)
    x <- (x - mu) / s
  }
  xd <- x - stats::ave(x, grp); yd <- y - stats::ave(y, grp)
  ok <- is.finite(xd) & is.finite(yd)
  sxx <- tapply((xd * xd)[ok], station[ok], sum); sxy <- tapply((xd * yd)[ok], station[ok], sum)
  use <- sxx > 0
  sxx <- sxx[use]; sxy <- sxy[use]
  G <- length(sxx)
  if (G == 0) stop("`x` does not vary within any fixed-effect group, so no effect can be estimated")
  b <- sum(sxy) / sum(sxx)
  sl <- sxy / sxx
  if (G < 2) {
    warning("only one station contributes: a station-clustered standard error needs at least two", call. = FALSE)
    se <- NA_real_; z <- NA_real_
  } else {
    sc <- sxy - b * sxx
    se <- sqrt(G / (G - 1) * sum(sc^2)) / sum(sxx)
    z <- if (reference == "t") crit_value(0.95, "t", G - 1) else 1.96
  }
  data.frame(fe = fe, effect_pp = b, se = se, lower95 = b - z * se, upper95 = b + z * se,
             stations = G, stations_pos = sum(sl > 0), stations_neg = sum(sl < 0))
}
