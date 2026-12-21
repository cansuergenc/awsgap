#' Calendar dates of a date or date-time vector
#'
#' `Date` input is returned as is. Date-times are converted in their own time
#' zone (not in UTC), so that local midnight stays on its calendar day.
#' @noRd
as_day <- function(x) {
  if (inherits(x, "POSIXt")) as.Date(format(x, "%Y-%m-%d")) else as.Date(x)
}

#' Day of year on a 365-day calendar
#'
#' Returns a 0-based day of year (0 to 364) on a calendar without 29 February.
#' Dates that fall on 29 February return `NA`.
#'
#' @param dates A `Date` vector. Date-times (`POSIXct`) are converted to the
#'   calendar day of their own time zone.
#' @return Integer vector of the same length as `dates`.
#' @export
#' @examples
#' doy365(as.Date(c("2001-01-01", "2004-03-01", "2004-02-29")))
doy365 <- function(dates) {
  dates <- as_day(dates)
  lt <- as.POSIXlt(dates)
  leap <- (lt$year + 1900) %% 4 == 0 & ((lt$year + 1900) %% 100 != 0 | (lt$year + 1900) %% 400 == 0)
  d <- lt$yday - as.integer(leap & lt$mon >= 2)
  d[lt$mon == 1 & lt$mday == 29] <- NA_integer_
  as.integer(d)
}

#' Calendar month (0 to 11) of each day of a 365-day year
#' @noRd
month_of_doy <- function() {
  as.integer(format(as.Date("2001-01-01") + 0:364, "%m")) - 1L
}

#' Longest run of days of the year without any value
#'
#' The run is circular (31 December is followed by 1 January).
#' @param doy Days of year (0 to 364) that have a value.
#' @return Number of consecutive days of the year without a value.
#' @noRd
doy_gap <- function(doy) {
  d <- sort(unique(doy[!is.na(doy)]))
  if (!length(d)) return(365L)
  as.integer(max(diff(c(d, d[1] + 365L))) - 1L)
}

#' Harmonic design matrix for a seasonal cycle
#'
#' Columns are an intercept followed by sine and cosine pairs for harmonics
#' 1 to `H` of the annual cycle.
#'
#' @param doy Day of year, 0 to 364.
#' @param H Number of harmonics.
#' @return A numeric matrix with `1 + 2 * H` columns.
#' @export
#' @examples
#' X <- harmonic_design(0:364, H = 2)
#' dim(X)
harmonic_design <- function(doy, H = 3) {
  w <- 2 * pi * doy / 365
  X <- matrix(1, length(doy), 1 + 2 * H)
  for (k in seq_len(H)) {
    X[, 2 * k] <- sin(k * w)
    X[, 2 * k + 1] <- cos(k * w)
  }
  X
}

#' Fit a smooth daily climatology
#'
#' Least-squares fit of a harmonic seasonal cycle to daily values.
#'
#' A harmonic fit is not constrained in a part of the year that was never
#' observed. With three harmonics and the Arelis record shipped with the
#' package, a window of the year was removed from every year and the fit
#' repeated, for every one of the 365 start days of the window. The largest
#' change of the fitted climatology inside the window was 1.8 deg C for a
#' 61-day window, 4.2 deg C for 92 days, 6.4 deg C for 122 days and 28.2 deg C
#' for 153 days (medians over the start days: 0.5, 1.1, 2.6 and 6.5 deg C).
#' The fit is therefore refused when
#' the longest run of days of the year without any value exceeds `max_gap`.
#'
#' @param x Daily values, `NA` where missing.
#' @param doy Day of year (0 to 364) of each value.
#' @param H Number of harmonics.
#' @param min_n Smallest number of non-missing values needed for a fit.
#' @param max_gap Longest run of days of the year without any value (over all
#'   years together) for which a fit is still returned; `Inf` switches the
#'   check off.
#' @return A length-365 vector (the climatology for days 0 to 364), or `NULL`
#'   when fewer than `min_n` values are available or the seasonal coverage is
#'   insufficient.
#' @export
#' @examples
#' doy <- rep(0:364, 3)
#' x <- -20 + 10 * cos(2 * pi * doy / 365) + rnorm(length(doy))
#' clim <- climatology_fit(x, doy)
#' # a station that only reports in summer has no usable climatology
#' is.null(climatology_fit(ifelse(doy > 90 & doy < 270, NA, x), doy))
climatology_fit <- function(x, doy, H = 3, min_n = 200, max_gap = 60) {
  stopifnot(length(x) == length(doy))
  ok <- is.finite(x) & !is.na(doy)
  if (sum(ok) < min_n) return(NULL)
  if (is.finite(max_gap) && doy_gap(doy[ok]) > max_gap) return(NULL)
  X <- harmonic_design(doy[ok], H)
  # the harmonic columns are close to orthogonal, so the normal equations are
  # well conditioned and much faster than a QR fit inside the bootstrap
  b <- tryCatch(solve(crossprod(X), crossprod(X, x[ok])), error = function(e) NULL)
  if (is.null(b)) {
    b <- stats::lm.fit(X, x[ok])$coefficients
    b[is.na(b)] <- 0
  }
  drop(harmonic_design(0:364, H) %*% b)
}

#' Great-circle distances between stations
#'
#' @param lat,lon Latitudes and longitudes in degrees.
#' @return A symmetric matrix of distances in kilometres.
#' @export
#' @examples
#' great_circle_km(c(-76.72, -77.44), c(162.97, 163.76))
great_circle_km <- function(lat, lon) {
  la <- lat * pi / 180
  lo <- lon * pi / 180
  ca <- outer(sin(la), sin(la)) + outer(cos(la), cos(la)) * cos(outer(lo, lo, "-"))
  6371 * acos(pmin(pmax(ca, -1), 1))
}

#' AR(1) conditional mean and variance between observed values
#'
#' For a stationary zero-mean Gaussian AR(1) process with coefficient `phi`
#' and marginal variance `s2`, returns the conditional mean and variance of
#' every missing element given the nearest observed values on each side (the
#' process is Markov, so these two values carry all the information). The
#' means and variances are exact for each element separately.
#'
#' [impute_station_year()] draws a gap as `mu + sqrt(var) * z` with `z` a
#' unit-variance AR(1) series. The marginal distribution of every day is then
#' exact, but the correlation between days of the same gap is only
#' approximate, and the variance of a gap mean is somewhat too large: for
#' `phi = 0.807` by a factor of 1.28 for a 5-day gap, 1.05 for a 30-day gap
#' and 1.01 for a 120-day gap. The approximation is therefore conservative.
#'
#' @param a Numeric matrix (rows are independent series), `NA` where missing.
#' @param phi AR(1) coefficient, strictly between -1 and 1.
#' @param s2 Marginal variance.
#' @return A list with matrices `mu` and `var`; observed cells return their
#'   value and zero variance.
#' @export
#' @examples
#' ar_bridge(matrix(c(1, NA, NA, -1), 1), phi = 0.7, s2 = 2)
ar_bridge <- function(a, phi, s2) {
  if (is.null(dim(a))) a <- matrix(a, 1)
  if (length(phi) != 1 || !is.finite(phi) || abs(phi) >= 1) stop("`phi` must be a single number strictly between -1 and 1")
  if (length(s2) != 1 || !is.finite(s2) || s2 < 0) stop("`s2` must be a single non-negative number")
  n <- nrow(a); TT <- ncol(a)
  ob <- is.finite(a)
  idx <- matrix(seq_len(TT), n, TT, byrow = TRUE)
  L <- t(matrix(apply(ifelse(ob, idx, 0L), 1, cummax), nrow = TT))
  Rr <- ifelse(ob, idx, TT + 1L)
  Rr <- t(matrix(apply(Rr[, TT:1, drop = FALSE], 1, cummin), nrow = TT))[, TT:1, drop = FALSE]
  hasL <- L >= 1; hasR <- Rr <= TT
  k1 <- ifelse(hasL, idx - L, 0); k2 <- ifelse(hasR, Rr - idx, 0)
  a0 <- a; a0[!ob] <- 0
  aL <- matrix(a0[cbind(rep(seq_len(n), TT), as.vector(pmin(pmax(L, 1), TT)))], n, TT)
  aR <- matrix(a0[cbind(rep(seq_len(n), TT), as.vector(pmin(pmax(Rr, 1), TT)))], n, TT)
  p1 <- phi^k1; p2 <- phi^k2; den <- 1 - (phi^(k1 + k2))^2
  mu <- matrix(0, n, TT); v <- matrix(s2, n, TT)
  both <- hasL & hasR; oL <- hasL & !hasR; oR <- hasR & !hasL
  mu[both] <- ((p1 * (1 - p2^2) * aL + p2 * (1 - p1^2) * aR) / den)[both]
  v[both] <- (s2 * (1 - p1^2) * (1 - p2^2) / den)[both]
  mu[oL] <- (p1 * aL)[oL]; v[oL] <- (s2 * (1 - p1^2))[oL]
  mu[oR] <- (p2 * aR)[oR]; v[oR] <- (s2 * (1 - p2^2))[oR]
  mu[ob] <- a[ob]; v[ob] <- 0
  list(mu = mu, var = v)
}

#' Stationary AR(1) noise with unit variance
#' @noRd
ar1_noise <- function(n, TT, phi) {
  e <- matrix(stats::rnorm(n * TT), n, TT)
  if (TT > 1) {
    s <- sqrt(1 - phi^2)
    for (t in 2:TT) e[, t] <- phi * e[, t - 1] + s * e[, t]
  }
  e
}

#' Critical value of an interval
#' @noRd
crit_value <- function(level, reference, df) {
  if (length(level) != 1 || !is.finite(level) || level <= 0 || level >= 1) stop("`level` must be a single number between 0 and 1")
  p <- 1 - (1 - level) / 2
  if (reference == "t") { if (df >= 1) stats::qt(p, df) else NA_real_ } else stats::qnorm(p)
}
