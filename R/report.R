#' Report on the stations of a network
#'
#' One row per station with the figures that decide whether the station can be
#' a target or a neighbour, and with rough indicators of the assumptions of the
#' method. The function only reports: it changes nothing in the network and
#' no other function uses its result.
#'
#' `n_candidates` counts the other stations that lie within `rmax_km`, have a
#' climatology, share at least `min_overlap` days with daily anomalies at both
#' stations and whose anomaly correlation with the station is at least `rmin`.
#' It is computed from the anomalies of the network object over all years.
#' [fit_station_model()] leaves the target year out, refits the climatology of
#' the target without that year and keeps at most `nmax` neighbours, so the
#' number of neighbours of a fitted model can differ from `n_candidates`.
#'
#' The moments in `anom_skew` and `anom_kurt` are the moment estimators
#' `m3 / m2^1.5` and `m4 / m2^2 - 3` of the daily anomalies. `anom_lag1` is
#' the correlation of the anomalies of consecutive calendar days, as in
#' [fit_station_model()], here over all years.
#'
#' The flags are rough indicators of the assumptions of the method, not
#' tests. The model treats the daily anomalies as continuous and normally
#' distributed around a smooth seasonal cycle. Variables with many identical
#' values, such as daily precipitation with its zeros, are outside its scope;
#' strongly skewed anomalies point the same way. A station without a flag is
#' not thereby validated: run [self_validate()] on the complete years of the
#' network before relying on the intervals.
#'
#' @param net An [aws_network()] object.
#' @param rmax_km,rmin,min_overlap Neighbour selection settings, as in
#'   [fit_station_model()].
#' @return A data frame with one row per station and the columns
#'   \describe{
#'     \item{station}{Station name.}
#'     \item{n_days}{Number of days with a value.}
#'     \item{first_year, last_year}{First and last year with a value.}
#'     \item{n_years_100}{Number of years with at least 100 daily values (the
#'       years that can serve as training years).}
#'     \item{has_clim}{Does the station have a climatology (at least 200 daily
#'       values)?}
#'     \item{season_gap}{Longest run of days of the year never observed.}
#'     \item{can_be_target}{`has_clim` and `season_gap` not larger than the
#'       `max_gap` of the network.}
#'     \item{n_candidates}{Number of candidate neighbours, see Details.}
#'     \item{share_mode}{Share of the most frequent value among the daily
#'       values (values are compared at 12 significant digits).}
#'     \item{anom_skew, anom_kurt}{Skewness and excess kurtosis of the daily
#'       anomalies.}
#'     \item{anom_lag1}{Lag-1 autocorrelation of the daily anomalies (`NA`
#'       with fewer than 30 pairs of consecutive days).}
#'     \item{flag}{Comma-separated list of the flags that apply, empty when
#'       none does: `"no climatology"`, `"neighbour only"` (a climatology but
#'       not a target), `"no neighbour"` (`n_candidates` is 0),
#'       `"many repeated values"` (`share_mode` above 0.3) and
#'       `"skewed anomalies"` (absolute skewness above 1).}
#'   }
#' @export
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' network_report(net)
network_report <- function(net, rmax_km = 1000, rmin = 0.5, min_overlap = 365) {
  stopifnot(inherits(net, "aws_network"))
  one_number <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!one_number(rmax_km) || !one_number(rmin) || !one_number(min_overlap)) stop("`rmax_km`, `rmin` and `min_overlap` must be single finite numbers")
  st <- net$stations
  n <- nrow(net$daily)
  max_gap <- net_max_gap(net)
  # pairs of consecutive calendar days, as in fit_station_model()
  consec <- if (n > 1) (net$year[-1] == net$year[-n] & net$doy[-1] == net$doy[-n] + 1L) |
    (net$year[-1] == net$year[-n] + 1L & net$doy[-1] == 0L & net$doy[-n] == 364L) else logical(0)
  rows <- lapply(seq_along(st), function(j) {
    x <- net$daily[, j]; ok <- is.finite(x)
    an <- net$anom[, j]; a <- an[is.finite(an)]
    yrs <- net$year[ok]
    season_gap <- if (is.null(net$season_gap)) doy_gap(net$doy[ok]) else net$season_gap[[j]]
    has_clim <- net$has_clim[j]
    can_be_target <- has_clim && season_gap <= max_gap
    n_candidates <- 0L
    if (has_clim) for (k in seq_along(st)) {
      if (k == j || net$dist[j, k] > rmax_km || !net$has_clim[k]) next
      use <- is.finite(an) & is.finite(net$anom[, k])
      if (sum(use) < min_overlap) next
      r <- suppressWarnings(stats::cor(an[use], net$anom[use, k]))
      if (is.finite(r) && r >= rmin) n_candidates <- n_candidates + 1L
    }
    skew <- NA_real_; kurt <- NA_real_; lag1 <- NA_real_
    if (length(a) >= 3) {
      d <- a - mean(a); m2 <- mean(d^2)
      if (m2 > 0) { skew <- mean(d^3) / m2^1.5; kurt <- mean(d^4) / m2^2 - 3 }
    }
    if (n > 1) {
      p <- consec & is.finite(an[-n]) & is.finite(an[-1])
      if (sum(p) >= 30) lag1 <- suppressWarnings(stats::cor(an[-n][p], an[-1][p]))
    }
    # values are compared at 12 significant digits, so that daily means that differ only by
    # floating-point rounding of the same average count as the same value
    xs <- signif(x[ok], 12)
    share_mode <- if (any(ok)) max(tabulate(match(xs, unique(xs)))) / sum(ok) else NA_real_
    flag <- c(if (!has_clim) "no climatology",
              if (has_clim && !can_be_target) "neighbour only",
              if (n_candidates == 0L) "no neighbour",
              if (is.finite(share_mode) && share_mode > 0.3) "many repeated values",
              if (is.finite(skew) && abs(skew) > 1) "skewed anomalies")
    data.frame(station = st[j], n_days = sum(ok),
               first_year = if (any(ok)) min(yrs) else NA_integer_, last_year = if (any(ok)) max(yrs) else NA_integer_,
               n_years_100 = sum(table(yrs) >= 100), has_clim = has_clim, season_gap = as.integer(season_gap),
               can_be_target = can_be_target, n_candidates = n_candidates, share_mode = share_mode,
               anom_skew = skew, anom_kurt = kurt, anom_lag1 = lag1, flag = paste(flag, collapse = ", "))
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
