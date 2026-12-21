#' Build a station network object
#'
#' Collects daily station values on a 365-day calendar, computes each
#' station's all-years climatology and anomalies, and the distances between
#' stations.
#'
#' Rows are sorted by date if they are not already. Duplicated dates and
#' missing dates are errors. Days that are absent from `daily` (as opposed to
#' present with `NA`) are allowed; the autocorrelation in
#' [fit_station_model()] only uses pairs of consecutive calendar days.
#'
#' @param daily Numeric matrix of daily values with one row per date and one
#'   column per station; column names are station names.
#' @param dates `Date` vector, one per row of `daily`. Rows falling on
#'   29 February are dropped. Date-times (`POSIXct`) are converted to the
#'   calendar day of their own time zone.
#' @param coords Data frame with columns `station`, `lat`, `lon` (degrees).
#'   Latitudes must lie in -90 to 90 and longitudes in -180 to 360; a value
#'   outside these ranges is an error that names the station.
#' @param H Number of harmonics in the climatology.
#' @param max_gap Longest run of days of the year without any value for which
#'   a station can still be a target; see [climatology_fit()]. The rule
#'   applies to targets only. A neighbour's anomaly enters the imputation only
#'   on days on which the neighbour has a value, where its least-squares
#'   climatology is constrained by data, so a station with a season never
#'   observed can still serve as a neighbour. Stations with fewer than 200
#'   daily values have no climatology and can be neither.
#' @return An object of class `aws_network`.
#' @export
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' net
aws_network <- function(daily, dates, coords, H = 3, max_gap = 60) {
  if (is.data.frame(daily)) daily <- as.matrix(daily)
  if (!is.matrix(daily) || !is.numeric(daily)) stop("`daily` must be a numeric matrix (dates x stations)")
  if (nrow(daily) != length(dates)) stop("`dates` must have one element per row of `daily`")
  if (is.null(colnames(daily)) || anyDuplicated(colnames(daily))) stop("`daily` needs unique column names (station names)")
  if (!all(c("station", "lat", "lon") %in% names(coords))) stop("`coords` needs the columns station, lat and lon")
  dates <- as_day(dates)
  if (anyNA(dates)) stop("`dates` contains missing values")
  if (anyDuplicated(dates)) stop("`dates` contains duplicated dates, for example ", format(dates[duplicated(dates)][1]))
  if (is.unsorted(dates)) { o <- order(dates); daily <- daily[o, , drop = FALSE]; dates <- dates[o] }
  d <- doy365(dates)
  keep <- !is.na(d)
  daily <- daily[keep, , drop = FALSE]; dates <- dates[keep]; d <- d[keep]
  st <- colnames(daily)
  m <- match(st, coords$station)
  if (anyNA(m)) stop("stations without coordinates: ", paste(st[is.na(m)], collapse = ", "))
  if (anyNA(coords$lat[m]) || anyNA(coords$lon[m])) stop("missing coordinates for: ", paste(st[is.na(coords$lat[m]) | is.na(coords$lon[m])], collapse = ", "))
  if (!is.numeric(coords$lat) || !is.numeric(coords$lon)) stop("the columns lat and lon of `coords` must be numeric (degrees)")
  bad_lat <- coords$lat[m] < -90 | coords$lat[m] > 90
  bad_lon <- coords$lon[m] < -180 | coords$lon[m] > 360
  if (any(bad_lat | bad_lon)) {
    bad <- which(bad_lat | bad_lon)
    stop("coordinates out of range (lat must be in [-90, 90], lon in [-180, 360]; are latitude and longitude swapped?): ",
         paste0(st[bad], " (lat ", format(coords$lat[m][bad]), ", lon ", format(coords$lon[m][bad]), ")", collapse = ", "))
  }
  anom <- matrix(NA_real_, nrow(daily), ncol(daily), dimnames = dimnames(daily))
  has_clim <- logical(ncol(daily)); season_gap <- integer(ncol(daily))
  for (j in seq_along(st)) {
    season_gap[j] <- doy_gap(d[is.finite(daily[, j])])
    # neighbour anomalies: no seasonal-coverage rule (they are only used where the station has values)
    cl <- climatology_fit(daily[, j], d, H, max_gap = Inf)
    if (!is.null(cl)) { anom[, j] <- daily[, j] - cl[d + 1]; has_clim[j] <- TRUE }
  }
  names(season_gap) <- st
  structure(list(daily = daily, dates = dates, doy = d, year = as.integer(format(dates, "%Y")),
                 anom = anom, has_clim = has_clim, season_gap = season_gap, H = H, max_gap = max_gap,
                 dist = great_circle_km(coords$lat[m], coords$lon[m]), stations = st),
            class = "aws_network")
}

#' @export
print.aws_network <- function(x, ...) {
  cat("<aws_network>", length(x$stations), "stations,", nrow(x$daily), "days,",
      format(min(x$dates)), "to", format(max(x$dates)), "\n")
  if (!all(x$has_clim)) cat("  no climatology (fewer than 200 daily values):",
                            paste(x$stations[!x$has_clim], collapse = ", "), "\n")
  if (!is.null(x$season_gap)) {
    nb_only <- x$has_clim & x$season_gap > net_max_gap(x)
    if (any(nb_only)) cat("  neighbour only (a run of more than", net_max_gap(x), "days of the year never observed):",
                          paste(x$stations[nb_only], collapse = ", "), "\n")
  }
  invisible(x)
}

#' Climatology gap setting of a network (objects built before 0.1.1 have none)
#' @noRd
net_max_gap <- function(net) if (is.null(net$max_gap)) Inf else net$max_gap

#' Fit the station model for one target year
#'
#' Fits, without the target year, the station's climatology, its AR(1)
#' anomaly parameters and the neighbour regressions. Neighbours are stations
#' within `rmax_km` whose daily anomaly correlation with the target is at
#' least `rmin` over at least `min_overlap` shared days; the `nmax` best are
#' kept.
#'
#' The target year never enters the target station's climatology, AR(1)
#' parameters or regressions. The anomalies of the neighbours are taken from
#' the network object, where each neighbour's climatology is fitted to all of
#' its own years.
#'
#' @param net An [aws_network()] object.
#' @param station Target station name.
#' @param year Target year (excluded from every fit).
#' @param rmax_km,rmin,nmax,min_overlap Neighbour selection settings.
#' @return An object of class `aws_station_model`.
#' @export
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' fit_station_model(net, "Arelis", 2002)
fit_station_model <- function(net, station, year, rmax_km = 1000, rmin = 0.5, nmax = 5, min_overlap = 365) {
  stopifnot(inherits(net, "aws_network"), length(station) == 1, length(year) == 1)
  j <- match(station, net$stations)
  if (is.na(j)) stop("unknown station: ", station)
  other <- net$year != year
  xo <- ifelse(other, net$daily[, j], NA)
  cl <- climatology_fit(xo, net$doy, net$H, max_gap = net_max_gap(net))
  if (is.null(cl)) {
    gap <- doy_gap(net$doy[is.finite(xo)])
    stop("no climatology for ", station, " without ", year, ": ", sum(is.finite(xo)), " daily values, longest run of days of the year never observed ",
         gap, " (limits: at least 200 values, run at most ", net_max_gap(net), " days)")
  }
  ao <- xo - cl[net$doy + 1]
  n <- length(ao)
  # lag-1 pairs: consecutive calendar days only (the 365-day calendar has no 29 February)
  consec <- (net$year[-1] == net$year[-n] & net$doy[-1] == net$doy[-n] + 1L) |
    (net$year[-1] == net$year[-n] + 1L & net$doy[-1] == 0L & net$doy[-n] == 364L)
  ok <- consec & is.finite(ao[-n]) & is.finite(ao[-1])
  if (sum(ok) < 30) stop("fewer than 30 pairs of consecutive days at ", station, " outside ", year, ": the AR(1) coefficient cannot be estimated")
  phi <- stats::cor(ao[-n][ok], ao[-1][ok])
  if (!is.finite(phi) || abs(phi) >= 1) stop("the AR(1) coefficient of ", station, " is not usable (", format(phi), ")")
  s2 <- mean((ao[is.finite(ao)] - mean(ao, na.rm = TRUE))^2)
  ord <- order(net$dist[j, ])
  nb <- list()
  for (k in ord) {
    if (k == j || net$dist[j, k] > rmax_km || !net$has_clim[k]) next
    an <- net$anom[, k]
    use <- other & is.finite(ao) & is.finite(an)
    if (sum(use) < min_overlap) next
    r <- suppressWarnings(stats::cor(ao[use], an[use]))
    if (!is.finite(r) || r < rmin) next
    beta <- sum(ao[use] * an[use]) / sum(an[use]^2)
    nb[[length(nb) + 1]] <- data.frame(k = k, station = net$stations[k], dist_km = net$dist[j, k],
                                       r = r, beta = beta, sig2 = mean((ao[use] - beta * an[use])^2),
                                       overlap_days = sum(use))
  }
  nb <- if (length(nb)) do.call(rbind, nb) else data.frame()
  if (nrow(nb)) nb <- utils::head(nb[order(-nb$r), ], nmax)
  structure(list(station = station, j = j, year = year, clim = cl, phi = phi, s2 = s2, neighbours = nb),
            class = "aws_station_model")
}

#' @export
print.aws_station_model <- function(x, ...) {
  cat("<aws_station_model>", x$station, "| target year", x$year, "| AR(1) phi =", round(x$phi, 3),
      "| neighbours:", nrow(x$neighbours), "\n")
  if (nrow(x$neighbours)) print(x$neighbours[, c("station", "dist_km", "r", "beta")], row.names = FALSE)
  invisible(x)
}
