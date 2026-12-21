#' Self-validation by transplanting real gap patterns
#'
#' Applies real daily gap patterns (for example those of incomplete years of
#' the same network) to a nearly complete target year, re-estimates the
#' annual statistics, and compares them with the values computed from the
#' complete year. This shows how much the gaps would bias a standard estimate
#' and whether the imputation intervals reach their nominal coverage at this
#' station.
#'
#' By default only the target station is masked and the neighbours keep their
#' own record of that year. If outages at the target tend to coincide with
#' outages at its neighbours, the neighbour-mode results are then optimistic.
#' `neighbour_outage = rho` removes, for every run of consecutive days that a
#' pattern takes from the target, each neighbour for the whole run with
#' probability `rho` (`rho = 1` removes all neighbours on every gap). The
#' monthly-then-annual estimate is formed from the daily values of the masked
#' year with [monthly_annual_mean()] (a month needs 25% of its days); for
#' sub-daily data, apply [monthly_annual_mean()] to the sub-daily values
#' instead. Coverage is a
#' proportion over the patterns, so a handful of patterns says little: with
#' 12 patterns and a true coverage of 95%, 10 or fewer covered happens in
#' about 12% of experiments.
#'
#' @param net An [aws_network()] object.
#' @param station,year A nearly complete target station-year.
#' @param gap_masks Logical matrix (patterns x 365), `TRUE` where a day is to
#'   be removed; a vector of length 365 is one pattern.
#' @param M Imputations per pattern.
#' @param mode `"neighbour"` or `"sparse"`.
#' @param level Interval level.
#' @param seed Optional random seed, passed to [set.seed()].
#' @param neighbour_outage Probability `rho` with which each neighbour is
#'   removed for a whole gap of the target, see Details.
#' @param model_args Named list of neighbour selection settings passed to
#'   [fit_station_model()]: any of `rmax_km`, `rmin`, `nmax` and
#'   `min_overlap`. The validation should be run with the settings that will
#'   be used for the imputation. The empty list (the default) keeps the
#'   defaults of [fit_station_model()].
#' @param ... Further arguments to [annual_summary()], for example
#'   `extreme_scale` or `reference`.
#' @return A data frame with one row per gap pattern: share of days removed,
#'   share of imputed days with a neighbour, errors of the monthly-then-annual
#'   estimate and of the imputation estimate, half-width of the interval of
#'   the annual mean, and whether each interval contains the true value. The
#'   columns `truth_*`, `median_*`, `q_lo_*`, `q_hi_*` and `bound_*` hold, for
#'   the coldest and the warmest day, the true value, the median and the
#'   percentile limits of the imputations and the bound set by the fully
#'   observed days; [calibrate_extreme_scale()] uses them.
#' @export
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' # gap patterns: the missing days of Linda in 2005 and 2006
#' masks <- rbind(!is.finite(net$daily[net$year == 2005, "Linda"]),
#'                !is.finite(net$daily[net$year == 2006, "Linda"]))
#' self_validate(net, "Arelis", 1998, masks, M = 20, seed = 1)
self_validate <- function(net, station, year, gap_masks, M = 50, mode = c("neighbour", "sparse"),
                          level = 0.95, seed = NULL, neighbour_outage = 0, model_args = list(), ...) {
  mode <- match.arg(mode)
  if (length(neighbour_outage) != 1 || !is.finite(neighbour_outage) || neighbour_outage < 0 || neighbour_outage > 1)
    stop("`neighbour_outage` must be a single number between 0 and 1")
  if (is.null(dim(gap_masks))) gap_masks <- matrix(gap_masks, 1)
  if (!is.logical(gap_masks) || ncol(gap_masks) != 365 || anyNA(gap_masks)) stop("`gap_masks` must be a logical matrix with 365 columns (or a logical vector of length 365) without NA")
  model_args <- check_model_args(model_args)
  if (!is.null(seed)) set.seed(seed)
  model <- do.call(fit_station_model, c(list(net, station, year), model_args))
  rows <- year_rows(net, year)
  truth_d <- ifelse(is.na(rows), NA, net$daily[ifelse(is.na(rows), 1L, rows), model$j])
  S <- is.finite(truth_d)
  if (!any(S)) stop(station, " has no daily value in ", year)
  tr <- c(mean(truth_d[S]), min(truth_d[S]), max(truth_d[S]))
  nbn <- as.character(model$neighbours$station)
  q <- c((1 - level) / 2, 1 - (1 - level) / 2)
  out <- vector("list", nrow(gap_masks))
  for (i in seq_len(nrow(gap_masks))) {
    x <- ifelse(gap_masks[i, ], NA, truth_d)
    monthw <- monthly_annual_mean(x, n_per_day = 1)
    off <- if (neighbour_outage > 0) draw_neighbour_outage(!is.finite(x), nbn, neighbour_outage) else NULL
    imp <- impute_station_year(net, model, x, M = M, mode = mode, neighbour_off = off)
    s <- annual_summary(imp, days = S, level = level, ...)
    d <- imp$draws[, S, drop = FALSE]; mn <- apply(d, 1, min); mx <- apply(d, 1, max)
    fv <- x[S & is.finite(x)]
    tol <- 1e-9
    out[[i]] <- data.frame(pattern = i, share_removed = mean(gap_masks[i, ] & S), neighbour_share = imp$neighbour_share,
      err_monthly_annual = monthw - tr[1], err_mean = s$estimate[1] - tr[1], halfwidth_mean = s$upper[1] - s$estimate[1],
      cover_mean = s$lower[1] - tol <= tr[1] & tr[1] <= s$upper[1] + tol,
      err_coldest = s$estimate[2] - tr[2], cover_coldest = s$lower[2] - tol <= tr[2] & tr[2] <= s$upper[2] + tol,
      err_warmest = s$estimate[3] - tr[3], cover_warmest = s$lower[3] - tol <= tr[3] & tr[3] <= s$upper[3] + tol,
      truth_coldest = tr[2], median_coldest = stats::median(mn), q_lo_coldest = stats::quantile(mn, q[1], names = FALSE),
      q_hi_coldest = stats::quantile(mn, q[2], names = FALSE), bound_coldest = if (length(fv)) min(fv) else NA_real_,
      truth_warmest = tr[3], median_warmest = stats::median(mx), q_lo_warmest = stats::quantile(mx, q[1], names = FALSE),
      q_hi_warmest = stats::quantile(mx, q[2], names = FALSE), bound_warmest = if (length(fv)) max(fv) else NA_real_)
  }
  do.call(rbind, out)
}

#' Check the neighbour selection settings given to self_validate()
#' @noRd
check_model_args <- function(model_args) {
  allowed <- c("rmax_km", "rmin", "nmax", "min_overlap")
  if (!is.list(model_args) || is.data.frame(model_args)) stop("`model_args` must be a named list")
  if (!length(model_args)) return(list())
  nm <- names(model_args)
  if (is.null(nm) || anyNA(nm) || any(nm == "")) stop("every element of `model_args` needs a name; allowed names: ", paste(allowed, collapse = ", "))
  bad <- setdiff(nm, allowed)
  if (length(bad)) stop("unknown name(s) in `model_args`: ", paste(bad, collapse = ", "), "; allowed names: ", paste(allowed, collapse = ", "))
  if (anyDuplicated(nm)) stop("duplicated name(s) in `model_args`: ", paste(unique(nm[duplicated(nm)]), collapse = ", "))
  model_args
}

#' Delta-adjustment sensitivity for informative gaps
#'
#' Shifts the imputed values on flagged days (for example storm days) by each
#' `delta` and recomputes the annual mean and its interval. If gaps on those
#' days are missing not at random, `delta` is the systematic difference
#' between the true values and those the imputation model predicts.
#'
#' Only imputed days are shifted; observed days, partially observed ones
#' included, keep their values.
#'
#' @param imp An [impute_station_year()] object.
#' @param flag Logical vector of length 365: days whose imputed values are
#'   shifted.
#' @param deltas Shifts to try (same units as the data).
#' @param level Interval level.
#' @param reference Reference distribution of the interval, see
#'   [annual_summary()].
#' @return A data frame with one row per `delta`: annual mean and interval,
#'   number of shifted days, and whether the shift moves the mean outside the
#'   unshifted interval.
#' @export
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' model <- fit_station_model(net, "Arelis", 1998)
#' x <- net$daily[net$year == 1998, "Arelis"]
#' x[152:212] <- NA
#' imp <- impute_station_year(net, model, x, M = 20, seed = 1)
#' delta_sensitivity(imp, flag = rep(TRUE, 365), deltas = c(-2, 0, 2))
delta_sensitivity <- function(imp, flag, deltas = c(-3, -2, -1, 0, 1, 2, 3), level = 0.95,
                              reference = c("normal", "t")) {
  reference <- match.arg(reference)
  if (!is.logical(flag) || length(flag) != 365 || anyNA(flag)) stop("`flag` must be a logical vector of length 365 without NA")
  one <- c(coldest = 1, warmest = 1)      # the extremes are not used here
  base <- annual_summary(imp, level = level, extreme_scale = one, reference = reference)[1, ]
  shifted <- !imp$observed & flag
  res <- lapply(deltas, function(dl) {
    d2 <- imp$draws; d2[, shifted] <- d2[, shifted] + dl
    s <- annual_summary(structure(list(draws = d2), class = "aws_imputation"), level = level, extreme_scale = one, reference = reference)[1, ]
    data.frame(delta = dl, n_shifted_days = sum(shifted), annual_mean = s$estimate, lower = s$lower, upper = s$upper,
               outside_base_interval = s$estimate < base$lower | s$estimate > base$upper)
  })
  do.call(rbind, res)
}
