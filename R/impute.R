#' Neighbour anomaly prediction for given days
#' @noRd
nb_predict <- function(net, nbs, rows, off = NULL) {
  p <- numeric(length(rows)); w <- numeric(length(rows))
  if (length(rows) && nrow(nbs)) for (i in seq_len(nrow(nbs))) {
    an <- net$anom[rows, nbs$k[i]]
    ok <- is.finite(an)
    if (!is.null(off)) ok <- ok & !off[, as.character(nbs$station[i])]
    p[ok] <- p[ok] + nbs$beta[i] * an[ok] / nbs$sig2[i]
    w[ok] <- w[ok] + 1 / nbs$sig2[i]
  }
  has <- w > 0
  p[has] <- p[has] / w[has]
  list(p = p, has = has)
}

#' Rows of the network for the 365 days of a year (NA where the date is absent)
#' @noRd
year_rows <- function(net, year) {
  r <- which(net$year == year)
  out <- rep(NA_integer_, 365)
  out[net$doy[r] + 1] <- r
  out
}

#' One bootstrap draw of the station model parameters
#' @noRd
boot_params <- function(net, model, train_years) {
  # index sampling: sample(x, ...) would draw from 1:x when x has length one
  yb <- train_years[sample.int(length(train_years), length(train_years), replace = TRUE)]
  idx <- unlist(lapply(yb, function(y) which(net$year == y)))
  cl <- climatology_fit(net$daily[idx, model$j], net$doy[idx], net$H, max_gap = net_max_gap(net))
  if (is.null(cl)) return(NULL)
  at <- net$daily[idx, model$j] - cl[net$doy[idx] + 1]
  nbs <- model$neighbours
  if (nrow(nbs)) {
    keep <- logical(nrow(nbs))
    for (i in seq_len(nrow(nbs))) {
      an <- net$anom[idx, nbs$k[i]]
      ok <- is.finite(at) & is.finite(an)
      if (sum(ok) < 100) next
      nbs$beta[i] <- sum(at[ok] * an[ok]) / sum(an[ok]^2)
      nbs$sig2[i] <- mean((at[ok] - nbs$beta[i] * an[ok])^2)
      keep[i] <- TRUE
    }
    nbs <- nbs[keep, , drop = FALSE]
  }
  list(clim = cl, nbs = nbs, years = yb)
}

#' Multiple imputation with bootstrap parameter draws for one station-year
#'
#' Produces `M` completed daily series for the target year. Each imputation
#' first resamples the training years (all years but the target) with
#' replacement and refits the climatology and neighbour regressions, so that
#' parameter uncertainty enters the imputations (multiple imputation with
#' bootstrap parameter draws). The AR(1) coefficient and variance are kept at
#' the values in `model`.
#'
#' Each imputation uses parameters refitted on one bootstrap resample of the
#' training years, as in the EMB algorithm of Honaker, King and Blackwell
#' (2011) \doi{10.18637/jss.v045.i07}, and the imputations are pooled with
#' Rubin's rules (for the annual mean; see [annual_summary()] for the coldest
#' and the warmest day). This differs from bootstrap-then-impute procedures
#' for variance estimation.
#'
#' In `"neighbour"` mode a missing day is the climatology plus the
#' inverse-variance weighted neighbour anomaly prediction plus a residual
#' taken, for the same calendar day, from a randomly chosen resampled
#' training year ("analog year"); this keeps the seasonality, autocorrelation,
#' tails and year-level offset of the real prediction errors. Days without any
#' neighbour observation fall back to the AR(1) bridge. In `"sparse"` mode no
#' neighbour is used: the year's anomaly level is estimated from the observed
#' days and shrunk by its reliability, and deviations are bridged with the
#' AR(1) model.
#'
#' Partially observed days enter as their diurnally adjusted value plus
#' independent noise with variance `err_var`; fully observed days are fixed.
#'
#' Training years are the years other than the target with at least 100 daily
#' values at the station. Without any such year the function stops. With one
#' or two it warns, because a bootstrap over so few years says little about
#' parameter uncertainty. If a bootstrap sample has no usable climatology it
#' is drawn again, at most `3 * M` times in total; if fewer than `M`
#' imputations result, a warning says how many.
#'
#' @param net An [aws_network()] object.
#' @param model An [fit_station_model()] object for the same station and year.
#' @param days A data frame from [daily_means()] (365 rows) or a numeric vector
#'   of 365 daily values (all observed values then count as exact and as fully
#'   observed days).
#' @param M Number of imputations (a positive integer).
#' @param mode `"neighbour"` or `"sparse"`.
#' @param seed Optional random seed, passed to [set.seed()]; this sets the
#'   random number stream of the session.
#' @param neighbour_off Optional logical matrix with 365 rows and one column
#'   per neighbour of `model` (column names are the neighbour station names),
#'   or a logical vector of length 365 that applies to every neighbour. `TRUE`
#'   marks a day of the target year on which that neighbour is treated as
#'   unavailable. It serves sensitivity analyses of outages shared by the
#'   target and its neighbours (see [self_validate()]); the training years are
#'   not affected.
#' @return An object of class `aws_imputation` with `draws` (an `M` x 365
#'   matrix), the observation status of each day, the settings, and
#'   `neighbour_share`: the share of imputed days on which at least one of the
#'   model's neighbours has a daily anomaly (`NA` when no day is imputed).
#'   Dates absent from the network count as days without a neighbour. A
#'   low share means that neighbour mode fills most gaps without neighbour
#'   information, where sparse mode is the better-founded choice.
#' @export
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' model <- fit_station_model(net, "Arelis", 1998)
#' x <- net$daily[net$year == 1998, "Arelis"]
#' x[152:212] <- NA                       # a two-month outage in winter
#' imp <- impute_station_year(net, model, x, M = 20, seed = 1)
#' imp
impute_station_year <- function(net, model, days, M = 100, mode = c("neighbour", "sparse"), seed = NULL,
                                neighbour_off = NULL) {
  mode <- match.arg(mode)
  stopifnot(inherits(net, "aws_network"), inherits(model, "aws_station_model"))
  if (!is.numeric(M) || length(M) != 1L || !is.finite(M) ||
      M < 1 || M != floor(M) || M > .Machine$integer.max) stop("`M` must be a positive whole number")
  if (is.na(model$j) || model$j > length(net$stations) || net$stations[model$j] != model$station)
    stop("`model` was not fitted on this network (station ", model$station, " not found at its position)")
  if (!is.null(seed)) set.seed(seed)
  if (is.numeric(days)) days <- data.frame(value = days, err_var = ifelse(is.finite(days), 0, NA),
                                           status = ifelse(is.finite(days), "full", "missing"))
  if (!is.data.frame(days) || !("value" %in% names(days))) stop("`days` must be a numeric vector or a data frame from daily_means()")
  if (nrow(days) != 365) stop("`days` must hold 365 days (29 February removed), not ", nrow(days))
  obs <- is.finite(days$value)
  if (is.null(days$err_var)) days$err_var <- ifelse(obs, 0, NA)
  if (is.null(days$status)) days$status <- ifelse(obs, ifelse(days$err_var > 0 & is.finite(days$err_var), "partial", "full"), "missing")
  v_part <- ifelse(obs, days$err_var, 0); v_part[!is.finite(v_part)] <- 0
  off <- check_neighbour_off(neighbour_off, model)
  mo <- month_of_doy()
  j <- model$j
  train_years <- sort(unique(net$year[net$year != model$year]))
  train_years <- train_years[vapply(train_years, function(y) sum(is.finite(net$daily[net$year == y, j])) >= 100, TRUE)]
  if (!length(train_years)) stop("no training year: ", model$station, " has no year other than ", model$year, " with at least 100 daily values")
  if (length(train_years) < 3) warning("only ", length(train_years), " training year(s) for ", model$station,
                                       ": the bootstrap carries little or no parameter uncertainty and the intervals will be too narrow", call. = FALSE)
  rows_t <- year_rows(net, model$year)
  draws <- matrix(NA_real_, M, 365)
  m <- 0; tries <- 0
  while (m < M && tries < 3 * M) {
    tries <- tries + 1
    bp <- boot_params(net, model, train_years)
    if (is.null(bp)) next
    m <- m + 1
    cl <- bp$clim
    base <- ifelse(obs, days$value + sqrt(v_part) * stats::rnorm(365), NA)
    a_obs <- base - cl
    if (mode == "neighbour") {
      pr <- nb_predict(net, bp$nbs, rows_t[!is.na(rows_t)], if (is.null(off)) NULL else off[!is.na(rows_t), , drop = FALSE])
      p_t <- numeric(365); has_t <- logical(365)
      p_t[!is.na(rows_t)] <- pr$p; has_t[!is.na(rows_t)] <- pr$has
      ya <- bp$years[sample.int(length(bp$years), 1)]
      ry <- year_rows(net, ya)
      py <- nb_predict(net, bp$nbs, ry[!is.na(ry)])
      r_y <- rep(NA_real_, 365)
      ok_y <- !is.na(ry)
      r_y[ok_y] <- ifelse(py$has & is.finite(net$daily[ry[ok_y], j]), (net$daily[ry[ok_y], j] - cl[ok_y]) - py$p, NA)
      sdm <- vapply(0:11, function(k) { v <- r_y[mo == k]; if (sum(is.finite(v)) > 5) stats::sd(v, na.rm = TRUE) * sqrt((sum(is.finite(v)) - 1) / sum(is.finite(v))) else sqrt(model$s2) }, 1)
      resid <- ifelse(is.finite(r_y), r_y, sdm[mo + 1] * stats::rnorm(365))
      br <- ar_bridge(matrix(a_obs, 1), model$phi, model$s2)
      zar <- ar1_noise(1, 365, model$phi)
      imp <- ifelse(has_t, cl + p_t + resid, cl + br$mu[1, ] + sqrt(br$var[1, ]) * zar[1, ])
    } else {
      ann <- vapply(bp$years, function(y) { r <- net$year == y; if (sum(is.finite(net$daily[r, j])) >= 180) mean(net$daily[r, j] - cl[net$doy[r] + 1], na.rm = TRUE) else NA_real_ }, 1)
      ann <- ann[is.finite(ann)]
      tau2 <- if (length(ann) >= 3) stats::var(ann) else model$s2 * 0.05
      nobs <- sum(obs)
      ubar <- if (nobs > 0) mean(a_obs, na.rm = TRUE) else 0
      se2 <- model$s2 * (1 + model$phi) / (1 - model$phi) / max(nobs, 1)
      lam <- tau2 / (tau2 + se2)
      u <- lam * ubar + sqrt(lam * se2) * stats::rnorm(1)
      br <- ar_bridge(matrix(a_obs - u, 1), model$phi, max(model$s2 - tau2, 0.25 * model$s2))
      zd <- ar1_noise(1, 365, model$phi)
      imp <- cl + u + br$mu[1, ] + sqrt(br$var[1, ]) * zd[1, ]
    }
    draws[m, ] <- ifelse(obs, base, imp)
  }
  if (m == 0) stop("no imputation could be made: none of ", tries, " bootstrap samples of the training years gave a usable climatology for ", model$station)
  if (m < M) warning("only ", m, " of the ", M, " requested imputations could be made (bootstrap samples without a usable climatology were dropped)", call. = FALSE)
  draws <- draws[seq_len(m), , drop = FALSE]
  structure(list(draws = draws, status = as.character(days$status), observed = obs, station = model$station,
                 year = model$year, mode = mode, M = m,
                 neighbour_share = neighbour_share(net, model, rows_t, obs, off)),
            class = "aws_imputation")
}

#' Share of imputed days with at least one neighbour observation
#' @noRd
neighbour_share <- function(net, model, rows_t, obs, off = NULL) {
  n_imputed <- sum(!obs)
  if (!n_imputed) return(NA_real_)
  # Dates absent from the network count as imputed days without neighbours.
  imp_days <- !obs & !is.na(rows_t)
  if (!any(imp_days)) return(0)
  nbs <- model$neighbours
  if (!nrow(nbs)) return(0)
  ok <- is.finite(net$anom[rows_t[imp_days], nbs$k, drop = FALSE])
  if (!is.null(off)) ok <- ok & !off[imp_days, as.character(nbs$station), drop = FALSE]
  sum(rowSums(ok) > 0) / n_imputed
}

#' Check and expand the neighbour_off argument to a 365 x neighbours matrix
#' @noRd
check_neighbour_off <- function(off, model) {
  if (is.null(off)) return(NULL)
  nb <- as.character(model$neighbours$station)
  if (is.null(dim(off))) {
    if (!is.logical(off) || length(off) != 365 || anyNA(off)) stop("`neighbour_off` must be a logical vector of length 365 or a logical matrix with 365 rows, without NA")
    return(matrix(off, 365, length(nb), dimnames = list(NULL, nb)))
  }
  if (!is.logical(off) || nrow(off) != 365 || anyNA(off)) stop("`neighbour_off` must be a logical matrix with 365 rows, without NA")
  if (is.null(colnames(off)) || !all(nb %in% colnames(off))) stop("`neighbour_off` needs one column per neighbour, named by station: ", paste(nb, collapse = ", "))
  off[, nb, drop = FALSE]
}

#' @export
print.aws_imputation <- function(x, ...) {
  cat("<aws_imputation>", x$station, x$year, "|", x$mode, "mode |", x$M, "imputations |",
      sum(!x$observed), "of 365 days imputed")
  if (!is.null(x$neighbour_share) && is.finite(x$neighbour_share))
    cat(" |", sprintf("%.0f%%", 100 * x$neighbour_share), "of them with a neighbour")
  cat("\n")
  invisible(x)
}

#' Default calibration factors for extreme-value intervals
#'
#' Factors by which the half-widths of the coldest-day and warmest-day
#' percentile intervals are scaled around their median. They were chosen as
#' the smallest factors that give 95% coverage in a masking experiment on the
#' AntAWS network (155 near-complete station-years from 26 stations, 200 real
#' gap patterns each); leave-one-station-out cross-validation gave coverage of
#' 95.3% to 95.5% with the same factors. They apply to 95% intervals and to
#' partial-day error variances of the `"block"` kind (see [daily_means()]).
#' Recalibrate for another network or another level with [self_validate()].
#' @format A list with elements `neighbour` and `sparse`, each a named numeric
#'   vector with elements `coldest` and `warmest`.
#' @export
#' @examples
#' extreme_scale_default$neighbour
extreme_scale_default <- list(neighbour = c(coldest = 1.00, warmest = 1.30),
                              sparse = c(coldest = 1.05, warmest = 1.30))

#' Annual statistics with multiple-imputation intervals
#'
#' The annual mean is pooled over the imputations. Its interval is the mean
#' of the imputations plus or minus a critical value times their standard
#' deviation times `sqrt(1 + 1/M)`. This is Rubin's total variance with the
#' within-imputation variance set to zero, because the quantity estimated is
#' the mean of this particular year, which would be known exactly if no day
#' were missing. With `reference = "normal"` (the default, used in the
#' validation of the package) the critical value is the normal quantile; with
#' `reference = "t"` it is the quantile of Student's t with `M - 1` degrees of
#' freedom, which is what Rubin's degrees-of-freedom formula gives for zero
#' within-imputation variance. The t interval is wider by 1.2% for `M = 100`,
#' 6.8% for `M = 20` and 15.4% for `M = 10`; use it when `M` is small.
#'
#' The coldest and warmest daily means use the median of the imputations as
#' point estimate. Their interval is the percentile interval of the
#' imputations with each half-width scaled by a calibration factor
#' ([extreme_scale_default]), then cut at the bound that the fully observed
#' days impose with certainty: the coldest day of the year cannot be warmer
#' than the coldest fully observed day, and the warmest day cannot be colder
#' than the warmest fully observed day.
#'
#' The default calibration factors were derived for 95% intervals. For another
#' `level` they are still applied, with a warning; pass `extreme_scale`
#' explicitly to choose the factors yourself.
#'
#' The default factors were derived from the AntAWS network and should not be
#' carried over to another network without recalibration (see
#' [calibrate_extreme_scale()] and [network_report()]); the method is meant for
#' continuous variables such as air temperature and pressure and is not
#' suitable for zero-inflated variables such as precipitation.
#'
#' @param imp An [impute_station_year()] object.
#' @param days Logical vector of length 365 selecting the days that define the
#'   year (default: all).
#' @param level Interval level.
#' @param extreme_scale Named numeric vector with elements `coldest` and
#'   `warmest`; `NULL` takes the default for the imputation mode, and
#'   `c(coldest = 1, warmest = 1)` gives the plain percentile interval.
#' @param reference Reference distribution of the annual-mean interval:
#'   `"normal"` or `"t"`.
#' @return A data frame with one row per statistic: `estimate`, `lower`,
#'   `upper`. With a single imputation the interval of the annual mean is
#'   `NA` (with a warning).
#' @export
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' model <- fit_station_model(net, "Arelis", 1998)
#' x <- net$daily[net$year == 1998, "Arelis"]
#' truth <- c(mean(x), min(x), max(x))
#' x[152:212] <- NA
#' imp <- impute_station_year(net, model, x, M = 20, seed = 1)
#' cbind(annual_summary(imp, reference = "t"), truth = truth)
annual_summary <- function(imp, days = rep(TRUE, 365), level = 0.95, extreme_scale = NULL,
                           reference = c("normal", "t")) {
  reference <- match.arg(reference)
  if (is.null(imp$draws) || !is.matrix(imp$draws) || ncol(imp$draws) != 365) stop("`imp` must come from impute_station_year()")
  if (nrow(imp$draws) < 1) stop("`imp` holds no imputation")
  if (!is.logical(days) || length(days) != 365 || anyNA(days) || !any(days)) stop("`days` must be a logical vector of length 365 with at least one TRUE")
  M <- nrow(imp$draws)
  z <- crit_value(level, reference, M - 1)
  if (is.null(extreme_scale)) {
    extreme_scale <- if (!is.null(imp$mode)) extreme_scale_default[[imp$mode]] else c(coldest = 1, warmest = 1)
    if (!is.null(imp$mode) && !isTRUE(all.equal(level, 0.95)))
      warning("the default extreme-value calibration factors were derived for 95% intervals; they are applied to level ", level, " unchanged", call. = FALSE)
  }
  if (!all(c("coldest", "warmest") %in% names(extreme_scale)) || any(!is.finite(unlist(extreme_scale[c("coldest", "warmest")]))))
    stop("`extreme_scale` needs finite elements named coldest and warmest")
  if (M < 2) warning("a single imputation gives no interval for the annual mean", call. = FALSE)
  d <- imp$draws[, days, drop = FALSE]
  mean_d <- rowMeans(d); min_d <- apply(d, 1, min); max_d <- apply(d, 1, max)
  hw <- if (M < 2) NA_real_ else z * stats::sd(mean_d) * sqrt(1 + 1 / M)
  q <- c((1 - level) / 2, 1 - (1 - level) / 2)
  qc <- stats::quantile(min_d, q, names = FALSE, type = 7); qw <- stats::quantile(max_d, q, names = FALSE, type = 7)
  mc <- stats::median(min_d); mw <- stats::median(max_d)
  lc <- mc - extreme_scale[["coldest"]] * (mc - qc[1]); uc <- mc + extreme_scale[["coldest"]] * (qc[2] - mc)
  lw <- mw - extreme_scale[["warmest"]] * (mw - qw[1]); uw <- mw + extreme_scale[["warmest"]] * (qw[2] - mw)
  full <- if (!is.null(imp$status)) (imp$status == "full")[days] else rep(FALSE, sum(days))
  if (any(full)) {
    fv <- d[1, full]
    uc <- min(uc, min(fv)); lw <- max(lw, max(fv))
  }
  data.frame(statistic = c("annual_mean", "coldest_day", "warmest_day"),
             estimate = c(mean(mean_d), mc, mw),
             lower = c(mean(mean_d) - hw, lc, lw),
             upper = c(mean(mean_d) + hw, uc, uw))
}
