#' Monthly-then-annual mean under a completeness rule
#'
#' The conventional estimate that the package is compared with: a monthly mean
#' is formed from the available values of a calendar month when at least
#' `min_coverage` of its values are present, and the annual value is the mean
#' of the available monthly means weighted by month length. With 3-hourly
#' input and the default rule this is the monthly rule of the AntAWS
#' compilation (a monthly mean needs at least 25% of the month's 3-hourly
#' values).
#'
#' @param x Numeric vector of `365 * n_per_day` values for one station-year
#'   (29 February removed), or a matrix with one such year per row.
#' @param n_per_day Number of values per day (8 for 3-hourly data, 1 for daily
#'   values).
#' @param min_coverage Smallest share of a month's values needed for its mean.
#' @return The annual value (one per row for a matrix); `NA` when no month
#'   passes the rule.
#' @export
#' @examples
#' x <- arelis_grid["2002", ]
#' monthly_annual_mean(x)                      # 3-hourly values
#' monthly_annual_mean(ross_aws$daily[format(ross_aws$dates, "%Y") == "2002", "Arelis"], n_per_day = 1)
monthly_annual_mean <- function(x, n_per_day = 8, min_coverage = 0.25) {
  if (is.null(dim(x))) x <- matrix(x, 1)
  if (ncol(x) != 365 * n_per_day) stop("`x` must have 365 * n_per_day = ", 365 * n_per_day, " values per year, not ", ncol(x))
  if (length(min_coverage) != 1 || !is.finite(min_coverage) || min_coverage <= 0 || min_coverage > 1) stop("`min_coverage` must be in (0, 1]")
  mo <- rep(month_of_doy(), each = n_per_day)
  mlen <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  apply(x, 1, function(v) {
    ok <- is.finite(v)
    mm <- vapply(0:11, function(m) { s <- mo == m; if (mean(ok[s]) >= min_coverage) mean(v[s & ok]) else NA_real_ }, 1)
    w <- ifelse(is.na(mm), 0, mlen)
    if (sum(w) > 0) sum(ifelse(is.na(mm), 0, mm) * w) / sum(w) else NA_real_
  })
}

#' Add extra loss on flagged days to gap patterns
#'
#' Removes each flagged day (for example a storm day) with probability
#' `gamma`, in addition to the days that a gap pattern already removes. This
#' builds the informative-loss scenario of the validation: if the imputation
#' stays accurate and its intervals keep their coverage as `gamma` grows, gaps
#' that favour the flagged days do little harm.
#'
#' @param gap_masks Logical matrix (patterns x 365), `TRUE` where a day is
#'   removed; a vector of length 365 is one pattern.
#' @param flag Logical vector of length 365 marking the days that can be lost
#'   in addition.
#' @param gamma Probability of the extra loss, between 0 and 1.
#' @param seed Optional random seed, passed to [set.seed()].
#' @return A logical matrix of the same size as `gap_masks`.
#' @export
#' @examples
#' masks <- matrix(FALSE, 2, 365); masks[1, 100:130] <- TRUE
#' storm <- rep(FALSE, 365); storm[c(5, 60, 200, 201)] <- TRUE
#' rowSums(add_flagged_loss(masks, storm, gamma = 0.5, seed = 1))
add_flagged_loss <- function(gap_masks, flag, gamma, seed = NULL) {
  if (is.null(dim(gap_masks))) gap_masks <- matrix(gap_masks, 1)
  if (!is.logical(gap_masks) || ncol(gap_masks) != 365 || anyNA(gap_masks)) stop("`gap_masks` must be a logical matrix with 365 columns without NA")
  if (!is.logical(flag) || length(flag) != 365 || anyNA(flag)) stop("`flag` must be a logical vector of length 365 without NA")
  if (length(gamma) != 1 || !is.finite(gamma) || gamma < 0 || gamma > 1) stop("`gamma` must be a single number between 0 and 1")
  if (!is.null(seed)) set.seed(seed)
  lose <- matrix(stats::runif(length(gap_masks)) < gamma, nrow(gap_masks), 365) & matrix(flag, nrow(gap_masks), 365, byrow = TRUE)
  gap_masks | lose
}

#' Runs of consecutive TRUE values
#' @return A two-column matrix of start and end positions (inclusive).
#' @noRd
true_runs <- function(u) {
  d <- diff(c(0L, as.integer(u), 0L))
  cbind(start = which(d == 1L), end = which(d == -1L) - 1L)
}

#' Draw shared neighbour outages for the gaps of a target year
#'
#' For every run of consecutive days without a value at the target and every
#' neighbour, the neighbour is removed for the whole run with probability
#' `rho`.
#' @return A logical matrix (365 x neighbours) for `impute_station_year()`.
#' @noRd
draw_neighbour_outage <- function(missing_days, neighbours, rho) {
  off <- matrix(FALSE, 365, length(neighbours), dimnames = list(NULL, neighbours))
  if (rho <= 0 || !length(neighbours)) return(off)
  runs <- true_runs(missing_days)
  for (k in seq_along(neighbours)) for (r in seq_len(nrow(runs)))
    if (stats::runif(1) < rho) off[runs[r, 1]:runs[r, 2], k] <- TRUE
  off
}

#' Delta adjustment needed to move the annual mean by its half-width
#'
#' If the imputed values on the flagged days (for example storm days) were all
#' wrong by the same amount `delta`, the annual mean would move by `delta`
#' times the share of the year's days that are imputed and flagged. The
#' tipping value is the `delta` at which this shift equals the half-width of
#' the interval of the annual mean. A tipping value far larger than any
#' plausible systematic error on the flagged days means that informative loss
#' on those days cannot overturn the interval.
#'
#' @param imp An [impute_station_year()] object.
#' @param flag Logical vector of length 365 marking the flagged days.
#' @param days Logical vector of length 365 selecting the days of the year.
#' @param halfwidth Half-width to be reached; `NULL` takes that of the
#'   interval of the annual mean from [annual_summary()].
#' @param ... Further arguments to [annual_summary()], for example `level`.
#' @return A one-row data frame: `halfwidth`, `share_imputed_flagged` (imputed
#'   flagged days as a share of `days`) and `delta_tipping` (`Inf` when no
#'   flagged day is imputed).
#' @export
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' model <- fit_station_model(net, "Arelis", 1998)
#' x <- net$daily[net$year == 1998, "Arelis"]
#' x[152:212] <- NA
#' imp <- impute_station_year(net, model, x, M = 20, seed = 1)
#' flag <- rep(FALSE, 365); flag[seq(150, 220, by = 7)] <- TRUE
#' delta_tipping(imp, flag)
delta_tipping <- function(imp, flag, days = rep(TRUE, 365), halfwidth = NULL, ...) {
  if (!is.logical(flag) || length(flag) != 365 || anyNA(flag)) stop("`flag` must be a logical vector of length 365 without NA")
  if (!is.logical(days) || length(days) != 365 || anyNA(days) || !any(days)) stop("`days` must be a logical vector of length 365 with at least one TRUE")
  if (is.null(halfwidth)) {
    s <- annual_summary(imp, days = days, ...)
    halfwidth <- s$upper[1] - s$estimate[1]
  }
  share <- sum(!imp$observed & flag & days) / sum(days)
  data.frame(halfwidth = halfwidth, share_imputed_flagged = share,
             delta_tipping = if (share > 0) halfwidth / share else Inf)
}

#' Trend of annual means with multiple-imputation intervals
#'
#' Ordinary least-squares trend of annual estimates, for example the annual
#' means of one station from [annual_summary()]. When the intervals of the
#' annual estimates are given, their half-widths are turned into standard
#' errors and combined with the least-squares weights,
#' `SE^2 = sum(w_i^2 se_i^2)`, which treats the errors of different years as
#' independent.
#'
#' The interval refers to the trend that the complete annual means of the
#' same years would give: it shows how much the gaps blur that trend. It does
#' not include year-to-year climate variability. To test a climate trend
#' against zero, set `regression_se = TRUE`, which adds the usual
#' least-squares variance of the slope computed from the regression
#' residuals.
#'
#' The independence assumption matters. In the validation of the package the trend
#' intervals of sparse mode covered the complete-data trend in about 97% of
#' replicates, but those of neighbour mode in only 86% to 88%, because the
#' yearly errors of neighbour mode share a component within periods (changes
#' in the neighbour network affect several consecutive years in the same
#' way). Treat neighbour-mode trend intervals as too narrow, prefer sparse mode
#' for trend inference, or check the coverage at your own stations with
#' [self_validate()].
#'
#' @param year Years of the annual estimates (need not be consecutive).
#' @param estimate Annual estimates.
#' @param lower,upper Optional interval limits of the annual estimates at
#'   `level`. Without them only the trend is returned.
#' @param level Level of the annual intervals and of the trend interval.
#' @param per Time unit of the trend in years (10 gives a trend per decade).
#' @param regression_se Add the least-squares variance of the slope from the
#'   regression residuals (see Details).
#' @return A one-row data frame: `trend`, `se`, `lower`, `upper` and
#'   `n_years`.
#' @export
#' @examples
#' set.seed(1)
#' yr <- 2001:2012
#' est <- -16 + 0.03 * (yr - 2001) + rnorm(12, 0, 0.3)
#' annual_trend(yr, est, est - 0.15, est + 0.15)
annual_trend <- function(year, estimate, lower = NULL, upper = NULL, level = 0.95, per = 10, regression_se = FALSE) {
  if (length(year) != length(estimate)) stop("`year` and `estimate` must have the same length")
  ok <- is.finite(year) & is.finite(estimate)
  if (sum(ok) < 3) stop("a trend needs at least three years with an estimate")
  if (anyDuplicated(year[ok])) stop("`year` contains duplicated years")
  x <- year[ok] - mean(year[ok]); w <- x / sum(x^2) * per
  trend <- sum(w * estimate[ok])
  se <- NA_real_; lo <- NA_real_; hi <- NA_real_
  if (!is.null(lower) || !is.null(upper)) {
    if (is.null(lower) || is.null(upper) || length(lower) != length(year) || length(upper) != length(year)) stop("`lower` and `upper` must both be given, one per year")
    z <- crit_value(level, "normal", Inf)
    sei <- (upper[ok] - lower[ok]) / (2 * z)
    if (any(!is.finite(sei))) stop("missing interval limits for some years")
    se <- sqrt(sum(w^2 * sei^2))
  }
  if (regression_se) {
    if (sum(ok) < 4) stop("`regression_se` needs at least four years")
    z <- crit_value(level, "normal", Inf)
    res <- estimate[ok] - mean(estimate[ok]) - trend / per * x
    v_reg <- sum(res^2) / (sum(ok) - 2) / sum(x^2) * per^2
    se <- sqrt(ifelse(is.finite(se), se^2, 0) + v_reg)
  }
  if (is.finite(se)) { lo <- trend - z * se; hi <- trend + z * se }
  data.frame(trend = trend, se = se, lower = lo, upper = hi, n_years = sum(ok))
}

#' Calibrate the scale factors of the extreme-value intervals
#'
#' Chooses, for the coldest and the warmest day, the smallest factor on `grid`
#' at which the calibrated intervals (see [annual_summary()]) reach `target`
#' coverage over all rows of a validation, for example the output of
#' [self_validate()] for several station-years. If no factor on the grid
#' reaches the target, the largest is returned. With `group` (for example the
#' station of each row) each group is left out in turn, the factor is chosen
#' on the other groups and applied to the group left out; the pooled coverage
#' of these out-of-sample intervals shows whether the factors transfer.
#'
#' @param v A data frame with, for `coldest` and `warmest`, the columns
#'   `truth_*` (the true value), `median_*`, `q_lo_*` and `q_hi_*` (median and
#'   percentile limits of the imputations) and `bound_*` (the bound set by the
#'   fully observed days, `NA` when there is none), as returned by
#'   [self_validate()].
#' @param grid Candidate factors.
#' @param target Coverage to reach.
#' @param group Optional vector, one element per row of `v`, defining the
#'   groups for leave-one-group-out validation.
#' @return A data frame with one row per statistic: the chosen factor,
#'   coverage at factor 1 and at the chosen factor, and, with `group`, the
#'   range of the leave-one-out factors and the pooled leave-one-out coverage.
#'   The chosen factors can be passed to [annual_summary()] as
#'   `extreme_scale = setNames(result$factor, result$statistic)`.
#' @export
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' masks <- rbind(!is.finite(net$daily[net$year == 2005, "Linda"]),
#'                !is.finite(net$daily[net$year == 2006, "Linda"]))
#' v <- self_validate(net, "Arelis", 1998, masks, M = 20, seed = 1)
#' calibrate_extreme_scale(v)
calibrate_extreme_scale <- function(v, grid = seq(1, 2, by = 0.05), target = 0.95, group = NULL) {
  need <- as.vector(outer(c("truth_", "median_", "q_lo_", "q_hi_", "bound_"), c("coldest", "warmest"), paste0))
  if (!is.data.frame(v) || !all(need %in% names(v))) stop("`v` needs the columns ", paste(need, collapse = ", "))
  if (!is.numeric(grid) || !length(grid) || any(!is.finite(grid)) || any(grid <= 0)) stop("`grid` must hold positive numbers")
  grid <- sort(unique(grid))
  if (!is.null(group) && length(group) != nrow(v)) stop("`group` must have one element per row of `v`")
  if (!is.null(group) && length(unique(group)) < 2) stop("leave-one-group-out validation needs at least two groups")
  tol <- 1e-9
  cover <- function(stat, lam) {
    md <- v[[paste0("median_", stat)]]; lo <- v[[paste0("q_lo_", stat)]]; hi <- v[[paste0("q_hi_", stat)]]
    b <- v[[paste0("bound_", stat)]]; tr <- v[[paste0("truth_", stat)]]
    L <- md - lam * (md - lo); U <- md + lam * (hi - md)
    if (stat == "coldest") U <- ifelse(is.finite(b), pmin(U, b), U) else L <- ifelse(is.finite(b), pmax(L, b), L)
    L - tol <= tr & tr <= U + tol
  }
  out <- lapply(c("coldest", "warmest"), function(stat) {
    cov <- vapply(grid, function(l) cover(stat, l), logical(nrow(v)))
    if (is.null(dim(cov))) cov <- matrix(cov, nrow = nrow(v))
    pick <- function(rows) { m <- colMeans(cov[rows, , drop = FALSE]); i <- which(m >= target); if (length(i)) min(i) else length(grid) }
    ia <- pick(seq_len(nrow(v)))
    row <- data.frame(statistic = stat, factor = grid[ia], coverage_factor_1 = mean(cover(stat, 1)), coverage = mean(cov[, ia]))
    if (!is.null(group)) {
      g <- as.character(group); cl <- logical(nrow(v)); lf <- numeric(0)
      for (gg in unique(g)) { i <- pick(which(g != gg)); lf <- c(lf, grid[i]); cl[g == gg] <- cov[g == gg, i] }
      row$factor_loo_min <- min(lf); row$factor_loo_max <- max(lf); row$coverage_loo <- mean(cl)
    }
    row
  })
  do.call(rbind, out)
}
