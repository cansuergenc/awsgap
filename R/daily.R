#' Diurnal profile and partial-day error variance
#'
#' Estimates, from fully observed days, the mean deviation of each sub-daily
#' slot from its daily mean by calendar month, and the error variance of a
#' diurnally adjusted daily mean when only some slots are observed.
#'
#' A month with fewer than `min_days` fully observed days has no profile: its
#' rows of `profile` and `err_var` are `NA` and its element of `estimated` is
#' `FALSE`. [daily_means()] then treats the partially observed days of that
#' month as missing instead of using them without a correction.
#'
#' @param grid Numeric matrix with one row per station-year and
#'   `365 * n_per_day` columns (slot order: day 1 slot 1, day 1 slot 2, ...),
#'   `NA` where missing. Use years other than the one to be estimated.
#' @param n_per_day Number of sub-daily slots per day (8 for 3-hourly data).
#' @param min_days Smallest number of fully observed days in a month needed
#'   to estimate that month's profile.
#' @return A list with
#'   \describe{
#'     \item{profile}{12 x `n_per_day` matrix of deviations.}
#'     \item{err_var}{12 x (`n_per_day` + 1) matrix; column `k + 1` holds the
#'       error variance when a contiguous block of `k` slots is observed
#'       (averaged over the position of the block).}
#'     \item{cov}{12 x `n_per_day` x `n_per_day` array: the covariance of the
#'       slot deviations around the profile, from which the error variance of
#'       any pattern of observed slots follows.}
#'     \item{estimated}{Logical vector, one per month.}
#'     \item{n_days}{Number of fully observed days per month.}
#'     \item{n_per_day}{As given.}
#'   }
#' @export
#' @examples
#' dp <- diurnal_profile(arelis_grid[rownames(arelis_grid) != "2002", ])
#' round(dp$profile[c(1, 7), ], 2)   # January and July
#' dp$n_days
diurnal_profile <- function(grid, n_per_day = 8, min_days = 20) {
  if (is.null(dim(grid))) grid <- matrix(grid, 1)
  if (length(n_per_day) != 1 || n_per_day < 1 || n_per_day != round(n_per_day)) stop("`n_per_day` must be a positive whole number")
  if (ncol(grid) != 365 * n_per_day) stop("`grid` must have 365 * n_per_day = ", 365 * n_per_day, " columns (29 February removed), not ", ncol(grid))
  mo <- month_of_doy()
  prof <- matrix(NA_real_, 12, n_per_day)
  ev <- matrix(NA_real_, 12, n_per_day + 1)
  cv <- array(NA_real_, c(12, n_per_day, n_per_day))
  rows <- list()
  for (i in seq_len(nrow(grid))) {
    g <- matrix(grid[i, ], nrow = 365, ncol = n_per_day, byrow = TRUE)
    full <- rowSums(is.finite(g)) == n_per_day
    dev <- g - rowMeans(g, na.rm = TRUE)
    rows[[i]] <- cbind(month = mo[full], dev[full, , drop = FALSE])
  }
  all <- do.call(rbind, rows)
  n_days <- as.integer(table(factor(all[, 1], levels = 0:11)))
  for (m in 0:11) {
    dd <- all[all[, 1] == m, -1, drop = FALSE]
    if (nrow(dd) >= min_days) {
      prof[m + 1, ] <- colMeans(dd)
      e <- sweep(dd, 2, prof[m + 1, ])
      ev[m + 1, c(1, n_per_day + 1)] <- 0
      cv[m + 1, , ] <- crossprod(e) / nrow(e)
      for (k in seq_len(n_per_day - 1)) {
        errs <- unlist(lapply(0:(n_per_day - 1), function(st0) {
          keep <- ((st0 + 0:(k - 1)) %% n_per_day) + 1
          rowMeans(e[, keep, drop = FALSE]) - rowMeans(e)
        }))
        ev[m + 1, k + 1] <- mean((errs - mean(errs))^2)
      }
    }
  }
  list(profile = prof, err_var = ev, cov = cv, estimated = n_days >= min_days, n_days = n_days, n_per_day = n_per_day)
}

#' Daily means from a sub-daily grid with a diurnal correction
#'
#' A day is kept when at least `min_obs` of its slots are observed. Fully
#' observed days return their plain mean. Partially observed days return the
#' mean of the observed slots after removing the month's diurnal profile, with
#' an error variance from [diurnal_profile()].
#'
#' Two error variances are available. `"block"` (the default) is the variance
#' for a contiguous block of as many slots as were observed, whatever their
#' actual position. It is the variance used in the validation of the package.
#' It is correct when the observed slots are contiguous and too large when
#' they are spread over the day: for the real slot patterns of Arelis in 2002,
#' transplanted onto fully observed days of the other years, the stated
#' variance was 2.1 times the actual one. `"pattern"` computes the variance
#' for the slots that were actually observed, from the covariance of the slot
#' deviations; the calibration factors in [extreme_scale_default] were not
#' derived with it.
#'
#' Partially observed days of a month without a diurnal profile cannot be
#' corrected; they are returned as missing, with a warning.
#'
#' @param x Numeric vector of length `365 * n_per_day` for one station-year
#'   (29 February removed).
#' @param dp Output of [diurnal_profile()] for the same station, estimated
#'   without this year.
#' @param min_obs Smallest number of observed slots for a daily mean.
#' @param err_var `"block"` or `"pattern"`, see Details.
#' @return A data frame with columns `value`, `err_var`, `n_obs` and `status`
#'   (`"full"`, `"partial"` or `"missing"`), one row per day.
#' @export
#' @examples
#' dp <- diurnal_profile(arelis_grid[rownames(arelis_grid) != "2002", ])
#' dm <- daily_means(arelis_grid["2002", ], dp)
#' table(dm$status)
daily_means <- function(x, dp, min_obs = 2, err_var = c("block", "pattern")) {
  err_var <- match.arg(err_var)
  n <- dp$n_per_day
  if (length(x) != 365 * n) stop("`x` must have 365 * ", n, " = ", 365 * n, " values (one 365-day year, 29 February removed), not ", length(x))
  if (length(min_obs) != 1 || min_obs < 1 || min_obs > n) stop("`min_obs` must be between 1 and ", n)
  g <- matrix(x, nrow = 365, ncol = n, byrow = TRUE)
  ob <- is.finite(g)
  cnt <- rowSums(ob)
  mo <- month_of_doy()
  est <- if (is.null(dp$estimated)) rep(TRUE, 12) else dp$estimated
  partial <- cnt >= min_obs & cnt < n
  lost <- partial & !est[mo + 1]
  if (any(lost)) {
    warning(sum(lost), " partially observed day(s) in month(s) ", paste(sort(unique(mo[lost] + 1)), collapse = ", "),
            " were set to missing: no diurnal profile could be estimated for these months", call. = FALSE)
    partial <- partial & !lost
  }
  raw <- rowMeans(g, na.rm = TRUE)
  prof <- dp$profile[mo + 1, , drop = FALSE]
  adj <- rowMeans(g - prof, na.rm = TRUE)
  value <- ifelse(cnt == n, raw, ifelse(partial, adj, NA_real_))
  ev <- rep(NA_real_, 365); ev[cnt == n] <- 0
  if (any(partial)) {
    if (err_var == "pattern" && is.null(dp$cov)) stop("`dp` has no slot covariance; rebuild it with diurnal_profile() to use err_var = \"pattern\"")
    if (err_var == "block") {
      ev[partial] <- dp$err_var[cbind(mo[partial] + 1, cnt[partial] + 1)]
    } else {
      for (d in which(partial)) {
        w <- ob[d, ] / cnt[d] - 1 / n
        ev[d] <- drop(crossprod(w, dp$cov[mo[d] + 1, , ] %*% w))
      }
    }
  }
  status <- ifelse(cnt == n, "full", ifelse(partial, "partial", "missing"))
  data.frame(value = value, err_var = ev, n_obs = cnt, status = status)
}
