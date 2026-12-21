# Regression tests for the problems found in the review of 0.1.0

real_net <- function() aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)

test_that("one training year is resampled as itself, with a warning", {
  k <- format(ross_aws$dates, "%Y") %in% c("1997", "1998")
  net <- aws_network(ross_aws$daily[k, ], ross_aws$dates[k], ross_aws$coords)
  m <- fit_station_model(net, "Arelis", 1998)
  set.seed(1)
  yrs <- unlist(lapply(1:20, function(i) boot_params(net, m, 1997)$years))
  expect_true(all(yrs == 1997))
  x <- net$daily[net$year == 1998, "Arelis"]; x[182:212] <- NA
  expect_warning(imp <- impute_station_year(net, m, x, M = 10, seed = 1), "training year")
  expect_equal(imp$M, 10)
  expect_false(anyNA(imp$draws))
})

test_that("no training year is an error, and an empty imputation object is reported", {
  net <- real_net()
  d <- ross_aws$daily; yr <- as.integer(format(ross_aws$dates, "%Y"))
  # 99 values per year: enough for a model in total, but no single year reaches the 100 values of a training year
  d[doy365(ross_aws$dates) >= 99, "Arelis"] <- NA
  expect_error(fit_station_model(aws_network(d, ross_aws$dates, ross_aws$coords), "Arelis", 1998), "never observed")
  net2 <- aws_network(d, ross_aws$dates, ross_aws$coords, max_gap = Inf)
  m <- fit_station_model(net2, "Arelis", 1998)
  expect_error(impute_station_year(net2, m, rep(NA_real_, 365), M = 5), "no training year")
  empty <- structure(list(draws = matrix(0, 0, 365)), class = "aws_imputation")
  expect_error(annual_summary(empty), "no imputation")
  m98 <- fit_station_model(net, "Arelis", 1998)
  x <- net$daily[net$year == 1998, "Arelis"]; x[10:40] <- NA
  expect_warning(s <- annual_summary(impute_station_year(net, m98, x, M = 1, seed = 1)), "single imputation")
  expect_true(is.na(s$lower[1]))
})

test_that("aws_network sorts dates, rejects duplicates, and phi does not depend on row order", {
  net <- real_net()
  set.seed(3); p <- sample(nrow(ross_aws$daily))
  net_s <- aws_network(ross_aws$daily[p, ], ross_aws$dates[p], ross_aws$coords)
  expect_identical(net_s$daily, net$daily)
  expect_identical(fit_station_model(net_s, "Arelis", 2002)$phi, fit_station_model(net, "Arelis", 2002)$phi)
  expect_error(aws_network(ross_aws$daily[c(1:10, 5), ], ross_aws$dates[c(1:10, 5)], ross_aws$coords), "duplicated")
  expect_error(aws_network(ross_aws$daily[1:3, ], c(ross_aws$dates[1:2], NA), ross_aws$coords), "missing")
})

test_that("lag-1 pairs are consecutive calendar days only", {
  # keep every second day: no two rows are consecutive days, so phi cannot be estimated
  k <- seq(1, nrow(ross_aws$daily), by = 2)
  net <- aws_network(ross_aws$daily[k, ], ross_aws$dates[k], ross_aws$coords)
  expect_error(fit_station_model(net, "Arelis", 2002), "consecutive")
})

test_that("date-times keep their local calendar day", {
  d <- as.POSIXct(c("2001-03-01 00:00", "2004-02-29 00:00", "2004-03-01 00:00"), tz = "Pacific/Auckland")
  expect_equal(doy365(d), c(59L, NA, 59L))
})

test_that("a season that was never observed gives no climatology", {
  doy <- rep(0:364, 5); x <- -20 + 10 * cos(2 * pi * doy / 365)
  expect_null(climatology_fit(ifelse(doy >= 90 & doy <= 272, NA, x), doy))
  expect_false(is.null(climatology_fit(ifelse(doy >= 90 & doy <= 149, NA, x), doy)))     # 60 days: allowed
  expect_null(climatology_fit(ifelse(doy >= 90 & doy <= 150, NA, x), doy))               # 61 days
  expect_false(is.null(climatology_fit(ifelse(doy >= 90 & doy <= 272, NA, x), doy, max_gap = Inf)))
  expect_equal(doy_gap(c(0:9, 360:364)), 350L)
  expect_equal(doy_gap(c(100:364)), 100L)                                               # circular run
  d <- ross_aws$daily; mo <- as.integer(format(ross_aws$dates, "%m"))
  d[mo %in% 4:9, "Arelis"] <- NA; d[mo %in% 4:9, "Linda"] <- NA
  net <- aws_network(d, ross_aws$dates, ross_aws$coords)
  # the seasonal-coverage rule applies to targets: such a station keeps its anomalies for use as a neighbour,
  # and these exist only on the days on which it has values
  expect_true(net$has_clim[match("Linda", net$stations)])
  expect_gt(net$season_gap[["Linda"]], 60)
  expect_output(print(net), "neighbour only")
  expect_true(all(is.na(net$anom[as.integer(format(net$dates, "%m")) %in% 4:9, "Linda"])))
  expect_error(fit_station_model(net, "Arelis", 1998), "never observed")
  expect_error(fit_station_model(net, "Linda", 1998), "never observed")
})

test_that("months without a diurnal profile are not used uncorrected", {
  mo <- month_of_doy()
  g <- arelis_grid[rownames(arelis_grid) != "1998", ]
  for (i in seq_len(nrow(g))) { m <- matrix(g[i, ], 365, 8, byrow = TRUE); m[mo == 6, 1] <- NA; g[i, ] <- as.vector(t(m)) }
  dp <- diurnal_profile(g)
  expect_false(dp$estimated[7]); expect_true(all(dp$estimated[-7]))
  expect_true(all(is.na(dp$profile[7, ])))
  x <- matrix(arelis_grid["1998", ], 365, 8, byrow = TRUE); x[mo == 6, 5:8] <- NA; x[mo == 0, 8] <- NA
  expect_warning(dm <- daily_means(as.vector(t(x)), dp), "no diurnal profile")
  expect_true(all(dm$status[mo == 6] == "missing")); expect_true(all(is.na(dm$value[mo == 6])))
  expect_true(all(dm$status[mo == 0] %in% c("partial", "missing")))
  expect_true(all(dm$err_var[dm$status == "partial"] > 0))
  # fully observed days of such a month are still used
  x2 <- matrix(arelis_grid["1998", ], 365, 8, byrow = TRUE)
  ok <- rowSums(is.finite(x2)) == 8
  dm2 <- suppressWarnings(daily_means(arelis_grid["1998", ], dp))
  expect_true(all(dm2$status[ok & mo == 6] == "full"))
})

test_that("input lengths are checked", {
  dp <- diurnal_profile(arelis_grid[rownames(arelis_grid) != "2002", ])
  expect_error(daily_means(c(arelis_grid["2002", ], rep(-20, 8)), dp), "365")
  expect_error(daily_means(arelis_grid["2002", 1:2912], dp), "365")
  expect_error(diurnal_profile(matrix(0, 2, 2928)), "columns")
  net <- real_net(); m <- fit_station_model(net, "Arelis", 1998)
  expect_error(impute_station_year(net, m, rep(0, 366), M = 2), "365 days")
  expect_error(annual_summary(impute_station_year(net, m, net$daily[net$year == 1998, 1], M = 2, seed = 1), days = rep(TRUE, 10)), "365")
})

test_that("diurnal_profile handles any number of slots and a single observed slot", {
  set.seed(2)
  for (n in c(1, 2, 4)) expect_silent(diurnal_profile(matrix(rnorm(3 * 365 * n), 3), n_per_day = n))
  dp <- diurnal_profile(arelis_grid[rownames(arelis_grid) != "2002", ])
  expect_true(all(dp$err_var[, 2] > dp$err_var[, 3]))            # one slot is worse than two
  dm <- daily_means(arelis_grid["2002", ], dp, min_obs = 1)
  one <- dm$n_obs == 1
  expect_true(sum(one) > 0 && all(dm$err_var[one] > 0) && all(dm$status[one] == "partial"))
})

test_that("pattern error variance equals the block variance for contiguous slots on average and the direct computation", {
  dp <- diurnal_profile(arelis_grid[rownames(arelis_grid) != "2002", ])
  mo <- month_of_doy()
  # average of the pattern variance over the 8 positions of a contiguous block = block variance
  for (m in c(1, 7)) for (k in c(1, 3, 6)) {
    v <- sapply(0:7, function(s) { ob <- rep(0, 8); ob[((s + 0:(k - 1)) %% 8) + 1] <- 1; w <- ob / k - 1 / 8; drop(crossprod(w, dp$cov[m, , ] %*% w)) })
    expect_equal(mean(v), dp$err_var[m, k + 1], tolerance = 1e-10)
  }
  x <- arelis_grid["2002", ]
  a <- daily_means(x, dp); b <- daily_means(x, dp, err_var = "pattern")
  expect_identical(a$value, b$value); expect_identical(a$status, b$status)
  expect_true(all(b$err_var[b$status == "full"] == 0))
  expect_true(all(b$err_var[b$status == "partial"] > 0))
  expect_lt(mean(b$err_var[b$status == "partial"]), mean(a$err_var[a$status == "partial"]))   # spread slots are better than a block
})

test_that("gap_diagnose matches a dummy-variable regression with a cluster sandwich computed by hand", {
  set.seed(8); S <- 6; n <- 3000
  st <- rep(sprintf("S%02d", 1:S), each = n)
  tt <- rep(as.POSIXct("2001-01-01", tz = "UTC") + 3 * 3600 * (0:(n - 1)), S)
  x <- rnorm(S * n) + as.POSIXlt(tt)$mon / 4
  miss <- runif(S * n) < 0.1 + 0.15 * (as.POSIXlt(tt)$mon %in% 5:7) + 0.04 * (x > 1)
  r <- gap_diagnose(miss, x, st, tt, fe = "station_yearmonth")
  lt <- as.POSIXlt(tt); g <- factor(paste(st, lt$year, lt$mon))
  xs <- ave(x, st, FUN = function(v) (v - mean(v)) / sd(v))
  f <- lm(I(100 * miss) ~ xs + g)
  X <- model.matrix(f); e <- residuals(f); bread <- solve(crossprod(X))
  meat <- Reduce(`+`, lapply(split(seq_along(e), st), function(i) tcrossprod(crossprod(X[i, , drop = FALSE], e[i]))))
  se <- sqrt((S / (S - 1)) * (bread %*% meat %*% bread)["xs", "xs"])
  expect_equal(r$effect_pp, unname(coef(f)["xs"]), tolerance = 1e-8)
  expect_equal(r$se, se, tolerance = 1e-8)
  rt <- gap_diagnose(miss, x, st, tt, fe = "station_yearmonth", reference = "t")
  expect_equal(rt$upper95 - rt$effect_pp, qt(0.975, S - 1) * r$se, tolerance = 1e-12)
  expect_equal(r$upper95 - r$effect_pp, 1.96 * r$se, tolerance = 1e-12)
  one <- st == "S01"
  expect_warning(r1 <- gap_diagnose(miss[one], x[one], st[one], tt[one]), "one station")
  expect_true(is.na(r1$se))
  expect_error(gap_diagnose(miss, rep(NA_real_, length(x)), st, tt), "no usable row")
  expect_error(gap_diagnose(miss, x[-1], st, tt), "same length")
})

test_that("annual_summary: t reference, level warning, argument checks", {
  net <- real_net(); m <- fit_station_model(net, "Arelis", 1998)
  x <- net$daily[net$year == 1998, "Arelis"]; x[152:212] <- NA
  imp <- impute_station_year(net, m, x, M = 12, seed = 4)
  a <- annual_summary(imp); b <- annual_summary(imp, reference = "t")
  expect_equal((b$upper[1] - b$estimate[1]) / (a$upper[1] - a$estimate[1]), qt(0.975, 11) / qnorm(0.975), tolerance = 1e-12)
  expect_identical(a[2:3, ], b[2:3, ])
  md <- rowMeans(imp$draws)
  expect_equal(a$upper[1], mean(md) + qnorm(0.975) * sd(md) * sqrt(1 + 1 / 12), tolerance = 1e-12)
  expect_warning(annual_summary(imp, level = 0.8), "95%")
  expect_silent(annual_summary(imp, level = 0.8, extreme_scale = c(coldest = 1, warmest = 1)))
  expect_error(annual_summary(imp, extreme_scale = c(1, 1)), "coldest")
  expect_silent(delta_sensitivity(imp, rep(TRUE, 365), deltas = 0, level = 0.9))
})

test_that("self_validate runs, accepts one pattern as a vector, and returns the truth for an empty mask", {
  net <- real_net()
  mo <- month_of_doy()
  v <- self_validate(net, "Arelis", 1998, mo == 6, M = 10, seed = 1)
  expect_equal(nrow(v), 1); expect_equal(v$share_removed, 31 / 365)
  v0 <- self_validate(net, "Arelis", 1998, rbind(rep(FALSE, 365), mo == 0), M = 5, seed = 1)
  expect_equal(v0$err_mean[1], 0, tolerance = 1e-12); expect_equal(v0$err_monthly_annual[1], 0, tolerance = 1e-12)
  expect_true(all(v0[1, c("cover_mean", "cover_coldest", "cover_warmest")] == TRUE))
  expect_error(self_validate(net, "Arelis", 1998, rep(TRUE, 300)), "365")
})

test_that("the target year does not enter the model or the imputations", {
  net <- real_net(); m0 <- fit_station_model(net, "Arelis", 2002)
  bad <- ross_aws$daily; tr <- format(ross_aws$dates, "%Y") == "2002"; bad[tr, "Arelis"] <- 1000 + seq_len(sum(tr))
  net_b <- aws_network(bad, ross_aws$dates, ross_aws$coords); m1 <- fit_station_model(net_b, "Arelis", 2002)
  expect_identical(m0[c("clim", "phi", "s2", "neighbours")], m1[c("clim", "phi", "s2", "neighbours")])
  x <- rep(NA_real_, 365); x[c(1:90, 250:365)] <- net$daily[net$year == 2002, "Arelis"][c(1:90, 250:365)]
  for (md in c("neighbour", "sparse"))
    expect_identical(impute_station_year(net, m0, x, M = 8, mode = md, seed = 9)$draws,
                     impute_station_year(net_b, m1, x, M = 8, mode = md, seed = 9)$draws)
})

test_that("ar_bridge handles one column and rejects unusable phi", {
  b <- ar_bridge(matrix(c(1, NA), 2, 1), 0.5, 2)
  expect_equal(dim(b$mu), c(2L, 1L)); expect_equal(b$var[, 1], c(0, 2))
  expect_error(ar_bridge(matrix(c(1, NA, 2), 1), 1, 1), "phi")
  expect_error(ar_bridge(matrix(c(1, NA, 2), 1), NA, 1), "phi")
  set.seed(1)
  A <- matrix(rnorm(40), 4); A[sample(40, 18)] <- NA
  B <- ar_bridge(A, 0.6, 1.5)
  for (i in 1:4) expect_equal(ar_bridge(A[i, ], 0.6, 1.5)$mu[1, ], B$mu[i, ])
})
