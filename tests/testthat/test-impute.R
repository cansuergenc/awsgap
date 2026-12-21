make_net <- function(seed = 1) {
  set.seed(seed)
  dates <- seq(as.Date("2001-01-01"), as.Date("2008-12-31"), by = "day")
  dates <- dates[!is.na(doy365(dates))]
  d <- doy365(dates)
  common <- as.vector(stats::arima.sim(list(ar = 0.8), length(d), sd = 2))
  clim <- -25 + 12 * cos(2 * pi * d / 365)
  st <- c("A", "B", "C", "D")
  daily <- sapply(seq_along(st), function(i) clim + (0.8 + 0.1 * i) * common + rnorm(length(d), 0, 1))
  colnames(daily) <- st
  coords <- data.frame(station = st, lat = c(-75, -75.5, -76, -74.5), lon = c(165, 166, 164, 167))
  aws_network(daily, dates, coords)
}

test_that("fit_station_model excludes the target year and finds neighbours", {
  net <- make_net()
  m <- fit_station_model(net, "A", 2005)
  expect_s3_class(m, "aws_station_model")
  expect_equal(nrow(m$neighbours), 3)
  j <- match("A", net$stations)
  cl_all_but <- climatology_fit(ifelse(net$year != 2005, net$daily[, j], NA), net$doy)
  expect_equal(m$clim, cl_all_but)
})

test_that("a year without gaps is returned unchanged by every imputation", {
  net <- make_net()
  m <- fit_station_model(net, "A", 2005)
  x <- net$daily[net$year == 2005, "A"]
  imp <- impute_station_year(net, m, x, M = 10, seed = 3)
  expect_equal(imp$M, 10)
  expect_true(all(abs(sweep(imp$draws, 2, x)) < 1e-12))
  s <- annual_summary(imp)
  expect_equal(s$estimate[1], mean(x), tolerance = 1e-12)
  expect_equal(s$lower[2], min(x), tolerance = 1e-12)
})

test_that("imputation is reproducible with a seed and fills every gap", {
  net <- make_net()
  m <- fit_station_model(net, "A", 2005)
  x <- net$daily[net$year == 2005, "A"]
  x[100:160] <- NA
  i1 <- impute_station_year(net, m, x, M = 20, seed = 7)
  i2 <- impute_station_year(net, m, x, M = 20, seed = 7)
  expect_identical(i1$draws, i2$draws)
  expect_false(anyNA(i1$draws))
  i3 <- impute_station_year(net, m, x, M = 20, mode = "sparse", seed = 7)
  expect_false(anyNA(i3$draws))
})

test_that("neighbour imputation recovers the annual mean of a gappy year", {
  net <- make_net(5)
  m <- fit_station_model(net, "A", 2006)
  full <- net$daily[net$year == 2006, "A"]
  x <- full; x[150:260] <- NA
  s <- annual_summary(impute_station_year(net, m, x, M = 60, seed = 11))
  expect_lt(abs(s$estimate[1] - mean(full)), 0.5)
})

test_that("delta 0 leaves the annual mean unchanged", {
  net <- make_net()
  m <- fit_station_model(net, "A", 2005)
  x <- net$daily[net$year == 2005, "A"]; x[10:40] <- NA
  imp <- impute_station_year(net, m, x, M = 20, seed = 2)
  ds <- delta_sensitivity(imp, flag = rep(TRUE, 365), deltas = c(0, 2))
  expect_equal(ds$annual_mean[1], annual_summary(imp)$estimate[1])
  expect_equal(ds$annual_mean[2] - ds$annual_mean[1], 2 * 31 / 365, tolerance = 1e-12)
})

test_that("gap_diagnose separates seasonal from condition-dependent loss", {
  set.seed(4)
  n <- 4000
  time <- as.POSIXct("2001-01-01", tz = "UTC") + 3 * 3600 * (0:(n - 1))
  st <- rep(c("A", "B"), each = n)
  tt <- c(time, time)
  month <- as.POSIXlt(tt)$mon
  x <- rnorm(2 * n)
  p <- 0.1 + 0.2 * (month %in% c(5, 6, 7)) + 0.05 * (x > 1)
  miss <- runif(2 * n) < p
  r_station <- gap_diagnose(miss, x, st, tt, fe = "station")
  r_month <- gap_diagnose(miss, x, st, tt, fe = "station_month")
  expect_gt(r_month$effect_pp, 0)
  expect_equal(r_month$stations, 2)
})

test_that("extreme intervals follow the calibration factor and the hard bounds", {
  net <- make_net(6)
  m <- fit_station_model(net, "A", 2004)
  x <- net$daily[net$year == 2004, "A"]; x[c(1:60, 170:250)] <- NA
  imp <- impute_station_year(net, m, x, M = 80, seed = 5)
  full <- is.finite(x)
  mn <- apply(imp$draws, 1, min); mx <- apply(imp$draws, 1, max)
  q <- c(0.025, 0.975)
  expected <- function(v, lam, bound, side) {
    qq <- stats::quantile(v, q, names = FALSE); md <- stats::median(v)
    lo <- md - lam * (md - qq[1]); hi <- md + lam * (qq[2] - md)
    if (side == "cold") hi <- min(hi, bound) else lo <- max(lo, bound)
    c(lo, hi)
  }
  for (lam in c(1, 1.3, 2)) {
    s <- annual_summary(imp, extreme_scale = c(coldest = lam, warmest = lam))
    expect_equal(unlist(s[2, c("lower", "upper")]), expected(mn, lam, min(x[full]), "cold"),
                 tolerance = 1e-12, ignore_attr = TRUE)
    expect_equal(unlist(s[3, c("lower", "upper")]), expected(mx, lam, max(x[full]), "warm"),
                 tolerance = 1e-12, ignore_attr = TRUE)
    expect_lte(s$upper[2], min(x[full]))
    expect_gte(s$lower[3], max(x[full]))
  }
  expect_equal(annual_summary(imp), annual_summary(imp, extreme_scale = extreme_scale_default$neighbour))
  imp_s <- impute_station_year(net, m, x, M = 40, mode = "sparse", seed = 5)
  expect_equal(annual_summary(imp_s), annual_summary(imp_s, extreme_scale = extreme_scale_default$sparse))
})

test_that("diurnal correction leaves fully observed days exact", {
  set.seed(9)
  grid <- matrix(rnorm(3 * 365 * 8, -20, 3), 3)
  dp <- diurnal_profile(grid)
  x <- grid[1, ]; x[seq(1, 365 * 8, by = 16)] <- NA
  dm <- daily_means(x, dp)
  g <- matrix(grid[1, ], 365, 8, byrow = TRUE)
  full <- dm$status == "full"
  expect_equal(dm$value[full], rowMeans(g)[full])
  expect_true(all(dm$err_var[full] == 0))
  expect_true(all(dm$status[!full] == "partial"))
})

test_that("neighbour_share counts imputed days with at least one neighbour observation", {
  net <- make_net()
  m <- fit_station_model(net, "A", 2005)
  x <- net$daily[net$year == 2005, "A"]
  x[50:89] <- NA
  rows <- which(net$year == 2005)
  imp <- impute_station_year(net, m, x, M = 5, seed = 4)
  expect_equal(imp$neighbour_share, 1)
  # remove every neighbour on half of the gap days: the share must drop to one half
  net2 <- net
  net2$anom[rows[50:69], m$neighbours$k] <- NA
  imp2 <- impute_station_year(net2, m, x, M = 5, seed = 4)
  expect_equal(imp2$neighbour_share, 0.5)
  imp3 <- impute_station_year(net, m, net$daily[net$year == 2005, "A"], M = 2, seed = 4)
  expect_true(is.na(imp3$neighbour_share))
  expect_output(print(imp2), "50% of them with a neighbour")
})

test_that("a date absent from the network has no neighbour", {
  keep <- ross_aws$dates != as.Date("2010-01-01")
  net <- aws_network(ross_aws$daily[keep, ], ross_aws$dates[keep], ross_aws$coords)
  model <- fit_station_model(net, "Arelis", 2010)
  x <- rep(0, 365)
  x[1:2] <- NA_real_
  imp <- impute_station_year(net, model, x, M = 2, seed = 1)
  expect_equal(imp$neighbour_share, 0.5)
  x[2] <- 0
  expect_equal(impute_station_year(net, model, x, M = 2, seed = 1)$neighbour_share, 0)
  expect_error(impute_station_year(net, model, x, M = 2.5), "positive whole number")
})
