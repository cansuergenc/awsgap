test_that("monthly_annual_mean weights monthly means by month length and applies the coverage rule", {
  mlen <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  mo <- rep(0:11, mlen)
  x <- mo + 0.5                                   # constant within each month
  expect_equal(monthly_annual_mean(x, n_per_day = 1), sum((0:11 + 0.5) * mlen) / 365)
  y <- x; y[mo == 0][1:24] <- NA                  # January keeps 7 of 31 days (< 25%)
  expect_equal(monthly_annual_mean(y, n_per_day = 1), sum((1:11 + 0.5) * mlen[-1]) / sum(mlen[-1]))
  y[mo == 0][1] <- 0.5                            # now 8 of 31 days (>= 25%)
  expect_equal(monthly_annual_mean(y, n_per_day = 1), sum((0:11 + 0.5) * mlen) / 365)
  expect_true(is.na(monthly_annual_mean(rep(NA_real_, 365), n_per_day = 1)))
  g <- rep(x, each = 8)
  expect_equal(monthly_annual_mean(rbind(g, g)), rep(sum((0:11 + 0.5) * mlen) / 365, 2), ignore_attr = TRUE)
  expect_error(monthly_annual_mean(1:10), "365")
})

test_that("add_flagged_loss only adds flagged days", {
  m <- matrix(FALSE, 3, 365); m[1, 10:20] <- TRUE
  f <- rep(FALSE, 365); f[c(15, 100, 200)] <- TRUE
  expect_identical(add_flagged_loss(m, f, 0, seed = 1), m)
  all_lost <- add_flagged_loss(m, f, 1, seed = 1)
  expect_true(all(all_lost[, f]))
  expect_identical(all_lost[, !f], m[, !f])
  expect_error(add_flagged_loss(m, f, 1.5), "gamma")
})

test_that("neighbour_off acts as if the neighbours had no data in the target year", {
  net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
  model <- fit_station_model(net, "Arelis", 2002)
  x <- net$daily[net$year == 2002, "Arelis"]; x[100:160] <- NA
  a <- impute_station_year(net, model, x, M = 5, seed = 2)
  b <- impute_station_year(net, model, x, M = 5, seed = 2, neighbour_off = rep(FALSE, 365))
  expect_identical(a$draws, b$draws)
  off <- matrix(FALSE, 365, nrow(model$neighbours), dimnames = list(NULL, model$neighbours$station))
  off[90:170, ] <- TRUE
  c1 <- impute_station_year(net, model, x, M = 5, seed = 2, neighbour_off = off)
  net2 <- net; rows <- which(net$year == 2002)[net$doy[net$year == 2002] %in% 89:169]
  net2$anom[rows, model$neighbours$k] <- NA
  c2 <- impute_station_year(net2, model, x, M = 5, seed = 2)
  expect_equal(c1$draws, c2$draws)
  expect_equal(c1$neighbour_share, c2$neighbour_share)
  expect_error(impute_station_year(net, model, x, M = 2, neighbour_off = off[, -1, drop = FALSE]), "one column per neighbour")
})

test_that("delta_tipping is the half-width divided by the share of imputed flagged days", {
  net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
  model <- fit_station_model(net, "Arelis", 1998)
  x <- net$daily[net$year == 1998, "Arelis"]; x[152:212] <- NA
  imp <- impute_station_year(net, model, x, M = 10, seed = 1)
  f <- rep(FALSE, 365); f[c(160, 170, 300)] <- TRUE   # two imputed, one observed
  d <- delta_tipping(imp, f)
  s <- annual_summary(imp)
  expect_equal(d$share_imputed_flagged, 2 / 365)
  expect_equal(d$delta_tipping, (s$upper[1] - s$estimate[1]) / (2 / 365))
  expect_equal(delta_tipping(imp, f, halfwidth = 0.1)$delta_tipping, 0.1 / (2 / 365))
  expect_equal(delta_tipping(imp, rep(FALSE, 365))$delta_tipping, Inf)
})

test_that("annual_trend gives the least-squares slope and the combined standard error", {
  yr <- c(1991, 1994, 1995, 2000, 2003, 2010)
  est <- c(-16.2, -16.0, -16.3, -15.8, -15.9, -15.5)
  fit <- stats::lm(est ~ yr)
  hw <- c(0.1, 0.2, 0.1, 0.3, 0.2, 0.1)
  tr <- annual_trend(yr, est, est - hw, est + hw)
  expect_equal(tr$trend, 10 * unname(coef(fit)[2]))
  w <- (yr - mean(yr)) / sum((yr - mean(yr))^2) * 10
  expect_equal(tr$se, sqrt(sum(w^2 * (hw / qnorm(0.975))^2)))
  expect_true(is.na(annual_trend(yr, est)$se))
  sm <- summary(fit)$coefficients["yr", "Std. Error"] * 10
  expect_equal(annual_trend(yr, est, regression_se = TRUE)$se, sm)
  expect_equal(annual_trend(yr, est, est - hw, est + hw, regression_se = TRUE)$se, sqrt(tr$se^2 + sm^2))
  expect_error(annual_trend(1:2, c(1, 2)), "three years")
})

test_that("calibrate_extreme_scale picks the smallest factor reaching the target", {
  set.seed(4)
  n <- 400
  v <- data.frame(truth_coldest = rnorm(n), median_coldest = 0, q_lo_coldest = -1.2, q_hi_coldest = 1.2, bound_coldest = NA,
                  truth_warmest = rnorm(n), median_warmest = 0, q_lo_warmest = -1, q_hi_warmest = 1, bound_warmest = NA)
  out <- calibrate_extreme_scale(v, grid = seq(1, 3, by = 0.05), group = rep(1:4, each = 100))
  cw <- out[out$statistic == "warmest", ]
  expect_gte(cw$coverage, 0.95)
  smaller <- cw$factor - 0.05
  expect_lt(mean(abs(v$truth_warmest) <= smaller + 1e-9), 0.95)
  expect_true(all(c("factor_loo_min", "factor_loo_max", "coverage_loo") %in% names(out)))
  v$bound_coldest <- 5                             # an upper bound above every truth cuts nothing that matters
  expect_equal(calibrate_extreme_scale(v)$factor[1], calibrate_extreme_scale(transform(v, bound_coldest = NA))$factor[1])
})

test_that("self_validate with full neighbour outage uses no neighbour", {
  net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
  masks <- rbind(!is.finite(net$daily[net$year == 2005, "Linda"]))
  v0 <- self_validate(net, "Arelis", 2002, masks, M = 5, seed = 1)
  v1 <- self_validate(net, "Arelis", 2002, masks, M = 5, seed = 1, neighbour_outage = 1)
  expect_gt(v0$neighbour_share, 0)
  expect_equal(v1$neighbour_share, 0)
  expect_true(all(c("truth_coldest", "q_lo_warmest", "bound_warmest", "halfwidth_mean") %in% names(v0)))
  expect_error(self_validate(net, "Arelis", 2002, masks, M = 5, neighbour_outage = 2), "neighbour_outage")
})
