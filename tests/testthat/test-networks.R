# Tests for the checks added in 0.2.2 for station networks other than AntAWS

real_net <- function() aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
linda_2005 <- function(net) rbind(!is.finite(net$daily[net$year == 2005, "Linda"]))

test_that("self_validate with empty model_args reproduces the 0.2.1 result", {
  net <- real_net()
  v <- self_validate(net, "Arelis", 2002, linda_2005(net), M = 20, seed = 3)
  expect_identical(self_validate(net, "Arelis", 2002, linda_2005(net), M = 20, seed = 3, model_args = list()), v)
  expect_identical(self_validate(net, "Arelis", 2002, linda_2005(net), M = 20, seed = 3,
                                 model_args = list(rmax_km = 1000, rmin = 0.5, nmax = 5, min_overlap = 365)), v)
  # the same call made with awsgap 0.2.1 (a tolerance allows for other platforms)
  ref <- readRDS(test_path("fixtures", "self_validate_0.2.1.rds"))
  expect_equal(v, ref, tolerance = 1e-8)
})

test_that("self_validate passes model_args to the neighbour selection", {
  net <- real_net()
  expect_equal(nrow(fit_station_model(net, "Arelis", 2002, rmax_km = 1)$neighbours), 0)
  v0 <- self_validate(net, "Arelis", 2002, linda_2005(net), M = 10, seed = 3, model_args = list(rmax_km = 1))
  expect_true(all(v0$neighbour_share == 0))
  v <- self_validate(net, "Arelis", 2002, linda_2005(net), M = 10, seed = 3)
  expect_gt(v$neighbour_share, 0)
  # without neighbours the days are filled by the AR(1) bridge, in a different way from the default model
  expect_false(isTRUE(all.equal(v0$err_mean, v$err_mean)))
  v1 <- self_validate(net, "Arelis", 2002, linda_2005(net), M = 10, seed = 3, model_args = list(nmax = 1))
  expect_false(isTRUE(all.equal(v1$err_mean, v$err_mean)))
})

test_that("self_validate rejects unknown or unnamed model_args", {
  net <- real_net()
  expect_error(self_validate(net, "Arelis", 2002, linda_2005(net), M = 5, model_args = list(radius = 10)), "unknown name")
  expect_error(self_validate(net, "Arelis", 2002, linda_2005(net), M = 5, model_args = list(year = 1998)), "unknown name")
  expect_error(self_validate(net, "Arelis", 2002, linda_2005(net), M = 5, model_args = list(500)), "needs a name")
  expect_error(self_validate(net, "Arelis", 2002, linda_2005(net), M = 5, model_args = list(rmin = 0.5, rmin = 0.6)), "duplicated")
  expect_error(self_validate(net, "Arelis", 2002, linda_2005(net), M = 5, model_args = c(rmax_km = 500)), "named list")
})

test_that("aws_network rejects coordinates out of range and names the station", {
  co <- ross_aws$coords
  swapped <- co; i <- swapped$station == "Arelis"
  swapped$lat[i] <- co$lon[i]; swapped$lon[i] <- co$lat[i]          # latitude and longitude exchanged
  expect_error(aws_network(ross_aws$daily, ross_aws$dates, swapped), "Arelis")
  expect_error(aws_network(ross_aws$daily, ross_aws$dates, swapped), "out of range")
  far <- co; far$lon[far$station == "Linda"] <- 400
  expect_error(aws_network(ross_aws$daily, ross_aws$dates, far), "Linda")
  low <- co; low$lat[low$station == "White Island"] <- -90.5
  expect_error(aws_network(ross_aws$daily, ross_aws$dates, low), "White Island")
  # the limits themselves, and longitudes on either convention, are accepted
  edge <- co; edge$lat[1] <- -90; edge$lon[1] <- 360; edge$lon[2] <- -180
  expect_s3_class(aws_network(ross_aws$daily, ross_aws$dates, edge), "aws_network")
  txt <- co; txt$lat <- as.character(txt$lat)
  expect_error(aws_network(ross_aws$daily, ross_aws$dates, txt), "numeric")
  # a station that is not in the network does not matter
  extra <- rbind(co, data.frame(station = "Elsewhere", lat = 500, lon = 0))
  expect_s3_class(aws_network(ross_aws$daily, ross_aws$dates, extra), "aws_network")
})

test_that("network_report describes the shipped network", {
  net <- real_net()
  r <- network_report(net)
  expect_equal(nrow(r), 7)
  expect_identical(names(r), c("station", "n_days", "first_year", "last_year", "n_years_100", "has_clim", "season_gap",
                               "can_be_target", "n_candidates", "share_mode", "anom_skew", "anom_kurt", "anom_lag1", "flag"))
  expect_identical(r$station, net$stations)
  expect_false(any(grepl("many repeated values", r$flag)))
  expect_equal(r$n_days, unname(colSums(is.finite(net$daily))))
  expect_identical(r$has_clim, net$has_clim)
  expect_equal(r$season_gap, unname(net$season_gap))
  expect_identical(r$can_be_target, unname(net$has_clim & net$season_gap <= net$max_gap))
  # the lag-1 autocorrelation over all years is close to the one of a station model (one year left out)
  expect_equal(r$anom_lag1[r$station == "Arelis"], fit_station_model(net, "Arelis", 2002)$phi, tolerance = 0.02)
  # a radius that excludes every other station leaves no candidate
  # (Marble Point and Marble Point II are about 0.24 km apart, so 1 km would keep that pair)
  r1 <- network_report(net, rmax_km = 0.1)
  expect_true(all(r1$n_candidates == 0)); expect_true(all(grepl("no neighbour", r1$flag)))
  # the report does not change the network
  expect_identical(net, real_net())
  expect_error(network_report(ross_aws), "aws_network")
})

test_that("network_report flags zero-inflated values and stations without a climatology", {
  set.seed(12)
  dates <- seq(as.Date("2001-01-01"), as.Date("2010-12-31"), by = "day")
  dates <- dates[!is.na(doy365(dates))]
  st <- paste0("P", 1:6)
  daily <- sapply(st, function(s) ifelse(runif(length(dates)) < 0.7, 0, rgamma(length(dates), shape = 0.8, scale = 6)))
  coords <- data.frame(station = st, lat = 40 + (1:6) / 10, lon = 30 + (1:6) / 10)
  net <- aws_network(daily, dates, coords)
  r <- network_report(net)
  expect_equal(nrow(r), 6)
  expect_true(all(grepl("many repeated values", r$flag)))
  expect_true(all(r$share_mode > 0.6 & r$share_mode < 0.8))
  expect_true(all(grepl("skewed anomalies", r$flag)))
  # independent stations: no neighbour reaches the correlation limit
  expect_true(all(r$n_candidates == 0))
  # a station with fewer than 200 values has no climatology, a station seen only in summer is a neighbour only
  d2 <- ross_aws$daily
  d2[-(1:150), "Ferrell II"] <- NA; d2[1:150, "Ferrell II"] <- -20
  mo <- as.integer(format(ross_aws$dates, "%m")); d2[mo %in% 4:9, "Linda"] <- NA
  r2 <- network_report(aws_network(d2, ross_aws$dates, ross_aws$coords))
  expect_match(r2$flag[r2$station == "Ferrell II"], "no climatology")
  expect_false(r2$can_be_target[r2$station == "Ferrell II"])
  expect_match(r2$flag[r2$station == "Linda"], "neighbour only")
  expect_true(r2$has_clim[r2$station == "Linda"]); expect_false(r2$can_be_target[r2$station == "Linda"])
})
