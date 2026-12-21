test_that("doy365 drops 29 February and shifts later days", {
  d <- doy365(as.Date(c("2001-01-01", "2001-12-31", "2004-03-01", "2004-02-29", "2004-02-28")))
  expect_equal(d, c(0L, 364L, 59L, NA_integer_, 58L))
})

test_that("climatology_fit recovers a known harmonic cycle", {
  doy <- rep(0:364, 4)
  x <- -20 + 8 * cos(2 * pi * doy / 365) - 3 * sin(4 * pi * doy / 365)
  cl <- climatology_fit(x, doy)
  expect_equal(cl, -20 + 8 * cos(2 * pi * (0:364) / 365) - 3 * sin(4 * pi * (0:364) / 365), tolerance = 1e-10)
  expect_null(climatology_fit(x[1:100], doy[1:100]))
})

test_that("ar_bridge equals Gaussian conditioning on the full AR(1) covariance", {
  phi <- 0.7; s2 <- 2
  a <- c(1.3, NA, NA, NA, -0.4, NA, 0.9, NA, NA)
  TT <- length(a)
  Sig <- s2 * phi^abs(outer(1:TT, 1:TT, "-"))
  o <- which(is.finite(a)); u <- which(!is.finite(a))
  mu_ref <- Sig[u, o] %*% solve(Sig[o, o], a[o])
  v_ref <- diag(Sig[u, u] - Sig[u, o] %*% solve(Sig[o, o], Sig[o, u]))
  br <- ar_bridge(matrix(a, 1), phi, s2)
  expect_equal(br$mu[1, u], as.vector(mu_ref), tolerance = 1e-12)
  expect_equal(br$var[1, u], as.vector(v_ref), tolerance = 1e-12)
  expect_equal(br$mu[1, o], a[o]); expect_equal(br$var[1, o], rep(0, length(o)))
})

test_that("great_circle_km gives a known distance", {
  d <- great_circle_km(c(0, 0), c(0, 90))
  expect_equal(d[1, 2], 6371 * pi / 2, tolerance = 1e-9)
})
