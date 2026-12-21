# Shared setup for reproducing the paper's experiments with the package.
# The gap masks, storm losses and neighbour outages are those of the analysis code (exported with the same random
# number streams), so that the package and the analysis code are compared on identical masked station-years.
# Usage: source() with R_DIR (export folder) and SRC (network data folder) set.
suppressMessages(library(awsgap))
coords <- read.csv(file.path(SRC, "full_coords.csv")); dts <- as.Date(read.csv(file.path(SRC, "full_dates.csv"))[[1]])
D <- matrix(readBin(file.path(SRC, "..", "rpy_compare", "full_daily.bin"), "double", length(dts) * nrow(coords)), ncol = nrow(coords), byrow = TRUE)
colnames(D) <- coords$station
net <- aws_network(D, dts, coords)
tg <- read.csv(file.path(R_DIR, "targets.csv")); nT <- nrow(tg)
TG <- matrix(readBin(file.path(R_DIR, "target_grid.bin"), "double", nT * 2920), ncol = 2920, byrow = TRUE)
pk <- read.csv(file.path(R_DIR, "profile_keys.csv"))
PG <- matrix(readBin(file.path(R_DIR, "profile_grid.bin"), "double", nrow(pk) * 2920), ncol = 2920, byrow = TRUE)
nD <- 2274
DM <- matrix(as.logical(readBin(file.path(R_DIR, "donor_masks.bin"), "raw", nD * 2920)), ncol = 2920, byrow = TRUE)
day_raw <- function(x) { g <- matrix(x, 365, 8, byrow = TRUE); n <- rowSums(is.finite(g)); ifelse(n >= 2, rowMeans(g, na.rm = TRUE), NA) }

# one masked trial: impute in the given modes and return the quantities needed for every summary
trial <- function(model, dp, x, S, M, seed, modes = c("neighbour", "sparse"), neighbour_off = NULL) {
  dm <- suppressWarnings(daily_means(x, dp))
  full <- dm$status == "full" & S
  out <- list(miss_frac = mean(!is.finite(x)), monthw = monthly_annual_mean(x), imputed = !is.finite(dm$value),
              full_min = if (any(full)) min(dm$value[full]) else NA, full_max = if (any(full)) max(dm$value[full]) else NA)
  for (md in modes) {
    imp <- impute_station_year(net, model, dm, M = M, mode = md, seed = seed, neighbour_off = neighbour_off)
    d <- imp$draws[, S, drop = FALSE]; mm <- rowMeans(d); mn <- apply(d, 1, min); mx <- apply(d, 1, max)
    p <- if (md == "neighbour") "nb" else "sp"
    out[paste0(p, c("_est", "_sd", "_M", "_share", "_min_lo", "_min_md", "_min_hi", "_max_lo", "_max_md", "_max_hi"))] <-
      list(mean(mm), sd(mm), nrow(d), imp$neighbour_share,
           stats::quantile(mn, 0.025, names = FALSE), stats::median(mn), stats::quantile(mn, 0.975, names = FALSE),
           stats::quantile(mx, 0.025, names = FALSE), stats::median(mx), stats::quantile(mx, 0.975, names = FALSE))
  }
  out
}
target_setup <- function(i) {
  s <- tg$station[i]; y <- tg$yr[i]
  model <- fit_station_model(net, s, y)
  dp <- diurnal_profile(PG[pk$station == s & pk$yr != y, , drop = FALSE])
  truth <- day_raw(TG[i, ]); S <- is.finite(truth)
  list(model = model, dp = dp, S = S, truth = c(mean(truth[S]), min(truth[S]), max(truth[S])))
}
