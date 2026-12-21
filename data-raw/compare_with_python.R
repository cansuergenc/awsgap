# Stochastic comparison of the R implementation with the Python analysis code:
# the same 400 masked station-years (20 targets x 20 real gap patterns) are
# imputed by both, M = 100 imputations each, in neighbour and sparse mode.
# Usage: Rscript data-raw/compare_with_python.R <comparison folder> <package data folder>
args <- commandArgs(trailingOnly = TRUE)
cmp <- args[1]; src <- args[2]
suppressMessages(pkgload::load_all(".", quiet = TRUE))
coords <- read.csv(file.path(src, "full_coords.csv")); dts <- as.Date(read.csv(file.path(src, "full_dates.csv"))[[1]])
D <- matrix(readBin(file.path(cmp, "full_daily.bin"), "double", length(dts) * nrow(coords)), ncol = nrow(coords), byrow = TRUE)
colnames(D) <- coords$station
net <- aws_network(D, dts, coords)
gk <- read.csv(file.path(cmp, "grid_keys.csv"))
GR <- matrix(readBin(file.path(cmp, "grid_rows.bin"), "double", nrow(gk) * 2920), ncol = 2920, byrow = TRUE)
ms <- read.csv(file.path(cmp, "masked_meta.csv"))
X <- matrix(readBin(file.path(cmp, "masked_X.bin"), "double", 400 * 2920), ncol = 2920, byrow = TRUE)
day_raw <- function(x) { g <- matrix(x, 365, 8, byrow = TRUE); n <- rowSums(is.finite(g)); ifelse(n >= 2, rowMeans(g, na.rm = TRUE), NA) }
out <- vector("list", nrow(ms)); models <- list(); t0 <- Sys.time()
for (i in seq_len(nrow(ms))) {
  key <- paste(ms$station[i], ms$yr[i])
  if (is.null(models[[key]])) models[[key]] <- fit_station_model(net, ms$station[i], ms$yr[i])
  m <- models[[key]]
  truth <- day_raw(GR[gk$station == ms$station[i] & gk$yr == ms$yr[i], ])
  S <- is.finite(truth)
  dp <- diurnal_profile(GR[gk$station == ms$station[i] & gk$yr != ms$yr[i], , drop = FALSE])
  dm <- daily_means(X[i, ], dp)
  row <- data.frame(ti = ms$ti[i], mask = ms$mask[i], truth_mean = mean(truth[S]), truth_min = min(truth[S]), truth_max = max(truth[S]))
  for (md in c("neighbour", "sparse")) {
    imp <- impute_station_year(net, m, dm, M = 100, mode = md, seed = 100000 + i + if (md == "sparse") 5000 else 0)
    s <- annual_summary(imp, days = S)
    p <- if (md == "neighbour") "nb" else "sp"
    row[paste0(p, c("_mean", "_mean_lo", "_mean_hi", "_coldest_est", "_coldest_lo", "_coldest_hi", "_warmest_est", "_warmest_lo", "_warmest_hi"))] <-
      list(s$estimate[1], s$lower[1], s$upper[1], s$estimate[2], s$lower[2], s$upper[2], s$estimate[3], s$lower[3], s$upper[3])
  }
  out[[i]] <- row
  if (i %% 40 == 0) cat(i, "done,", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")
}
res <- do.call(rbind, out)
write.csv(res, file.path(cmp, "r_stochastic.csv"), row.names = FALSE)
