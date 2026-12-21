# Recomputes every number quoted in README.md from the shipped data sets.
# Run after installing the package. The masking study of section "Interval calibration" takes several minutes.
library(awsgap)
net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
f2 <- function(x) sprintf("%.2f", x)

## A year with many incomplete days (Arelis 2002)
g02 <- arelis_grid["2002", ]
cat("Arelis 2002, share of 3-hourly values missing:", sprintf("%.3f", mean(!is.finite(g02))), "\n")
dp <- diurnal_profile(arelis_grid[rownames(arelis_grid) != "2002", ])
dm <- daily_means(g02, dp)
print(table(dm$status))

## A long outage (Arelis 1998, June and July removed)
truth <- net$daily[net$year == 1998, "Arelis"]
cat("Arelis 1998 daily means present:", sum(is.finite(truth)), "\n")
x <- truth; x[152:212] <- NA
model98 <- fit_station_model(net, "Arelis", 1998)
imp98 <- impute_station_year(net, model98, x, M = 100, seed = 1)
s98 <- annual_summary(imp98)
cat("mean of remaining days", f2(mean(x, na.rm = TRUE)), "| true annual mean", f2(mean(truth)),
    "| neighbour MI", f2(s98$estimate[1]), "(", f2(s98$lower[1]), "to", f2(s98$upper[1]), ")\n")
print(imp98)                                     # share of imputed days with a neighbour value
sp98 <- annual_summary(impute_station_year(net, model98, x, M = 100, mode = "sparse", seed = 1))
cat("sparse MI", f2(sp98$estimate[1]), "(", f2(sp98$lower[1]), "to", f2(sp98$upper[1]), ")\n")

## Self-validation with the Linda gap patterns (Arelis 1998)
miss <- sapply(1991:2021, function(y) sum(!is.finite(net$daily[net$year == y, "Linda"])))
years <- (1991:2021)[miss >= 20 & miss <= 300]
masks <- t(sapply(years, function(y) !is.finite(net$daily[net$year == y, "Linda"])))
v <- self_validate(net, "Arelis", 1998, masks, M = 100, seed = 1)
cat("Linda patterns:", length(years), "| RMSE monthly-then-annual", f2(sqrt(mean(v$err_monthly_annual^2))),
    "| RMSE imputation", f2(sqrt(mean(v$err_mean^2))), "\n")
print(colSums(v[c("cover_mean", "cover_coldest", "cover_warmest")]))
cat("warmest day of Arelis 1998:", f2(max(truth)), "\n")

## Interval calibration: Linda patterns on every complete Arelis year, both modes
ay <- sort(unique(net$year))
ay <- ay[vapply(ay, function(y) sum(is.finite(net$daily[net$year == y, "Arelis"])) == 365, TRUE)]
res <- list()
for (y in ay) {
  keep <- years != y
  for (md in c("neighbour", "sparse")) {
    vv <- self_validate(net, "Arelis", y, masks[keep, , drop = FALSE], M = 100, mode = md, seed = y)
    res[[length(res) + 1]] <- data.frame(year = y, mode = md, vv)
  }
}
res <- do.call(rbind, res)
cat("complete Arelis years:", length(ay), "| trials per mode:", sum(res$mode == "neighbour"), "\n")
for (md in c("neighbour", "sparse")) {
  r <- res[res$mode == md, ]
  cat(md, ": RMSE monthly-then-annual", f2(sqrt(mean(r$err_monthly_annual^2))), "| RMSE MI", f2(sqrt(mean(r$err_mean^2))),
      "| coverage mean", sprintf("%.1f%%", 100 * mean(r$cover_mean)), "coldest", sprintf("%.1f%%", 100 * mean(r$cover_coldest)),
      "warmest", sprintf("%.1f%%", 100 * mean(r$cover_warmest)), "\n")
}
cy <- tapply(res$cover_mean[res$mode == "neighbour"], res$year[res$mode == "neighbour"], mean)
print(round(100 * sort(cy)[1:5])); cat("years with 100% coverage (neighbour, annual mean):", sum(cy == 1), "of", length(cy), "\n")

## Error variance of partially observed days (Arelis 2002 slot patterns on fully observed days of the other years)
G <- arelis_grid; oth <- G[rownames(G) != "2002", ]; dp <- diurnal_profile(oth)
x02 <- matrix(G["2002", ], ncol = 8, byrow = TRUE); mo <- awsgap:::month_of_doy()
pat <- !is.na(x02); k <- rowSums(pat)
O <- lapply(seq_len(nrow(oth)), function(i) matrix(oth[i, ], ncol = 8, byrow = TRUE))
st_b <- st_p <- err2 <- numeric(0); n_full <- 0
for (d in which(k >= 2 & k < 8)) {
  m <- mo[d] + 1; if (!dp$estimated[m]) next
  w <- pat[d, ] / sum(pat[d, ]) - 1 / 8; vp <- drop(crossprod(w, dp$cov[m, , ] %*% w))
  for (Y in O) for (dd in which(mo == mo[d])) {
    v <- Y[dd, ]; if (!all(is.finite(v))) next
    e <- mean(v[pat[d, ]] - dp$profile[m, pat[d, ]]) - mean(v)
    err2 <- c(err2, e^2); st_b <- c(st_b, dp$err_var[m, k[d] + 1]); st_p <- c(st_p, vp)
  }
}
cat("pairs (partial day x fully observed day):", length(err2), "| stated/actual, block:", f2(mean(st_b) / mean(err2)),
    "| pattern:", f2(mean(st_p) / mean(err2)), "\n")
