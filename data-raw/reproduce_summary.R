# Summaries of the package runs (reproduce_jobs.R) beside the analysis code's values on the same masks.
# Usage: set R_DIR (package run outputs) and CODE (analysis-code per-trial files), then source().
suppressMessages(library(awsgap))
rm_ <- function(x) sqrt(mean(x^2, na.rm = TRUE))
tg <- read.csv(file.path(R_DIR, "targets.csv")); nT <- nrow(tg)
pm <- read.csv(file.path(R_DIR, "pkg_main.csv")); ps <- read.csv(file.path(R_DIR, "pkg_storm.csv")); po <- read.csv(file.path(R_DIR, "pkg_outage.csv"))
cm <- read.csv(file.path(CODE, "masking_experiment_all_trials.csv"))
cs <- read.csv(file.path(CODE, "storm_scenario_all_trials.csv")); co <- read.csv(file.path(CODE, "outage_scenario_all_trials.csv"))
gams <- c(0, 0.10, 0.25, 0.50, 0.75); rhos <- c(0, 0.076, 0.128, 0.25, 0.5, 0.75, 1)
## align the analysis-code rows with the package rows (same target, same mask)
cm$t <- rep(seq_len(nT), each = 200); cm$r <- rep(1:200, nT)
stopifnot(all(cm$station == tg$station[cm$t]), all(cm$yr == tg$yr[cm$t]))
cmm <- merge(pm[, c("t", "r")], cm, by = c("t", "r"), sort = FALSE); cmm <- cmm[order(cmm$t, cmm$r), ]; pm <- pm[order(pm$t, pm$r), ]
cs$t <- rep(seq_len(nT), each = 250); cs$gamma_i <- rep(rep(1:5, each = 50), nT); cs$r <- rep(rep(1:50, 5), nT)
co$t <- rep(seq_len(nT), each = 350); co$r <- rep(rep(1:50, 7), nT)
stopifnot(all(co$station == tg$station[co$t]))
cs <- cs[cs$r <= 10, ]; co <- co[co$r <= 10, ]
z95 <- qnorm(0.975); tol <- 1e-9
out <- list()
## 1. monthly-then-annual: deterministic, must agree exactly
out$monthw_max_abs_diff <- max(abs((pm$monthw - pm$truth_mean) - cmm$monthw), na.rm = TRUE)
## 2. annual mean on the first 20 masks of every target (3,100 trials)
f20 <- pm$r <= 20; c20 <- cmm$r <= 20
hw <- function(sd, M) z95 * sd * sqrt(1 + 1 / M)
pk <- with(pm[f20, ], data.frame(e_mw = monthw - truth_mean, e_nb = nb_est - truth_mean, e_sp = sp_est - truth_mean,
                                 h_nb = hw(nb_sd, nb_M), h_sp = hw(sp_sd, sp_M)))
pk$c_nb <- abs(pk$e_nb) <= pk$h_nb + tol; pk$c_sp <- abs(pk$e_sp) <= pk$h_sp + tol
cd <- with(cmm[c20, ], data.frame(e_mw = monthw, e_nb = mi_nb, e_sp = mi_sp, h_nb = hw_nb, h_sp = hw_sp, c_nb = cov_nb == "True" | cov_nb == TRUE,
                                  c_sp = cov_sp == "True" | cov_sp == TRUE))
tab_mean <- function(d) c(n = nrow(d), rmse_monthw = rm_(d$e_mw), bias_nb = mean(d$e_nb), rmse_nb = rm_(d$e_nb), cov_nb = mean(d$c_nb),
                          hw_nb = median(d$h_nb), bias_sp = mean(d$e_sp), rmse_sp = rm_(d$e_sp), cov_sp = mean(d$c_sp), hw_sp = median(d$h_sp))
out$annual <- rbind(package = tab_mean(pk), analysis_code = tab_mean(cd))
## Monte Carlo agreement of the two implementations on each masked year
sd_c_nb <- cmm$hw_nb[c20] / (z95 * sqrt(1 + 1 / 100)); sd_c_sp <- cmm$hw_sp[c20] / (z95 * sqrt(1 + 1 / 100))
z_nb <- (pm$nb_est[f20] - pm$truth_mean[f20] - cmm$mi_nb[c20]) / sqrt(pm$nb_sd[f20]^2 / pm$nb_M[f20] + sd_c_nb^2 / 100)
z_sp <- (pm$sp_est[f20] - pm$truth_mean[f20] - cmm$mi_sp[c20]) / sqrt(pm$sp_sd[f20]^2 / pm$sp_M[f20] + sd_c_sp^2 / 100)
out$mc_agreement <- c(share_absz_gt_1.96_nb = mean(abs(z_nb) > 1.96), share_absz_gt_1.96_sp = mean(abs(z_sp) > 1.96),
                      mean_log_width_ratio_nb = mean(log(hw(pm$nb_sd[f20], pm$nb_M[f20]) / cmm$hw_nb[c20])),
                      mean_log_width_ratio_sp = mean(log(hw(pm$sp_sd[f20], pm$sp_M[f20]) / cmm$hw_sp[c20])))
## 3. extremes: calibrated coverage with the default factors, and factors chosen by calibrate_extreme_scale()
ext_v <- function(d, md) data.frame(
  truth_coldest = d$truth_min, median_coldest = d[[paste0(md, "_min_md")]], q_lo_coldest = d[[paste0(md, "_min_lo")]],
  q_hi_coldest = d[[paste0(md, "_min_hi")]], bound_coldest = d$full_min,
  truth_warmest = d$truth_max, median_warmest = d[[paste0(md, "_max_md")]], q_lo_warmest = d[[paste0(md, "_max_lo")]],
  q_hi_warmest = d[[paste0(md, "_max_hi")]], bound_warmest = d$full_max)
ext_c <- function(d, md) data.frame(
  truth_coldest = d$truth_min, median_coldest = d[[paste0(md, "_min_q50")]], q_lo_coldest = d[[paste0(md, "_min_q2.5")]],
  q_hi_coldest = d[[paste0(md, "_min_q97.5")]], bound_coldest = d$full_min,
  truth_warmest = d$truth_max, median_warmest = d[[paste0(md, "_max_q50")]], q_lo_warmest = d[[paste0(md, "_max_q2.5")]],
  q_hi_warmest = d[[paste0(md, "_max_q97.5")]], bound_warmest = d$full_max)
ext <- list()
for (md in c("nb", "sp")) {
  mode <- if (md == "nb") "neighbour" else "sparse"; lam <- extreme_scale_default[[mode]]
  for (src in c("package", "analysis_code")) {
    v <- if (src == "package") ext_v(pm[f20, ], md) else ext_c(cmm[c20, ], md)
    g <- if (src == "package") pm$station[f20] else cmm$station[c20]
    cal_def <- calibrate_extreme_scale(v, grid = c(lam[["coldest"]], lam[["warmest"]]), target = 0)   # coverage at a given factor
    covd <- sapply(c("coldest", "warmest"), function(s) calibrate_extreme_scale(v, grid = lam[[s]], target = 0)$coverage[match(s, c("coldest", "warmest"))])
    cal <- calibrate_extreme_scale(v, group = g)
    ext[[paste(md, src)]] <- data.frame(mode = mode, source = src, statistic = cal$statistic, coverage_default = covd,
                                        factor_chosen = cal$factor, coverage_loo = cal$coverage_loo,
                                        factor_loo_min = cal$factor_loo_min, factor_loo_max = cal$factor_loo_max)
  }
}
out$extremes <- do.call(rbind, ext)
## 4. trends: 7 stations with at least 8 target years, 50 masks per year, built with annual_trend()
ny <- table(tg$station); trend_st <- names(ny)[ny >= 8]
set.seed(314)
trend_rows <- list()
for (s in trend_st) {
  ix <- which(tg$station == s); yrs <- tg$yr[ix]; o <- order(yrs); ix <- ix[o]; yrs <- yrs[o]; n <- length(yrs); R <- 50
  P <- lapply(ix, function(i) pm[pm$t == i & pm$r <= R, ]); C <- lapply(ix, function(i) cmm[cmm$t == i & cmm$r <= R, ])
  ord <- lapply(P, function(d) order(d$miss_frac))
  idx_inc <- t(sapply(seq_len(n), function(i) { lo <- round(R * (i - 1) / n); hi <- round(R * i / n); ord[[i]][lo + sample.int(hi - lo, R, replace = TRUE)] }))
  truth_tr <- annual_trend(yrs, sapply(P, function(d) d$truth_mean[1]))$trend
  for (scen in c("random", "increasing")) for (rep in seq_len(R)) {
    k <- if (scen == "random") rep(rep, n) else idx_inc[, rep]
    g <- function(L, col) sapply(seq_len(n), function(i) L[[i]][[col]][k[i]])
    tr <- sapply(seq_len(n), function(i) P[[i]]$truth_mean[k[i]])
    p_nb <- g(P, "nb_est"); p_sp <- g(P, "sp_est")
    p_hn <- hw(g(P, "nb_sd"), g(P, "nb_M")); p_hs <- hw(g(P, "sp_sd"), g(P, "sp_M"))
    a_nb <- annual_trend(yrs, p_nb, p_nb - p_hn, p_nb + p_hn); a_sp <- annual_trend(yrs, p_sp, p_sp - p_hs, p_sp + p_hs)
    c_nb <- tr + g(C, "mi_nb"); c_sp <- tr + g(C, "mi_sp"); c_hn <- g(C, "hw_nb"); c_hs <- g(C, "hw_sp")
    b_nb <- annual_trend(yrs, c_nb, c_nb - c_hn, c_nb + c_hn); b_sp <- annual_trend(yrs, c_sp, c_sp - c_hs, c_sp + c_hs)
    trend_rows[[length(trend_rows) + 1]] <- data.frame(station = s, scenario = scen, rep = rep, truth = truth_tr,
      pkg_mw = annual_trend(yrs, g(P, "monthw"))$trend - truth_tr, pkg_nb = a_nb$trend - truth_tr, pkg_sp = a_sp$trend - truth_tr,
      pkg_cov_nb = a_nb$lower <= truth_tr & truth_tr <= a_nb$upper, pkg_cov_sp = a_sp$lower <= truth_tr & truth_tr <= a_sp$upper,
      code_mw = annual_trend(yrs, tr + g(C, "monthw"))$trend - truth_tr, code_nb = b_nb$trend - truth_tr, code_sp = b_sp$trend - truth_tr,
      code_cov_nb = b_nb$lower <= truth_tr & truth_tr <= b_nb$upper, code_cov_sp = b_sp$lower <= truth_tr & truth_tr <= b_sp$upper)
  }
}
TR <- do.call(rbind, trend_rows)
out$trend <- do.call(rbind, lapply(split(TR, TR$scenario), function(d) data.frame(scenario = d$scenario[1], replicates = nrow(d),
  pkg_rmse_mw = rm_(d$pkg_mw), pkg_mean_mw = mean(d$pkg_mw), pkg_rmse_nb = rm_(d$pkg_nb), pkg_rmse_sp = rm_(d$pkg_sp),
  pkg_cov_nb = mean(d$pkg_cov_nb), pkg_cov_sp = mean(d$pkg_cov_sp),
  code_rmse_mw = rm_(d$code_mw), code_mean_mw = mean(d$code_mw), code_rmse_nb = rm_(d$code_nb), code_rmse_sp = rm_(d$code_sp),
  code_cov_nb = mean(d$code_cov_nb), code_cov_sp = mean(d$code_cov_sp))))
## 4b. monthly-then-annual trends on all 200 patterns, with the analysis code's stratum draws: the headline result of the paper
TG <- matrix(readBin(file.path(R_DIR, "target_grid.bin"), "double", nT * 2920), ncol = 2920, byrow = TRUE)
DM <- matrix(as.logical(readBin(file.path(R_DIR, "donor_masks.bin"), "raw", 2274 * 2920)), ncol = 2920, byrow = TRUE)
pick200 <- as.matrix(read.csv(file.path(R_DIR, "pick_main200.csv"), header = FALSE)) + 1L
inc <- read.csv(file.path(R_DIR, "trend_increasing_idx.csv"))
tcode <- read.csv(file.path(CODE, "trend_experiment_replicates.csv"))
mw_rows <- list()
for (s in trend_st) {
  ix <- which(tg$station == s); ix <- ix[order(tg$yr[ix])]; yrs <- tg$yr[ix]; n <- length(yrs)
  day_raw <- function(x) { g <- matrix(x, 365, 8, byrow = TRUE); k <- rowSums(is.finite(g)); ifelse(k >= 2, rowMeans(g, na.rm = TRUE), NA) }
  truth <- sapply(ix, function(i) mean(day_raw(TG[i, ]), na.rm = TRUE))
  E <- sapply(ix, function(i) { X <- matrix(TG[i, ], 200, 2920, byrow = TRUE); X[DM[pick200[i, ], ]] <- NA; monthly_annual_mean(X) }) -
       matrix(truth, 200, n, byrow = TRUE)                                    # 200 x n errors of the annual value
  tt <- annual_trend(yrs, truth)$trend
  for (scen in c("random", "increasing")) {
    k <- if (scen == "random") matrix(1:200, n, 200, byrow = TRUE) else
      t(sapply(yrs, function(y) inc$mask[inc$station == s & inc$yr == y][order(inc$rep[inc$station == s & inc$yr == y])] + 1L))
    err <- sapply(1:200, function(r) annual_trend(yrs, truth + E[cbind(k[, r], seq_len(n))])$trend - tt)
    mw_rows[[length(mw_rows) + 1]] <- data.frame(station = s, scenario = scen, rep = 1:200, pkg = err,
                                                 code = tcode$slope_err_monthw[tcode$station == s & tcode$scenario == scen])
  }
}
MW <- do.call(rbind, mw_rows)
out$trend_monthw_200 <- do.call(rbind, lapply(split(MW, MW$scenario), function(d) data.frame(scenario = d$scenario[1], replicates = nrow(d),
  pkg_mean = mean(d$pkg), code_mean = mean(d$code), pkg_rmse = rm_(d$pkg), code_rmse = rm_(d$code), max_abs_diff = max(abs(d$pkg - d$code)))))
## 5. storm scenario on 10 patterns per target
med_hw_nb <- median(pk$h_nb)
ps$h_nb <- hw(ps$nb_sd, ps$nb_M); ps$h_sp <- hw(ps$sp_sd, ps$sp_M)
out$storm <- do.call(rbind, lapply(gams, function(g) {
  d <- ps[abs(ps$gamma - g) < 1e-12, ]; e <- cs[cs$gamma_i == match(g, gams), ]
  tip <- med_hw_nb / d$imp_storm_share[d$imp_storm_share > 0]
  tipc <- median(cd$h_nb) / e$imp_storm_share[e$imp_storm_share > 0]
  data.frame(gamma = g, n = nrow(d), miss = median(d$miss_frac), pkg_rmse_nb = rm_(d$nb_est - d$truth_mean),
             pkg_cov_nb = mean(abs(d$nb_est - d$truth_mean) <= d$h_nb + tol), pkg_cov_sp = mean(abs(d$sp_est - d$truth_mean) <= d$h_sp + tol),
             pkg_tip = median(tip), code_rmse_nb = rm_(e$b_nb), code_cov_nb = mean(e$cov_nb == "True" | e$cov_nb == TRUE),
             code_cov_sp = mean(e$cov_sp == "True" | e$cov_sp == TRUE), code_tip = median(tipc))
}))
## 6. shared-outage scenario on 10 patterns per target
po$h_nb <- hw(po$nb_sd, po$nb_M); po$h_sp <- hw(po$sp_sd, po$sp_M)
out$outage <- do.call(rbind, lapply(rhos, function(r) {
  d <- po[abs(po$rho - r) < 1e-12, ]; e <- co[abs(co$rho - r) < 1e-12, ]
  data.frame(rho = r, n = nrow(d), pkg_share = mean(d$nb_share, na.rm = TRUE), pkg_rmse_nb = rm_(d$nb_est - d$truth_mean),
             pkg_cov_nb = mean(abs(d$nb_est - d$truth_mean) <= d$h_nb + tol), pkg_rmse_sp = rm_(d$sp_est - d$truth_mean),
             pkg_cov_sp = mean(abs(d$sp_est - d$truth_mean) <= d$h_sp + tol),
             code_share = mean(e$share_nb, na.rm = TRUE), code_rmse_nb = rm_(e$b_nb), code_cov_nb = mean(e$cov_nb == "True" | e$cov_nb == TRUE),
             code_rmse_sp = rm_(e$b_sp), code_cov_sp = mean(e$cov_sp == "True" | e$cov_sp == TRUE))
}))
saveRDS(list(out = out, trend_replicates = TR), file.path(R_DIR, "package_reproduction.rds"))
for (k in names(out)) { cat("\n==", k, "\n"); print(out[[k]], digits = 4) }
## CSV copies for the manuscript build
write.csv(data.frame(source = rownames(out$annual), out$annual), file.path(R_DIR, "repro_annual.csv"), row.names = FALSE)
write.csv(data.frame(metric = c(names(out$mc_agreement), "monthw_max_abs_diff"), value = c(out$mc_agreement, out$monthw_max_abs_diff)),
          file.path(R_DIR, "repro_agreement.csv"), row.names = FALSE)
for (k in c("extremes", "trend", "trend_monthw_200", "storm", "outage")) write.csv(out[[k]], file.path(R_DIR, paste0("repro_", k, ".csv")), row.names = FALSE)
