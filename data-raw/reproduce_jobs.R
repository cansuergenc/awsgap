# Package runs of the paper's experiments on the analysis code's masks. Usage (after reproduce_setup.R):
#   run_main(); run_storm(); run_outage()      # each writes one CSV, row by row, and resumes where it stopped
append_row <- function(row, file) write.table(as.data.frame(row), file, sep = ",", row.names = FALSE,
                                              col.names = !file.exists(file), append = file.exists(file))
done_targets <- function(file) if (file.exists(file)) unique(read.csv(file)$t) else integer(0)
flat <- function(o) o[!names(o) %in% "imputed"]

run_main <- function(file = file.path(R_DIR, "pkg_main.csv"), M = 100) {
  pick <- as.matrix(read.csv(file.path(R_DIR, "pick_main.csv"), header = FALSE)) + 1L
  ny <- table(tg$station); trend_st <- names(ny)[ny >= 8]
  for (i in setdiff(seq_len(nT), done_targets(file))) {
    ts <- target_setup(i); R <- if (tg$station[i] %in% trend_st) 50 else 20
    for (r in seq_len(R)) {
      x <- TG[i, ]; x[DM[pick[i, r], ]] <- NA
      o <- trial(ts$model, ts$dp, x, ts$S, M, seed = 1e6 + i * 1000 + r)
      append_row(c(list(t = i, station = tg$station[i], yr = tg$yr[i], r = r, truth_mean = ts$truth[1], truth_min = ts$truth[2],
                        truth_max = ts$truth[3]), flat(o)), file)
    }
  }
}

run_storm <- function(file = file.path(R_DIR, "pkg_storm.csv"), M = 50) {
  pick <- as.matrix(read.csv(file.path(R_DIR, "pick_storm.csv"), header = FALSE)) + 1L
  gams <- c(0, 0.10, 0.25, 0.50, 0.75)
  L <- array(as.logical(readBin(file.path(R_DIR, "storm_loss.bin"), "raw", nT * 5 * 10 * 365)), c(365, 10, 5, nT))
  FL <- matrix(as.logical(readBin(file.path(R_DIR, "storm_flag.bin"), "raw", nT * 365)), nT, 365, byrow = TRUE)
  for (i in setdiff(seq_len(nT), done_targets(file))) {
    ts <- target_setup(i)
    for (r in 1:10) for (g in 1:5) {
      mk <- DM[pick[i, r], ] | rep(L[, r, g, i], each = 8)
      x <- TG[i, ]; x[mk] <- NA
      o <- trial(ts$model, ts$dp, x, ts$S, M, seed = 2e6 + i * 1000 + r)
      share <- sum(o$imputed & ts$S & FL[i, ]) / sum(ts$S)
      append_row(c(list(t = i, station = tg$station[i], yr = tg$yr[i], r = r, gamma = gams[g], truth_mean = ts$truth[1],
                        imp_storm_share = share), flat(o)), file)
    }
  }
}

run_outage <- function(file = file.path(R_DIR, "pkg_outage.csv"), M = 50) {
  pick <- as.matrix(read.csv(file.path(R_DIR, "pick_out.csv"), header = FALSE)) + 1L
  rhos <- c(0, 0.076, 0.128, 0.25, 0.5, 0.75, 1); offt <- read.csv(file.path(R_DIR, "outage_off.csv"))
  for (i in setdiff(seq_len(nT), done_targets(file))) {
    ts <- target_setup(i); nbn <- as.character(ts$model$neighbours$station); oi <- offt[offt$t == i - 1, ]
    for (r in 1:10) {
      x <- TG[i, ]; x[DM[pick[i, r], ]] <- NA
      sp <- trial(ts$model, ts$dp, x, ts$S, M, seed = 3e6 + i * 1000 + r, modes = "sparse")
      for (rho in rhos) {
        off <- matrix(FALSE, 365, length(nbn), dimnames = list(NULL, nbn))
        ok <- oi[oi$r == r - 1 & abs(oi$rho - rho) < 1e-12, ]
        for (q in seq_len(nrow(ok))) off[(ok$start[q] + 1):ok$end[q], ok$neighbour[q]] <- TRUE
        nb <- trial(ts$model, ts$dp, x, ts$S, M, seed = 4e6 + i * 1000 + r, modes = "neighbour", neighbour_off = off)
        append_row(c(list(t = i, station = tg$station[i], yr = tg$yr[i], r = r, rho = rho, truth_mean = ts$truth[1]),
                     flat(nb), flat(sp)[grep("^sp_", names(flat(sp)))]), file)
      }
    }
  }
}
