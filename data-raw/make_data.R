# Builds the example data sets of the package from the AntAWS data set
# (Wang et al. 2023, Earth System Science Data 15, 411-429,
# doi:10.5194/essd-15-411-2023; data doi:10.48567/key7-ch19, CC BY 4.0).
#
# Input: three CSV files exported from the 3-hourly AntAWS records
#   ross_daily.csv   date plus one column per station: daily mean of the
#                    3-hourly air temperature (deg C), set to NA on days with
#                    fewer than two observations, 29 February removed
#   ross_coords.csv  station, lat, lon (from the AntAWS station table)
#   arelis_grid.csv  one row per year (row name), 2920 columns: the 3-hourly
#                    air temperature of Arelis on a 365-day calendar
# Usage: Rscript data-raw/make_data.R <folder with the three CSV files>

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else "."
d <- utils::read.csv(file.path(src, "ross_daily.csv"), check.names = FALSE)
co <- utils::read.csv(file.path(src, "ross_coords.csv"))
g <- as.matrix(utils::read.csv(file.path(src, "arelis_grid.csv"), row.names = 1, check.names = FALSE))
dimnames(g) <- list(rownames(g), NULL)

daily <- as.matrix(d[, -1]); rownames(daily) <- NULL
ross_aws <- list(daily = daily, dates = as.Date(d$date), coords = co)
arelis_grid <- g
save(ross_aws, file = "data/ross_aws.rda", compress = "xz")
save(arelis_grid, file = "data/arelis_grid.rda", compress = "xz")
