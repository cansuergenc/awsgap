#' Daily air temperature at seven western Ross Sea region stations
#'
#' Daily mean air temperature at Arelis and the six stations that served as
#' its neighbours in the validation of the package (Marble Point II, Marble
#' Point, White Island, Franklin Island, Ferrell II, Linda), 1980 to 2021.
#' Daily means are the averages of the 3-hourly values, set to `NA` on days
#' with fewer than two observations; 29 February is removed.
#'
#' @format A list with three elements:
#' \describe{
#'   \item{daily}{Numeric matrix, 15330 days x 7 stations, deg C; column names
#'     are station names.}
#'   \item{dates}{`Date` vector of the rows.}
#'   \item{coords}{Data frame with `station`, `lat`, `lon` (degrees).}
#' }
#' @source AntAWS data set: Wang, Y., Zhang, X., Ning, W., Lazzara, M. A.,
#'   Ding, M., Reijmer, C. H., Smeets, P. C. J. P., Grigioni, P., Heil, P.,
#'   Thomas, E. R., Mikolajczyk, D. E., Welhouse, L. J., Keller, L. M., Zhai, Z.,
#'   Sun, Y., and Hou, S. (2023). The AntAWS dataset: a compilation of
#'   Antarctic automatic weather station observations. Earth System Science
#'   Data 15, 411-429, \doi{10.5194/essd-15-411-2023}. Data:
#'   \doi{10.48567/key7-ch19}, licence CC BY 4.0.
#' @examples
#' net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
#' net
"ross_aws"

#' Three-hourly air temperature at Arelis
#'
#' The 3-hourly air temperature of Arelis for the 30 calendar years 1991 to
#' 2020, on a 365-day calendar (29 February removed). The station also has
#' daily values in 1990 and 2021; these are in [ross_aws] only.
#'
#' @format Numeric matrix, one row per year (row names are years) and 2920
#'   columns (365 days x 8 three-hourly observation times, in the order of the
#'   source files), deg C, `NA` where
#'   missing.
#' @source As for [ross_aws].
#' @examples
#' # the diurnal profile is estimated without the year it is applied to
#' dp <- diurnal_profile(arelis_grid[rownames(arelis_grid) != "2002", ])
#' dm <- daily_means(arelis_grid["2002", ], dp)
#' table(dm$status)
"arelis_grid"
