# awsgap

Gap-aware annual statistics for automatic weather station (AWS) records.

Polar AWS records lose observations in winter, in storms and when a station
goes silent for weeks. A monthly-then-annual average of what remains is then
biased in a direction that depends on when the gaps fell. `awsgap` gives a
station operator or a climatologist three tools for such records:

1. **Diagnosis.** `gap_diagnose()` fits within-station linear probability
   models with absorbed fixed effects (station, station by month or station
   by year-month) and station-clustered standard errors, to show whether
   missingness depends on a condition (for example a pressure anomaly that
   marks a storm) beyond season.
2. **Estimation.** `daily_means()` turns 3-hourly values into daily means
   with a diurnal correction and an error variance for partially observed
   days. `impute_station_year()` fills the missing days by
   multiple imputation with bootstrap parameter draws, from neighbour-station
   anomalies where neighbours exist (`mode = "neighbour"`) or from a
   station-only AR(1) model (`mode = "sparse"`). `annual_summary()` returns
   the annual mean with a Rubin interval and the coldest and warmest daily
   means with calibrated intervals.
3. **Checking.** `self_validate()` transplants real gap patterns onto a
   nearly complete year of the same station and reports error and interval
   coverage. `delta_sensitivity()` shows how far the annual mean moves if the
   values on flagged days (for example storm days) were systematically
   colder or warmer than the model predicts.

## Installation

```r
# from the source package file
install.packages("awsgap_0.2.2.tar.gz", repos = NULL, type = "source")
# once the repository is public
# remotes::install_github("cansuergenc/awsgap")
```

The package needs R 4.1 or later and only the base packages `stats` and
`utils`.

## Example

The package ships two data sets taken from the AntAWS compilation (Wang et
al. 2023): daily air temperature at Arelis and six nearby stations in the
western Ross Sea region (`ross_aws`), and the 3-hourly air temperature of
Arelis (`arelis_grid`).

### A year with many incomplete days

In 2002 about 40% of the 3-hourly Arelis values are missing. The losses are
spread over the days: 310 days are partially observed, 53 are complete and
only 2 have fewer than two observations. The work is therefore done by the
diurnal correction, and the interval of the annual mean reflects the
uncertainty of the partially observed days.

```r
library(awsgap)

net <- aws_network(ross_aws$daily, ross_aws$dates, ross_aws$coords)
model <- fit_station_model(net, "Arelis", 2002)   # fitted without 2002
model

# daily means: diurnal profile from the other years, then the 2002 values
dp <- diurnal_profile(arelis_grid[rownames(arelis_grid) != "2002", ])
dm <- daily_means(arelis_grid["2002", ], dp)
table(dm$status)

imp <- impute_station_year(net, model, dm, M = 100, mode = "neighbour", seed = 1)
annual_summary(imp)
```

### A long outage, checked against the known values

Arelis has all 365 daily means in 1998. Removing June and July (61 days)
shows what the imputation does with an outage, because the answer is known.
The mean of the remaining days is -15.79 deg C against a true annual mean of
-16.56 deg C; with the seed below, neighbour-mode imputation gives -16.96
(95% interval -17.50 to -16.42). Printing `imp98` shows that none of the 61
imputed days has a neighbour value: the neighbours of Arelis report almost
nothing in 1998, so the gap is filled by the AR(1) bridge alone. Sparse mode
gives -17.13 (-17.66 to -16.61), an interval that just misses the true value.

```r
model98 <- fit_station_model(net, "Arelis", 1998)
truth <- net$daily[net$year == 1998, "Arelis"]
x <- truth
x[152:212] <- NA                                  # 1 June to 31 July

imp98 <- impute_station_year(net, model98, x, M = 100, seed = 1)
cbind(annual_summary(imp98), truth = c(mean(truth), min(truth), max(truth)))

# how sensitive is the annual mean to gaps that are not missing at random?
delta_sensitivity(imp98, flag = rep(TRUE, 365), deltas = c(-2, -1, 0, 1, 2))
```

### Self-validation with real gap patterns

`self_validate()` repeats this with real gap patterns. Here the patterns are
the missing days of the 14 years in which the neighbouring station Linda
lost between 20 and 300 daily values.

```r
miss <- sapply(1991:2021, function(y) sum(!is.finite(net$daily[net$year == y, "Linda"])))
years <- (1991:2021)[miss >= 20 & miss <= 300]
masks <- t(sapply(years, function(y) !is.finite(net$daily[net$year == y, "Linda"])))
v <- self_validate(net, "Arelis", 1998, masks, M = 100, seed = 1)
sqrt(colMeans(v[c("err_monthly_annual", "err_mean")]^2))     # root mean square errors
colSums(v[c("cover_mean", "cover_coldest", "cover_warmest")])
```

For these 14 patterns the root mean square error of the annual mean is
2.65 deg C for the monthly-then-annual estimate and 0.28 deg C for the
imputation. The interval contains the true value in 13 of 14 cases for the
annual mean, in 14 for the coldest day and in 8 for the warmest day. The
warmest day of 1998 (1.29 deg C) was unusually low for this station, and the
imputation overestimates it when the summer days are removed. This is the
station-to-station and year-to-year variation of coverage described in the
next section, and the reason to run `self_validate()` on your own stations
before relying on the extreme-value intervals.

### Trends, informative loss and shared outages

You can run sensitivity analyses on your own stations. `annual_trend()` turns the annual means of several years
into a trend per decade with an interval (for the trend of the complete years, or, with
`regression_se = TRUE`, for a climate trend), `add_flagged_loss()` makes gaps
favour flagged days such as storm days, `delta_tipping()` says how wrong the
imputed flagged days would have to be to move the annual mean by its
half-width, and `self_validate(neighbour_outage = )` lets the neighbours go
silent together with the target.

```r
# annual means of every Arelis year with at least 300 daily values, gaps imputed
yrs <- (1991:2020)[sapply(1991:2020, function(y) sum(is.finite(net$daily[net$year == y, "Arelis"])) >= 300)]
am <- do.call(rbind, lapply(yrs, function(y) {
  imp <- impute_station_year(net, fit_station_model(net, "Arelis", y), net$daily[net$year == y, "Arelis"],
                             M = 50, mode = "sparse", seed = y)
  cbind(year = y, annual_summary(imp)[1, c("estimate", "lower", "upper")])
}))
annual_trend(am$year, am$estimate, am$lower, am$upper)                        # gap uncertainty only
annual_trend(am$year, am$estimate, am$lower, am$upper, regression_se = TRUE)  # plus year-to-year variability

# storm-like flagged days lost with extra probability 0.5, and all neighbours silent on every gap
flag <- seq_len(365) %% 15 == 0
v_storm <- self_validate(net, "Arelis", 1998, add_flagged_loss(masks, flag, 0.5, seed = 2), M = 50, seed = 1)
v_out <- self_validate(net, "Arelis", 1998, masks, M = 50, seed = 1, neighbour_outage = 1)
colMeans(v_out[c("neighbour_share", "cover_mean")])

# scale factors of the extreme-value intervals chosen on your own validation
calibrate_extreme_scale(rbind(v_storm, v_out))
```

## Choosing between neighbour and sparse mode

Neighbour stations can go silent together with the target. Printing an
imputation shows `neighbour_share`, the share of imputed days on which at
least one neighbour has data. In the AntAWS network a neighbour was missing
on 15.6% of the days on which its target was missing, against 8.6% of the
other days. Under that level of shared outage the neighbour-mode error of the
annual mean (root-mean-square error 0.188 deg C) was the same as without
shared outages (0.187 deg C). When every neighbour was removed for every gap,
neighbour mode had an error of 0.236 deg C and sparse mode 0.215 deg C, with
interval coverage of 0.950 and 0.957. Use sparse mode when few imputed days
have a neighbour. No exact threshold has been tested.

## Interval calibration

The coldest and warmest days of a year are extremes of the completed
series, and plain percentile intervals of the imputations were too narrow
for the warmest day in the validation (coverage 89.4% in neighbour mode and
86.4% in sparse mode for a nominal 95%). `annual_summary()` therefore scales
the half-widths around the median by the factors in
`extreme_scale_default` (neighbour mode: coldest 1.00 and warmest 1.30,
sparse mode: coldest 1.05 and warmest 1.30) and cuts each interval at the bound
that the fully observed days impose with certainty. The factors are the
smallest on a 0.05 grid that reach 95% coverage in 31,000 masking trials
(155 near-complete station-years from 26 AntAWS stations, 200 real gap
patterns each). Leaving each station out in turn and choosing the factor on
the other stations gave pooled coverage between 95.3% and 95.5%. Coverage
varies between stations, so for a network unlike the Antarctic one,
recalibrate with `self_validate()` and pass your own `extreme_scale`.

A check that can be repeated with the shipped data alone: the 14 Linda gap
patterns applied to each of the 22 Arelis years with 365 daily means (a
pattern is not applied to its own calendar year; 297 trials per mode, 100
imputations each, random seed = the target year). The root mean square error of the annual mean was
2.83 deg C for the monthly-then-annual estimate, 0.19 deg C in neighbour mode
and 0.46 deg C in sparse mode. The 95% interval of the annual mean contained
the true value in 91.2% of the trials in neighbour mode and in 98.0% in
sparse mode; the coldest-day interval in 99.7% and 98.7%, the warmest-day
interval in 97.3% and 99.7%. The misses of the neighbour-mode annual mean are
concentrated in a few years (coverage 43% in 1995, 46% in 1997, 62% in 1993,
and 100% in 17 of the 22 years), so the trials are not independent and the
pooled figure is uncertain. It still shows that at a single station the
neighbour-mode interval of the annual mean can be too narrow in individual
years.

The factors belong to 95% intervals and to the default settings:
`annual_summary()` warns when they are applied to another level.

## Using awsgap with other station networks

The defaults and the validation figures in this README come from the Antarctic
AntAWS network. For another network, check the network and recalibrate before
relying on the intervals:

```r
# 1. build the network: a dates x stations matrix, the dates, and station coordinates
net <- aws_network(daily, dates, coords)

# 2. inspect it: which stations can be targets, how many candidate neighbours
#    each has, and rough indicators of the model assumptions (column `flag`)
network_report(net)

# 3. validate on complete years of your own network with real gap patterns of
#    the same network, using the neighbour settings you will impute with
settings <- list(rmax_km = 300, rmin = 0.6)
v <- self_validate(net, "My station", 2015, gap_masks, M = 100, seed = 1,
                   model_args = settings)

# 4. recalibrate the factors of the extreme-value intervals on that validation
cal <- calibrate_extreme_scale(v)
scale <- setNames(cal$factor, cal$statistic)

# 5. impute and summarise with the same settings and your own factors
model <- do.call(fit_station_model, c(list(net, "My station", 2020), settings))
imp <- impute_station_year(net, model, days_2020, M = 100, seed = 1)
annual_summary(imp, extreme_scale = scale)
```

Step 3 should cover several complete station-years and many gap patterns
(`rbind()` the results before step 4); a handful of patterns says little about
coverage. Two limits apply:

* The factors in `extreme_scale_default` were derived from the AntAWS network.
  Do not carry them over to another network without the recalibration above.
* The method is meant for continuous variables such as air temperature and
  pressure. It is not suitable for zero-inflated variables such as
  precipitation; `network_report()` flags such stations with
  `"many repeated values"`.

## Options and limits

* **Small numbers of imputations or stations.** The intervals use the normal
  quantile by default, as in the validation. `annual_summary(reference = "t")`
  uses Student's t with `M - 1` degrees of freedom (1.2% wider for `M = 100`,
  15.4% wider for `M = 10`), and `gap_diagnose(reference = "t")` uses
  `G - 1` degrees of freedom for `G` stations.
* **Error variance of partially observed days.** The default (`"block"`)
  assumes that the observed slots of a day are contiguous. When they are
  spread over the day it is too large: the 310 slot patterns of the partially
  observed Arelis days of 2002, each applied to every fully observed day of
  the same month in the other years (207,071 pairs), gave a stated variance
  2.12 times the actual one. `daily_means(err_var = "pattern")`
  computes the variance for the slots actually observed (stated/actual 1.00
  in the same test). The calibration factors above were derived with
  `"block"`.
* **Seasonal coverage.** A station cannot be a target when more than 60
  consecutive days of the year were never observed in any year (`max_gap` in
  `aws_network()`): its harmonic climatology is not constrained there. It can
  still be a neighbour, because a neighbour's anomaly is used only on days on
  which it has a value. Printing the network lists such stations.
* **Months without a diurnal profile.** A calendar month with fewer than 20
  fully observed days in the profile years has no diurnal profile; its
  partially observed days are treated as missing, with a warning.
* **Training years.** The bootstrap resamples years. With fewer than three
  training years `impute_station_year()` warns that the intervals are too
  narrow.

## Data source and licence

AntAWS data set: Wang, Y., Zhang, X., Ning, W., Lazzara, M. A., Ding, M.,
Reijmer, C. H., Smeets, P. C. J. P., Grigioni, P., Heil, P., Thomas, E. R.,
Mikolajczyk, D. E., Welhouse, L. J., Keller, L. M., Zhai, Z., Sun, Y., and Hou,
S. (2023). The AntAWS dataset: a compilation of Antarctic automatic weather
station observations. *Earth System Science Data* 15, 411-429,
https://doi.org/10.5194/essd-15-411-2023. Data:
https://doi.org/10.48567/key7-ch19 (CC BY 4.0). The example data cover seven stations. Both data sets omit 29 February. Daily means require at least two observations.

Package code: MIT licence.
