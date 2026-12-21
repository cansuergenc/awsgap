# awsgap 0.2.2

Checks for the use of the package with station networks other than AntAWS. No
algorithm and no default value has changed: for the same seed the results are
identical to 0.2.1.

* `network_report()`: new function with one row per station (days and years
  with values, climatology, seasonal coverage, whether the station can be a
  target, number of candidate neighbours, share of the most frequent value,
  skewness, excess kurtosis and lag-1 autocorrelation of the anomalies) and
  flags for stations that do not suit the method. It only reports.
* `self_validate()` gains `model_args`, a named list of the neighbour
  selection settings `rmax_km`, `rmin`, `nmax` and `min_overlap` passed to
  `fit_station_model()`, so that a validation can use the settings of the
  imputation. Other names are an error. The empty default gives the results of
  0.2.1.
* `aws_network()` stops when a latitude is outside -90 to 90 or a longitude
  outside -180 to 360, and names the station (for example when latitude and
  longitude are exchanged).
* The method is now called "multiple imputation with bootstrap parameter
  draws" in `?impute_station_year`, the README and the package description
  (before: "bootstrap-then-impute multiple imputation", a name that the
  literature uses for bootstrap procedures of variance estimation).
  `?impute_station_year` cites the EMB algorithm of Honaker, King and
  Blackwell (2011). Only the documentation changed.
* README: new section "Using awsgap with other station networks"; the
  installation instructions no longer point to CRAN, where the package is not
  available. `?annual_summary` states that the default factors of the
  extreme-value intervals come from the AntAWS network and that the method is
  not suitable for zero-inflated variables such as precipitation.
* `.Rbuildignore` added. The repository now holds the development scripts
  under `data-raw/`; they are not part of the built package.
  `readme_checks.R` and `climatology_gap_check.R` need only the installed
  package. `make_data.R`, `compare_with_python.R` and the three
  `reproduce_*.R` scripts need files exported from the AntAWS data set and
  from the analysis code of the paper, which are not in the repository.

# awsgap 0.2.1

* Fixed the denominator of `neighbour_share` when one or more imputed
  dates are absent from the network. This leaves the imputed values unchanged.
* Imputation now rejects fractional counts before drawing bootstrap samples.
* Updated the AntAWS references and clarified which scripts are distributed.

# awsgap 0.2.0

New functions for sensitivity analyses and validation. The development
scripts under `data-raw/` mentioned below are outside the distributed package.

## New functions

* `annual_trend()`: least-squares trend of annual estimates with an interval
  from the multiple-imputation intervals of the years. The documentation
  states that neighbour-mode trend intervals were too narrow in the
  validation.
* `delta_tipping()`: the systematic shift of the imputed values on flagged
  days (for example storm days) that would move the annual mean by the
  half-width of its interval.
* `add_flagged_loss()`: adds extra loss on flagged days to gap patterns, for
  the informative-loss scenario.
* `calibrate_extreme_scale()`: chooses the scale factors of the
  extreme-value intervals from a validation, with optional
  leave-one-group-out checking.
* `monthly_annual_mean()`: the monthly-then-annual mean under a completeness
  rule, for sub-daily or daily values (with 3-hourly values and the default
  rule, the monthly rule of the AntAWS compilation).

## Changes

* `impute_station_year()` gains `neighbour_off`, which marks days of the
  target year on which a neighbour is treated as unavailable. Without it the
  imputations are identical to 0.1.2 for the same seed.
* `self_validate()` gains `neighbour_outage`, the probability with which each
  neighbour is removed for a whole gap of the target, and returns the share
  of imputed days with a neighbour, the half-width of the interval of the
  annual mean, and the columns that `calibrate_extreme_scale()` needs. Its
  monthly-then-annual estimate now comes from `monthly_annual_mean()` (same
  values as before).
* `data-raw/reproduce_setup.R` and `data-raw/reproduce_jobs.R` run the
  masking experiment, the storm-loss scenario and the shared-outage scenario
  of the paper with the package, on the gap masks of the analysis code.
* The author list of the AntAWS reference in `?ross_aws` is corrected
  (Mikolajczyk, D. E.).

# awsgap 0.1.2

* `impute_station_year()` returns `neighbour_share`, the share of imputed
  days on which at least one of the model's neighbours has a daily anomaly.
  The print method shows it. It draws no random numbers, so imputations are
  unchanged for the same seed.
* The seasonal-coverage rule of 0.1.1 (`max_gap`) now applies to targets
  only. A neighbour's anomaly is used only on days on which the neighbour has
  a value, where its climatology is fitted to data, so stations with a season
  never observed are kept as neighbours. `aws_network()` stores the longest
  unobserved run of each station (`season_gap`) and its print method lists
  the stations that can serve only as neighbours. With this change the
  neighbour lists of all 155 target station-years of the AntAWS validation
  are the same as in the analysis code (in 0.1.1 they differed for 15
  station-years at Erin and Theresa, where the station J.C. was dropped).
* Internal helpers are no longer listed in the reference manual.
* The DOIs in `?ross_aws` are given as links, which keeps their hyphens in
  the PDF manual.
* The numbers on the climatology fit in `?climatology_fit`, and those quoted
  in the README, are computed by the scripts `data-raw/climatology_gap_check.R`
  and `data-raw/readme_checks.R`.
* README: new section on choosing between neighbour and sparse mode.

# awsgap 0.1.1

Corrections after an independent review of 0.1.0. Results for valid input
(sorted daily dates, at least three training years, every calendar month
represented) are numerically identical to 0.1.0.

## Bug fixes

* `impute_station_year()`: with exactly one training year the bootstrap drew
  from `1:year` instead of the year itself (`sample()` on a vector of length
  one), every draw failed and an object with zero imputations was returned
  without a message. Years are now resampled by index.
* `impute_station_year()` stops with a clear message when there is no training
  year or no imputation could be made, and warns when fewer imputations than
  requested were made or fewer than three training years exist.
* `annual_summary()` no longer fails with "subscript out of bounds" on an
  object without imputations; it reports the problem. A single imputation
  gives a warning.
* `aws_network()` sorts unsorted dates and rejects duplicated or missing dates.
  `fit_station_model()` computes the lag-1 autocorrelation from pairs of
  consecutive calendar days only (before, adjacent rows were used whatever
  their dates, so shuffled input gave an autocorrelation near zero).
* `climatology_fit()` refuses a fit when a run of more than `max_gap`
  (default 60) days of the year was never observed. Before, a station observed
  only from October to March received a winter climatology far above any
  observed value (for Arelis restricted to October to March, up to 54.4 deg C;
  see `data-raw/climatology_gap_check.R`). Such stations are no longer used as
  targets (and, in 0.1.1 only, not as neighbours either).
* `diurnal_profile()` marks months with too few fully observed days as not
  estimated (`NA`) instead of returning a zero profile and zero error
  variance; `daily_means()` sets the partially observed days of such months to
  missing, with a warning, instead of using them uncorrected and as exact.
* `daily_means()` and `diurnal_profile()` check the length of their input
  (a 366-day year was silently truncated and shifted before).
* `diurnal_profile()` works for `n_per_day` of 1 and 2 and estimates the error
  variance of a single observed slot (`min_obs = 1` gave variance zero).
* `gap_diagnose()` drops rows with a missing time, returns `NA` with a warning
  when only one station contributes, and stops when no row is usable.
* `self_validate()` accepts a single gap pattern given as a vector.
* `ar_bridge()` works for a single column and rejects `phi` outside (-1, 1).
* Date-times are converted to the calendar day of their own time zone.

## New options (defaults unchanged)

* `annual_summary(reference = "t")` and `gap_diagnose(reference = "t")` use
  Student's t (with `M - 1` and `G - 1` degrees of freedom) instead of the
  normal quantile.
* `daily_means(err_var = "pattern")` computes the error variance of a
  partially observed day for the slots that were actually observed.
* `self_validate()` passes further arguments to `annual_summary()`.

## Documentation

* Examples for every exported function; the README example now also shows an
  imputation of a long outage, compared with the known values.
* `ar_bridge()`: the conditional means and variances are exact, the joint
  draw inside a gap is an approximation (conservative).
* `annual_summary()` warns when the default calibration factors, derived for
  95% intervals, are applied to another level.

# awsgap 0.1.0

* First version.
