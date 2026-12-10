# Age-period-cohort model of the RATE of active players rated >= floor (default 2200) per
# population, with natural splines and a player bootstrap. Fitted for All, Women and Men.
#
#   D(a, t) ~ Poisson(mu),  log mu = log E(a, t) + b0 + a1 * (age - mean age) + d * (year - mean year)
#                                   + f_A(age) + f_P(year) + f_C(cohort)
# D = active players rated >= floor (first list of the year), single-year age a and year t.
# f_A, f_P, f_C = natural splines with their linear parts removed (orthogonal to a line).
# a1 = age slope - cohort slope; d = period slope + cohort slope (the drift; not separable).
#
# Exposure E(a, t) = player-weighted population (R/apc_common.R): S * sum_c w_c * Pop_c(a, t, sex),
# with Pop from UN World Population Prospects 2024 (R/prep_wpp.R) and w_c = country c's share of
# the group's player-years in the sample (fixed over time). E thus follows the age structure and
# growth of the populations that produce players, without absorbing changes in where players
# come from. S scales E to the total population of the countries with players, so the age
# curve reads as players per million people. Federations -> ISO3 countries via fed_iso3().
#
# Reported Carstensen-style: age effect as rates per million (at the average period and cohort),
# period and cohort effects as detrended rate ratios, and one drift per group as % per year.
# Uncertainty: Poisson bootstrap over players (all of a player's years move together); 95% bands.
#
# Output: data/apc_rate_effects_floorXXXX.csv, data/apc_rate_fit_floorXXXX.csv,
#         data/apc_rate_weights_floorXXXX.csv; plots via R/plot_apc_rate.R
# Usage: Rscript R/fit_apc_rate_spline.R [floor=2200] [year_min=1971] [age_min=8] [age_max=85]
#        [min_cohort_n=50] [min_n=100] [df_age=10] [df_period=12] [df_cohort=12] [df_women=6] [B=200] [seed=1]
source("R/plot_common.R")
suppressPackageStartupMessages({ library(splines); library(countrycode) })
opt <- list(floor = 2200, year_min = 1971, age_min = 8, age_max = 85, min_cohort_n = 50, min_n = 100,
            df_age = 10, df_period = 12, df_cohort = 12, df_women = 6, B = 200, seed = 1)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
tag <- sprintf("_floor%d", as.integer(opt$floor))
set.seed(opt$seed)

source("R/apc_common.R")
# Players (sample) with country of federation.
panel <- active_panel()[!is.na(age) & between(age, opt$age_min, opt$age_max) & rating >= opt$floor &
                          year >= opt$year_min & sex %in% c("M", "F")]
panel[, `:=`(cohort = year - age, iso3 = fed_iso3(fed))]
miss <- panel[is.na(iso3), .N, by = fed][order(-N)]
if (nrow(miss)) message("Player-years without a country (excluded from weights only): ",
                        paste(sprintf("%s %d", miss$fed, miss$N), collapse = ", "))
groups <- c(all = "All", F = "Women", M = "Men")

fit_group <- function(s) {
  d <- if (s == "all") panel else panel[sex == s]
  ex <- player_weighted_exposure(d$iso3, s, opt$age_min:opt$age_max, sort(unique(d$year)))
  E <- ex$E; wts <- ex$weights

  yrs_all <- sort(unique(d$year))
  grid <- CJ(age = opt$age_min:opt$age_max, year = yrs_all)[, cohort := year - age]
  keep_a <- range(d[, .N, by = age][N >= opt$min_n, age])   # age range with enough player-years (women: sparse after ~60)
  grid <- grid[between(age, keep_a[1], keep_a[2])]
  keep_c <- d[, .N, by = cohort][N >= opt$min_cohort_n, cohort]
  grid <- merge(grid[cohort %in% keep_c], E, by = c("year", "age"))
  setorder(grid, age, year); grid[, cell := .I]
  d <- merge(d[, .(player_id, age, year)], grid[, .(age, year, cell)], by = c("age", "year"))
  d[, pid := as.integer(factor(player_id))]

  ages <- sort(unique(grid$age)); yrs <- sort(unique(grid$year)); cos <- sort(unique(grid$cohort))
  dfs <- if (s == "F") rep(opt$df_women, 3) else c(opt$df_age, opt$df_period, opt$df_cohort)
  Ua <- nl_basis(ages, dfs[1]); Up <- nl_basis(yrs, dfs[2]); Uc <- nl_basis(cos, dfs[3])
  X <- cbind(1, grid$age - mean(ages), grid$year - mean(yrs),
             Ua[match(grid$age, ages), , drop = FALSE], Up[match(grid$year, yrs), , drop = FALSE],
             Uc[match(grid$cohort, cos), , drop = FALSE])
  ia <- 3 + seq_len(ncol(Ua)); ip <- max(ia) + seq_len(ncol(Up)); ic <- max(ip) + seq_len(ncol(Uc))
  off <- log(grid$E)

  counts <- function(w) { y <- numeric(nrow(grid)); r <- rowsum(w, d$cell); y[as.integer(rownames(r))] <- r[, 1]; y }
  pfit <- function(y, start = NULL) glm.fit(X, y, offset = off, family = poisson(), start = start,
                                            control = glm.control(maxit = 50))$coefficients
  y0 <- counts(rep(1, nrow(d)))
  b0 <- pfit(y0)
  np <- max(d$pid)
  boot <- t(vapply(seq_len(opt$B), function(b) pfit(counts(rpois(np, 1)[d$pid]), start = b0), numeric(ncol(X))))
  boot <- boot[complete.cases(boot), , drop = FALSE]

  mu <- exp(off + X %*% b0)
  dev <- 2 * sum(ifelse(y0 > 0, y0 * log(y0 / mu), 0) - (y0 - mu))
  dev0 <- { m0 <- sum(y0) / sum(grid$E) * grid$E; 2 * sum(ifelse(y0 > 0, y0 * log(y0 / m0), 0) - (y0 - m0)) }

  quant <- function(b) {
    fa <- as.vector(Ua %*% b[ia]); fp <- as.vector(Up %*% b[ip]); fc <- as.vector(Uc %*% b[ic])
    c(1e6 * exp(b[1] + b[2] * (ages - mean(ages)) + fa), exp(fp), exp(fc), 100 * (exp(b[3]) - 1))
  }
  est <- quant(b0); qb <- apply(boot, 1, quant)
  lo <- apply(qb, 1, quantile, 0.025); hi <- apply(qb, 1, quantile, 0.975)
  key <- data.table(dim = rep(c("Age", "Period", "Cohort"), c(length(ages), length(yrs), length(cos))),
                    x = c(ages, yrs, cos))
  k <- nrow(key)
  eff <- cbind(key, value = est[1:k], lo = lo[1:k], hi = hi[1:k])[, group := groups[[s]]]
  fit <- data.table(group = groups[[s]], players = np, player_years = nrow(d), cells = nrow(grid),
                    dev_explained = 1 - dev / dev0, drift_pct = est[k + 1], drift_lo = lo[k + 1], drift_hi = hi[k + 1],
                    boot_draws = nrow(boot), df = paste(dfs, collapse = "/"))
  message(sprintf("%s: %s players, %s player-years, deviance explained %.3f, drift %+.2f%%/yr [%+.2f, %+.2f]",
                  groups[[s]], comma(np), comma(nrow(d)), 1 - dev / dev0, est[k + 1], lo[k + 1], hi[k + 1]))
  list(eff = eff, fit = fit, wts = wts[, group := groups[[s]]])
}

res <- lapply(names(groups), fit_group)
fwrite(rbindlist(lapply(res, `[[`, "eff")), sprintf("data/apc_rate_effects%s.csv", tag))
fwrite(rbindlist(lapply(res, `[[`, "fit")), sprintf("data/apc_rate_fit%s.csv", tag))
fwrite(rbindlist(lapply(res, `[[`, "wts"))[order(group, -w)], sprintf("data/apc_rate_weights%s.csv", tag))
system2(file.path(R.home("bin"), "Rscript"), c("R/plot_apc_rate.R", sprintf("floor=%d", as.integer(opt$floor))))
