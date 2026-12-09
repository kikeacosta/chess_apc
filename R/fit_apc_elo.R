# Age-period-cohort model of Elo levels of active FIDE-rated players.
#
# Model (fitted separately for All, Women, Men):
#   Elo_it = mu + alpha_age + beta_year + gamma_cohort + e_it,   cohort = birth year = year - age
# with one dummy per single-year age, year and birth cohort. It is fitted on age x year x cohort
# cell means weighted by the number of players, which gives the same point estimates as OLS on
# player-years.
#
# Identification. Because cohort = year - age, the three linear trends cannot be separated.
# Any (alpha_a + t*a, beta_p - t*p, gamma_c + t*c) fits equally well. What the data do identify:
#   * the detrended effects (deviations from a straight line: curvature, bumps, breaks) of age,
#     period and cohort;
#   * two combinations of the linear slopes: age slope - cohort slope, and
#     period slope + cohort slope (the "net drift").
# The script reports those, plus one illustrative full decomposition that assumes no linear
# period drift (Elo treated as a stable scale over time). This is an assumption, not an estimate.
#
# Selection caveat. Only rated players are observed, and FIDE's rating floor fell from 2200
# (1970s) to 1000 (2012) and rose to 1400 in 2024. Mean Elo therefore mixes true change with
# changing truncation, which loads mostly on period and cohort. Use `floor` to keep only ratings
# at or above a common threshold for a consistently truncated sample (e.g. 2200).
#
# Standard errors are not reported. Players appear in many years, so naive OLS errors would be
# far too small.
#
# Output: plots/apc_elo[_floorXXXX].png, data/apc_elo_effects[_floorXXXX].csv,
#         data/apc_elo_fit[_floorXXXX].csv
# Usage: Rscript R/fit_apc_elo.R [floor = 0] [age_min = 8] [age_max = 85] [min_cohort_n = 200]
source("R/plot_common.R")
a <- as.numeric(commandArgs(TRUE))
floor_elo    <- if (length(a) >= 1) a[1] else 0
age_min      <- if (length(a) >= 2) a[2] else 8
age_max      <- if (length(a) >= 3) a[3] else 85
min_cohort_n <- if (length(a) >= 4) a[4] else 200
tag <- if (floor_elo > 0) sprintf("_floor%d", as.integer(floor_elo)) else ""

panel <- active_panel()[!is.na(age) & between(age, age_min, age_max) & rating >= floor_elo]
panel[, cohort := birth_year]
groups <- c(all = "All", F = "Women", M = "Men")

detrend <- function(idx, eff) { r <- residuals(lm(eff ~ idx)); list(det = as.numeric(r), slope = coef(lm(eff ~ idx))[[2]]) }

fit_group <- function(s) {
  d <- if (s == "all") panel else panel[sex == s]
  # Drop sparse cohorts at the edges (they are nearly unidentified).
  cn <- d[, .N, by = cohort][N >= min_cohort_n, cohort]
  d <- d[cohort %in% cn]
  cell <- d[, .(n = .N, y = mean(rating)), by = .(age, year, cohort)]
  cell[, `:=`(A = factor(age), P = factor(year), C = factor(cohort))]

  # Nested models for the usual APC comparison table (weighted R^2 on cell means).
  mods <- list(`Age` = y ~ A, `Age + Period` = y ~ A + P, `Age + Cohort` = y ~ A + C,
               `Age + Period + Cohort` = y ~ A + P + C)
  fits <- lapply(mods, function(f) lm(f, data = cell, weights = cell$n))
  tss <- sum(cell$n * (cell$y - weighted.mean(cell$y, cell$n))^2)
  fit_tab <- data.table(group = groups[[s]], model = names(mods),
                        df = sapply(fits, function(f) f$rank),
                        rmse = sapply(fits, function(f) sqrt(sum(cell$n * residuals(f)^2) / sum(cell$n))),
                        r2 = sapply(fits, function(f) 1 - sum(cell$n * residuals(f)^2) / tss))

  # Extract APC effects (one aliased column is NA in lm -> 0), first level = reference 0.
  co <- coef(fits[[4]]); co[is.na(co)] <- 0
  eff_of <- function(pre, lev) { v <- co[paste0(pre, lev)]; v[is.na(v)] <- 0; as.numeric(v) }
  ages <- as.numeric(levels(cell$A)); yrs <- as.numeric(levels(cell$P)); cos <- as.numeric(levels(cell$C))
  ea <- eff_of("A", levels(cell$A)); ep <- eff_of("P", levels(cell$P)); ec <- eff_of("C", levels(cell$C))
  da <- detrend(ages, ea); dp <- detrend(yrs, ep); dc <- detrend(cos, ec)

  # Identified slope combinations (per year of age / calendar year / birth year).
  age_minus_coh <- da$slope - dc$slope
  net_drift     <- dp$slope + dc$slope
  # Illustrative decomposition: period linear slope = 0  ->  age slope = age_minus_coh + net_drift
  #                                                         cohort slope = net_drift.
  sa <- age_minus_coh + net_drift; sc <- net_drift
  ill <- function(idx, det, slope) det + slope * (idx - mean(idx))

  n_by <- function(v, lev) d[, .N, by = v][match(lev, get(v)), N]
  eff <- rbind(
    data.table(dim = "Age", x = ages, detrended = da$det, illustrative = ill(ages, da$det, sa), n = n_by("age", ages)),
    data.table(dim = "Period", x = yrs, detrended = dp$det, illustrative = ill(yrs, dp$det, 0), n = n_by("year", yrs)),
    data.table(dim = "Cohort", x = cos, detrended = dc$det, illustrative = ill(cos, dc$det, sc), n = n_by("cohort", cos)))
  eff[, group := groups[[s]]]
  slopes <- data.table(group = groups[[s]], age_minus_cohort_slope = age_minus_coh, net_drift = net_drift,
                       illustrative_age_slope = sa, illustrative_cohort_slope = sc)
  list(eff = eff, fit = fit_tab, slopes = slopes)
}

res <- lapply(names(groups), fit_group)
eff <- rbindlist(lapply(res, `[[`, "eff")); fit <- rbindlist(lapply(res, `[[`, "fit"))
slopes <- rbindlist(lapply(res, `[[`, "slopes"))
eff[, `:=`(dim = factor(dim, c("Age", "Period", "Cohort")), group = factor(group, groups))]
fwrite(eff, sprintf("data/apc_elo_effects%s.csv", tag))
fwrite(merge(fit, slopes, by = "group"), sprintf("data/apc_elo_fit%s.csv", tag))

cols <- scale_colour_manual(values = c(All = "grey15", Women = "#C4456B", Men = "#3B6FB6"), name = NULL)
mk <- function(v, ttl) ggplot(eff, aes(x, .data[[v]], colour = group)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_line(linewidth = 0.8) +
  facet_wrap(~dim, scales = "free_x", nrow = 1) + cols +
  labs(title = ttl, x = NULL, y = "Elo points") +
  theme(strip.text = element_text(face = "bold", size = 12))

fmt <- function(x) sprintf("%+.1f", x)
slope_txt <- paste(sprintf("%s: age - cohort slope %s, net drift (period + cohort) %s pts/yr",
                           slopes$group, fmt(slopes$age_minus_cohort_slope), fmt(slopes$net_drift)), collapse = "  |  ")
r2_txt <- paste(fit[model == "Age + Period + Cohort", sprintf("%s R2 = %.3f", group, r2)], collapse = ", ")
p <- mk("detrended", "Identified: detrended effects (curvature; linear trends removed)") /
     mk("illustrative", "Illustrative full decomposition, assuming zero linear period drift") +
  plot_annotation(
    title = sprintf("Age-period-cohort model of FIDE Elo, active players%s",
                    if (floor_elo > 0) sprintf(" rated %d+", as.integer(floor_elo)) else ""),
    subtitle = paste0(sprintf("Ages %d-%d, cohorts with >= %d player-years; weighted by players. ", age_min, age_max, min_cohort_n),
                      r2_txt, ".\n", slope_txt),
    theme = theme(plot.title = element_text(face = "bold", size = 16))) &
  theme(legend.position = "bottom")
save_plot(p, sprintf("apc_elo%s.png", tag), w = 15, h = 10)

print(fit[, .(group, model, df, rmse = round(rmse, 1), r2 = round(r2, 3))])
print(slopes[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
