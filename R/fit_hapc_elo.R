# Hierarchical age-period-cohort (HAPC) model of Elo, players rated >= floor (default 2200).
#
# Cross-classified random-effects model (Yang & Land), fitted with lme4, separately for
# All (with a sex fixed effect), Women and Men:
#   Elo_it = b0 + f(age_it) [+ b_F * female_i] + u_year + v_cohort + w_player + e_it
#   f      = natural spline of age (df_age), fixed effect
#   u_year ~ N(0, s2_P), v_cohort ~ N(0, s2_C), w_player ~ N(0, s2_I), e ~ N(0, s2_e)
# The player random intercept accounts for repeated observations of the same player
# (players are nested in birth cohorts), so age is mostly identified from within-player
# trajectories.
#
# Identification caveat. HAPC does not solve the APC identification problem. Treating period
# and cohort as random intercepts shrinks any linear trend in them toward zero, so linear
# trends end up in the fixed age curve (Bell & Jones 2014; Luo & Hodges 2016). Read the period
# and cohort effects as deviations around a flat line, and the age curve as conditional on that.
#
# Uncertainty: the age curve has 95% CIs from the fixed-effect covariance. Period and cohort
# effects are conditional modes (BLUPs) +/- 1.96 conditional SD.
#
# Output: plots/hapc_elo[_floorXXXX].png, data/hapc_elo_effects[...].csv, data/hapc_elo_variance[...].csv
# Usage: Rscript R/fit_hapc_elo.R [floor=2200] [age_min=8] [age_max=85] [df_age=6] [min_cohort_n=50]
source("R/plot_common.R")
suppressPackageStartupMessages({ library(lme4); library(splines) })
opt <- list(floor = 2200, age_min = 8, age_max = 85, df_age = 6, min_cohort_n = 50)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
tag <- sprintf("_floor%d", as.integer(opt$floor))

panel <- active_panel()[!is.na(age) & between(age, opt$age_min, opt$age_max) & rating >= opt$floor & sex %in% c("M", "F")]
panel[, `:=`(cohort = year - age, female = as.numeric(sex == "F"))]
groups <- c(all = "All", F = "Women", M = "Men")
ages <- opt$age_min:opt$age_max

fit_group <- function(s) {
  d <- if (s == "all") panel else panel[sex == s]
  d <- d[cohort %in% d[, .N, by = cohort][N >= opt$min_cohort_n, cohort]]
  basis <- ns(d$age, df = opt$df_age)
  A <- unclass(basis); attributes(A) <- list(dim = dim(A)); colnames(A) <- paste0("age", seq_len(ncol(A)))
  d <- cbind(d, A)
  fx <- paste(colnames(A), collapse = " + ")
  if (s == "all") fx <- paste(fx, "+ female")
  f <- as.formula(paste("rating ~", fx, "+ (1 | year) + (1 | cohort) + (1 | player_id)"))
  t0 <- Sys.time()
  m <- lmer(f, data = d, REML = TRUE, control = lmerControl(calc.derivs = FALSE))
  message(sprintf("%s: %s player-years, %s players, fitted in %.1f min", groups[[s]], comma(nrow(d)),
                  comma(uniqueN(d$player_id)), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  # Age curve: predicted Elo at the average period and cohort (random effects = 0);
  # for All, at the sample share of women.
  Xn <- cbind(1, predict(basis, ages)); if (s == "all") Xn <- cbind(Xn, mean(d$female))
  b <- fixef(m); V <- as.matrix(vcov(m))
  fit <- as.vector(Xn %*% b); se <- sqrt(rowSums((Xn %*% V) * Xn))
  age_eff <- data.table(dim = "Age", x = ages, est = fit, lo = fit - 1.96 * se, hi = fit + 1.96 * se)

  re <- as.data.table(ranef(m, condVar = TRUE))
  re <- re[grpvar %in% c("year", "cohort"), .(dim = fifelse(grpvar == "year", "Period", "Cohort"),
                                              x = as.numeric(as.character(grp)), est = condval,
                                              lo = condval - 1.96 * condsd, hi = condval + 1.96 * condsd)]
  # Detrend period and cohort effects: their linear trends are not identified (they trade off
  # against the age curve), so we remove them and report them separately as "drift" in % of
  # mean Elo per year. Slope from a precision-weighted regression on the BLUPs; band of the
  # detrended effect = +/- 1.96 conditional SD (slope uncertainty ignored).
  mean_elo <- mean(d$rating)
  drift <- re[, {
    sd_i <- (hi - lo) / (2 * 1.96)
    l <- lm(est ~ x, weights = 1 / sd_i^2)
    sl <- coef(l)[["x"]]; se <- sqrt(vcov(l)["x", "x"])
    .(slope = sl, slope_lo = sl - 1.96 * se, slope_hi = sl + 1.96 * se, res = list(residuals(l)), sd_i = list(sd_i))
  }, by = dim]
  for (k in seq_len(nrow(drift))) {
    i <- re$dim == drift$dim[k]
    r <- drift$res[[k]]; sdi <- drift$sd_i[[k]]
    re[i, `:=`(est = r, lo = r - 1.96 * sdi, hi = r + 1.96 * sdi)]
  }
  # Carstensen-style reparametrisation. With linear parts sP * year + sC * cohort and
  # cohort = year - age:  sP * year + sC * cohort = -sC * age + (sP + sC) * year.
  # The age curve absorbs -sC * age, so it is shown in Elo values. One drift per group:
  # d = sP + sC (SE combined assuming independence).
  sP <- drift[dim == "Period", slope]; sC <- drift[dim == "Cohort", slope]
  seP <- drift[dim == "Period", (slope_hi - slope) / 1.96]; seC <- drift[dim == "Cohort", (slope_hi - slope) / 1.96]
  shift <- sC * (ages - mean(ages))
  age_eff[, `:=`(est = est - shift, lo = lo - shift, hi = hi - shift)]
  dd <- sP + sC; se_d <- sqrt(seP^2 + seC^2)
  drift <- data.table(group = groups[[s]], drift = dd, drift_lo = dd - 1.96 * se_d, drift_hi = dd + 1.96 * se_d,
                      period_slope = sP, cohort_slope = sC, mean_elo = mean_elo)
  drift[, `:=`(pct = 100 * drift / mean_elo, pct_lo = 100 * drift_lo / mean_elo, pct_hi = 100 * drift_hi / mean_elo)]
  eff <- rbind(age_eff, re)[, group := groups[[s]]]

  vc <- as.data.table(VarCorr(m))[, .(component = fcase(grp == "player_id", "Player", grp == "cohort", "Cohort",
                                                        grp == "year", "Period", default = "Residual"), sd = sdcor, var = vcov)]
  vc[, share := var / sum(var)]
  vc[, `:=`(group = groups[[s]], player_years = nrow(d), players = uniqueN(d$player_id),
            female_coef = if (s == "all") b[["female"]] else NA_real_)]
  list(eff = eff, vc = vc, drift = drift)
}

res <- lapply(names(groups), fit_group)
eff <- rbindlist(lapply(res, `[[`, "eff")); vc <- rbindlist(lapply(res, `[[`, "vc"))
drift <- rbindlist(lapply(res, `[[`, "drift"))
fwrite(drift, sprintf("data/hapc_elo_drift%s.csv", tag))
eff[, `:=`(dim = factor(dim, c("Age", "Period", "Cohort")), group = factor(group, groups))]
fwrite(eff, sprintf("data/hapc_elo_effects%s.csv", tag))
fwrite(vc, sprintf("data/hapc_elo_variance%s.csv", tag))

pal <- c(All = "grey15", Women = "#C4456B", Men = "#3B6FB6")
panel_plot <- function(dm, ttl, ylab, zero = TRUE) {
  e <- eff[dim == dm]
  ggplot(e, aes(x, est, colour = group, fill = group)) +
    (if (zero) geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 0.8) +
    scale_colour_manual(values = pal, name = NULL, aesthetics = c("colour", "fill")) +
    labs(title = ttl, x = NULL, y = ylab)
}
vc_txt <- paste(vc[, .(txt = sprintf("%s: player %.0f%%, period %.1f%%, cohort %.1f%%, residual %.0f%%",
                                     group[1], 100 * share[component == "Player"], 100 * share[component == "Period"],
                                     100 * share[component == "Cohort"], 100 * share[component == "Residual"])),
                   by = group]$txt, collapse = "  |  ")
fem <- vc[group == "All", female_coef[1]]
drift_txt <- paste(drift[, sprintf("%s %+.3f%% [%+.3f, %+.3f]", group, pct, pct_lo, pct_hi)], collapse = "  |  ")
p <- (panel_plot("Age", "Age (Elo values)", "Elo", zero = FALSE) |
      panel_plot("Period", "Period (random intercepts, detrended)", "Elo points") |
      panel_plot("Cohort", "Cohort (random intercepts, detrended)", "Elo points")) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = sprintf("Hierarchical APC model of FIDE Elo, active players rated %d+", as.integer(opt$floor)),
    subtitle = paste0(sprintf("Elo ~ ns(age, %d) + (1|year) + (1|cohort) + (1|player); All also has a sex effect (women %+.0f). ",
                              opt$df_age, fem),
                      "Bands: 95% CI (age) and +/- 1.96 conditional SD (period, cohort).\nVariance shares - ", vc_txt,
                      "
Drift (linear period + cohort trend), % of mean Elo per year, 95% CI:  ", drift_txt),
    theme = theme(plot.title = element_text(face = "bold", size = 16))) &
  theme(legend.position = "bottom")
save_plot(p, sprintf("hapc_elo%s.png", tag), w = 16, h = 7.5)
print(vc[, .(group, component, sd = round(sd, 1), share = round(share, 3))])
print(drift[, .(group, drift = round(drift, 2), pct = round(pct, 3), pct_lo = round(pct_lo, 3), pct_hi = round(pct_hi, 3))])
