# Age-period-cohort model of Elo with natural splines and bootstrap uncertainty.
#
# Model (separately for All, Women, Men), on active player-years:
#   Elo_it = mu + a * age + p * year + f_A(age) + f_P(year) + f_C(cohort) + e_it
# where f_A, f_P, f_C are natural cubic splines (df_age, df_period, df_cohort) with their
# linear part removed. Each f is orthogonal to a straight line over its grid of single-year
# values. Since cohort = year - age, a cohort slope cannot be added: the linear trends are
# not identified separately. What is identified:
#   * f_A, f_P, f_C = detrended effects (curvature)
#   * a = age slope - cohort slope;  p = period slope + cohort slope (net drift)
# Reported Carstensen-style: age effect as Elo values, mu + a * (age - mean age) + f_A(age);
# period and cohort effects detrended; one drift p (% of mean Elo per year) per group.
# Splines smooth sharp period breaks (e.g. the 2024 rating reform) over neighbouring years.
#
# Fitted by weighted least squares on age x year cell means (weights = players).
# Uncertainty: Poisson bootstrap over players (B draws). Each player gets a random weight,
# so all of a player's years move together. This accounts for repeated observations of the
# same player. Bands are 95% percentile intervals.
#
# Selection: only rated players are observed and FIDE's floor changed over time. `floor`
# keeps ratings >= floor (2200 = consistent truncation in every year since 1971).
#
# Output: plots/apc_elo_spline[_floorXXXX].png, data/apc_elo_spline_effects[_floorXXXX].csv,
#         data/apc_elo_spline_fit[_floorXXXX].csv
# Usage: Rscript R/fit_apc_elo_spline.R [floor=2200] [age_min=8] [age_max=85] [min_cohort_n=200] [min_n=100]
#        [df_age=10] [df_period=12] [df_cohort=12] [B=200] [seed=1]
source("R/plot_common.R")
suppressPackageStartupMessages(library(splines))
opt <- list(floor = 2200, age_min = 8, age_max = 85, min_cohort_n = 200, min_n = 100,
            df_age = 10, df_period = 12, df_cohort = 12, B = 200, seed = 1)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
tag <- if (opt$floor > 0) sprintf("_floor%d", as.integer(opt$floor)) else ""
set.seed(opt$seed)

panel <- active_panel()[!is.na(age) & between(age, opt$age_min, opt$age_max) & rating >= opt$floor]
panel[, cohort := year - age]
groups <- c(all = "All", F = "Women", M = "Men")

# Spline basis on a grid of integer values with constant + linear part projected out,
# orthonormalised (SVD) so the columns are well conditioned.
nl_basis <- function(grid, df) {
  B <- unclass(ns(grid, df = df)); attributes(B) <- list(dim = dim(B))
  X <- cbind(1, grid)
  R <- B - X %*% solve(crossprod(X), crossprod(X, B))
  s <- svd(R); s$u[, s$d > 1e-8 * max(s$d), drop = FALSE]
}

fit_group <- function(s) {
  d <- if (s == "all") panel else panel[sex == s]
  d <- d[cohort %in% d[, .N, by = cohort][N >= opt$min_cohort_n, cohort]]
  # Also drop years and ages with fewer than min_n player-years (nearly unidentified, e.g. 2200+ women in the 1970s).
  d <- d[year %in% d[, .N, by = year][N >= opt$min_n, year] & age %in% d[, .N, by = age][N >= opt$min_n, age]]
  ages <- sort(unique(d$age)); yrs <- sort(unique(d$year)); cos <- sort(unique(d$cohort))
  Ua <- nl_basis(ages, opt$df_age); Up <- nl_basis(yrs, opt$df_period); Uc <- nl_basis(cos, opt$df_cohort)

  cells <- unique(d[, .(age, year, cohort)])[order(age, year)][, cell := .I]
  d <- merge(d[, .(player_id, age, year, rating)], cells, by = c("age", "year"))
  setorder(d, cell)
  d[, pid := as.integer(factor(player_id))]
  X <- cbind(1, cells$age - mean(ages), cells$year - mean(yrs),
             Ua[match(cells$age, ages), , drop = FALSE],
             Up[match(cells$year, yrs), , drop = FALSE],
             Uc[match(cells$cohort, cos), , drop = FALSE])
  ia <- 3 + seq_len(ncol(Ua)); ip <- max(ia) + seq_len(ncol(Up)); ic <- max(ip) + seq_len(ncol(Uc))

  wfit <- function(w) {
    sw <- as.vector(rowsum(w * d$rating, d$cell, reorder = TRUE))
    n  <- as.vector(rowsum(w, d$cell, reorder = TRUE))
    y <- ifelse(n > 0, sw / pmax(n, 1e-12), 0)
    list(coef = lm.wfit(X, y, n)$coefficients, y = y, n = n)
  }
  pt <- wfit(rep(1, nrow(d)))
  np <- max(d$pid)
  boot <- t(vapply(seq_len(opt$B), function(b) wfit(rpois(np, 1)[d$pid])$coef, numeric(ncol(X))))
  ok <- complete.cases(boot)   # drop draws where a sparse cohort/age got zero weight (unidentified column)
  if (any(!ok)) message(sprintf("  %s: dropped %d of %d bootstrap draws with unidentified columns", groups[[s]], sum(!ok), opt$B))
  boot <- boot[ok, , drop = FALSE]

  # Fit statistics (weighted, on cell means).
  res <- pt$y - X %*% pt$coef
  r2 <- 1 - sum(pt$n * res^2) / sum(pt$n * (pt$y - weighted.mean(pt$y, pt$n))^2)

  mean_elo <- mean(d$rating)
  n_coh <- d[, .N, by = cohort][match(cos, cohort), N]
  # Carstensen-style parametrisation:
  #   age    = Elo values: mu + a * (age - mean age) + f_A(age)  (a = age - cohort slope)
  #   period = f_P (detrended), cohort = f_C (detrended)
  #   drift  = p = period slope + cohort slope, reported once.
  quant <- function(b) {
    a <- b[2]; p <- b[3]
    fa <- as.vector(Ua %*% b[ia]); fp <- as.vector(Up %*% b[ip]); fc <- as.vector(Uc %*% b[ic])
    rel <- 100 * (fc - weighted.mean(fc, n_coh)) / mean_elo
    c(b[1] + a * (ages - mean(ages)) + fa, fp, fc, rel, a, p)
  }
  est <- quant(pt$coef)
  qb <- apply(boot, 1, quant)
  lo <- apply(qb, 1, quantile, 0.025); hi <- apply(qb, 1, quantile, 0.975)

  na <- length(ages); npd <- length(yrs); nc <- length(cos)
  key <- data.table(dim = rep(c("Age", "Period", "Cohort"), c(na, npd, nc)), x = c(ages, yrs, cos))
  k <- nrow(key)
  eff <- cbind(key, value = est[1:k], lo = lo[1:k], hi = hi[1:k])
  eff[dim == "Cohort", `:=`(rel_pct = est[k + 1:nc], rel_lo = lo[k + 1:nc], rel_hi = hi[k + 1:nc],
                            n = n_coh, mean_elo = mean_elo)]
  eff[, group := groups[[s]]]
  j <- k + nc
  fit <- data.table(group = groups[[s]], players = np, player_years = nrow(d), cells = nrow(cells), r2 = r2,
                    mean_elo = mean_elo,
                    age_minus_cohort_slope = est[j + 1], amc_lo = lo[j + 1], amc_hi = hi[j + 1],
                    net_drift = est[j + 2], drift_lo = lo[j + 2], drift_hi = hi[j + 2])
  fit[, `:=`(net_drift_pct = 100 * net_drift / mean_elo, drift_pct_lo = 100 * drift_lo / mean_elo, drift_pct_hi = 100 * drift_hi / mean_elo,
             amc_pct = 100 * age_minus_cohort_slope / mean_elo, amc_pct_lo = 100 * amc_lo / mean_elo, amc_pct_hi = 100 * amc_hi / mean_elo)]
  message(sprintf("%s: %s players, %s player-years, R2 = %.3f", groups[[s]], comma(np), comma(nrow(d)), r2))
  list(eff = eff, fit = fit)
}

res <- lapply(names(groups), fit_group)
eff <- rbindlist(lapply(res, `[[`, "eff"), fill = TRUE); fit <- rbindlist(lapply(res, `[[`, "fit"))
eff[, `:=`(dim = factor(dim, c("Age", "Period", "Cohort")), group = factor(group, groups))]
fwrite(eff, sprintf("data/apc_elo_spline_effects%s.csv", tag))
fwrite(fit, sprintf("data/apc_elo_spline_fit%s.csv", tag))

pal <- c(All = "grey15", Women = "#C4456B", Men = "#3B6FB6")
mk <- function(dm, ttl, ylab, zero = TRUE) ggplot(eff[dim == dm], aes(x, value, colour = group, fill = group)) +
  (if (zero) geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = pal, name = NULL, aesthetics = c("colour", "fill")) +
  labs(title = ttl, x = NULL, y = ylab)

ci <- function(e, l, h) sprintf("%+.3f%% [%+.3f, %+.3f]", e, l, h)
slope_txt <- paste0("Drift (linear period + cohort trend), % of mean Elo per year, 95% CI:  ",
                    paste(fit[, sprintf("%s %s", group, ci(net_drift_pct, drift_pct_lo, drift_pct_hi))], collapse = "  |  "))
p <- (mk("Age", "Age (Elo values)", "Elo", zero = FALSE) |
      mk("Period", "Period (detrended)", "Elo points") |
      mk("Cohort", "Cohort (detrended)", "Elo points")) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = sprintf("Age-period-cohort spline model of FIDE Elo, active players%s",
                    if (opt$floor > 0) sprintf(" rated %d+", as.integer(opt$floor)) else ""),
    subtitle = paste0(sprintf("Natural splines (df: age %d, period %d, cohort %d); ages %d-%d; cohorts with >= %d player-years. ",
                              opt$df_age, opt$df_period, opt$df_cohort, opt$age_min, opt$age_max, opt$min_cohort_n),
                      sprintf("Bands: 95%% player bootstrap (B = %d). ", opt$B),
                      paste(fit[, sprintf("%s R2 = %.3f", group, r2)], collapse = ", "), ".\n", slope_txt),
    theme = theme(plot.title = element_text(face = "bold", size = 16))) &
  theme(legend.position = "bottom")
save_plot(p, sprintf("apc_elo_spline%s.png", tag), w = 16, h = 6.5)
print(fit[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
