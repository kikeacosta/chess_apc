# Age-period-cohort model of the Elo of the player at a FIXED POPULATION RANK: in each sex, age
# and year, the rating of the k-th best active player, with k = q * E(a, t) / 1e6 and E the
# player-weighted population (WPP 2024, R/apc_common.R). E.g. q = 0.2 means "the best player
# per 5 million men of that age". This measures how strong the top of each age group is,
# per head of population, so it does not depend on how many people are rated or on the
# rating floor (cells where the k-th player would be below `floor` are dropped as censored).
#
#   Elo_k(a, t) = b0 + a1 * (age - mean age) + d * (year - mean year) + f_A(age) + f_P(year) + f_C(cohort) + e
# Natural splines with linear parts removed; a1 = age - cohort slope, d = period + cohort slope
# (drift, not separable). Fitted by least squares over age x year cells (equal weights).
# Uncertainty: Poisson bootstrap over players (all of a player's years move together); the k-th
# player is recomputed from the reweighted players in each draw; 95% bands.
# Output (same layout as R/fit_apc_elo_spline.R, drawn by R/plot_apc_models.R model=toprank):
#   data/apc_toprank_effects.csv, data/apc_toprank_fit.csv, data/apc_toprank_cells.csv
# Usage: Rscript R/fit_apc_toprank_spline.R [q_all=0.2] [q_men=0.2] [q_women=0.1] [floor=2200]
#        [year_min=1971] [age_min=8] [age_max=85] [min_cells=10] [df_age=10] [df_period=12]
#        [df_cohort=12] [df_women=6] [B=200] [seed=1]
# Robustness options (results go to files with _<tag> appended, no plots):
#   smooth=1    outcome = mean rating over ranks k..2k instead of the single k-th player
#   inactive=1  include players flagged inactive (still on the list) in the ranking
#   wyear=1     country weights from each year's player-years instead of fixed shares
#   tag=<name>  suffix for the output files
source("R/plot_common.R"); source("R/apc_common.R")
opt <- list(q_all = 0.2, q_men = 0.2, q_women = 0.1, floor = 2200, year_min = 1971, age_min = 8, age_max = 85,
            min_cells = 10, df_age = 10, df_period = 12, df_cohort = 12, df_women = 6, B = 200, seed = 1,
            smooth = 0, inactive = 0, wyear = 0)
tag <- ""
for (x in commandArgs(TRUE)) {
  if (startsWith(x, "tag=")) tag <- paste0("_", sub("tag=", "", x)) else opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
}
set.seed(opt$seed)

src <- if (opt$inactive == 1) {
  merge(load_tbl("ratings_yearly"), load_tbl("players")[, .(player_id, sex, birth_year)], by = "player_id")[, age := year - birth_year]
} else active_panel()
panel <- src[!is.na(age) & between(age, opt$age_min, opt$age_max) & rating >= opt$floor &
               year >= opt$year_min & sex %in% c("M", "F")]
rm(src)
panel[, `:=`(cohort = year - age, iso3 = fed_iso3(fed))]
groups <- c(all = "All", F = "Women", M = "Men")
qs <- c(all = opt$q_all, F = opt$q_women, M = opt$q_men)

fit_group <- function(s) {
  d <- if (s == "all") panel else panel[sex == s]
  ex <- player_weighted_exposure(d$iso3, s, opt$age_min:opt$age_max, sort(unique(d$year)),
                                 year_of = if (opt$wyear == 1) d$year else NULL)
  grid <- ex$E[, k := qs[[s]] * E / 1e6]
  cnt <- d[, .N, by = .(age, year)]
  need <- if (opt$smooth == 1) 2 else 1
  grid <- merge(grid, cnt, by = c("age", "year"))[k >= 1 & N >= need * k]   # uncensored cells only
  grid[, cohort := year - age]
  # Keep ages and cohorts with enough cells to estimate their effects.
  grid <- grid[age %in% grid[, .N, by = age][N >= opt$min_cells, age]]
  grid <- grid[cohort %in% grid[, .N, by = cohort][N >= opt$min_cells, cohort]]
  setorder(grid, age, year); grid[, cell := .I]

  d <- merge(d[, .(player_id, age, year, rating)], grid[, .(age, year, cell, k)], by = c("age", "year"))
  d[, pid := as.integer(factor(player_id))]
  setorder(d, cell, -rating)
  # Rating of the k-th best player per cell given player weights w (NA if the cell's weight < k).
  # With smooth=1: weighted mean rating over ranks k..2k (each player covers ranks (cw - w, cw]).
  kth <- function(w) {
    d[, `:=`(wi = w[pid], cw = cumsum(w[pid])), by = cell]
    r <- if (opt$smooth == 1) {
      d[, ov := pmax(0, pmin(cw, 2 * k) - pmax(cw - wi, k))]
      d[, .(elo = if (max(cw) >= 2 * k[1]) sum(ov * rating) / sum(ov) else NA_real_), by = cell]
    } else d[cw >= k, .(elo = rating[1]), by = cell]
    y <- rep(NA_real_, nrow(grid)); y[r$cell] <- r$elo; y
  }

  ages <- sort(unique(grid$age)); yrs <- sort(unique(grid$year)); cos <- sort(unique(grid$cohort))
  dfs <- if (s == "F") rep(opt$df_women, 3) else c(opt$df_age, opt$df_period, opt$df_cohort)
  Ua <- nl_basis(ages, dfs[1]); Up <- nl_basis(yrs, dfs[2]); Uc <- nl_basis(cos, dfs[3])
  X <- cbind(1, grid$age - mean(ages), grid$year - mean(yrs),
             Ua[match(grid$age, ages), , drop = FALSE], Up[match(grid$year, yrs), , drop = FALSE],
             Uc[match(grid$cohort, cos), , drop = FALSE])
  ia <- 3 + seq_len(ncol(Ua)); ip <- max(ia) + seq_len(ncol(Up)); ic <- max(ip) + seq_len(ncol(Uc))
  lsfit_y <- function(y) { ok <- !is.na(y); lm.fit(X[ok, , drop = FALSE], y[ok])$coefficients }

  np <- max(d$pid)
  y0 <- kth(rep(1, np)); grid[, elo := y0]
  b0 <- lsfit_y(y0)
  boot <- t(vapply(seq_len(opt$B), function(b) lsfit_y(kth(rpois(np, 1))), numeric(ncol(X))))
  boot <- boot[complete.cases(boot), , drop = FALSE]
  r2 <- 1 - sum((y0 - X %*% b0)^2) / sum((y0 - mean(y0))^2)
  mean_elo <- mean(y0)

  quant <- function(b) {
    fa <- as.vector(Ua %*% b[ia]); fp <- as.vector(Up %*% b[ip]); fc <- as.vector(Uc %*% b[ic])
    c(b[1] + b[2] * (ages - mean(ages)) + fa, fp, fc, 100 * b[3] / mean_elo, b[3])
  }
  est <- quant(b0); qb <- apply(boot, 1, quant)
  lo <- apply(qb, 1, quantile, 0.025); hi <- apply(qb, 1, quantile, 0.975)
  key <- data.table(dim = rep(c("Age", "Period", "Cohort"), c(length(ages), length(yrs), length(cos))),
                    x = c(ages, yrs, cos))
  n <- nrow(key)
  eff <- cbind(key, value = est[1:n], lo = lo[1:n], hi = hi[1:n])[, group := groups[[s]]]
  fit <- data.table(group = groups[[s]], q_per_million = qs[[s]], players = np, cells = nrow(grid),
                    mean_elo = mean_elo, r2 = r2,
                    net_drift_pct = est[n + 1], drift_pct_lo = lo[n + 1], drift_pct_hi = hi[n + 1],
                    drift_elo = est[n + 2], drift_elo_lo = lo[n + 2], drift_elo_hi = hi[n + 2],
                    boot_draws = nrow(boot), df = paste(dfs, collapse = "/"))
  message(sprintf("%s: best %g per million; %d cells, ages %d-%d, years %d-%d; R2 %.3f; drift %+.2f Elo/yr [%+.2f, %+.2f] = %+.3f%%/yr",
                  groups[[s]], qs[[s]], nrow(grid), min(ages), max(ages), min(yrs), max(yrs), r2,
                  est[n + 2], lo[n + 2], hi[n + 2], est[n + 1]))
  list(eff = eff, fit = fit, cells = grid[, .(group = groups[[s]], age, year, cohort, E, k, n_2200 = N, elo)])
}

res <- lapply(names(groups), fit_group)
fwrite(rbindlist(lapply(res, `[[`, "eff")), sprintf("data/apc_toprank_effects%s.csv", tag))
fwrite(rbindlist(lapply(res, `[[`, "fit")), sprintf("data/apc_toprank_fit%s.csv", tag))
fwrite(rbindlist(lapply(res, `[[`, "cells")), sprintf("data/apc_toprank_cells%s.csv", tag))
if (tag == "") system2(file.path(R.home("bin"), "Rscript"), c("R/plot_apc_models.R", "model=toprank"))
