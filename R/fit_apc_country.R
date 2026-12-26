# Age-period-cohort models fitted separately by country, for the federations with the most players.
#
# Two models per country, both on active players rated >= floor (default 2200) from year_min (1971,
# when the 2200 floor becomes consistent), sexes pooled:
#   1. Mean Elo (as R/fit_apc_elo_spline.R):
#        Elo_it = mu + a * age + p * year + f_A(age) + f_P(year) + f_C(cohort) + e_it
#      weighted least squares on age x year cell means.
#   2. Rate (as R/fit_apc_rate_spline.R): Poisson model of the number of players per population,
#        log mu = log E_c(a, t) + b0 + a1 * age + d * year + f_A + f_P + f_C
#      with E_c = the country's own population by single age and year (WPP 2024).
# f_A, f_P, f_C = natural splines with their linear parts removed. The linear age, period and
# cohort slopes are not separable; the drift = period slope + cohort slope is reported.
# Uncertainty: Poisson bootstrap over players; 95% percentile bands.
#
# Country = the player's current federation (FIDE register), applied to the whole career, so
# Soviet-era players now under RUS count as RUS, etc. (see docs/S1_data_and_players.html, section 10).
# Splines are stiffer than in the pooled models (smaller samples per country).
#
# Output: data/apc_country_effects_floorXXXX.csv, data/apc_country_fit_floorXXXX.csv;
#         plot via R/plot_apc_country.R
# Usage: Rscript R/fit_apc_country.R [feds=RUS,GER,IND,ESP,FRA] [floor=2200] [year_min=1971]
#        [age_min=8] [age_max=85] [min_cohort_n=50] [min_n=50] [df_age=8] [df_period=10] [df_cohort=10]
#        [B=200] [seed=1]
source("R/plot_common.R"); source("R/apc_common.R")
opt <- list(floor = 2200, year_min = 1971, age_min = 8, age_max = 85, min_cohort_n = 50, min_n = 50,
            df_age = 8, df_period = 10, df_cohort = 10, B = 200, seed = 1)
feds <- c("RUS", "GER", "IND", "ESP", "FRA")
for (x in commandArgs(TRUE)) {
  if (startsWith(x, "feds=")) feds <- strsplit(sub("feds=", "", x), ",")[[1]]
  else opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
}
tag <- sprintf("_floor%d", as.integer(opt$floor))
set.seed(opt$seed)

panel <- active_panel()[!is.na(age) & between(age, opt$age_min, opt$age_max) & rating >= opt$floor &
                          year >= opt$year_min & federation %in% feds,
                        .(player_id, federation, sex, age, year, rating = as.numeric(rating))]
panel[, cohort := year - age]

# Restrict to well-populated cohorts, years and ages; build the spline design on the cell grid.
design <- function(grid) {
  ages <- sort(unique(grid$age)); yrs <- sort(unique(grid$year)); cos <- sort(unique(grid$cohort))
  Ua <- nl_basis(ages, opt$df_age); Up <- nl_basis(yrs, opt$df_period); Uc <- nl_basis(cos, opt$df_cohort)
  X <- cbind(1, grid$age - mean(ages), grid$year - mean(yrs),
             Ua[match(grid$age, ages), , drop = FALSE], Up[match(grid$year, yrs), , drop = FALSE],
             Uc[match(grid$cohort, cos), , drop = FALSE])
  ia <- 3 + seq_len(ncol(Ua)); ip <- max(ia) + seq_len(ncol(Up)); ic <- max(ip) + seq_len(ncol(Uc))
  list(X = X, ages = ages, yrs = yrs, cos = cos, Ua = Ua, Up = Up, Uc = Uc, ia = ia, ip = ip, ic = ic)
}
summarise_boot <- function(est, boot, quant, D, key_extra = NULL) {
  qb <- apply(boot[complete.cases(boot), , drop = FALSE], 1, quant)
  lo <- apply(qb, 1, quantile, 0.025); hi <- apply(qb, 1, quantile, 0.975)
  key <- data.table(dim = rep(c("Age", "Period", "Cohort"), c(length(D$ages), length(D$yrs), length(D$cos))),
                    x = c(D$ages, D$yrs, D$cos))
  k <- nrow(key)
  list(eff = cbind(key, value = est[1:k], lo = lo[1:k], hi = hi[1:k]),
       drift = c(est[k + 1], lo[k + 1], hi[k + 1]), draws = sum(complete.cases(boot)))
}

fit_elo <- function(d) {
  d <- d[cohort %in% d[, .N, by = cohort][N >= opt$min_cohort_n, cohort]]
  d <- d[year %in% d[, .N, by = year][N >= opt$min_n, year] & age %in% d[, .N, by = age][N >= opt$min_n, age]]
  cells <- unique(d[, .(age, year, cohort)])[order(age, year)][, cell := .I]
  d <- merge(d[, .(player_id, age, year, rating)], cells, by = c("age", "year"))
  d[, pid := as.integer(factor(player_id))]
  D <- design(cells)
  wfit <- function(w) {
    n <- as.vector(rowsum(w, d$cell, reorder = TRUE)); sw <- as.vector(rowsum(w * d$rating, d$cell, reorder = TRUE))
    y <- ifelse(n > 0, sw / pmax(n, 1e-12), 0)
    list(coef = lm.wfit(D$X, y, n)$coefficients, y = y, n = n)
  }
  pt <- wfit(rep(1, nrow(d)))
  np <- max(d$pid)
  boot <- t(vapply(seq_len(opt$B), function(b) wfit(rpois(np, 1)[d$pid])$coef, numeric(ncol(D$X))))
  res <- pt$y - D$X %*% pt$coef
  r2 <- 1 - sum(pt$n * res^2) / sum(pt$n * (pt$y - weighted.mean(pt$y, pt$n))^2)
  mean_elo <- mean(d$rating)
  # Age in Elo values (at average period and cohort); period, cohort detrended in Elo points;
  # drift as % of mean Elo per year.
  quant <- function(b) c(b[1] + b[2] * (D$ages - mean(D$ages)) + D$Ua %*% b[D$ia],
                         D$Up %*% b[D$ip], D$Uc %*% b[D$ic], 100 * b[3] / mean_elo)
  s <- summarise_boot(quant(pt$coef), boot, quant, D)
  list(eff = s$eff, fit = data.table(players = np, player_years = nrow(d), fit_stat = r2, mean_elo = mean_elo,
                                     drift = s$drift[1], drift_lo = s$drift[2], drift_hi = s$drift[3], boot_draws = s$draws))
}

fit_rate <- function(d, iso3) {
  E <- player_weighted_exposure(rep(iso3, nrow(d)), "all", opt$age_min:opt$age_max, sort(unique(d$year)))$E
  grid <- CJ(age = opt$age_min:opt$age_max, year = sort(unique(d$year)))[, cohort := year - age]
  keep_a <- range(d[, .N, by = age][N >= opt$min_n, age])
  keep_y <- range(d[, .N, by = year][N >= opt$min_n, year])   # e.g. India: almost no 2200+ players before the 1990s
  grid <- grid[between(age, keep_a[1], keep_a[2]) & between(year, keep_y[1], keep_y[2]) &
                 cohort %in% d[, .N, by = cohort][N >= opt$min_cohort_n, cohort]]
  grid <- merge(grid, E, by = c("year", "age"))
  setorder(grid, age, year); grid[, cell := .I]
  d <- merge(d[, .(player_id, age, year)], grid[, .(age, year, cell)], by = c("age", "year"))
  d[, pid := as.integer(factor(player_id))]
  D <- design(grid); off <- log(grid$E)
  counts <- function(w) { y <- numeric(nrow(grid)); r <- rowsum(w, d$cell); y[as.integer(rownames(r))] <- r[, 1]; y }
  pfit <- function(y, start = NULL) glm.fit(D$X, y, offset = off, family = poisson(), start = start,
                                            control = glm.control(maxit = 50))$coefficients
  y0 <- counts(rep(1, nrow(d))); b0 <- pfit(y0)
  np <- max(d$pid)
  boot <- t(vapply(seq_len(opt$B), function(b) pfit(counts(rpois(np, 1)[d$pid]), start = b0), numeric(ncol(D$X))))
  mu <- exp(off + D$X %*% b0)
  dev <- function(m) 2 * sum(ifelse(y0 > 0, y0 * log(y0 / m), 0) - (y0 - m))
  dexp <- 1 - dev(mu) / dev(sum(y0) / sum(grid$E) * grid$E)
  # Age = players per million (at average period and cohort); period, cohort = detrended rate ratios;
  # drift in % per year.
  quant <- function(b) c(1e6 * exp(b[1] + b[2] * (D$ages - mean(D$ages)) + D$Ua %*% b[D$ia]),
                         exp(D$Up %*% b[D$ip]), exp(D$Uc %*% b[D$ic]), 100 * (exp(b[3]) - 1))
  s <- summarise_boot(quant(b0), boot, quant, D)
  list(eff = s$eff, fit = data.table(players = np, player_years = nrow(d), fit_stat = dexp, mean_elo = NA_real_,
                                     drift = s$drift[1], drift_lo = s$drift[2], drift_hi = s$drift[3], boot_draws = s$draws))
}

res <- list()
for (f in feds) {
  d <- panel[federation == f]
  iso3 <- fed_iso3(f)
  for (m in c("elo", "rate")) {
    r <- if (m == "elo") fit_elo(d) else fit_rate(d, iso3)
    r$eff[, `:=`(federation = f, model = m)]; r$fit[, `:=`(federation = f, model = m)]
    res[[paste(f, m)]] <- r
    message(sprintf("%s %-4s: %s players, %s player-years, %s = %.3f, drift %+.3f%%/yr [%+.3f, %+.3f]",
                    f, m, comma(r$fit$players), comma(r$fit$player_years), if (m == "elo") "R2" else "dev. expl.",
                    r$fit$fit_stat, r$fit$drift, r$fit$drift_lo, r$fit$drift_hi))
  }
}
eff <- rbindlist(lapply(res, `[[`, "eff")); fit <- rbindlist(lapply(res, `[[`, "fit"))
setcolorder(fit, c("federation", "model"))
fwrite(eff, sprintf("data/apc_country_effects%s.csv", tag))
fwrite(fit, sprintf("data/apc_country_fit%s.csv", tag))
print(fit[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
system2(file.path(R.home("bin"), "Rscript"), c("R/plot_apc_country.R", sprintf("floor=%d", as.integer(opt$floor))))
