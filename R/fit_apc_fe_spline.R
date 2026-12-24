# Within-player model of Elo: player fixed effects + spline age and period effects.
#
#   rating_it = alpha_i + b * (age_it - mean age) + f_A(age_it) + f_P(year_t) + e_it
# alpha_i absorbs everything constant for a player (talent, cohort, country, sex), so the age
# and period curves come only from changes within each player's career: who enters or leaves
# the lists does not shift them (except through dropout, see below).
# Within a player, age and year rise together, so only the sum of the linear age and period
# slopes is identified (b). It is shown in the age curve, i.e. assuming no linear rating
# inflation/deflation over the window; f_A, f_P = natural splines with linear parts removed.
# Cohort effects are not estimated: they are absorbed by alpha_i.
#
# Sample: all active players (any rating) in years >= year_min (default 2005, when the lists
# reach down to ~1600 and below; earlier floors of 2000-2200 would truncate careers). The March
# 2024 reform (ratings below 2000 raised by 0.4 * (2000 - R)) is undone for years >= 2025:
# R = (R' - 800) / 0.6 when R' < 2000. Players with one year only carry no information.
# Caveat: players who decline more tend to stop playing, so late-career decline may be understated.
# Uncertainty: Poisson bootstrap over players; 95% bands.
# Age curve shown relative to age 30 (the level is absorbed by alpha_i).
#
# Output: data/apc_fe_effects.csv, data/apc_fe_fit.csv; plots via R/plot_apc_fe.R
# Usage: Rscript R/fit_apc_fe_spline.R [year_min=2005] [age_min=8] [age_max=85] [min_n=100]
#        [df_age=10] [df_period=8] [df_women=6] [B=200] [seed=1] [min_mean=0]
# min_mean=2000: keep only players whose average rating over the window is >= 2000 (strong players;
# outputs get the suffix _mean2000). Selecting on the average rating slightly favours players who rose.
source("R/plot_common.R"); source("R/apc_common.R")
opt <- list(year_min = 2005, age_min = 8, age_max = 85, min_n = 100, df_age = 10, df_period = 8,
            df_women = 6, B = 200, seed = 1, min_mean = 0)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
set.seed(opt$seed)
tag <- paste0(tc_tag, if (opt$min_mean > 0) sprintf("_mean%d", as.integer(opt$min_mean)))

panel <- active_panel()[!is.na(age) & between(age, opt$age_min, opt$age_max) & year >= opt$year_min &
                          sex %in% c("M", "F"), .(player_id, sex, age, year, rating = as.numeric(rating))]
panel[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]   # undo the 2024 reform
if (opt$min_mean > 0) panel <- panel[player_id %in% panel[, mean(rating), by = player_id][V1 >= opt$min_mean, player_id]]
groups <- c(all = "All", F = "Women", M = "Men")

fit_group <- function(s) {
  d <- if (s == "all") copy(panel) else panel[sex == s]
  ok_a <- range(d[, .N, by = age][N >= opt$min_n, age]); d <- d[between(age, ok_a[1], ok_a[2])]
  d <- d[player_id %in% d[, .N, by = player_id][N >= 2, player_id]]
  d[, pid := as.integer(factor(player_id))]
  ages <- sort(unique(d$age)); yrs <- sort(unique(d$year))
  dfa <- if (s == "F") opt$df_women else opt$df_age
  dfp <- min(if (s == "F") opt$df_women else opt$df_period, length(yrs) - 2)
  Ua <- nl_basis(ages, dfa); Up <- nl_basis(yrs, dfp)
  X <- cbind(d$age - mean(ages), Ua[match(d$age, ages), , drop = FALSE], Up[match(d$year, yrs), , drop = FALSE])
  ia <- 1 + seq_len(ncol(Ua)); ip <- max(ia) + seq_len(ncol(Up))
  # Within-player demeaning.
  ni <- tabulate(d$pid)
  Xt <- X - (rowsum(X, d$pid) / ni)[d$pid, , drop = FALSE]
  yt <- d$rating - (rowsum(d$rating, d$pid)[, 1] / ni)[d$pid]
  solve_w <- function(w) { wr <- w[d$pid]; solve(crossprod(Xt * wr, Xt), crossprod(Xt * wr, yt))[, 1] }
  b0 <- solve_w(rep(1, max(d$pid)))
  r2w <- 1 - sum((yt - Xt %*% b0)^2) / sum(yt^2)
  boot <- t(vapply(seq_len(opt$B), function(b) solve_w(rpois(max(d$pid), 1)), numeric(ncol(X))))

  a30 <- which.min(abs(ages - 30))
  quant <- function(b) {
    ac <- b[1] * (ages - mean(ages)) + as.vector(Ua %*% b[ia])
    c(ac - ac[a30], as.vector(Up %*% b[ip]), b[1])
  }
  est <- quant(b0); qb <- apply(boot, 1, quant)
  lo <- apply(qb, 1, quantile, 0.025); hi <- apply(qb, 1, quantile, 0.975)
  key <- data.table(dim = rep(c("Age", "Period"), c(length(ages), length(yrs))), x = c(ages, yrs))
  n <- nrow(key)
  eff <- cbind(key, value = est[1:n], lo = lo[1:n], hi = hi[1:n])[, group := groups[[s]]]
  fit <- data.table(group = groups[[s]], players = max(d$pid), player_years = nrow(d), within_r2 = r2w,
                    slope = est[n + 1], slope_lo = lo[n + 1], slope_hi = hi[n + 1],
                    years = sprintf("%d-%d", min(yrs), max(yrs)), df = sprintf("%d/%d", dfa, dfp))
  message(sprintf("%s: %s players, %s player-years, within R2 %.3f, linear age+period slope %+.2f Elo/yr [%+.2f, %+.2f]",
                  groups[[s]], comma(max(d$pid)), comma(nrow(d)), r2w, est[n + 1], lo[n + 1], hi[n + 1]))
  list(eff = eff, fit = fit)
}

res <- lapply(names(groups), fit_group)
fwrite(rbindlist(lapply(res, `[[`, "eff")), sprintf("data/apc_fe_effects%s.csv", tag))
fwrite(rbindlist(lapply(res, `[[`, "fit")), sprintf("data/apc_fe_fit%s.csv", tag))
system2(file.path(R.home("bin"), "Rscript"), c("R/plot_apc_fe.R", sprintf("min_mean=%d", as.integer(opt$min_mean))))
