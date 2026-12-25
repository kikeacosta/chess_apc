# Move-quality panel: how precisely would each sampling option measure ageing?
#
# Usage: Rscript R/mq_panel_design.R [root=.] [workers=4]
# Draws each candidate sample from the real TWIC classical games (2012-2026) and
# computes the standard errors it would give, before any engine time is spent.
# No engine results are used, only the noise levels measured in the pilot.
# Writes intermediate/mq_design_options.csv and intermediate/mq_design_supply.csv.
#
# Precision model, on a player's mean loss per season (points per 100 moves):
#   loss_it = player_i + year_t + sum_b s_b * x_b(age_it) + walk_it + noise_it
# x_b = years lived inside age band b (40s, 50s, 60s, 70+). Ages 25-39 are the
# reference: s_b is the extra annual loss compared with players of 25-39, which is
# identified even with free year effects. A second fit adds k_b * cohort_i * x_b(age_it),
# the change in s_b per decade of birth. Rating drift is a third fit: loss at a fixed Elo
# on calendar year, with its trend (is the drift itself changing?) as a quadratic term.
suppressPackageStartupMessages({ library(data.table); library(arrow); library(parallel) })
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
workers <- if (length(a) >= 2) as.integer(a[2]) else 4L
setDTthreads(2)

# From the pilot (R/mq_pilot_compare.R) and 8,518 Lichess-evaluated games of Nov 2026.
P <- list(sd_game = 1.1,        # between a player's games, points per 100 moves
          per_elo = 0.0018,     # loss per Elo point (0.18 per 100 Elo)
          walk_elo = 20,        # yearly random change in true strength, Elo
          sd_level = 0.10,      # lasting differences between players of equal Elo
          sd_season = 0.07)     # a season's strength not captured by Elo (about 40 Elo)

source("R/mq_panel_frame.R")
supply <- merge(p[, .(player_games = .N, players = uniqueN(id)), keyby = .(band = bands(age))],
                q[, .(panel_players = uniqueN(id), panel_seasons = .N, panel_games_cap10 = sum(pmin(n, 10L)), panel_elo = round(mean(elo))),
                  keyby = .(band = bands(age))], all.x = TRUE)
fwrite(supply, "intermediate/mq_design_supply.csv")
cat(sprintf("%d eligible games, %d qualifying players\n", nrow(g), nrow(players))); print(supply)

B <- 1e5
opts <- list(
  "Random games"                              = u[game_id %in% g$game_id][order(u), head(game_id, B)],
  "Panel, same share of all ages, 10 games"   = panel(f(1, 1, 1, 1, 1), B),
  "Panel, 50+ first, 6 games"                 = panel(mix, B, "c6"),
  "Panel, 50+ first, 10 games"                = panel(mix, B),
  "Panel, 50+ first, 20 games"                = panel(mix, B, "c20"),
  "Panel, 50+ first, 10 games, every 2nd year" = panel(mix, B, "c10e"),
  "Panel, 50+ first, larger reference group"  = panel(f(.5, .3, .6, 1, 1), B),
  "Panel, only 60+ favoured"                  = panel(f(.1, .1, .2, 1, 1), B),
  "Recommended mix, 50k games"                = panel(mix, 5e4),
  "Recommended mix, 200k games"               = panel(mix, 2e5),
  "Recommended mix, 300k games"               = panel(mix, 3e5),
  "Recommended mix, 400k games"               = panel(mix, 4e5))

precision <- function(d, P) {               # d: id, year, n, age, by, elo
  d <- d[order(d$id, d$year), ]
  xb <- cbind(pmin(pmax(d$age - 40, 0), 10), pmin(pmax(d$age - 50, 0), 10), pmin(pmax(d$age - 60, 0), 10), pmax(d$age - 70, 0))
  co <- (d$by - 1960) / 10; yr <- (d$year - 2019) / 10; el <- (d$elo - 2200) / 100
  Y <- outer(d$year, sort(unique(d$year))[-1], "==") * 1
  X1 <- cbind(xb, Y); X2 <- cbind(xb, xb * co, Y); X3 <- cbind(1, yr, yr^2, el, el^2)
  I1 <- matrix(0, ncol(X1), ncol(X1)); I2 <- matrix(0, ncol(X2), ncol(X2)); I3 <- matrix(0, 5, 5)
  for (i in split(seq_len(nrow(d)), d$id)) {
    t <- d$year[i]; m <- length(i); N <- diag(P$sd_game^2 / d$n[i], m)
    if (m > 1) {
      V <- solve((P$walk_elo * P$per_elo)^2 * outer(t - 2012, t - 2012, pmin) + N + 1e4)
      A <- X1[i, , drop = FALSE]; I1 <- I1 + crossprod(A, V %*% A)
      A <- X2[i, , drop = FALSE]; I2 <- I2 + crossprod(A, V %*% A)
    }
    A <- X3[i, , drop = FALSE]; I3 <- I3 + crossprod(A, solve(N + P$sd_level^2 + diag(P$sd_season^2, m), A))
  }
  se <- function(V, on, off = NULL) { w <- numeric(ncol(V)); w[on] <- 1; w[off] <- -1; sqrt(sum(w * (V %*% w))) }
  V1 <- solve(I1); V2 <- solve(I2); V3 <- solve(I3)
  # Smallest true difference found with 80% power at the 5% level, in Elo per year.
  # drift = Elo per decade; drift_trend = change in Elo per year of drift, per decade.
  x <- c(decline_40s = se(V1, 1), decline_50s = se(V1, 2), decline_60s = se(V1, 3), decline_70s = se(V1, 4),
         accel_60s_40s = se(V1, 3, 1), cohort_60s = se(V2, 7, 5), cohort_70s = se(V2, 8, 5),
         drift = se(V3, 2), drift_trend = se(V3, 3) * 2 / 10) / P$per_elo * 2.8
  round(x, 2)
}
sets <- lapply(opts, function(ids) as.data.frame(p[age >= 25 & game_id %in% ids, .(n = .N, age = age[1], by = by[1], elo = mean(elo)), by = .(id, year)]))
cl <- makeCluster(min(workers, length(sets))); res <- parLapplyLB(cl, sets, precision, P = P); 
out <- rbindlist(Map(function(nm, ids, d, r) {
  k <- p[game_id %in% ids]
  cbind(data.table(option = nm, games = length(ids), players_25plus = uniqueN(d$id), player_games_50plus = k[age >= 50, .N],
                   players_60plus_3seasons = as.data.table(d)[age >= 60, .N, by = id][N >= 3, .N]), as.data.table(as.list(r)))
}, names(opts), opts, sets, res))
print(out); fwrite(out, "intermediate/mq_design_options.csv")

# How much the answer depends on the assumed noise, for the 200k-game sample.
alt <- list(base = P, noisier_games = modifyList(P, list(sd_game = 1.4)), quieter_games = modifyList(P, list(sd_game = 0.9)),
            walk_35_elo = modifyList(P, list(walk_elo = 35)), flatter_elo_slope = modifyList(P, list(per_elo = 0.0014)))
s <- parLapplyLB(cl, alt, function(P, d, fn) fn(d, P), d = sets[["Recommended mix, 200k games"]], fn = precision); stopCluster(cl)
s <- cbind(assumption = names(alt), rbindlist(lapply(s, function(x) as.data.table(as.list(x)))))
print(s); fwrite(s, "intermediate/mq_design_sensitivity.csv")

# Who is in the 200k-game sample.
ids <- opts[["Recommended mix, 200k games"]]
k <- p[game_id %in% ids & age >= 25]; k[, season_n := .N, by = .(id, year)]
z <- k[season_n >= 5, .(seasons = uniqueN(year), span = max(year) - min(year)), by = id][seasons >= 3 & span >= 3, id]
comp <- k[, .(player_games = .N, players = uniqueN(id), panel_players = uniqueN(id[id %in% z]), elo = round(mean(elo)),
              share_of_all_games = round(.N / p[band_all == .BY[[1]], .N], 2)), keyby = .(band = bands(age))]
print(comp); fwrite(comp, "intermediate/mq_design_sample.csv")
print(p[game_id %in% ids, .(games = uniqueN(game_id)), keyby = year])
