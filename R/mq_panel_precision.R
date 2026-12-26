# Move-quality panel: how precisely would a set of games measure ageing? Sourced by
# R/mq_panel_design.R (which games) and R/mq_panel_size.R (how many). Also measures the noise of a game,
# for R/mq_panel_loss.R and R/mq_panel_budget.R.
#
# Precision model, on a player's mean loss per season (points per 100 moves):
#   loss_it = player_i + year_t + sum_b s_b * x_b(age_it) + walk_it + noise_it
# x_b = years lived inside age band b (40s, 50s, 60s, 70+). Ages 25-39 are the
# reference: s_b is the extra annual loss compared with players of 25-39, which is
# identified even with free year effects. A second fit adds k_b * cohort_i * x_b(age_it),
# the change in s_b per decade of birth. Rating drift is a third fit: loss at a fixed Elo
# on calendar year, with its trend (is the drift itself changing?) as a quadratic term.

# From the pilot (R/mq_pilot_compare.R) and 8,518 Lichess-evaluated games of Nov 2026.
P <- list(sd_game = 1.1,        # between a player's games, points per 100 moves
          per_elo = 0.0018,     # loss per Elo point (0.18 per 100 Elo)
          walk_elo = 20,        # yearly random change in true strength, Elo
          sd_level = 0.10,      # lasting differences between players of equal Elo
          sd_season = 0.07)     # a season's strength not captured by Elo (about 40 Elo)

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

# Noise of one player-game in Elo, measured on real evaluations (columns of R/mq_panel_loss.R). It is the
# spread that, with independent player-games, would give the standard error actually obtained when the two
# players of a game are allowed to be alike.
#   on = "age"    for effects that differ between the two players
#   on = "year"   for drift, which moves both players of a game at once: a stronger pool also means stronger
#                 opponents, so part of the change cancels out, and adjusting for the opponent's loss
#                 removes signal instead of noise
# Only standard errors are used; the effect of age or year is never returned.
game_noise <- function(d, y, adjust = NULL, on = c("age", "year")) {
  on <- match.arg(on)
  X <- cbind(1, d[[on]] - mean(d[[on]]), (d$elo - 2200) / 100, (d$opp_elo - 2200) / 100, if (!is.null(adjust)) d[[adjust]], if (on == "age") d$year - 2019)
  B <- solve(crossprod(X)); b <- B %*% crossprod(X, d[[y]]); S <- rowsum(X * as.vector(d[[y]] - X %*% b), d$game_id)
  per_elo <- -(b[3] + if (on == "year") b[4] else 0) / 100
  sqrt((B %*% crossprod(S) %*% B)[2, 2] / B[2, 2]) / per_elo
}
