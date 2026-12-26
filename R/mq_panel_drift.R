# Move-quality panel: does a given Elo rating stand for the same strength over time?
#
# Usage: Rscript R/mq_panel_drift.R [root=.] [low=1000_back] [high=25000]
# Reads  data/move_quality_panel/loss_<run>.csv.gz for both runs (R/mq_panel_loss.R)
# Writes intermediate/mq_drift_years.csv   strength behind a fixed Elo, by year, relative to 2012
#        intermediate/mq_drift.csv         drift per decade, and change in the yearly drift, for every check
#
# Model (docs/move_quality_design.html, section 6), one row per player and game, players aged 25 and over:
#   loss = year + own Elo + opponent's Elo (both with their squares) + age bands + colour
# The opponent's loss is not included: it would remove part of a change shared by everyone. The year effects
# are turned into Elo with the sum of the slopes of the two Elos, because a drift of the scale moves both players
# of a game. Positive = a fixed Elo stands for MORE strength than in 2012 (the ratings have deflated);
# negative = it stands for less (inflated). FIDE's raise of March 2024 is undone, as in R/mq_panel_age.R.
# Two standard errors: `se` allows for repeated games of a player and for the two players of a game being
# alike; `se_years` comes from the scatter of the yearly values around the line, so it also counts changes that
# affect a whole year. The report uses the larger of the two.
suppressPackageStartupMessages(library(data.table)); setDTthreads(2)
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
low <- if (length(a) >= 2) a[2] else "1000_back"
high <- if (length(a) >= 3) a[3] else "25000"
dir <- file.path(root, "data/move_quality_panel")
s <- rbindlist(lapply(c("sample.csv.gz", "extension.csv.gz"), function(x) fread(file.path(dir, x), select = c("game_id", "date"))))
new <- s[date >= as.IDate("2024-03-01"), game_id]; rm(s)
rd <- function(x) {
  d <- fread(file.path(dir, paste0("loss_", x, ".csv.gz")))[moves >= 10 & !is.na(opp_loss) & age >= 25 & age <= 90]
  for (v in c("elo", "opp_elo")) set(d, j = v, value = as.numeric(d[[v]]))
  for (v in c("elo", "opp_elo")) d[game_id %in% new & get(v) < 2000, (v) := (get(v) - 800) / 0.6]
  d[]
}

fit <- function(d, y = "loss", age = TRUE, extra = NULL, scale = NULL) {
  yr <- sort(unique(d$year)); e <- (d$elo - 2200) / 100; o <- (d$opp_elo - 2200) / 100; g <- d$age
  X <- cbind(1, e, o, e^2, o^2, d$white * 1, if (age) cbind(pmin(g, 40), pmin(pmax(g - 40, 0), 10), pmin(pmax(g - 50, 0), 10), pmin(pmax(g - 60, 0), 10), pmax(g - 70, 0)),
             if (!is.null(extra)) base::scale(as.matrix(d[, ..extra]), scale = FALSE), outer(d$year, yr[-1], "==") * 1)
  X <- X[, c(TRUE, apply(X[, -1], 2, function(x) max(x) > min(x)))]     # terms that do not vary in this group
  B <- solve(crossprod(X)); b <- B %*% crossprod(X, d[[y]]); j <- ncol(X) - (length(yr) - 1) + seq_along(yr[-1])
  # slope at the mean Elo of the players
  k <- -(b[2] + b[3] + 2 * b[4] * mean(e) + 2 * b[5] * mean(o)) / 100
  if (!is.null(scale)) k <- scale
  psi <- (X * as.vector(d[[y]] - X %*% b)) %*% B[, j]
  V <- crossprod(rowsum(psi, d$id)) + crossprod(rowsum(psi, d$game_id)) - crossprod(psi)
  list(year = yr, v = c(0, -b[j] / k), V = rbind(0, cbind(0, V / k^2)), scale = k, n = nrow(d), games = uniqueN(d$game_id), players = uniqueN(d$id))
}
# Straight line through the yearly values, and a curve for the change in the drift.
trend <- function(measure, f) {
  t <- (f$year - 2019) / 10; X1 <- cbind(1, t); X2 <- cbind(1, t, t^2); one <- function(X, i, m) {
    H <- solve(crossprod(X), t(X)); b <- H %*% f$v; r <- f$v - X %*% b
    c(m * b[i], abs(m) * sqrt((H %*% f$V %*% t(H))[i, i]), abs(m) * sqrt(sum(r^2) / (length(t) - ncol(X)) * solve(crossprod(X))[i, i]))
  }
  p <- one(X1, 2, 1); q <- one(X2, 3, 2 / 10)              # second derivative: Elo per year, per decade
  data.table(measure, drift_decade = p[1], se = p[2], se_years = p[3], change_in_drift = q[1], change_se = q[2], change_se_years = q[3],
             elo100 = 100 * f$scale, player_games = f$n, games = f$games, players = f$players)
}

d <- rd(low); out <- list(); add <- function(m, x, ...) { f <- fit(x, ...); out[[m]] <<- trend(m, f); gc(); invisible(f) }
f0 <- add("Main", d)
add("Without the age bands", d, age = FALSE)
add("Both players aged 25 to 39", d[age < 40 & opp_age >= 25 & opp_age < 40])
add("Opponent aged 25 or more", d[opp_age >= 25])
for (b in list(c(0, 2000), c(2000, 2200), c(2200, 2400), c(2400, 3000)))
  add(sprintf("Elo %d-%d", b[1], b[2] - 1), d[elo >= b[1] & elo < b[2]])
# By age, on the same scale (the slopes of everyone): is the drift the same for all ages? The main reading of
# the rating study (anchor40) needs its trend to be the same at 70 as in the 40s.
ages <- list(c(25, 39), c(40, 49), c(50, 59), c(60, 69), c(70, 90))
for (g in ages) add(sprintf("Aged %d-%d", g[1], g[2]), d[age >= g[1] & age <= g[2]], scale = f0$scale)
for (g in ages) add(sprintf("Aged %d-%d, without 2020 and 2021", g[1], g[2]), d[age >= g[1] & age <= g[2] & !year %in% 2020:2021], scale = f0$scale)
add("Without 2020 and 2021", d[!year %in% 2020:2021])
add("Until 2023, before the reform", d[year <= 2023])
add("Followed players (first part)", d[part == "sample"])
if ("run" %in% names(d)) add("Without probable transcription errors", d[run < 6])
add("Without the limit per move", d, y = "loss_raw")
add("Opening moves included", d, y = "loss_all")
if (all(c("balance", "ply") %in% names(d))) add("Adjusted for the type of position", d, extra = c("balance", "ply", "moves"))
if ("loss_late" %in% names(d)) for (m in c(1, 0)) add(if (m) "Moves 31-100 only" else "All moves, same games as the row above", d[moves_late >= 10], y = if (m) "loss_late" else "loss")
add("Players seen in 5 or more years", d[id %in% d[, uniqueN(year), by = id][V1 >= 5, id]])
h <- rd(high); k <- merge(d[, .(game_id, white)], h[, .(game_id, white)], by = c("game_id", "white"))
add("Games at both budgets: 1,000 nodes", d[k, on = c("game_id", "white")])
add("Games at both budgets: 25,000 nodes", h[k, on = c("game_id", "white")])

r <- rbindlist(out); num <- names(r)[2:8]; fwrite(copy(r)[, (num) := lapply(.SD, round, 3), .SDcols = num], "intermediate/mq_drift.csv")
print(r[, c(.(measure = measure), lapply(.SD, round, 2)), .SDcols = num]); print(r[, .(measure, games, players)])
y <- data.table(year = f0$year, elo = round(f0$v, 1), se = round(sqrt(diag(f0$V)), 1), games = d[, uniqueN(game_id), keyby = year]$V1,
                mean_loss = round(d[, mean(loss), keyby = year]$V1, 3), mean_elo = round(d[, mean(elo), keyby = year]$V1))
fwrite(y, "intermediate/mq_drift_years.csv"); print(y)
