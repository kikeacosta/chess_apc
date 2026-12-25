# Move-quality panel: how precisely would each sampling option measure ageing?
#
# Usage: Rscript R/mq_panel_design.R [root=.] [workers=4]
# Draws each candidate sample from the real TWIC classical games (2012-2026) and
# computes the standard errors it would give, before any engine time is spent.
# No engine results are used, only the noise levels measured in the pilot.
# Writes intermediate/mq_design_options.csv and intermediate/mq_design_supply.csv.
#
# The precision model and its noise levels are in R/mq_panel_precision.R.
suppressPackageStartupMessages({ library(data.table); library(arrow); library(parallel) })
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
workers <- if (length(a) >= 2) as.integer(a[2]) else 4L
setDTthreads(2)

source("R/mq_panel_precision.R")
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
