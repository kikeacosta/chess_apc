# Move-quality pilot: does the engine budget change what we conclude about players?
#
# Usage: Rscript R/mq_pilot_compare.R [root=.] [low=100000] [high=1000000]
# Compares three evaluations of the same games: Stockfish 19 at `low` and `high`
# nodes per position (py/mq_eval.py) and the evaluations published by Lichess.
# Only games finished in both engine runs are compared.
#
# Move quality = expected score lost by a move, in points per move (0 = as good as
# the engine's choice). Centipawns become an expected score with Lichess's curve,
# 1 / (1 + exp(-0.00368208 * cp)). The engine's own choice counts as 0. Moves 10-100,
# only while the position is undecided (expected score 0.10-0.90 before the move,
# judged by the `high` run so that all three measures use the same moves).
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
low  <- if (length(a) >= 2) a[2] else "100000"
high <- if (length(a) >= 3) a[3] else "1000000"
pilot <- file.path(root, "data/move_quality_pilot")

s <- fread(file.path(pilot, "sample.csv"), encoding = "UTF-8")
es <- function(cp, mate) fifelse(!is.na(mate), as.numeric(mate > 0), 1 / (1 + exp(-0.00368208 * cp)))

read_run <- function(nodes) {
  f <- list.files(file.path(pilot, paste0("evals_", nodes)), "\\.csv$", full.names = TRUE)
  d <- rbindlist(lapply(f, fread, colClasses = list(character = c("played", "best", "over"),
                                                    numeric = c("cp", "mate"))))
  # A mate score of 0 or a finished game: use the result on the board.
  d[, ew := fcase(over == "1-0", 1, over == "0-1", 0, over == "1/2-1/2", 0.5, default = NA_real_)]
  d[is.na(ew), ew := es(cp, mate)]
  setorder(d, game_id, ply)
  d[, `:=`(ew_next = shift(ew, -1L), next_ply = shift(ply, -1L)), by = game_id]
  d <- d[nzchar(played) & next_ply == ply + 1L]
  d[, white := ply %% 2L == 0L]
  d[, `:=`(before = fifelse(white, ew, 1 - ew), after = fifelse(white, ew_next, 1 - ew_next))]
  d[, .(game_id, ply, white, before, loss = fifelse(played == best, 0, pmax(0, before - after)),
        hit = played == best)]
}
lo <- read_run(low); hi <- read_run(high)

# Lichess: eval after ply k is the evaluation of the position before ply k + 1.
l <- fread(cmd = NULL, file = file.path(pilot, "lichess_2026-11_plies.csv.gz"), colClasses = list(numeric = c("cp", "mate")))
l <- merge(l[lid %in% s$lid], s[, .(lid, game_id)], by = "lid")
l[, ew := es(cp, mate)]; setorder(l, game_id, ply)
l[, ew_prev := shift(ew), by = game_id]
l <- l[!is.na(ew) & !is.na(ew_prev)]
l[, white := ply %% 2L == 1L]
li <- l[, .(game_id, ply = ply - 1L, loss_li = pmax(0, fifelse(white, ew_prev - ew, ew - ew_prev)))]

m <- merge(lo, hi, by = c("game_id", "ply", "white"), suffixes = c("_lo", "_hi"))
m <- merge(m, li, by = c("game_id", "ply"), all.x = TRUE)
m <- m[before_hi >= 0.10 & before_hi <= 0.90 & ply <= 199L]
message(sprintf("%d games finished in both runs, %d scored moves (%.1f per player and game)",
                uniqueN(m$game_id), nrow(m), nrow(m) / uniqueN(m[, .(game_id, white)])))

cat("\n== Per move ==\n")
print(m[, .(mean_loss_low = mean(loss_lo), mean_loss_high = mean(loss_hi), mean_loss_lichess = mean(loss_li, na.rm = TRUE),
            best_move_low = mean(hit_lo), best_move_high = mean(hit_hi),
            cor_low_high = cor(loss_lo, loss_hi), cor_lichess_high = cor(loss_li, loss_hi, use = "complete.obs"))])

long <- rbind(s[, .(game_id, white = TRUE,  id = white_fide_id, elo = white_elo, age = year - white_birth_year)],
              s[, .(game_id, white = FALSE, id = black_fide_id, elo = black_elo, age = year - black_birth_year)])
pg <- merge(m[, .(moves = .N, low = mean(loss_lo), high = mean(loss_hi), lichess = mean(loss_li, na.rm = TRUE),
                  hit_low = mean(hit_lo), hit_high = mean(hit_hi)), by = .(game_id, white)], long, by = c("game_id", "white"))
pg <- pg[moves >= 10L]

cors <- function(d, what) d[, .(level = what, n = .N, low_high = cor(low, high), lichess_high = cor(lichess, high, use = "complete.obs"),
                                bestmove_low_high = cor(hit_low, hit_high),
                                elo_low = cor(elo, low), elo_high = cor(elo, high), elo_bestmove_high = cor(elo, hit_high))]
pl <- pg[, .(games = .N, moves = sum(moves), elo = mean(elo), age = age[1], low = weighted.mean(low, moves),
             high = weighted.mean(high, moves), lichess = weighted.mean(lichess, moves, na.rm = TRUE),
             hit_low = weighted.mean(hit_low, moves), hit_high = weighted.mean(hit_high, moves)), by = id]
cat("\n== Correlations of mean loss between budgets, and with Elo ==\n")
print(rbind(cors(pg, "player-game"), cors(pl[games >= 5L], "player, 5+ games")))

# Noise that the budget adds against noise from playing few games.
cat("\n== Spread between player-games ==\n")
print(pg[, .(sd_between_games = sd(high), sd_low_minus_high = sd(low - high), bias_low_minus_high = mean(low - high),
             sd_lichess_minus_high = sd(lichess - high, na.rm = TRUE))])

cat("\n== By rating (loss per 100 moves, points) ==\n")
print(pg[, .(player_games = .N, low = 100 * weighted.mean(low, moves), high = 100 * weighted.mean(high, moves),
             lichess = 100 * weighted.mean(lichess, moves, na.rm = TRUE)), keyby = .(elo = cut(elo, c(0, 2000, 2200, 2400, 3000), dig.lab = 4))])
cat("\n== Players with 5+ games ==\n")
print(pl[games >= 5L][order(high), .(id, age, elo = round(elo), games, moves, low = round(100 * low, 2),
                                    high = round(100 * high, 2), lichess = round(100 * lichess, 2))])
fwrite(pg, file.path(pilot, "player_games.csv")); fwrite(pl, file.path(pilot, "players.csv"))
