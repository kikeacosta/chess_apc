# Move-quality panel: from engine evaluations to one row per player and game.
#
# Usage: Rscript R/mq_panel_loss.R [root=.] [nodes=25000]
# Reads  data/move_quality_panel/{sample,games}.csv.gz and evals_<nodes>/batch_*.csv.gz
# Writes data/move_quality_panel/player_games_<nodes>.csv.gz, points per 100 moves:
#   loss       main measure: moves 10-100, out of opening theory, undecided position
#   loss_all   the same without the theory filter
#   best       share of moves equal to the engine's choice
#   serious    share of moves losing 0.10 or more
# Prints the checks that decide whether the full run goes on. They look at noise and scale;
# no result by age is printed.
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
nodes <- if (length(a) >= 2) a[2] else "25000"
dir <- file.path(root, "data/move_quality_panel")

s <- fread(file.path(dir, "sample.csv.gz"), encoding = "UTF-8")
th <- fread(file.path(dir, "games.csv.gz"), select = c("game_id", "n_ply", "theory_ply"))
f <- list.files(file.path(dir, paste0("evals_", nodes)), "^batch_.*\\.csv\\.gz$", full.names = TRUE)
one <- function(x) {
  d <- fread(x, colClasses = list(character = c("played", "best", "over"), numeric = c("cp", "mate")))
  d[, ew := fcase(over == "1-0", 1, over == "0-1", 0, over == "1/2-1/2", 0.5, default = NA_real_)]
  d[is.na(ew), ew := fifelse(!is.na(mate), as.numeric(mate > 0), 1 / (1 + exp(-0.00368208 * cp)))]
  setorder(d, game_id, ply); d[, `:=`(ew2 = shift(ew, -1L), ply2 = shift(ply, -1L)), by = game_id]
  d <- d[nzchar(played) & ply2 == ply + 1L & ply <= 199L]
  d[, white := ply %% 2L == 0L][, b := fifelse(white, ew, 1 - ew)]
  d <- d[b >= 0.10 & b <= 0.90][, l := fifelse(played == best, 0, pmax(0, fifelse(white, ew - ew2, ew2 - ew)))]
  d[th, out := ply >= i.theory_ply, on = "game_id"]
  d[, .(moves = sum(out), loss = 100 * mean(l[out]), best = mean((played == best)[out]), serious = mean((l >= 0.10)[out]),
        moves_all = .N, loss_all = 100 * mean(l)), by = .(game_id, white)]
}
d <- rbindlist(lapply(f, one))
long <- rbind(s[, .(game_id, order, check, year, white = TRUE, id = white_fide_id, elo = white_elo, opp_elo = black_elo, age = year - white_birth_year, focal = focal_white)],
              s[, .(game_id, order, check, year, white = FALSE, id = black_fide_id, elo = black_elo, opp_elo = white_elo, age = year - black_birth_year, focal = focal_black)])
d <- merge(long, d, by = c("game_id", "white"))
fwrite(d, file.path(dir, paste0("player_games_", nodes, ".csv.gz")))

k <- d[moves >= 10]
cat(sprintf("%d games, %d player-games, %d (%.0f%%) with 10+ scored moves; mean %.1f moves, %.1f before the theory filter\n",
            uniqueN(d$game_id), nrow(d), nrow(k), 100 * nrow(k) / nrow(d), mean(k$moves), mean(k$moves_all)))
cat(sprintf("Mean loss %.2f (%.2f without the theory filter); best move %.0f%%, serious errors %.1f%%\n", mean(k$loss), mean(k$loss_all), 100 * mean(k$best), 100 * mean(k$serious)))
m <- lm(loss ~ I((elo - 2200) / 100) + I((opp_elo - 2200) / 100), k); se <- summary(m)$coefficients
cat(sprintf("Loss per 100 Elo: %.2f (SE %.2f); needs to be -0.14 or beyond\n", se[2, 1], se[2, 2]))
w <- k[, if (.N >= 3) .(ss = sum((loss - mean(loss))^2), df = .N - 1), by = .(id, year)]
cat(if (nrow(w) >= 100) sprintf("Spread between a player's games in a season: %.2f; needs to be 1.4 or less\n", w[, sqrt(sum(ss) / sum(df))])
    else sprintf("Spread around the Elo line: %.2f (too few repeated players for the within-season spread)\n", sd(resid(m))))
