# Move-quality panel: from engine evaluations to one row per player and game.
#
# Usage: Rscript R/mq_panel_loss.R [root=.] [run=1000_back] [workers=4]
#   run = 1000_back   evaluations of py/mq_panel_eval.py (one row per game)
#   run = 25000       the first design: one row per position, 25,000 nodes, searched forwards
# Reads  data/move_quality_panel/evals_<run>/batch_*.csv.gz, moves/ (or games.csv.gz for the old
#        format), sample.csv.gz and extension.csv.gz
# Writes data/move_quality_panel/loss_<run>.csv.gz, points per 100 moves, moves 10-100, out of
#        opening theory and with the position undecided (expected score 0.10-0.90 before the move):
#   loss       main measure: expected score lost, counting at most 0.20 for one move
#   loss_raw   the same without that limit
#   opp_loss   the opponent's `loss` in the same game: how error-prone the game was
#   best       share of moves equal to the engine's choice
#   serious    share of moves losing 0.10 or more
#   loss_all   `loss` without the theory filter
#   run        longest series in the game of consecutive moves, by both players in turn, that lose 0.15 or
#              more each: long series mean that a move was recorded wrongly and nobody 'sees' a hanging piece
#   balance    how level the positions were: mean distance of the expected score from 0.5 before the move
#   loss_late  `loss` in moves 31-100 only, beyond the reach of most home preparation; moves_late = their number
#   ply        mean half-move number of the scored moves
suppressPackageStartupMessages({ library(data.table); library(parallel) })
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
run <- if (length(a) >= 2) a[2] else "1000_back"
workers <- if (length(a) >= 3) as.integer(a[3]) else 4L
dir <- file.path(root, "data/move_quality_panel"); by_game <- grepl("back", run)

score_batch <- function(f, by_game, dir) {
  library(data.table); setDTthreads(1)
  # fread unpacks a .gz to a temporary file, which takes 70 times longer than reading it in memory.
  read_gz <- function(f, ...) { z <- gzfile(f); on.exit(close(z)); fread(text = readLines(z), ...) }
  if (by_game) {
    x <- read_gz(f, colClasses = list(character = c("evals", "best")))
    th <- read_gz(file.path(dir, "moves", basename(f)), select = c("game_id", "theory_ply"))
    v <- strsplit(x$evals, " ", fixed = TRUE); n <- lengths(v)
    d <- data.table(game_id = rep(x$game_id, n), ply = rep(x$first_ply, n) + sequence(n) - 1L, v = unlist(v),
                    hit = unlist(strsplit(x$best, " ", fixed = TRUE)) == "=")
    d[, mate := startsWith(v, "#")]; d[, over := v %chin% c("1-0", "0-1", "1/2-1/2")]
    d[, ew := NA_real_][mate == FALSE & over == FALSE, ew := 1 / (1 + exp(-0.00368208 * as.numeric(v)))]
    d[mate == TRUE, ew := as.numeric(!startsWith(v, "#-"))]
    d[over == TRUE, ew := fcase(v == "1-0", 1, v == "0-1", 0, default = 0.5)]
  } else {
    d <- read_gz(f, colClasses = list(character = c("played", "best", "over"), numeric = c("cp", "mate")))
    d[, ew := fcase(over == "1-0", 1, over == "0-1", 0, over == "1/2-1/2", 0.5, default = NA_real_)]
    d[is.na(ew), ew := fifelse(!is.na(mate), as.numeric(mate > 0), 1 / (1 + exp(-0.00368208 * cp)))]
    d[, hit := nzchar(played) & played == best]; setorder(d, game_id, ply)
    if (!exists("theory", globalenv())) assign("theory", fread(file.path(dir, "games.csv.gz"), select = c("game_id", "theory_ply"), key = "game_id"), globalenv())
    th <- get("theory", globalenv())[.(unique(d$game_id))]        # read once per worker
  }
  d[, ew2 := shift(ew, -1L), by = game_id]
  d <- d[!is.na(ew2) & ply <= 199L]                       # the last position of a game has no move
  d[, white := ply %% 2L == 0L][, b := fifelse(white, ew, 1 - ew)]
  d[, big := fifelse(white, ew - ew2, ew2 - ew) >= 0.15]
  runs <- d[, .(n = .N, big = big[1L]), by = .(game_id, rleid(game_id, big))][, .(run = max(n * big)), by = game_id]
  d <- d[b >= 0.10 & b <= 0.90][, l := fifelse(hit, 0, pmax(0, fifelse(white, ew - ew2, ew2 - ew)))]
  d[, `:=`(k = pmin(l, 0.20), out = ply >= th$theory_ply[match(game_id, th$game_id)])]
  d <- d[, .(moves = sum(out), loss = 100 * mean(k[out]), loss_raw = 100 * mean(l[out]), best = mean(hit[out]),
        serious = mean((l >= 0.10)[out]), balance = mean(abs(b - 0.5)[out]), ply = mean(ply[out]),
        moves_late = sum(out & ply >= 60L), loss_late = 100 * mean(k[out & ply >= 60L]), moves_all = .N, loss_all = 100 * mean(k)), by = .(game_id, white)]
  d[, run := runs$run[match(game_id, runs$game_id)]][]
}

f <- list.files(file.path(dir, paste0("evals_", run)), "^batch_.*\\.csv\\.gz$", full.names = TRUE)
cl <- makeCluster(min(workers, length(f)))
d <- rbindlist(parLapplyLB(cl, f, score_batch, by_game = by_game, dir = dir, chunk.size = 5))
stopCluster(cl)

keep <- c("game_id", "order", "check", "year", "white_fide_id", "black_fide_id", "white_elo", "black_elo", "white_birth_year", "black_birth_year")
s <- fread(file.path(dir, "sample.csv.gz"), select = keep)[, part := "sample"]
e <- file.path(dir, "extension.csv.gz")
if (file.exists(e) && !all(d$game_id %in% s$game_id)) s <- rbind(s, fread(e, select = keep)[, part := "extension"])
s <- s[game_id %in% d$game_id]
side <- function(me, op, w) s[, .(game_id, order, part, check, year, white = w, id = get(paste0(me, "_fide_id")), elo = get(paste0(me, "_elo")),
                                  age = year - get(paste0(me, "_birth_year")), opp_id = get(paste0(op, "_fide_id")), opp_elo = get(paste0(op, "_elo")),
                                  opp_age = year - get(paste0(op, "_birth_year")))]
d <- merge(rbind(side("white", "black", TRUE), side("black", "white", FALSE)), d, by = c("game_id", "white"))
d <- merge(d, d[moves >= 10, .(game_id, white = !white, opp_loss = loss)], by = c("game_id", "white"), all.x = TRUE)
setorder(d, order, -white)
num <- c("loss", "loss_raw", "opp_loss", "best", "serious", "loss_all", "loss_late", "balance", "ply"); d[, (num) := lapply(.SD, round, 4), .SDcols = num]
fwrite(d, file.path(dir, paste0("loss_", run, ".csv.gz")))

# Noise and scale only; no result by age is printed.
k <- d[moves >= 10 & !is.na(opp_loss)]
cat(sprintf("%d games, %d player-games, %d (%.0f%%) with 10+ scored moves on both sides; mean %.1f moves, %.1f before the theory filter\n",
            uniqueN(d$game_id), nrow(d), nrow(k), 100 * nrow(k) / nrow(d), mean(k$moves), mean(k$moves_all)))
cat(sprintf("Mean loss %.2f (%.2f without the limit per move); best move %.0f%%, serious errors %.1f%%\n",
            mean(k$loss), mean(k$loss_raw), 100 * mean(k$best), 100 * mean(k$serious)))
source("R/mq_panel_precision.R")
cat(sprintf("Noise of one player-game, in Elo: for age effects %.0f with the plain loss, %.0f with the limit per move, %.0f also adjusted for the opponent's loss; for drift %.0f\n",
            game_noise(k, "loss_raw"), game_noise(k, "loss"), game_noise(k, "loss", "opp_loss"), game_noise(k, "loss", on = "year")))
