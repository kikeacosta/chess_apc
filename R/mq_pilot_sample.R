# Move-quality pilot: choose 200 classical TWIC games of November 2026 that are
# also in the Lichess broadcasts with engine evaluations.
#
# Usage: Rscript R/mq_pilot_sample.R [root=.]   (after py/mq_lichess_index.py)
# 20 focal players (5 age groups x 2 rating levels x 2 players) x up to 10 games,
# topped up to 200 games with other games of the same players' events. Rows are
# in random order, so any first part of the list is itself a balanced sample.
suppressPackageStartupMessages({ library(data.table); library(arrow) })
root <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(root)) root <- "."
pilot <- file.path(root, "data/move_quality_pilot")
set.seed(20261224)

g <- setDT(read_parquet(file.path(root, "data/twic_games.parquet")))
g <- g[tc == "standard" & !online & date >= as.IDate("2026-10-31") & date <= as.IDate("2026-12-01") &
         !is.na(white_elo) & !is.na(black_elo) & !is.na(white_birth_year) & !is.na(black_birth_year) &
         n_moves >= 20 & result %in% c("1-0", "0-1", "1/2-1/2")]

l <- fread(file.path(pilot, "lichess_2026-11_games.csv"), encoding = "UTF-8")
l <- l[Variant == "Standard" & n_eval >= n_ply - 2 & n_ply >= 38 & !is.na(WhiteFideId) & !is.na(BlackFideId)]
l[, ldate := as.IDate(gsub("\\.", "-", fifelse(nzchar(Date) & !grepl("\\?", Date), Date, UTCDate)))]

# Same players and colours, at most 2 days apart (time zones, date typos), and
# the same number of moves; keep unique matches only.
m <- merge(g[, .(game_id, white_fide_id, black_fide_id, date, n_moves, result)],
           l[, .(lid, white_fide_id = as.integer(WhiteFideId), black_fide_id = as.integer(BlackFideId),
                 ldate, n_ply, lres = Result, TimeControl)], by = c("white_fide_id", "black_fide_id"),
           allow.cartesian = TRUE)
m <- m[abs(as.integer(date - ldate)) <= 2L & abs(n_moves - ceiling(n_ply / 2)) <= 1L & result == lres]
m <- m[!duplicated(game_id) & !duplicated(lid)]
message(sprintf("%d classical TWIC games in Nov 2026; %d matched to a Lichess game with evals", nrow(g), nrow(m)))
g <- merge(g, m[, .(game_id, lid, lichess_tc = TimeControl)], by = "game_id")

p <- rbind(g[, .(game_id, event, id = white_fide_id, elo = white_elo, by = white_birth_year)],
           g[, .(game_id, event, id = black_fide_id, elo = black_elo, by = black_birth_year)])
p <- p[, .(games = .N, elo = mean(elo), age = 2026L - by[1], event = event[1]), by = id]
p[, `:=`(age_group = cut(age, c(0, 18, 30, 45, 60, 100), c("<=18", "19-30", "31-45", "46-60", "61+")),
         level = fifelse(elo >= 2200, "2200+", "<2200"))]
print(dcast(p[games >= 7], age_group ~ level, value.var = "id", fun.aggregate = length))
f <- p[games >= 7][sample(.N)][, head(.SD, 2L), by = .(age_group, level)]
message(sprintf("%d focal players, %s games each", nrow(f), paste(range(f$games), collapse = "-")))

pick <- g[white_fide_id %in% f$id | black_fide_id %in% f$id]
if (nrow(pick) > 200L) pick <- pick[sample(.N, 200L)]
if (nrow(pick) < 200L) {
  more <- g[event %in% f$event & !game_id %in% pick$game_id]
  if (nrow(more) < 200L - nrow(pick)) more <- g[!game_id %in% pick$game_id]
  pick <- rbind(pick, more[sample(.N, 200L - nrow(pick))])
}
pick <- pick[sample(.N)]
fwrite(pick, file.path(pilot, "sample.csv")); fwrite(f, file.path(pilot, "focal_players.csv"))
message(sprintf("%d games, %d events, mean %.1f moves, Elo %d-%d", nrow(pick), uniqueN(pick$event),
                mean(pick$n_moves), min(pick$white_elo, pick$black_elo), max(pick$white_elo, pick$black_elo)))
print(f[order(age_group, level), .(id, age, elo = round(elo), games, event = substr(event, 1, 40))])
