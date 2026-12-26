# Move-quality panel: draw the games to evaluate (docs/S4_move_quality.html, appendix).
#
# Usage: Rscript R/mq_panel_sample.R [root=.] [budget=200000]
# Writes data/move_quality_panel/
#   sample.csv.gz     one row per sampled game, in the order it will be evaluated: the
#                     500 check games first (balanced by age and period), then a random order
#   players.csv       every qualifying player, with stratum and whether the player was drawn
#   reference.csv.gz  games used to decide what counts as opening theory: the same number
#                     of classical games from every year, whoever played them
# The sample is frozen: the script stops if sample.csv.gz already exists.
suppressPackageStartupMessages({ library(data.table); library(arrow) })
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
budget <- if (length(a) >= 2) as.integer(a[2]) else 200000L
setDTthreads(4)
out <- file.path(root, "data/move_quality_panel"); dir.create(out, showWarnings = FALSE)
if (file.exists(file.path(out, "sample.csv.gz"))) stop("sample.csv.gz exists; delete it by hand to draw again")

source("R/mq_panel_frame.R")
source("R/mq_panel_twic.R")
ids <- setdiff(panel(mix, round(budget * 1.1)), rapid)[seq_len(budget)]; x <- picks$c10
message(sprintf("%d probable rapid games in TWIC left out", length(rapid)))
scale <- x[game_id %in% ids][, need := r / mix[s]][, .(need = min(need)), by = game_id][, max(need)]
players[, `:=`(weight = mix[as.character(stratum)])][, `:=`(share_drawn = pmin(1, scale * weight), drawn = r / weight <= scale)]
fwrite(players[, .(id, stratum, share_drawn, drawn)], file.path(out, "players.csv"))
print(players[, .(players = .N, drawn = sum(drawn), share = share_drawn[1]), keyby = stratum])

s <- tw[game_id %in% ids]

# Why each game is in: a focal pick for White, Black or both.
f1 <- x[game_id %in% ids & id %in% players[drawn == TRUE, id], .(game_id, id)]
s[, `:=`(focal_white = paste(game_id, white_fide_id) %in% f1[, paste(game_id, id)],
         focal_black = paste(game_id, black_fide_id) %in% f1[, paste(game_id, id)])]

# Order: 500 check games, about 33 per age band and period, then the rest at random.
set.seed(20261225)
s[, z := runif(.N)]
long <- rbind(s[, .(game_id, z, year, age = year - white_birth_year)], s[, .(game_id, z, year, age = year - black_birth_year)])
long <- long[age %between% c(25, 90)][, cell := paste(bands(age), cut(year, c(2011, 2016, 2021, 2026)))]
setorder(long, z); chk <- integer()
for (cl in sort(unique(long$cell))) chk <- c(chk, head(setdiff(unique(long[cell == cl, game_id]), chk), 34L))
chk <- chk[sample(length(chk))][1:500]
s[, check := game_id %in% chk]
setorder(s, -check, z); s[, `:=`(order = .I, z = NULL)]; setcolorder(s, c("order", "check", "game_id"))
stopifnot(nrow(s) == length(ids), !anyDuplicated(s$game_id), sum(s$check) == 500)

ref <- tw[tc == "standard" & !online & year %in% 2012:2026 & n_moves >= 10]
k <- ref[, .N, by = year][, min(N)]
ref <- ref[sample(.N)][, head(.SD, k), by = year]
message(sprintf("%d sampled games; %d reference games (%d per year)", nrow(s), nrow(ref), k))
fwrite(ref[, .(game_id, issue, year, white, black, round, event, date, result)], file.path(out, "reference.csv.gz"))
fwrite(s, file.path(out, "sample.csv.gz"))
print(s[, .(games = .N), keyby = year])
print(long[game_id %in% chk, .(player_games = .N), keyby = cell])
