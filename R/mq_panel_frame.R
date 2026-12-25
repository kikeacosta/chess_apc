# Move-quality panel: the eligible games, the qualifying players and the rule that
# picks games. Sourced by R/mq_panel_design.R and R/mq_panel_size.R (precision), and by
# R/mq_panel_sample.R and R/mq_panel_extend.R (the games), so all use exactly the same draw.
# Needs `root` (project root). Do not change the order of the random draws below.
g <- setDT(read_parquet(file.path(root, "data/twic_games.parquet"),
  col_select = c("game_id", "date", "tc", "online", "white_fide_id", "black_fide_id", "white_elo", "black_elo",
                 "white_birth_year", "black_birth_year", "result", "n_moves")))
g[, year := year(date)]
g <- g[tc == "standard" & !online & year >= 2012 & !is.na(white_elo) & !is.na(black_elo) & !is.na(white_fide_id) &
         !is.na(black_fide_id) & !is.na(white_birth_year) & !is.na(black_birth_year) & n_moves >= 20 &
         result %in% c("1-0", "0-1", "1/2-1/2")]
p <- rbind(g[, .(game_id, year, id = white_fide_id, elo = white_elo, by = white_birth_year)],
           g[, .(game_id, year, id = black_fide_id, elo = black_elo, by = black_birth_year)])
p[, age := year - by]; p <- p[age %between% c(8, 90)]
set.seed(20261224)
u <- data.table(game_id = unique(p$game_id)); u[, u := runif(.N)]
p[u, u := i.u, on = "game_id"]              # one random number per game, so two focal players tend to pick the same games
bands <- function(x) cut(x, c(0, 24, 39, 49, 59, 69, 99), c("<25", "25-39", "40-49", "50-59", "60-69", "70+"))

# Qualifying players: 3+ seasons with 5+ games each, first to last at least 3 years apart, aged 25+.
py <- p[age >= 25, .(n = .N, age = age[1], by = by[1], elo = mean(elo)), keyby = .(id, year)]
q <- py[n >= 5]; q[, `:=`(seasons = .N, span = max(year) - min(year), top = max(age)), by = id]
q <- q[seasons >= 3 & span >= 3]
q[, stratum := bands(top)]                  # stratum = oldest qualifying age
p[, band_all := bands(age)]
players <- unique(q[, .(id, stratum)]); players[, r := frank(runif(.N), ties.method = "first") / .N, by = stratum]

# Games chosen for a panel: at most `cap` games per player and season. `w` sets the
# priority of each stratum; all shares are scaled together (up to 1) until the panel
# reaches `budget` games. `every2` keeps only even years, for twice as many players.
pick <- function(cap, every2 = FALSE) {
  x <- merge(p[id %in% players$id], q[!every2 | year %% 2 == 0, .(id, year)], by = c("id", "year"))
  setorder(x, id, year, u); x <- x[, .(game_id = head(game_id, cap)), by = .(id, year)]
  x[players, `:=`(r = i.r, s = as.character(i.stratum)), on = "id"]
}
picks <- list(c6 = pick(6L), c10 = pick(10L), c20 = pick(20L), c10e = pick(10L, TRUE))
panel <- function(w, budget, from = "c10") {
  x <- picks[[from]]; need <- x$r / w[x$s]  # a player enters once the common scale passes r / w
  first <- data.table(game_id = x$game_id, need = need)[, .(need = min(need)), by = game_id][order(need)]
  head(first$game_id, budget)
}
f <- function(a25, a40, a50, a60, a70) c("25-39" = a25, "40-49" = a40, "50-59" = a50, "60-69" = a60, "70+" = a70)
mix <- f(.2, .3, .6, 1, 1)   # recommended priorities by oldest qualifying age
