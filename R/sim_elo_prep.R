# Simulated Elo worlds, step 1: the real careers that the simulation keeps, and the targets for calibration.
#
# The simulation (R/sim_elo.R) invents only the strength and the results of the players. Who they are, when they enter and
# leave the lists, at which rating they enter and how many rated games they play each year are those of the FIDE
# lists, so the mix of ages and birth years is the real one.
#
# Reads  <data>/ratings_yearly, players, player_year_activity, twic_player_games (.parquet)
# Writes data/sim_elo/careers.rds   players (id, birth year, sex, federation, entry), active and games matrices
#        intermediate/sim_elo_targets_age.csv   real mean annual change by age, first year on the lists and later
#        intermediate/sim_elo_mixing.csv        share of games played inside the own age group and federation, from TWIC
# Usage: Rscript R/sim_elo_prep.R [data=data]
suppressPackageStartupMessages({ library(data.table); library(arrow); library(dplyr, warn.conflicts = FALSE) })
data <- sub("data=", "", c(grep("^data=", commandArgs(TRUE), value = TRUE), "data")[1])
dir.create("data/sim_elo", showWarnings = FALSE, recursive = TRUE)
rd <- function(n, cols) as.data.table(read_parquet(file.path(data, paste0(n, ".parquet")), col_select = all_of(cols)))
y <- rd("ratings_yearly", c("player_id", "year", "rating", "inactive")); y[, rating := as.numeric(rating)]
y[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]                 # 2024 reform undone, as in R/fit_decline40.R
p <- rd("players", c("player_id", "sex", "birth_year", "federation"))
g <- rd("player_year_activity", c("player_id", "year", "games"))

ids <- y[year %in% 2005:2026 & inactive == FALSE, unique(player_id)]
y <- y[player_id %in% ids]; setkey(y, player_id, year)
first <- y[, .(first_ever = year[1L]), by = player_id]
s <- y[year >= 2005][, .(entry = year[1L], r0 = rating[1L]), by = player_id]
pl <- merge(merge(s, first, by = "player_id"), p, by = "player_id"); setkey(pl, player_id)
pl[, new := first_ever >= 2005 & entry > 2005]                                   # not listed before 2005
w <- y[year >= 2005]; i <- match(w$player_id, pl$player_id)
active <- matrix(FALSE, nrow(pl), 22, dimnames = list(NULL, 2005:2026)); active[cbind(i, w$year - 2004L)] <- !w$inactive
games <- matrix(0L, nrow(pl), 22, dimnames = list(NULL, 2005:2026))              # games behind the change INTO list t
g <- g[player_id %in% ids & !is.na(games)]; games[cbind(match(g$player_id, pl$player_id), g$year - 2004L)] <- g$games
floor <- y[year >= 2005, .(floor = as.numeric(quantile(rating, 0.005))), by = year][order(year), floor]
before <- y[year < 2005, .(player_id, year, rating)]                             # kept as they are: they define entry
saveRDS(list(players = pl, active = active, games = games, floor = floor, before = before), "data/sim_elo/careers.rds", compress = FALSE)

# Real changes between consecutive active lists, by age at the start of the year
d <- y[inactive == FALSE & year >= 2005]; d <- merge(d, pl[, .(player_id, birth_year, entry, new)], by = "player_id"); setkey(d, player_id, year)
d[, `:=`(prev = shift(rating), py = shift(year)), by = player_id]; d <- d[py == year - 1 & !is.na(birth_year)]
d[, `:=`(age = year - 1 - birth_year, change = rating - prev, tenure = fifelse(new & year == entry + 1, "first", "later"))]
fwrite(d[between(age, 5, 90), .(change = mean(change), sd = sd(change), n = .N), by = .(tenure, age)][order(tenure, age)], "intermediate/sim_elo_targets_age.csv")
fwrite(d[between(age, 5, 90), .(change = mean(change), n = .N), by = .(year, band = cut(age, c(0, 17, 24, 39, 49, 59, 69, 90)))][order(year, band)], "data/sim_elo/targets_year.csv")

# Who meets whom, from the classical games of TWIC: spread of the Elo difference, and share of games within a federation
t <- open_dataset(file.path(data, "twic_player_games.parquet")) |> filter(online == FALSE, tc == "standard" | tc == "classical") |>
  select(fide_id, opp_fide_id, elo, opp_elo, age, year, score) |> collect() |> as.data.table()
print(t[, .(games = .N, sd_diff = sd(elo - opp_elo, na.rm = TRUE), draws = mean(score == 0.5, na.rm = TRUE)), by = .(level = cut(elo, c(0, 1400, 1700, 2000, 2300, 3000)))][order(level)])

# If a share m of games is played inside a group and the rest with anyone of similar rating, then
# P(opponent in the group | in the group) - P(opponent in the group | outside) = m, at the same rating. For under-18s and for federations.
j <- t[!is.na(elo) & !is.na(age) & !is.na(opp_elo)]; b <- p[, .(fide_id = suppressWarnings(as.integer(player_id)), opp_by = birth_year, opp_fed = federation)][!is.na(fide_id)]
j[b, `:=`(opp_by = i.opp_by, opp_fed = i.opp_fed), on = .(opp_fide_id = fide_id)]; j[b, fed := i.opp_fed, on = .(fide_id)]
j <- j[!is.na(opp_by) & !is.na(fed) & !is.na(opp_fed)][, `:=`(jun = age < 18, ojun = year - opp_by < 18, level = cut(elo, c(0, 1400, 1700, 2000, 2300, 3000)))]
a <- j[, .(games = .N, juniors = mean(ojun[jun]) - mean(ojun[!jun])), by = level][order(level)]
f <- j[, .N, by = .(level, fed)][, q := N / sum(N), by = level][, .(q2 = sum(q^2)), by = level]                 # chance of meeting one's own federation
fd <- merge(j[, .(same = mean(fed == opp_fed)), by = level], f, by = "level")[, country := (same - q2) / (1 - q2)]
mix <- merge(a, fd[, .(level, country)], by = "level")[, `:=`(juniors = round(juniors, 3), country = round(country, 3))]
fwrite(mix, "intermediate/sim_elo_mixing.csv"); print(mix)
