# Two checks behind section 4.1 of docs/decline.html (mean Elo by birth cohort), standard ratings, January lists 2005-2026,
# active players, 2024 reform undone.
#   gap    mean Elo at 58-62 of those born 1960-64 minus those born 1945-49 (equal weight to each age), for all players
#          and for players already on a list by January 2005: how much of the gap in levels is late entry into the lists
#   change mean within-player annual change by age, 8-89, all federations and Spain: where the change turns negative
#   young  Spain, born 1990s-2010s: mean Elo of the cohort by year, mean change of those already listed, and number and
#          mean rating of the newcomers: why a cohort's mean can fall while its players improve
# Output: intermediate/decline_level_checks_{gap,change,young}.csv    Usage: Rscript R/decline_level_checks.R
suppressPackageStartupMessages({library(data.table); library(arrow); library(dplyr, warn.conflicts = FALSE)})
setDTthreads(2)
feds <- c(ESP = "Spain", GER = "Germany", FRA = "France", RUS = "Russia", CZE = "Czech Republic")
ds <- open_dataset("data/ratings_yearly.parquet")
old <- unique((ds |> filter(year <= 2005) |> select(player_id) |> collect())$player_id)
y <- as.data.table(ds |> filter(year >= 2005, inactive == FALSE) |> select(player_id, year, rating) |> collect())
p <- as.data.table(open_dataset("data/players.parquet") |> select(player_id, birth_year, federation) |>
                     filter(!is.na(birth_year), !is.na(federation)) |> collect())
y <- p[y, on = "player_id", nomatch = 0][, r := as.numeric(rating)][year >= 2025 & r < 2000, r := (r - 800) / 0.6]
y[, rating := NULL]

g <- y[federation %in% names(feds) & year - birth_year >= 58 & year - birth_year <= 62 &
         (birth_year %in% 1945:1949 | birth_year %in% 1960:1964)]
g[, `:=`(coh = fifelse(birth_year < 1950, "early", "late"), age = year - birth_year, listed = player_id %in% old)]
one <- function(d, who) dcast(d[, .(m = mean(r), n = uniqueN(player_id)), by = .(federation, coh, age)][
  , .(mean = mean(m), min_n = min(n)), by = .(federation, coh)], federation ~ coh, value.var = c("mean", "min_n"))[
  , `:=`(gap = mean_late - mean_early, who = who)][]
gap <- rbind(one(g, "all"), one(g[listed == TRUE], "listed_by_2005"))
gap[, country := feds[federation]]; setorder(gap, who, federation)
fwrite(gap[, .(who, country, mean_early, mean_late, gap, min_n_early, min_n_late)], "intermediate/decline_level_checks_gap.csv")

setkey(y, player_id, year)
y[, `:=`(pr = shift(r), py = shift(year), first = year == min(year)), by = player_id]
y[, `:=`(ch = fifelse(py == year - 1, r - pr, NA_real_), age0 = year - 1 - birth_year)]
b <- c(7, 12, 15, 18, 21, 24, 27, 30, 33, 36, 39, 49, 59, 69, 79, 89)
ages <- paste(head(b, -1) + 1, tail(b, -1), sep = "-")
ch <- y[!is.na(ch) & age0 >= 8 & age0 <= 89][, band := cut(age0, b, labels = ages)]
fwrite(merge(ch[, .(all = mean(ch), n_all = .N), keyby = band],
             ch[federation == "ESP", .(spain = mean(ch), n_spain = .N), keyby = band], by = "band"),
       "intermediate/decline_level_checks_change.csv")
fwrite(y[federation == "ESP" & birth_year >= 1990 & birth_year <= 2019,
         .(players = .N, mean = mean(r), change_of_listed = mean(ch, na.rm = TRUE), newcomers = sum(first),
           mean_newcomers = mean(r[first])), keyby = .(decade = 10 * (birth_year %/% 10), year)],
       "intermediate/decline_level_checks_young.csv")
print(gap[, .(who, country, round(mean_early), round(mean_late), round(gap), min_n_early, min_n_late)])
