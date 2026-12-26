# Two checks behind section 4.1 of docs/S2_decline_after_40.html (mean Elo by birth cohort), standard ratings, January lists 2005-2026,
# active players, 2024 reform undone.
#   change mean within-player annual change by age, 8-89, all federations and Spain: where the change turns negative
#   young  Spain, born 1990s-2010s: mean Elo of the cohort by year, mean change of those already listed, and number and
#          mean rating of the newcomers: why a cohort's mean can fall while its players improve
# The gap in mean Elo at 58-62 between cohorts, also in section 4.1, comes from R/plot_reves_selection.R (reves_selection_levels.csv).
# Output: intermediate/decline_level_checks_{change,young}.csv    Usage: Rscript R/decline_level_checks.R
suppressPackageStartupMessages({library(data.table); library(arrow); library(dplyr, warn.conflicts = FALSE)})
setDTthreads(2)
ds <- open_dataset("data/ratings_yearly.parquet")
y <- as.data.table(ds |> filter(year >= 2005, inactive == FALSE) |> select(player_id, year, rating) |> collect())
p <- as.data.table(open_dataset("data/players.parquet") |> select(player_id, birth_year, federation) |>
                     filter(!is.na(birth_year), !is.na(federation)) |> collect())
y <- p[y, on = "player_id", nomatch = 0][, r := as.numeric(rating)][year >= 2025 & r < 2000, r := (r - 800) / 0.6]
y[, rating := NULL]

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
