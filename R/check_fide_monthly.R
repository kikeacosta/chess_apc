# Checks on the tables of R/build_fide_monthly.R, and activity after 40 by age and year.
#
#   1. The light reader gives the same values as the full parser (four lists of different layouts).
#   2. January ratings equal data/ratings_yearly.
#   3. By list: players, games and K coverage, and whether ratings move only when games are reported:
#      a rating should not change without games, nor by more than K x games.
#   4. By player-year: the January-to-January change is zero when the 12 months add up to no games, and how
#      much of the change comes from lists without games.
#   5. Mean games a year and K by age band and year, players aged 40+ active in both January lists.
#
# Output: intermediate/fide_monthly_coverage.csv (3), intermediate/activity_age_year.csv (5), printed summary.
# tc=rapid or tc=blitz checks those systems; the two files get the suffix _rapid or _blitz.
# Usage: Rscript R/check_fide_monthly.R [tc=standard|rapid|blitz] [raw=raw] [data=data]
suppressPackageStartupMessages({ library(data.table); library(arrow) })
source("R/parse_fide.R")
opt <- list(tc = "standard", raw = "raw", data = "data")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
stopifnot(opt$tc %in% c("standard", "rapid", "blitz")); fast <- opt$tc != "standard"; sfx <- if (fast) paste0("_", opt$tc) else ""
cache <- file.path(opt$raw, paste0("fide_monthly/parsed", sfx))
rd <- function(f, ...) as.data.table(read_parquet(f, ...))
files <- list.files(cache, "^\\d{6}[.]parquet$", full.names = TRUE)
ym <- as.integer(sub("[.]parquet$", "", basename(files)))

# 1 ---------------------------------------------------------------------------------------------
for (z in if (fast) sprintf("fide_monthly/%s_%s", opt$tc, c("aug12frl", "sep12frl", "jan17frl")) else
          c("fide/jan05frl", "fide/jan07frl", "fide_monthly/aug12frl", "fide_monthly/standard_sep12frl")) {
  p <- file.path(opt$raw, paste0(z, ".zip")); if (!file.exists(p)) next
  txt <- unzip(p, exdir = tempdir()); txt <- grep("[.]txt$", txt, ignore.case = TRUE, value = TRUE)[1]
  a <- parse_fide_file(txt, basename(z))[, .(fide_id, rating, games, k, inactive)]
  b <- parse_fide_games(txt, basename(z)); unlink(txt)
  cat(sprintf("reader = full parser, %-18s %s\n", basename(z), isTRUE(all.equal(a, b, check.attributes = FALSE))))
}

# 2 ---------------------------------------------------------------------------------------------
y <- rd(file.path(opt$data, sprintf("ratings_yearly%s.parquet", sfx)), col_select = c("player_id", "year", "list_date", "rating", "games", "inactive"))
y <- y[year >= 2005 & month(list_date) == 1 & !startsWith(player_id, "OB:")]
y[, fide_id := as.integer(sub("~.*$", "", player_id))]
jan <- rbindlist(lapply(files[ym %% 100 == 1], rd))[, year := year(list_date)]
m <- merge(y, jan, by = c("fide_id", "year"), all = TRUE, suffixes = c("", "_m"))
cat(sprintf("January ratings: %s in both, %d only in ratings_yearly, %d only in the monthly table; different rating %d, games %d, inactive flag %d\n",
  format(m[!is.na(rating) & !is.na(rating_m), .N], big.mark = ","), m[is.na(rating_m), .N], m[is.na(rating), .N],
  m[rating != rating_m, .N], m[games != games_m, .N], m[inactive != inactive_m, .N]))
rm(jan, m); invisible(gc())

# 3 ---------------------------------------------------------------------------------------------
prev <- NULL; moved <- list()
cov <- rbindlist(lapply(files, function(f) {
  x <- rd(f); setkey(x, fide_id)
  r <- x[, .(list_date = list_date[1], rated = .N, inactive = mean(inactive), games_known = mean(!is.na(games)), k_known = mean(!is.na(k)),
             with_games = mean(games > 0, na.rm = TRUE), games = sum(games, na.rm = TRUE), max_games = max(games, na.rm = TRUE))]
  if (!is.null(prev)) {
    j <- x[prev, on = "fide_id", nomatch = 0][, ch := rating - i.rating]
    moved[[f]] <<- j[games == 0 & ch != 0, .(fide_id, list_date, ch)]
    r[, `:=`(both = nrow(j), changed_no_games = j[games == 0, mean(ch != 0)], changed_with_games = j[games > 0, mean(ch != 0)],
             over_k_games = j[games > 0 & !is.na(k), if (.N) mean(abs(ch) > k * games + 1) else NA_real_])]
  }
  prev <<- x[, .(fide_id, rating)]
  r
}), fill = TRUE)
num <- setdiff(names(cov), "list_date"); cov[, (num) := lapply(.SD, function(v) if (is.double(v)) round(v, 4) else v), .SDcols = num]
fwrite(cov, sprintf("intermediate/fide_monthly_coverage%s.csv", sfx))
cat("\nLists by year\n")
print(cov[, .(lists = .N, rated = round(mean(rated)), games_known = min(games_known), k_known = round(mean(k_known), 2), million_games = round(sum(games) / 1e6, 2),
              changed_no_games = round(max(changed_no_games, na.rm = TRUE), 4), changed_with_games = round(min(changed_with_games, na.rm = TRUE), 3),
              over_k_games = if (all(is.na(over_k_games))) NA_real_ else round(max(over_k_games, na.rm = TRUE), 4)), by = .(year = year(list_date))])

odd <- cov[changed_no_games > 0.5, format(list_date)]
cat("\nLists where most ratings move without games (only 2024-03-01, the reform, is expected):", odd, "\n")
# Net change of the year that comes from lists without games, leaving out the reform itself.
moved <- rbindlist(moved)[list_date != as.IDate("2024-03-01")]
moved <- moved[, .(no_game_change = sum(ch)), by = .(fide_id, year = year(list_date) + (month(list_date) > 1L))]

# 4 and 5 -----------------------------------------------------------------------------------------
act <- rd(file.path(opt$data, sprintf("player_year_activity%s.parquet", sfx)))
pl <- rd(file.path(opt$data, sprintf("players%s.parquet", sfx)), col_select = c("player_id", "birth_year"))
fl <- y[, .(player_id, year, inactive)]
act <- merge(act, pl, by = "player_id")[!is.na(birth_year)]
act <- merge(act, moved, by = c("fide_id", "year"), all.x = TRUE)[is.na(no_game_change), no_game_change := 0L]
act <- merge(act, fl, by = c("player_id", "year"))
act <- merge(act, fl[, .(player_id, year = year + 1L, inactive_prev = inactive)], by = c("player_id", "year"))
act <- act[inactive == FALSE & inactive_prev == FALSE][, age := year - 1L - birth_year][between(age, 40, 89)]
act[, band := cut(age, c(39, 49, 59, 69, 79, 89), labels = c("40-49", "50-59", "60-69", "70-79", "80-89"))]
cat(sprintf("\nPlayer-years aged 40-89, active in both Januaries: %s; on every list of the year %.1f%%\n", format(nrow(act), big.mark = ","), 100 * act[, mean(lists == lists_expected)]))
print(act[, .(n = .N, no_games = round(mean(games == 0), 3), unchanged = round(mean(rating == rating_prev), 3),
              changed_when_no_games = round(mean((rating != rating_prev)[games == 0]), 4),
              unchanged_with_games = round(mean((rating == rating_prev)[games > 0]), 4),
              all_lists = round(mean(lists == lists_expected), 3), moved_without_games = round(mean(no_game_change != 0), 3),
              no_game_change = round(mean(no_game_change), 2), k_x_games = round(mean(k_mean * games, na.rm = TRUE))), keyby = year], digits = 4)
tab <- act[, .(player_years = .N, games_mean = round(mean(games), 2), games_median = as.numeric(median(games)), games_if_any = round(mean(games[games > 0]), 2), no_games = round(mean(games == 0), 4),
               k_mean = round(sum(k_mean * games, na.rm = TRUE) / sum(games[!is.na(k_mean)]), 2)), keyby = .(year, band)]
fwrite(tab, sprintf("intermediate/activity_age_year%s.csv", sfx))
cat("\nMean games a year\n"); print(dcast(tab, year ~ band, value.var = "games_mean"))
cat("\nMean games a year, players with at least one\n"); print(dcast(tab, year ~ band, value.var = "games_if_any"))
cat("\nMean K, weighted by games\n"); print(dcast(tab[!is.na(k_mean)], year ~ band, value.var = "k_mean"))
