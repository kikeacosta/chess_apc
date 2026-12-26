# Rated games and K-factor per player from every FIDE rating list: standard 2005-2026, rapid and blitz
# 2012-2026 (tc=rapid, tc=blitz).
#
# The main panel (R/build.R) uses one January list a year, which shows only the games of the last
# rating period. Every list published in between is needed to know how many games stand behind a
# year's rating change and which K-factor was applied.
#
# Lists. Quarterly (Jan, Apr, Jul, Oct) to Jul 2009, every two months (Jan, Mar, ... Nov) from Sep 2009
# to Jul 2012, monthly from Aug 2012. Files: monYYfrl.zip to Aug 2012, standard_monYYfrl.zip after.
# R/download_fide.R fetches them: Januaries are read from raw/fide/, the rest from raw/fide_monthly/.
# Lists stay zipped: each is extracted to a temporary folder, read and deleted (unzipped, all of them would
# take about 9 GB). K is published only from late 2012; before that it is NA, not imputed.
# Rapid and blitz: monthly from Jul 2012, all in raw/fide_monthly/ (rapid_monYYfrl.zip, blitz_monYYfrl.zip). The
# panel is data/ratings_yearly_<tc>.parquet (R/build_rapid_blitz.R), parsed lists go to raw/fide_monthly/parsed_<tc>/
# and the outputs get the suffix _<tc>. step=all leaves out the list-level table, which nothing uses; step=combine writes it.
#
# Timing. The list of date L carries the ratings after the rating period that ends at L, and `games` are
# the games rated in that period. The change from the January list of year t-1 to that of year t is
# therefore the sum over the lists published after January t-1, up to and including January t.
#
# Outputs (data/):
#   fide_monthly_games.parquet     one row per player x list: fide_id, list_date, rating, games, k, inactive
#                                  (rated players only; one row group per list, ordered by date)
#   player_year_activity.parquet   one row per player x year t of data/ratings_yearly (2006 on) with a
#                                  January rating in both t-1 and t. A rating filled from a nearby list counts
#                                  too (filled_from in ratings_yearly); its games period does not match exactly:
#     player_id, fide_id, year, rating_prev, rating
#     lists, lists_expected    lists the player is on / lists published in the 12 months
#     games, lists_with_games  games rated in the 12 months, and in how many lists they appear
#     k_mean                   K weighted by games (NA without games or without a published K)
#     k_last                   last published K in the 12 months
#     games_no_k               games in lists without a published K
#     and, for year 2025 only, the 2024 reform (new scale from the list of 1 March 2024):
#     games_pre_reform, games_post_reform, rating_feb24, rating_mar24 (new scale)
#
#   rise_oct2022_<tc>.parquet      rapid and blitz only. On the list of 1 October 2022 FIDE moved every rapid or blitz
#                                  rating more than 100 points below the player's standard rating up to exactly 100
#                                  below (one-off change, FIDE document CM2-2022/29). One row per player moved:
#                                  player_id, before (September 2022), standard (October 2022), rise
#                                  = standard - 100 - before. undo_rise() in R/plot_common.R takes it out.
#
# Usage: Rscript R/build_fide_monthly.R [tc=standard|rapid|blitz] [from=200501] [to=202612] [step=all|parse|combine|activity|rise]
#        [part=1/1] [raw=raw] [data=data]
#   step=parse with part=1/2, part=2/2 parses in two processes; parsed lists are cached
#   in raw/fide_monthly/parsed/, so later runs only parse new files.
suppressPackageStartupMessages({ library(data.table); library(arrow) })
source("R/parse_fide.R")
opt <- list(tc = "standard", from = "200501", to = "202612", step = "all", part = "1/1", raw = "raw", data = "data")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
stopifnot(opt$step %in% c("all", "parse", "combine", "activity", "rise"))
stopifnot(opt$tc %in% c("standard", "rapid", "blitz")); fast <- opt$tc != "standard"; sfx <- if (fast) paste0("_", opt$tc) else ""
root <- file.path(opt$raw, "fide_monthly"); cache <- file.path(root, paste0("parsed", sfx))
dir.create(cache, showWarnings = FALSE, recursive = TRUE); dir.create(opt$data, showWarnings = FALSE)

# Schedule -----------------------------------------------------------------------------------
mon <- c("jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec")
sched <- CJ(y = 2005:2100, m = 1:12)[, ym := y * 100L + m][ym >= as.integer(opt$from) & ym <= as.integer(opt$to)]
sched <- sched[(ym <= 200907 & m %in% c(1, 4, 7, 10)) | (ym >= 200909 & ym <= 201207 & m %% 2 == 1) | ym >= 201208]
if (fast) sched <- sched[ym >= 201207]
sched[, `:=`(name = paste0(if (fast) paste0(opt$tc, "_") else fifelse(ym <= 201208, "", "standard_"), mon[m], sprintf("%02d", y %% 100L), "frl"),
             list_date = as.IDate(sprintf("%d-%02d-01", y, m)))]
sched[, zip := { a <- sprintf("%s/fide/%s.zip", opt$raw, name); fifelse(file.exists(a), a, sprintf("%s/%s.zip", root, name)) }]

have <- sched[file.exists(zip)]
if (nrow(have) < nrow(sched)) message(sprintf("%d of %d lists missing: %s%s", nrow(sched) - nrow(have), nrow(sched),
  paste(head(sched[!file.exists(zip), name], 6), collapse = ", "), if (nrow(sched) - nrow(have) > 6) " ..." else ""))

# Parse ----------------------------------------------------------------------------------------
parsed_path <- function(ym) sprintf("%s/%d.parquet", cache, ym)
if (opt$step %in% c("all", "parse")) {
  pt <- as.integer(strsplit(opt$part, "/")[[1]])
  todo <- have[!file.exists(parsed_path(ym))]
  todo <- todo[seq_len(.N) %% pt[2] == pt[1] - 1L]
  for (i in seq_len(nrow(todo))) {
    f <- unzip(todo$zip[i], list = TRUE)$Name; f <- grep("[.]txt$", f, ignore.case = TRUE, value = TRUE)[1]
    txt <- unzip(todo$zip[i], files = f, exdir = tempdir())
    x <- parse_fide_games(txt, todo$name[i]); unlink(txt)
    x <- unique(x[!is.na(rating), .(fide_id, list_date = todo$list_date[i], rating, games, k, inactive)], by = "fide_id")
    setkey(x, fide_id)
    tmp <- paste0(parsed_path(todo$ym[i]), ".part"); write_parquet(x, tmp); file.rename(tmp, parsed_path(todo$ym[i]))
    message(sprintf("%-20s %7d rated, %4.1f%% with games, K published for %3.0f%%", todo$name[i], nrow(x), 100 * mean(x$games > 0, na.rm = TRUE), 100 * mean(!is.na(x$k))))
    rm(x); invisible(gc())
  }
}

# Combine: one file, one row group per list, written list by list to keep memory low ---------------
lists <- have[file.exists(parsed_path(ym))]
out_games <- file.path(opt$data, sprintf("fide_monthly_games%s.parquet", sfx))
if (opt$step == "combine" || (opt$step == "all" && !fast)) {
  sch <- schema(fide_id = int32(), list_date = date32(), rating = int16(), games = int16(), k = int8(), inactive = bool())
  sink <- FileOutputStream$create(paste0(out_games, ".part"))
  w <- ParquetFileWriter$create(sch, sink, properties = ParquetWriterProperties$create(names(sch), compression = "zstd"))
  n <- 0
  for (f in parsed_path(lists$ym)) { tb <- read_parquet(f, as_data_frame = FALSE)$cast(sch); w$WriteTable(tb, chunk_size = tb$num_rows); n <- n + tb$num_rows }
  w$Close(); sink$close(); file.rename(paste0(out_games, ".part"), out_games)
  message(sprintf("%s: %s rows, %d lists", out_games, format(n, big.mark = ","), nrow(lists)))
}

# Player x year ----------------------------------------------------------------------------------
if (opt$step %in% c("all", "activity")) {
  # Panel players whose January ratings exist in both t-1 and t. "<id>~k" are earlier holders of a reused ID.
  y <- as.data.table(read_parquet(file.path(opt$data, sprintf("ratings_yearly%s.parquet", sfx)), col_select = c("player_id", "year", "list_date", "rating")))
  y <- y[year >= 2005 & month(list_date) == 1 & !startsWith(player_id, "OB:")]
  y[, fide_id := as.integer(sub("~.*$", "", player_id))]
  setkey(y, player_id, year)
  y[, `:=`(rating_prev = shift(rating), py = shift(year)), by = player_id]
  y <- y[py == year - 1L, .(player_id, fide_id, year, rating_prev, rating)]
  lists[, year := fifelse(m == 1L, y, y + 1L)]                                 # January closes the year
  expected <- sched[, .(lists_expected = .N), by = .(year = fifelse(m == 1L, y, y + 1L))]
  res <- rbindlist(lapply(sort(intersect(unique(y$year), unique(lists$year))), function(t) {
    x <- rbindlist(lapply(parsed_path(lists[year == t, ym]), read_parquet))
    x <- x[fide_id %in% y[year == t, fide_id]]
    # Plain sums and last() by player are optimised by data.table; conditional sums over 500,000 groups are not.
    x[is.na(games), games := 0L]
    x[, `:=`(played = as.integer(games > 0L), gk = fifelse(is.na(k), 0L, games))][, kg := fifelse(is.na(k), 0L, k * games)]
    a <- x[, .(lists = .N, games = sum(games), lists_with_games = sum(played), kg = sum(kg), gk = sum(gk)), by = fide_id]
    a <- merge(a, x[!is.na(k), .(k_last = last(k)), by = fide_id], by = "fide_id", all.x = TRUE)      # x is in date order
    a[, `:=`(k_mean = fifelse(gk > 0, kg / gk, NA_real_), games_no_k = games - gk)][, c("kg", "gk") := NULL]
    if (t == 2025L) {                                        # the list of 1 March 2024 is the first on the new scale
      x[, late := fifelse(list_date > as.IDate("2024-03-01"), games, 0L)]
      r <- x[, .(games_post_reform = sum(late), games_pre_reform = sum(games)), by = fide_id][, games_pre_reform := games_pre_reform - games_post_reform]
      a <- Reduce(function(p, q) merge(p, q, by = "fide_id", all.x = TRUE),
                  list(a, r, x[list_date == as.IDate("2024-02-01"), .(fide_id, rating_feb24 = rating)],
                       x[list_date == as.IDate("2024-03-01"), .(fide_id, rating_mar24 = rating)]))
    }
    a[, year := t]
    message(t, ": ", x[, uniqueN(list_date)], " lists, ", nrow(a), " players")
    a
  }), fill = TRUE)
  act <- merge(y, res, by = c("fide_id", "year"))
  act <- merge(act, expected, by = "year")
  first <- c("player_id", "fide_id", "year", "rating_prev", "rating", "lists", "lists_expected", "games", "lists_with_games", "k_mean", "k_last", "games_no_k")
  setcolorder(act, first); setkey(act, player_id, year)
  write_parquet(act, file.path(opt$data, sprintf("player_year_activity%s.parquet", sfx)))
  message(sprintf("data/player_year_activity%s.parquet: %s player-years, %d-%d", sfx, format(nrow(act), big.mark = ","), min(act$year), max(act$year)))
}

# One-off change of October 2022 (rapid and blitz) -----------------------------------------------------
if (fast && opt$step %in% c("all", "rise")) {
  rd <- function(dir, ym) as.data.table(read_parquet(sprintf("%s/%s/%d.parquet", root, dir, ym)))
  x <- merge(rd(basename(cache), 202209)[, .(fide_id, before = rating)], rd("parsed", 202210)[, .(fide_id, standard = rating)], by = "fide_id")
  x <- merge(x[standard - before > 100], rd(basename(cache), 202210)[, .(fide_id, after = rating)], by = "fide_id")
  stopifnot(x[, all(after >= standard - 100)])                                 # the rule holds for everyone
  x <- x[, .(player_id = as.character(fide_id), before, standard, rise = standard - 100L - before)]
  write_parquet(x, file.path(opt$data, sprintf("rise_oct2022%s.parquet", sfx)))
  message(sprintf("data/rise_oct2022%s.parquet: %s players moved up, mean %.0f points", sfx, format(nrow(x), big.mark = ","), mean(x$rise)))
}
