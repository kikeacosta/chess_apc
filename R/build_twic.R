# Build a game-level database from The Week in Chess (TWIC) and join it to the
# FIDE player database (birth year, sex, federation).
#
# TWIC (theweekinchess.com) publishes a weekly PGN of master games. PGN zips
# exist from issue 920 (June 2012) on; earlier issues are ChessBase-only. From
# 920 virtually every game carries WhiteFideId / BlackFideId tags, so games
# link to data/players by FIDE ID.
#
# Usage (from the project root, after R/build.R):
#   Rscript R/build_twic.R [from=920] [to=latest] [download=TRUE]
#     from, to   TWIC issue range; `to` defaults to probing for the latest issue
#     download   FALSE = only parse zips already in raw/twic/
#
# Inputs
#   raw/twic/twicNNNNg.zip    downloaded here (skipped when already present)
#   data/players.parquet      from R/build.R
# Outputs (data/, each as .csv.gz and .parquet)
#   twic_games         one row per game: tags, number of moves, time-control
#                      class, online flag, both players' birth year / sex / fed
#   twic_player_games  one row per player x game (long): player's and
#                      opponent's Elo, score, Elo-expected score, age, cohort.
#                      The table for APC models of performance vs. rating.
# Cache
#   raw/twic/hdr/twicNNNN.rds parsed headers per issue (delete to re-parse)
#
# Caveats
#   - TWIC has no TimeControl tag. `tc` is guessed from the Event name
#     (rapid / blitz / bullet / chess960, Titled Tuesday = blitz, "3-0" style
#     notation by base minutes); other over-the-board games are "standard",
#     other online games "unknown". Rapid/blitz tie-breaks inside classical
#     events are not caught. For classical-only analyses use
#     tc == "standard" & !online.
#   - `online` = Site ends in "INT" (e.g. "chess.com INT"). Since ~2020 online
#     events (mostly Titled Tuesday) are a large share of TWIC games.
#   - TWIC sometimes re-publishes corrected games in a later issue; duplicates
#     (same date, players, round, event) keep the latest issue.
#   - Elo in the PGN is the player's rating at the time of the event (as given
#     by TWIC), not the January list used in ratings_yearly.
suppressPackageStartupMessages({ library(data.table); library(arrow); library(curl) })

args <- commandArgs(trailingOnly = TRUE)
arg <- function(i, default) if (length(args) >= i && nzchar(args[i])) args[i] else default
from     <- as.integer(arg(1, 920))
to       <- arg(2, NA)
download <- as.logical(arg(3, TRUE))

zip_dir <- "raw/twic"; hdr_dir <- file.path(zip_dir, "hdr")
dir.create(hdr_dir, recursive = TRUE, showWarnings = FALSE)
dir.create("data", showWarnings = FALSE)

# ---------------------------------------------------------------- download
# The site's mod_security rejects requests without a browser-like User-Agent.
# A missing issue returns an HTML 404 page, so check for the zip magic "PK".
ua <- "Mozilla/5.0 (Windows NT 10.0; Win64; x64) chess_apc research script"
zip_path <- function(n) file.path(zip_dir, sprintf("twic%dg.zip", n))
is_zip <- function(f) file.exists(f) && identical(readBin(f, "raw", 2L), charToRaw("PK"))

fetch_issue <- function(n) {
  f <- zip_path(n)
  if (is_zip(f)) return(TRUE)
  h <- new_handle(useragent = ua, failonerror = FALSE)
  res <- tryCatch(curl_fetch_disk(sprintf("https://theweekinchess.com/zips/twic%dg.zip", n), f, handle = h),
                  error = function(e) NULL)
  ok <- !is.null(res) && res$status_code == 200L && is_zip(f)
  if (!ok) unlink(f)
  Sys.sleep(1)  # be polite to a one-person site
  ok
}

if (download) {
  if (is.na(to)) {
    # Probe forward until two consecutive issues are missing.
    n <- from; misses <- 0L; last_ok <- NA_integer_
    while (misses < 2L) {
      if (fetch_issue(n)) { last_ok <- n; misses <- 0L } else misses <- misses + 1L
      if (n %% 50L == 0L) message("  issue ", n)
      n <- n + 1L
    }
    to <- last_ok
  } else {
    to <- as.integer(to)
    for (n in from:to) if (!fetch_issue(n)) message("  issue ", n, " not available")
  }
  message("TWIC issues ", from, "-", to, " downloaded")
} else {
  have <- as.integer(sub("twic(\\d+)g\\.zip", "\\1", list.files(zip_dir, "^twic\\d+g\\.zip$")))
  to <- if (is.na(to)) max(have) else as.integer(to)
}

# ---------------------------------------------------------------- parse
tags <- c("Event", "Site", "Date", "Round", "White", "Black", "Result",
          "WhiteTitle", "BlackTitle", "WhiteElo", "BlackElo", "ECO",
          "WhiteFideId", "BlackFideId", "EventDate")

parse_issue <- function(n) {
  cache <- file.path(hdr_dir, sprintf("twic%d.rds", n))
  if (file.exists(cache)) return(readRDS(cache))
  f <- zip_path(n)
  if (!is_zip(f)) return(NULL)
  pgn <- unzip(f, list = TRUE)$Name
  pgn <- pgn[grepl("\\.pgn$", pgn, ignore.case = TRUE)][1]
  con <- unz(f, pgn); on.exit(close(con))
  x <- readLines(con, warn = FALSE, encoding = "UTF-8")
  x <- iconv(x, "UTF-8", "UTF-8", sub = "?")  # a few old issues have stray latin1 bytes
  x <- trimws(x)
  game <- cumsum(startsWith(x, "[Event "))
  dt <- data.table(game, x)[game > 0L & nzchar(x)]
  is_tag <- startsWith(dt$x, "[")

  hdr <- dt[is_tag, .(game, key = sub("^\\[(\\w+) .*", "\\1", x),
                      val = sub('^\\[\\w+ "(.*)"\\]$', "\\1", x))][key %in% tags]
  hdr <- dcast(hdr, game ~ key, value.var = "val", fun.aggregate = function(v) v[1], fill = NA)
  for (t in setdiff(tags, names(hdr))) set(hdr, j = t, value = NA_character_)

  # Number of moves = last move number in the movetext (the final line may
  # hold only the last black move and the result, so look at the last two).
  mv <- dt[!is_tag, .(last = paste(tail(x, 2L), collapse = " ")), by = game]
  mv[, n_moves := suppressWarnings(as.integer(sub(".*?(\\d+)\\.(?!.*\\d+\\.).*", "\\1", last, perl = TRUE)))]
  hdr <- merge(hdr, mv[, .(game, n_moves)], by = "game", all.x = TRUE)
  hdr[, issue := n]
  saveRDS(hdr, cache)
  hdr
}

issues <- from:to
message("Parsing ", length(issues), " issues ...")
g <- rbindlist(lapply(issues, parse_issue), use.names = TRUE, fill = TRUE)
setnames(g, c("Event", "Site", "Date", "Round", "White", "Black", "Result", "WhiteTitle",
              "BlackTitle", "WhiteElo", "BlackElo", "ECO", "WhiteFideId", "BlackFideId", "EventDate"),
         c("event", "site", "date", "round", "white", "black", "result", "white_title",
           "black_title", "white_elo", "black_elo", "eco", "white_fide_id", "black_fide_id", "event_date"))
g[, game := NULL]

# ---------------------------------------------------------------- clean
g[, date := as.IDate(gsub("\\.", "-", date), optional = TRUE)]
g[, event_date := as.IDate(gsub("\\.", "-", event_date), optional = TRUE)]
# Date typos (e.g. 2013 for 2012): fall back to EventDate when they disagree by
# more than ~2 months, or when Date is missing.
g[is.na(date) | (!is.na(event_date) & abs(as.integer(date - event_date)) > 60L), date := event_date]
g[, year := year(date)]
for (v in c("white_elo", "black_elo", "white_fide_id", "black_fide_id"))
  set(g, j = v, value = suppressWarnings(as.integer(g[[v]])))
for (v in c("white_elo", "black_elo")) set(g, i = which(g[[v]] == 0L), j = v, value = NA_integer_)
for (v in c("white_fide_id", "black_fide_id")) set(g, i = which(g[[v]] == 0L), j = v, value = NA_integer_)
g[, score_white := fcase(result == "1-0", 1, result == "0-1", 0, result == "1/2-1/2", 0.5)]

ev <- tolower(g$event)
g[, online := grepl("\\bINT$", site)]
# Time-control notation in online event names, e.g. "1st 3-0 Thu ..." or "5+3"
# (not over the board, where "26-27" is a league season).
tc_min <- suppressWarnings(as.integer(sub(".*\\b(\\d{1,2})[-+]\\d{1,2}\\b.*", "\\1", ev)))
tc_min[!grepl("\\b\\d{1,2}[-+]\\d{1,2}\\b", ev) | !g$online] <- NA
g[, tc := fcase(grepl("960|freestyle|fischer random", ev), "chess960",
                grepl("bullet", ev) | (!is.na(tc_min) & tc_min < 3L), "bullet",
                grepl("blitz|titled tue|titled arena|speedchess|speed chess|armageddon", ev) |
                  (!is.na(tc_min) & tc_min < 10L), "blitz",
                grepl("rapid|rpd|\\bquick", ev) | (!is.na(tc_min) & tc_min < 60L), "rapid",
                online, "unknown",   # online event with no time-control clue
                default = "standard")]

# Duplicates across issues: keep the latest version.
setorder(g, -issue)
n0 <- nrow(g)
g <- unique(g, by = c("date", "white_fide_id", "black_fide_id", "white", "black", "round", "event"))
message(sprintf("%d games parsed, %d duplicates removed", n0, n0 - nrow(g)))
setorder(g, date, event, round)

# ---------------------------------------------------------------- join players
pl <- read_parquet("data/players.parquet", col_select = c("player_id", "fide_id", "birth_year", "sex", "federation"))
setDT(pl)
pl <- pl[!is.na(fide_id) & player_id == as.character(fide_id)]  # modern FIDE identity, not OB: splits
pl <- unique(pl, by = "fide_id")
for (side in c("white", "black")) {
  m <- pl[, .(fide_id, birth_year, sex, federation)]
  setnames(m, c(paste0(side, "_fide_id"), paste0(side, c("_birth_year", "_sex", "_fed"))))
  g <- merge(g, m, by = paste0(side, "_fide_id"), all.x = TRUE, sort = FALSE)
}
setcolorder(g, c("issue", "date", "year", "event", "site", "round", "tc", "online",
                 "white", "white_fide_id", "white_title", "white_elo", "white_birth_year", "white_sex", "white_fed",
                 "black", "black_fide_id", "black_title", "black_elo", "black_birth_year", "black_sex", "black_fed",
                 "result", "score_white", "n_moves", "eco", "event_date"))
setorder(g, date, event, round)

# ---------------------------------------------------------------- long table
long_side <- function(side, opp, colour) {
  s <- function(v) g[[paste0(side, "_", v)]]; o <- function(v) g[[paste0(opp, "_", v)]]
  data.table(game_id = g$game_id, date = g$date, year = g$year, tc = g$tc, online = g$online,
             colour = colour, fide_id = s("fide_id"), birth_year = s("birth_year"), sex = s("sex"),
             fed = s("fed"), title = s("title"), elo = s("elo"),
             opp_fide_id = o("fide_id"), opp_elo = o("elo"), opp_birth_year = o("birth_year"),
             score = if (colour == "W") g$score_white else 1 - g$score_white, n_moves = g$n_moves)
}
g[, game_id := .I]
pg <- rbind(long_side("white", "black", "W"), long_side("black", "white", "B"))
pg[, `:=`(age = year - birth_year, cohort = birth_year,
          expected = 1 / (1 + 10^((opp_elo - elo) / 400)))]
pg[, surplus := score - expected]
setorder(pg, game_id, colour)
setcolorder(g, "game_id")

# ---------------------------------------------------------------- write
fwrite(g, "data/twic_games.csv.gz");         write_parquet(g, "data/twic_games.parquet")
fwrite(pg, "data/twic_player_games.csv.gz"); write_parquet(pg, "data/twic_player_games.parquet")

# ---------------------------------------------------------------- summary
message(sprintf("\n%d games, %s to %s, %d distinct FIDE IDs",
                nrow(g), min(g$date, na.rm = TRUE), max(g$date, na.rm = TRUE),
                uniqueN(c(g$white_fide_id, g$black_fide_id), na.rm = TRUE)))
message(sprintf("player-games: %.1f%% with FIDE ID, %.1f%% linked to a birth year, %.1f%% with both Elos",
                100 * mean(!is.na(pg$fide_id)), 100 * mean(!is.na(pg$birth_year)),
                100 * mean(!is.na(pg$elo) & !is.na(pg$opp_elo))))
print(g[, .N, by = .(tc, online)][order(-N)])
print(g[, .(games = .N, online_share = round(mean(online), 2)), by = year][order(year)])
