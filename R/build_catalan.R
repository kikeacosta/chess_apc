# Build the Catalan Chess Federation (FCE) Elo tables, kept separate from FIDE.
# Source: https://escacs.cat/index.php/component/fce?op=25  (raw/fce/)
#   2004-2014: zips with 2-3 lists per year (.txt / real .xls)
#   2015-09 onwards: monthly "*.xls" files that are really tab-separated text
# Outputs (data/): catalan_ratings_all_lists, catalan_ratings_yearly, catalan_players
suppressPackageStartupMessages({ library(data.table); library(readxl); library(arrow) })

# Map the varying column headers to a common schema.
std_names <- c(codi = "fce_code", codigo = "fce_code", id_no = "fce_code",
               nom = "name", jugador = "name", name = "name",
               elo = "rating", rtg_nat = "rating",
               titol = "title", title = "title",
               club = "club", clubname = "club",
               partides = "games", part_sem = "games", computades = "games",
               constant = "k", constante = "k", k = "k",
               sexe = "sex", codifide = "fide_id", fechanac = "birth",
               categoria = "category", llicenciafeda = "feda_license")

read_any <- function(f) {
  if (grepl("[.]txt$", f) || !identical(readBin(f, "raw", 4), as.raw(c(0xd0, 0xcf, 0x11, 0xe0)))) {
    x <- fread(f, sep = "\t", colClasses = "character", encoding = "Latin-1", fill = TRUE, quote = "")
    x[, names(x) := lapply(.SD, function(v) iconv(v, "latin1", "UTF-8"))]
  } else {
    x <- as.data.table(suppressMessages(read_excel(f, sheet = 1, col_types = "text")))
  }
  nm <- tolower(trimws(names(x)))
  keep <- nm %in% names(std_names)
  x <- x[, which(keep), with = FALSE]
  setnames(x, unname(std_names[nm[keep]]))
  x
}

# List date for each file.
files <- c(list.files("raw/fce", pattern = "^Elo\\d{6}", full.names = TRUE),
           list.files("raw/fce/unz", recursive = TRUE, full.names = TRUE))
list_date <- function(f) {
  b <- basename(f); d <- basename(dirname(f))
  if (grepl("^Elo\\d{6}", b)) return(as.IDate(sprintf("%s-%s-01", substr(b, 4, 7), substr(b, 8, 9))))
  y <- as.integer(substr(d, 1, 4)); n <- as.integer(substr(d, 6, 6))
  # 2004-2008: two lists (Jan, Jul); 2009-2014: three lists (approx. Jan, May/Jun, Sep/Oct)
  m <- if (y <= 2008) c(1, 7)[n] else c(1, 5, 9)[n]
  as.IDate(sprintf("%d-%02d-01", y, m))
}

obs <- rbindlist(lapply(files, function(f) {
  x <- read_any(f)
  x[, `:=`(list_date = list_date(f), file = basename(f))]
  x
}), fill = TRUE)

num <- function(v) suppressWarnings(as.integer(gsub("[^0-9]", "", v)))
obs[, `:=`(fce_code = num(fce_code), rating = num(rating), games = num(games),
           k = num(k), fide_id = num(fide_id))]
obs[, name := trimws(gsub("\\s+", " ", gsub("\\s+,", ",", name)))]
obs[, sex := toupper(trimws(sex))][!sex %in% c("M", "F"), sex := NA]
obs[fide_id == 0L, fide_id := NA]
obs[title %in% c("", "NA"), title := NA]
obs <- obs[!is.na(fce_code) & !is.na(rating) & rating > 0]
obs[, year := year(list_date)]
setorder(obs, fce_code, list_date)
obs <- unique(obs, by = c("fce_code", "list_date"))

# FCE code -> FIDE ID crosswalk (2012-2014 files carry the FIDE ID).
xwalk <- obs[!is.na(fide_id), .N, by = .(fce_code, fide_id)][order(fce_code, -N)][!duplicated(fce_code)]
obs[rating < 500, rating := NA]   # a few typos (e.g. "170")
obs <- obs[!is.na(rating)]

# Extend the crosswalk by exact normalized-name match against FIDE players,
# accepted only when the name is unique on both sides.
norm <- function(x) {
  x <- toupper(stringi::stri_trans_general(x, "Latin-ASCII"))
  x <- gsub("[^A-Z, ]", "", x); x <- gsub("\\s*,\\s*", ",", x); trimws(gsub("\\s+", " ", x))
}
fp <- as.data.table(read_parquet("data/players.parquet"))[!is.na(fide_id), .(fide_id, key = norm(name))]
fp <- fp[, if (.N == 1L) .SD, by = key]
cn <- unique(obs[!fce_code %in% xwalk$fce_code, .(fce_code, name)])[, key := norm(name)]
cn <- unique(cn[, .(fce_code, key)])[, if (.N == 1L) .SD, by = key]
name_match <- merge(cn, fp, by = "key")[!fide_id %in% xwalk$fide_id]
xwalk <- rbind(xwalk[, .(fce_code, fide_id, link = "fce_file")],
               name_match[, .(fce_code, fide_id, link = "name_match")])

obs[, fide_id := NULL]
obs <- merge(obs, xwalk[, .(fce_code, fide_id, fide_link = link)], by = "fce_code", all.x = TRUE)

# Players: most recent name/club/title; most frequent recorded sex.
last <- obs[order(fce_code, list_date)][!duplicated(fce_code, fromLast = TRUE)]
sexm <- obs[!is.na(sex), .N, by = .(fce_code, sex)][order(fce_code, -N)][!duplicated(fce_code), .(fce_code, sex)]
players <- obs[, .(first_year = min(year), last_year = max(year), n_lists = .N,
                   peak_rating = max(rating)), by = fce_code]
players <- merge(players, last[, .(fce_code, fide_id, fide_link, name, club, title, category)], by = "fce_code")
players <- merge(players, sexm, by = "fce_code", all.x = TRUE)

# One Catalan Elo per year: first list of the year (January).
yearly <- obs[order(fce_code, list_date)][!duplicated(obs[order(fce_code, list_date), .(fce_code, year)]),
              .(fce_code, fide_id, year, list_date, rating, games, k, club, title)]

out <- list(catalan_players = players, catalan_ratings_yearly = yearly,
            catalan_ratings_all_lists = obs[, .(fce_code, fide_id, list_date, name, sex, rating,
                                                games, k, title, club, category, file)])
for (n in names(out)) {
  fwrite(out[[n]], sprintf("data/%s.csv.gz", n))
  write_parquet(out[[n]], sprintf("data/%s.parquet", n))
  message(sprintf("%-26s %8d rows", n, nrow(out[[n]])))
}
