# Build the centralized chess player database.
#
# Sources
#   raw/olimpbase/all.csv  OlimpBase digitized FIDE lists 1967-2001 (www.olimpbase.org/Elo)
#   raw/fide/*frl/         FIDE January standard lists 2002-2026 (ratings.fide.com)
#   raw/fide/players_list/ FIDE current full player list (all registered players)
#   raw/fide_monthly/      the other FIDE lists (R/download_fide.R), only to fill federations that a January
#                          list leaves out (intermediate/fide_fill_lists.csv, R/check_fide_gaps.R)
#
# Outputs (data/)
#   players.csv.gz          one row per player: id, name, sex, birth date/year, federation
#   ratings_yearly.csv.gz   long: player x year -> standard Elo (first list of each year)
#   ratings_all_lists.csv.gz long: every list observation (all OlimpBase lists + FIDE Januaries)
#   ratings_wide.csv.gz     wide: one row per player, one column per year
#   *.parquet               same tables in Parquet
# Rows with a date in filled_from are not in that January list: see "missing federations" below.
#
# Usage (from the project root): Rscript R/build.R [raw=raw] [out=data] [workers=2]
suppressPackageStartupMessages({ library(data.table); library(arrow) })
source("R/parse_fide.R")
opt <- list(raw = "raw", out = "data", workers = "2")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub("^[^=]*=", "", x)
dir.create(opt$out, showWarnings = FALSE)

# ---------------------------------------------------------------- OlimpBase
ob <- fread(file.path(opt$raw, "olimpbase/all.csv"), sep = ";", header = FALSE, encoding = "Latin-1",
            colClasses = "character", fill = 16, quote = "")
ob <- ob[, 2:14]
setnames(ob, c("name_list", "name", "period", "fide_id", "birth", "title", "fed",
               "rating", "change", "games", "flag", "note", "fed_orig"))
ob[, `:=`(name = enc2utf8(iconv(name, "latin1", "UTF-8")),
          name_list = iconv(name_list, "latin1", "UTF-8"))]
ob[, `:=`(fide_id = as.integer(fide_id), rating = as.integer(rating),
          games = as.integer(games), period = as.integer(period))]
ob[, birth_date := as.IDate(gsub("\\.", "-", birth), optional = TRUE)]
ob[is.na(birth_date) & grepl("^\\d{4}", birth), birth_year := as.integer(substr(birth, 1, 4))]
ob[!is.na(birth_date), birth_year := year(birth_date)]
ob[, sex := fifelse(grepl("w", flag), "F", "M")]
ob[, inactive := grepl("i", flag)]
# The January 1990 list uses an older, different ID numbering: drop those IDs
# and link those rows by canonical name like the pre-1990 lists.
ob[period < 199007L, fide_id := NA]
ob[title == "", title := NA]

# Identity: OlimpBase's canonical name links a person across lists. Players
# rated before 1990 have no FIDE ID; borrow it from their later rows when the
# canonical name maps to exactly one FIDE ID. Otherwise give a synthetic key.
name_ids <- ob[!is.na(fide_id), .(n_ids = uniqueN(fide_id), id1 = fide_id[1]), by = name]
ob <- merge(ob, name_ids, by = "name", all.x = TRUE)
ob[is.na(fide_id) & n_ids == 1L, fide_id := id1]
ob[, player_id := fifelse(!is.na(fide_id), as.character(fide_id), paste0("OB:", name))]
ob[, c("n_ids", "id1") := NULL]

ob_obs <- ob[!is.na(rating), .(player_id, fide_id, source = "olimpbase",
             list_date = as.IDate(sprintf("%d-%02d-01", period %/% 100, pmax(1L, period %% 100))),
             name = name_list, fed, title, sex, rating, games, inactive, birth_date, birth_year,
             ob_name = name)]

# ---------------------------------------------------------------- FIDE lists
mon <- c(jan = 1, feb = 2, mar = 3, apr = 4, may = 5, jun = 6, jul = 7, aug = 8,
         sep = 9, oct = 10, nov = 11, dec = 12)
dirs <- grep("frl$", list.dirs(file.path(opt$raw, "fide"), recursive = FALSE), value = TRUE)
# Read in separate processes, the largest files first: faster, and their memory is freed at the end.
read_list <- function(d) {
  if (basename(d) == "players_list") return(parse_fide_file(list.files(d, full.names = TRUE)[1], "current"))
  f <- list.files(d, full.names = TRUE, pattern = "[.]txt$", ignore.case = TRUE)[1]
  p <- basename(d)
  m <- regmatches(p, regexec("([a-z]{3})(\\d{2})frl", p))[[1]]
  x <- parse_fide_file(f, p)
  x[, list_date := as.IDate(sprintf("20%s-%02d-01", m[3], mon[[m[2]]]))]
  x
}
cl <- parallel::makeCluster(as.integer(opt$workers))
invisible(parallel::clusterEvalQ(cl, source("R/parse_fide.R")))
parallel::clusterExport(cl, "mon")
parsed <- parallel::parLapplyLB(cl, c(file.path(opt$raw, "fide/players_list"), rev(dirs)), read_list, chunk.size = 1L)
parallel::stopCluster(cl)
cur <- parsed[[1]]
fide_obs <- rbindlist(rev(parsed[-1])); rm(parsed)
print(fide_obs[, .(players = .N), keyby = list_date])

# Missing federations: some January lists leave out every player of a federation, who are back in a later
# list (R/check_fide_gaps.R). Those players are added to that January as they stand in the nearest list that
# has their federation, given in intermediate/fide_fill_lists.csv. filled_from holds the date of that list; it
# is NA in every row that the January list does publish. Games are left empty: they refer to another period.
gaps <- fread("intermediate/fide_fill_lists.csv")
lists <- fread("intermediate/fide_lists.csv")[type == "standard"]
fide_obs[, filled_from := as.IDate(NA)]
filled <- rbindlist(lapply(sort(unique(gaps$from)), function(d) {
  l <- lists[list_date == d]
  tmp <- tempfile(); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))
  zip <- file.path(opt$raw, l$folder, l$file)
  x <- parse_fide_file(unzip(zip, files = unzip(zip, list = TRUE)$Name[1], exdir = tmp), sub("[.]zip$", "", l$file))
  x <- merge(x, gaps[from == d, .(fed, list_date = jan, filled_from = from)], by = "fed", allow.cartesian = TRUE)
  x[!fide_obs, on = c("fide_id", "list_date")]     # not the players listed that January under another code
}), use.names = TRUE)
filled <- unique(filled[!is.na(rating)], by = c("fide_id", "list_date"))
filled[, games := NA_integer_]
message("Player-Januaries filled from another list: ", nrow(filled))
fide_obs <- rbind(fide_obs, filled, use.names = TRUE)

fide_obs <- fide_obs[!is.na(rating), .(player_id = as.character(fide_id), fide_id,
                     source = "fide", list_date, name, fed, title, sex, rating, games, inactive,
                     birth_date, birth_year, filled_from)]

# FIDE has reused some IDs: an ID that belonged to a 1970s-90s player in OlimpBase can
# belong to a different person in later FIDE lists. Detect conflicts by comparing the
# OlimpBase identity with FIDE's for the same ID, and keep conflicting OlimpBase
# histories as separate (OB:) players.
name_key <- function(names) {
  x <- unique(names); i <- match(names, x)          # each different name is worked out once
  x <- toupper(stringi::stri_trans_general(x, "Latin-ASCII"))
  sur <- gsub("[^A-Z]", "", sub(",.*$", "", x))
  giv <- gsub("[^A-Z]", "", sub("^[^,]*,?", "", x))
  list(sur3 = substr(sur, 1, 3)[i], giv1 = substr(giv, 1, 1)[i])
}
# Filled rows are left out here, so that filling never changes who is who.
fide_id_info <- rbind(fide_obs[is.na(filled_from), .(fide_id = as.integer(player_id), name, birth_year)],
                      cur[, .(fide_id, name, birth_year)])[fide_id %in% ob$fide_id]
fide_id_info[, c("sur3", "giv1") := name_key(name)]
fide_id_info <- fide_id_info[, .(f_sur = list(unique(sur3)), f_giv = list(unique(giv1)),
                                 f_by = as.integer(median(birth_year, na.rm = TRUE))), by = fide_id]
ob_id_info <- ob[!is.na(fide_id), .(o_name = name[.N], o_by = as.integer(median(birth_year, na.rm = TRUE))),
                 by = fide_id]
ob_id_info[, c("o_sur", "o_giv") := name_key(o_name)]
chk <- merge(ob_id_info, fide_id_info, by = "fide_id")
chk[, name_conflict := !mapply(function(s, g, fs, fg) s %in% fs | g %in% fg, o_sur, o_giv, f_sur, f_giv)]
chk[, by_conflict := !is.na(o_by) & !is.na(f_by) & abs(o_by - f_by) > 2]
reused <- chk[name_conflict | by_conflict, fide_id]
message("OlimpBase IDs reused by a different FIDE player: ", length(reused))
ob_obs[fide_id %in% reused, `:=`(player_id = paste0("OB:", ob_name), fide_id = NA)]
# Safety net: an OlimpBase rating that would make the player younger than 8 under
# FIDE's (current or later-list) birth year belongs to a different person.
f_by <- fide_id_info[!is.na(f_by), .(fide_id, f_by)]
ob_obs <- merge(ob_obs, f_by, by = "fide_id", all.x = TRUE)
young <- ob_obs[!is.na(f_by) & year(list_date) - f_by < 8, unique(fide_id)]
message("Extra reused IDs found by implausible age: ", length(young))
ob_obs[fide_id %in% young, `:=`(player_id = paste0("OB:", ob_name), fide_id = NA)]
ob_obs[, c("ob_name", "f_by") := NULL]

# ---------------------------------------------------------------- observations
obs <- rbind(ob_obs, fide_obs, fill = TRUE)
rm(ob, ob_obs, fide_obs, filled, fide_id_info, ob_id_info, chk, name_ids); invisible(gc())
obs[, year := year(list_date)]
setorder(obs, player_id, list_date)
obs <- unique(obs, by = c("player_id", "list_date"))

# Split IDs whose history mixes different people (ID reuse, also inside FIDE's own
# lists): walk each ID in date order and start a new person when the birth year jumps
# by more than 2 years, or both surname (3 letters) and first initial change.
# The latest segment keeps the plain FIDE ID; earlier ones become "<id>~<k>".
# Only published rows decide this. A filled row then joins the next published row of its ID, or else the
# previous one, if surname, first initial or birth year agree; if none does it is another person, "<id>~0".
obs[, c("sur3", "giv1") := name_key(name)]
cand <- obs[!startsWith(player_id, "OB:") & is.na(filled_from),
            .(by_rng = { b <- birth_year[!is.na(birth_year)]; if (length(b)) diff(range(b)) else 0L },
              n_sur = uniqueN(sur3)), by = player_id][by_rng > 2 | n_sur > 1, player_id]
seg_of <- function(by, s, g) {
  seg <- integer(length(by)); k <- 1L; last_by <- NA_integer_; last_s <- s[1]; last_g <- g[1]
  for (i in seq_along(by)) {
    if (i > 1 && ((!is.na(by[i]) && !is.na(last_by) && abs(by[i] - last_by) > 2) ||
                  (s[i] != last_s && g[i] != last_g))) k <- k + 1L
    seg[i] <- k
    if (!is.na(by[i])) last_by <- by[i]
    last_s <- s[i]; last_g <- g[i]
  }
  seg
}
obs[player_id %in% cand & is.na(filled_from), seg := seg_of(birth_year, sur3, giv1), by = player_id]
with_fill <- obs[!is.na(filled_from), unique(player_id)]
obs[, row := .I][!is.na(filled_from), row := NA]
obs[player_id %in% with_fill & is.na(filled_from) & is.na(seg), seg := 1L]
obs[player_id %in% with_fill, `:=`(row_next = nafill(row, "nocb"), row_prev = nafill(row, "locf")), by = player_id]
same_person <- function(i, j) {
  agree <- function(v) obs[[v]][i] == obs[[v]][j]
  !is.na(j) & (agree("sur3") | agree("giv1") | fcoalesce(agree("birth_year"), FALSE))
}
i <- obs[, which(!is.na(filled_from))]
j_next <- obs$row_next[i]; j_prev <- obs$row_prev[i]
set(obs, i, "seg", fcase(is.na(j_next) & is.na(j_prev), 1L, same_person(i, j_next), obs$seg[j_next],
                         same_person(i, j_prev), obs$seg[j_prev], default = 0L))
obs[player_id %in% c(cand, with_fill), nseg := max(seg), by = player_id]
split_ids <- obs[!is.na(nseg) & nseg > 1, uniqueN(player_id)]
obs[!is.na(seg) & seg < nseg, `:=`(player_id = paste0(player_id, "~", seg), fide_id = NA)]
obs[, c("sur3", "giv1", "seg", "nseg", "row", "row_next", "row_prev") := NULL]
message("FIDE IDs split into several people: ", split_ids)
setorder(obs, player_id, list_date)

# One Elo per year: the first published list of that year (January from 1975 on).
yearly <- unique(obs, by = c("player_id", "year"))[   # obs is sorted by date
  , .(player_id, year, list_date, rating, games, inactive, fed, title, filled_from)]

# ---------------------------------------------------------------- players
last_obs <- obs[!duplicated(player_id, fromLast = TRUE)]
# Most frequent non-missing value of a column per player (vectorized).
mode_by <- function(col) {
  x <- obs[!is.na(get(col)), .N, by = c("player_id", col)]
  setorderv(x, c("player_id", "N"), c(1, -1))
  x <- x[!duplicated(player_id)]
  setnames(x, col, paste0(col, "_hist"))
  x[, N := NULL][]
}
attrs <- obs[, .(first_year = min(year), last_year = max(year), n_years = uniqueN(year),
                 peak_rating = max(rating)), by = player_id]
peak <- obs[order(player_id, -rating, list_date)][!duplicated(player_id), .(player_id, peak_year = year)]
attrs <- Reduce(function(a, b) merge(a, b, by = "player_id", all.x = TRUE),
                list(attrs, peak, mode_by("birth_date"), mode_by("birth_year"), mode_by("sex")))

players <- merge(attrs, last_obs[, .(player_id, fide_id, name_last = name,
                                     fed_last = fed, title_last = title)], by = "player_id")
# Current FIDE register is the authority for sex / birth year / federation.
cur_attr <- cur[, .(fide_id, name_cur = name, sex_cur = sex, birth_year_cur = birth_year,
                    fed_cur = fed, title_cur = title, inactive_cur = inactive)]
players <- merge(players, cur_attr, by = "fide_id", all.x = TRUE)
# Ignore the current-register record when it is clearly a different person who
# inherited the ID (both surname and initial differ, or birth year differs > 2).
kc <- name_key(players$name_cur); kl <- name_key(players$name_last)
by_hist <- fcoalesce(players$birth_year_hist, year(players$birth_date_hist))
mismatch <- !is.na(players$name_cur) &
  ((kc$sur3 != kl$sur3 & kc$giv1 != kl$giv1) |
   (!is.na(players$birth_year_cur) & !is.na(by_hist) & abs(players$birth_year_cur - by_hist) > 2))
message("Current-register records not matching the rated history: ", sum(mismatch))
cur_cols <- c("name_cur", "sex_cur", "birth_year_cur", "fed_cur", "title_cur", "inactive_cur")
players[mismatch, (cur_cols) := NA]
players[mismatch, fide_id := NA]
players[, `:=`(
  name        = fcoalesce(name_cur, name_last),
  sex         = fcoalesce(sex_cur, sex_hist),
  birth_date  = birth_date_hist,
  birth_year  = fcoalesce(birth_year_cur, birth_year_hist, year(birth_date_hist)),
  federation  = fcoalesce(fed_cur, fed_last),
  title       = fcoalesce(title_cur, title_last),
  in_current_fide_list = !is.na(name_cur)
)]
# A full birth date that contradicts the birth year is dropped.
players[!is.na(birth_date) & year(birth_date) != birth_year, birth_date := NA]
players <- players[, .(player_id, fide_id, name, sex, birth_date, birth_year, federation,
                       title, first_year, last_year, n_years, peak_rating, peak_year,
                       in_current_fide_list)]
setorder(players, -peak_rating)

# ---------------------------------------------------------------- write
wide <- dcast(yearly, player_id ~ year, value.var = "rating")
setnames(wide, -1, paste0("elo_", names(wide)[-1]))
wide <- merge(players[, .(player_id, fide_id, name, sex, birth_date, birth_year, federation)],
              wide, by = "player_id")

out <- list(players = players, ratings_yearly = yearly,
            ratings_all_lists = obs[, !"year"], ratings_wide = wide)
for (n in names(out)) {
  fwrite(out[[n]], sprintf("%s/%s.csv.gz", opt$out, n))
  write_parquet(out[[n]], sprintf("%s/%s.parquet", opt$out, n))
  message(sprintf("%-18s %9d rows", n, nrow(out[[n]])))
}
