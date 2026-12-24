# Build the FIDE rapid and blitz rating panels, the counterpart of data/ratings_yearly for the
# two faster time controls.
#
# Source: raw/fide_<tc>/<tc>_janYYfrl/ , FIDE's official January lists (ratings.fide.com/download/
# <tc>_janYYfrl.zip). FIDE's first rapid and blitz lists are July 2012, so the first January is 2013.
# download=TRUE fetches the zips that are missing.
#
# Outputs (data/):
#   ratings_yearly_<tc>.parquet  player_id, year, list_date, rating, games, inactive, fed, title
#   players_<tc>.parquet         player_id, fide_id, name, sex, birth_year, federation, title
# player_id = FIDE ID, as in data/players, so the three rating systems join on it. Sex, birth year and
# federation come from data/players when the ID is there, then the current FIDE register, then the
# player's own lists. IDs whose birth year differs by more than 2 years between sources or lists
# (reused IDs) are dropped.
# Usage: Rscript R/build_rapid_blitz.R tc=rapid|blitz [from=2013] [to=2026] [download=FALSE]
suppressPackageStartupMessages({ library(data.table); library(arrow) })
source("R/parse_fide.R")
opt <- list(tc = "rapid", from = 2013, to = 2026, download = "FALSE")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
stopifnot(opt$tc %in% c("rapid", "blitz"))
# The current register is large (320 MB): parsed once, then cached as data/register.parquet.
register <- function() {
  src <- list.files("raw/fide/players_list", full.names = TRUE)[1]; out <- "data/register.parquet"
  if (!file.exists(out) || file.mtime(out) < file.mtime(src))
    write_parquet(parse_fide_file(src, "current")[, .(fide_id, name, sex, birth_year, fed, title)], out)
  as.data.table(read_parquet(out))
}
years <- as.integer(opt$from):as.integer(opt$to)
root <- sprintf("raw/fide_%s", opt$tc)
dir.create(root, showWarnings = FALSE, recursive = TRUE); dir.create("data", showWarnings = FALSE)

obs <- rbindlist(lapply(years, function(y) {
  p <- sprintf("%s_jan%02dfrl", opt$tc, y %% 100); d <- file.path(root, p)
  if (!dir.exists(d) && as.logical(opt$download)) {
    z <- paste0(d, ".zip")
    download.file(sprintf("https://ratings.fide.com/download/%s.zip", p), z, mode = "wb", quiet = TRUE)
    unzip(z, exdir = d)
  }
  f <- list.files(d, full.names = TRUE, pattern = "[.]txt$", ignore.case = TRUE)[1]
  if (is.na(f)) stop("missing list: ", d, " (use download=TRUE)")
  x <- parse_fide_file(f, p)[!is.na(rating)]
  message(p, ": ", nrow(x), " rated, ", sum(x$inactive), " flagged inactive")
  x[, .(player_id = as.character(fide_id), fide_id, year = y, list_date = as.IDate(sprintf("%d-01-01", y)),
        name, fed, title, sex, rating, games, inactive, birth_year)]
}))
obs <- unique(obs, by = c("player_id", "year"))
setkey(obs, player_id, year)

last_known <- function(col) obs[!is.na(get(col)), .(v = get(col)[.N]), by = player_id]
own <- obs[, .(fide_id = fide_id[1], name_l = name[.N], fed_l = fed[.N], title_l = title[.N]), by = player_id]
own <- merge(own, setnames(last_known("birth_year"), "v", "by_l"), by = "player_id", all.x = TRUE)
own <- merge(own, setnames(last_known("sex"), "v", "sex_l"), by = "player_id", all.x = TRUE)
rng <- obs[!is.na(birth_year), .(spread = max(birth_year) - min(birth_year)), by = player_id]
std <- as.data.table(read_parquet("data/players.parquet"))[!is.na(fide_id) & player_id == as.character(fide_id),
         .(player_id, name_s = name, sex_s = sex, by_s = birth_year, fed_s = federation, title_s = title)]
reg <- register()[, .(player_id = as.character(fide_id), name_r = name, sex_r = sex, by_r = birth_year, fed_r = fed, title_r = title)]
pl <- Reduce(function(a, b) merge(a, b, by = "player_id", all.x = TRUE), list(own, std, unique(reg, by = "player_id"), rng))
bad <- pl[(!is.na(spread) & spread > 2) | (!is.na(by_l) & !is.na(by_s) & abs(by_l - by_s) > 2) |
          (!is.na(by_l) & !is.na(by_r) & abs(by_l - by_r) > 2), player_id]
message("dropped, conflicting birth years: ", length(bad))
pl <- pl[!player_id %in% bad, .(player_id, fide_id, name = fcoalesce(name_s, name_r, name_l), sex = fcoalesce(sex_s, sex_r, sex_l),
           birth_year = fcoalesce(by_s, by_r, by_l), federation = fcoalesce(fed_s, fed_r, fed_l), title = fcoalesce(title_s, title_r, title_l))]
yr <- obs[!player_id %in% bad, .(player_id, year, list_date, rating, games, inactive, fed, title)]
write_parquet(yr, sprintf("data/ratings_yearly_%s.parquet", opt$tc))
write_parquet(pl, sprintf("data/players_%s.parquet", opt$tc))
message(sprintf("%s: %d player-years, %d players (%d without a birth year)", opt$tc, nrow(yr), nrow(pl), sum(is.na(pl$birth_year))))
