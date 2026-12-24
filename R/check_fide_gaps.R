# Find federations that are missing from FIDE's standard lists.
#
# Some published lists leave out every player of a federation, for one list or for several, and the
# players come back later. The files themselves are intact. A player missing from a January list has no
# rating for that year in data/ratings_yearly, so these gaps matter for the main panel.
#
# A gap starts at the first list where a federation with at least `min_n` players falls to 2% or less of
# its previous count, and lasts until it is back above 50% of it. To tell missing players from a mere
# change of federation code (Romania ROM -> ROU, Bulgaria -> FID in 2017), the players of the last list
# before the gap are looked up by FIDE ID in the first list of the gap, under any code.
#
# Usage (from the project root, after R/download_fide.R): Rscript R/check_fide_gaps.R [raw=raw] [min_n=5]
# Outputs
# intermediate/fide_federation_gaps.csv, one row per federation and gap:
#   fed, last_before, first_missing, back (first list with the federation again, NA = never under that code)
#   lists_missing, januaries (years whose January list falls in the gap)
#   players_before, absent (of those, not in the first list of the gap under any code), absent_share
#   others_absent (share of the players of the other federations who are not in that list either)
# intermediate/fide_fill_lists.csv, one row per federation and January to fill in R/build.R:
#   fed, jan, from (date of the list to take the players from), months (from - jan)
# Only gaps where the players are really absent and that last two years at most: a small federation away for
# longer (Mali 2002-2015) may just have had no rated players. And only if the list keeps the players of the
# other federations: January 2002 leaves out the inactive players of all of them, which is not a gap. The
# list used is the nearest one that has the federation, the earlier one at equal distance.
suppressPackageStartupMessages(library(data.table))
opt <- list(raw = "raw", min_n = "5")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub("^[^=]*=", "", x)

lists <- fread("intermediate/fide_lists.csv")[type == "standard"][order(list_date)]
lists[, path := file.path(opt$raw, folder, file)]

# Only ID and federation are needed. From Sep 2012 the federation is at a fixed column; before that it
# is the three capitals in front of the rating (the 2002-2005 headers do not line up with the data).
# The list is unzipped to a temporary file because fread() is about ten times faster than readLines(unz()).
read_id_fed <- function(path, ids = TRUE) {
  tmp <- tempfile(); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))
  f <- unzip(path, files = unzip(path, list = TRUE)$Name[1], exdir = tmp)
  x <- data.table::fread(f, sep = "\n", header = FALSE, quote = "", strip.white = FALSE,
                         encoding = "Latin-1", colClasses = "character", nThread = 2L)[[1]]
  bad <- !validEnc(x) | Encoding(x) != "unknown"
  if (any(bad)) x[bad] <- iconv(x[bad], "latin1", "ASCII", sub = "?")
  col <- if (grepl("WTit", x[1])) regexpr("Fed", x[1])[1] else NA
  fed <- if (!is.na(col)) substr(x, col, col + 2L) else {
    m <- regexpr(" [A-Z]{3} +[0-9]{3,4} ", x)
    ifelse(m > 0, substr(x, m + 1L, m + 3L), NA_character_)
  }
  if (!ids) return(fed)
  id <- if (!is.na(col)) substr(x, 1L, 15L) else sub("^ *([0-9]+) .*", "\\1", substr(x, 1L, 16L))
  data.table::data.table(id = suppressWarnings(as.integer(id)), fed = fed)[!is.na(id)]
}

cl <- parallel::makeCluster(2L)
parallel::clusterExport(cl, "read_id_fed")
cnt <- rbindlist(parallel::parLapplyLB(cl, lists$path, function(p) {
  list(path = p, tab = list(table(read_id_fed(p, ids = FALSE))))
}, chunk.size = 1L))
cnt <- cnt[, .(fed = names(tab[[1]]), n = as.integer(tab[[1]])), by = path]
cnt <- cnt[grepl("^[A-Z]{3}$", fed)]
cnt <- cnt[CJ(path = lists$path, fed = unique(cnt$fed)), on = c("path", "fed")][is.na(n), n := 0L]
cnt[lists, on = "path", list_date := i.list_date]
setorder(cnt, fed, list_date)

find_gaps <- function(d, v) {
  out <- NULL; i <- 2L
  while (i <= length(v)) {
    if (v[i - 1L] >= as.integer(opt$min_n) && v[i] <= 0.02 * v[i - 1L]) {
      b <- which(seq_along(v) > i & v > 0.5 * v[i - 1L])[1]
      out <- rbind(out, data.table(last_before = d[i - 1L], first_missing = d[i], back = d[b],
                                   lists_missing = if (is.na(b)) length(v) - i + 1L else b - i,
                                   januaries = paste(year(d[i:(if (is.na(b)) length(v) else b - 1L)])[
                                     month(d[i:(if (is.na(b)) length(v) else b - 1L)]) == 1L], collapse = " ")))
      if (is.na(b)) break
      i <- b
    }
    i <- i + 1L
  }
  out
}
gaps <- cnt[, find_gaps(list_date, n), by = fed]

gaps[lists, on = c(last_before = "list_date"), path_before := i.path]
gaps[lists, on = c(first_missing = "list_date"), path_first := i.path]
gaps <- rbindlist(parallel::parLapplyLB(cl, split(gaps, by = "first_missing"), function(g) {
  before <- read_id_fed(g$path_before[1]); now <- read_id_fed(g$path_first[1])$id
  ids <- lapply(g$fed, function(f) before$id[which(before$fed == f)])
  g$players_before <- lengths(ids)
  g$absent <- vapply(ids, function(i) sum(!i %in% now), 1L)
  g$others_absent <- round(mean(!before$id[!before$fed %in% g$fed] %in% now), 3)
  g
}, chunk.size = 1L))
parallel::stopCluster(cl)
gaps[, c("path_before", "path_first") := NULL]
gaps[, absent_share := round(absent / players_before, 3)]
setcolorder(gaps, "others_absent", after = "absent_share")
setorder(gaps, first_missing, -absent)
fwrite(gaps, "intermediate/fide_federation_gaps.csv")

real <- gaps[absent_share > 0.5]
message(nrow(gaps), " gaps, ", nrow(real), " with the players really absent")
print(real[, .(federations = .N, absent = sum(absent)), by = first_missing], nrows = 100)

month_no <- function(d) 12L * year(d) + month(d)
real[, ok := !is.na(back) & month_no(back) - month_no(last_before) <= 24L & others_absent < 0.1]
fill <- real[januaries != "" & ok == TRUE,
             .(jan = as.IDate(sprintf("%s-01-01", strsplit(as.character(januaries), " ")[[1]]))),
             by = .(fed, last_before, back)]
fill[, from := fifelse(month_no(jan) - month_no(last_before) <= month_no(back) - month_no(jan), last_before, back)]
fill <- fill[, .(fed, jan, from, months = month_no(from) - month_no(jan))][order(jan, fed)]
fwrite(fill, "intermediate/fide_fill_lists.csv")
cat("\nFederations to fill, by January and list used\n")
print(fill[, .(federations = .N), keyby = .(jan, from, months)], nrows = 100)
cat("\nJanuaries affected and not filled\n")
print(real[januaries != "" & ok == FALSE, .(fed, last_before, first_missing, back, players_before, others_absent)])
