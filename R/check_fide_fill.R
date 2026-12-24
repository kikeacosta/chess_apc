# How good is the fill of missing federations in R/build.R?
#
# R/build.R takes the players of a federation that a January list leaves out from the nearest list that has
# them. Here the same is done, with the same pairs of lists, for the federations that January does publish,
# where the true January rating is known.
#
# Usage (from the project root): Rscript R/check_fide_fill.R [raw=raw]
# Output: intermediate/fide_fill_check.csv, one row per January and list used:
#   jan, from, months (from - jan), federations (the filled ones)
#   n_jan        players in that January list, federations with 20+ players in both lists
#   covered      share of them that the other list has, same federation
#   extra        players of the other list who are not in that January, as a share of n_jan
#   same_rating  share of covered players with exactly the January rating
#   mean_diff, mean_abs_diff   other list minus January, Elo points (active players: _active)
#   same_flag    share with the same active/inactive flag
suppressPackageStartupMessages(library(data.table))
source("R/parse_fide.R")
opt <- list(raw = "raw")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub("^[^=]*=", "", x)

gaps <- fread("intermediate/fide_fill_lists.csv")
lists <- fread("intermediate/fide_lists.csv")[type == "standard"]
pairs <- gaps[, .(federations = paste(sort(fed), collapse = " ")), keyby = .(jan, from, months)]

read_list <- function(d) {
  l <- lists[list_date == d]
  tmp <- tempfile(); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))
  zip <- file.path(opt$raw, l$folder, l$file)
  x <- parse_fide_file(unzip(zip, files = unzip(zip, list = TRUE)$Name[1], exdir = tmp), sub("[.]zip$", "", l$file))
  unique(x[!is.na(rating), .(fide_id, fed, rating, inactive)], by = "fide_id")
}
check <- function(i) {
  p <- pairs[i]
  a <- tabs[[as.character(p$jan)]]; b <- tabs[[as.character(p$from)]]
  feds <- merge(a[, .N, by = fed][N >= 20], b[, .N, by = fed][N >= 20], by = "fed")$fed
  feds <- setdiff(feds, strsplit(p$federations, " ")[[1]])
  j <- a[fed %in% feds]; o <- b[fed %in% feds]
  m <- merge(j, o, by = c("fide_id", "fed"), suffixes = c("", "_o"))[, diff := rating_o - rating]
  p[, .(jan, from, months, federations, n_jan = nrow(j),
        covered = round(nrow(m) / nrow(j), 4), extra = round(o[!fide_id %in% a$fide_id, .N] / nrow(j), 4),
        same_rating = round(m[, mean(diff == 0)], 4),
        mean_diff = round(m[, mean(diff)], 2), mean_abs_diff = round(m[, mean(abs(diff))], 2),
        mean_diff_active = round(m[inactive == FALSE, mean(diff)], 2),
        mean_abs_diff_active = round(m[inactive == FALSE, mean(abs(diff))], 2),
        same_flag = round(m[, mean(inactive == inactive_o)], 4))]
}
# Each list is read once, the largest first, in four processes.
days <- lists[list_date %in% unique(c(pairs$jan, pairs$from))][order(-txt_bytes), as.character(list_date)]
cl <- parallel::makeCluster(4L)
invisible(parallel::clusterEvalQ(cl, { library(data.table); source("R/parse_fide.R") }))
parallel::clusterExport(cl, c("lists", "opt"))
tabs <- setNames(parallel::parLapplyLB(cl, days, read_list, chunk.size = 1L), days)
parallel::stopCluster(cl)
res <- rbindlist(lapply(seq_len(nrow(pairs)), check))
setorder(res, jan, from)
fwrite(res, "intermediate/fide_fill_check.csv")
print(res[, !"federations"], nrows = 100)
