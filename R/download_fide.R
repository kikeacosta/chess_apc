# Download every rating list FIDE publishes (standard, rapid, blitz) and write an inventory of them.
#
# Lists on https://ratings.fide.com/download/ (checked 23 Dec 2026):
#   standard      Jan 2001 - Jul 2009  quarterly (Jan, Apr, Jul, Oct)       monYYfrl.zip
#                 Sep 2009 - Jul 2012  every two months (Jan, Mar, ..., Nov) monYYfrl.zip
#                 Aug 2012             monthly from here on                  aug12frl.zip
#                 Sep 2012 -           monthly                               standard_monYYfrl.zip
#   rapid, blitz  Jul 2012 -           monthly                               rapid_ / blitz_monYYfrl.zip
# FIDE serves no list for the other months.
#
# Zips are kept as downloaded and never extracted: unzipped, all lists together take about 16 GB.
# Read one directly with unz(zip, unzip(zip, list = TRUE)$Name[1]).
#
# Usage (from the project root):
#   Rscript R/download_fide.R [to=YYYYMM] [types=standard,rapid,blitz] [con=4] [raw=raw] [download=TRUE]
#     to        last list month; default the current month
#     con       simultaneous downloads
#     raw       raw/ folder, so a git worktree can use the main checkout's
#     download  FALSE = only rebuild the inventory
# Run it again each month: lists already on disk are skipped, and an interrupted run can be resumed.
#
# Files
#   raw/fide_monthly/*.zip          downloaded here; unfinished files are named *.part
#   raw/fide/                       January standard lists 2002-2026 used by R/build.R; not downloaded again
#   intermediate/fide_lists.csv     one row per list: file, folder, type, list_date, bytes, txt_bytes,
#                                   players (rows in the list), header (the list's own column names)
suppressPackageStartupMessages({ library(data.table); library(curl) })

opt <- list(to = format(Sys.Date(), "%Y%m"), types = "standard,rapid,blitz", con = "4", raw = "raw",
            download = "TRUE")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub("^[^=]*=", "", x)
types <- strsplit(opt$types, ",")[[1]]
stopifnot(types %in% c("standard", "rapid", "blitz"), grepl("^\\d{6}$", opt$to))
out <- file.path(opt$raw, "fide_monthly")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------- schedule
mon <- c("jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec")
s <- CJ(type = types, y = 2001:(as.integer(opt$to) %/% 100L), m = 1:12)
s[, ym := y * 100L + m]
s <- s[ym <= as.integer(opt$to) &
         (ym >= 201208 |
            (type == "standard" & ym <= 200907 & m %in% c(1, 4, 7, 10)) |
            (type == "standard" & ym >= 200909 & m %% 2 == 1) |
            (type != "standard" & ym == 201207))]
s[, file := sprintf("%s%s%02dfrl.zip", fifelse(type == "standard" & ym <= 201208, "", paste0(type, "_")),
                    mon[m], y %% 100L)]
s[, list_date := as.IDate(sprintf("%d-%02d-01", y, m))]
is_zip <- function(f) file.exists(f) && identical(readBin(f, "raw", 2L), charToRaw("PK"))
locate_zip <- function(file) {
  p <- file.path(opt$raw, c("fide_monthly", "fide"), file)
  p <- p[vapply(p, is_zip, NA)]
  if (length(p)) p[1] else NA_character_
}
s[, path := vapply(file, locate_zip, "")]

# ---------------------------------------------------------------- download
# A file is accepted only if it is a zip and has the length the server announced.
# Each finished file starts the next one. Queueing them all at once would not work: curl counts the
# time a request waits for a free connection towards the connection timeout.
fetch_all <- function(files) {
  pool <- new_pool()
  start_next <- function() {
    if (!length(files)) return(invisible())
    file <- files[1]; files <<- files[-1]
    part <- file.path(out, paste0(file, ".part"))
    unlink(part)
    h <- new_handle(url = paste0("https://ratings.fide.com/download/", file),
                    useragent = "Mozilla/5.0 (research script)", connecttimeout = 30L,
                    low_speed_limit = 1000L, low_speed_time = 60L)
    multi_add(h, pool = pool, data = part,
              done = function(res) {
                len <- as.numeric(parse_headers_list(res$headers)[["content-length"]])
                ok <- res$status_code == 200L && is_zip(part) && (!length(len) || file.size(part) == len)
                if (ok) file.rename(part, file.path(out, file)) else unlink(part)
                message(sprintf("%s %-26s %s", format(Sys.time(), "%H:%M:%S"), file,
                                if (ok) sprintf("%.1f MB", file.size(file.path(out, file)) / 1e6)
                                else paste("FAILED, status", res$status_code)))
                start_next()
              },
              fail = function(msg) { unlink(part); message(file, " FAILED: ", msg); start_next() })
  }
  for (i in seq_len(as.integer(opt$con))) start_next()
  multi_run(pool = pool)
}
if (as.logical(opt$download)) {
  for (try in 1:3) {
    todo <- s[is.na(path), file]
    if (!length(todo)) break
    message("Round ", try, ": ", length(todo), " lists to download")
    fetch_all(todo)
    s[is.na(path), path := vapply(file, locate_zip, "")]
  }
}

# ---------------------------------------------------------------- inventory
# Rows are counted from line ends and the header is kept as text, so this does not depend on the
# column layout. Lists already in the inventory with the same size are not read again.
scan_list <- function(path) {
  z <- unzip(path, list = TRUE)
  z <- z[which.max(z$Length), ]
  con <- unz(path, z$Name, open = "rb"); on.exit(close(con))
  n <- 0; total <- 0; first <- NULL; last <- raw(0)
  while (length(b <- readBin(con, "raw", 8e6))) {
    if (is.null(first)) first <- b[seq_len(min(1000L, length(b)))]
    n <- n + sum(b == as.raw(10L)); total <- total + length(b); last <- b[length(b)]
  }
  if (length(last) && last != as.raw(10L)) n <- n + 1
  l1 <- iconv(rawToChar(first[first != as.raw(0L)]), "latin1", "UTF-8")
  l1 <- trimws(gsub("[\r\t ]+", " ", strsplit(l1, "\n")[[1]][1]))
  has_header <- grepl("name", l1, ignore.case = TRUE)
  list(txt_bytes = total, complete = total == z$Length, players = as.integer(n - has_header),
       header = if (has_header) l1 else NA_character_)
}
inv_file <- "intermediate/fide_lists.csv"
inv <- s[!is.na(path), .(file, folder = basename(dirname(path)), type, list_date, bytes = file.size(path), path)]
old <- if (file.exists(inv_file)) fread(inv_file, colClasses = c(list_date = "IDate")) else NULL
if (!is.null(old)) inv <- merge(inv, old[, .(file, bytes, txt_bytes, players, header)],
                                by = c("file", "bytes"), all.x = TRUE)
new <- if (is.null(old)) inv$path else inv[is.na(txt_bytes), path]
if (length(new)) {
  message("Reading ", length(new), " lists for the inventory")
  cl <- parallel::makeCluster(min(4L, length(new)))
  res <- rbindlist(parallel::parLapplyLB(cl, new, scan_list))
  parallel::stopCluster(cl)
  if (!all(res$complete)) stop("Truncated: ", paste(new[!res$complete], collapse = ", "))
  res[, `:=`(path = new, complete = NULL)]
  keep <- if (is.null(old)) NULL else inv[!is.na(txt_bytes)]
  inv <- rbind(keep, merge(inv[path %in% new, .(file, folder, type, list_date, bytes, path)], res, by = "path"),
               use.names = TRUE)
}
# A run limited by to= or types= keeps the rows of the other lists.
if (!is.null(old)) inv <- rbind(inv, old[!file %in% inv$file], fill = TRUE)
setorder(inv, type, list_date)
fwrite(inv[, .(file, folder, type, list_date, bytes, txt_bytes, players, header)], inv_file)

print(inv[, .(lists = .N, first = min(list_date), last = max(list_date), MB = round(sum(bytes) / 1e6),
              GB_unzipped = round(sum(txt_bytes) / 1e9, 1)), by = type])
miss <- s[is.na(path), file]
message(if (length(miss)) paste("NOT ON DISK:", paste(miss, collapse = ", ")) else "All scheduled lists are on disk")
