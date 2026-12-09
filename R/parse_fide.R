# Parse FIDE fixed-width rating list TXT files (2001 - present).
# Column positions are derived from each file's header line, because the
# layout changed several times over the years.
suppressPackageStartupMessages(library(data.table))

locate <- function(header, pattern) {
  m <- regexpr(pattern, header, ignore.case = TRUE, perl = TRUE)
  if (m < 0) NA_integer_ else as.integer(m)
}

# 2002-2005 files: headers are misaligned with data (2004 has none), so rows
# are parsed with a regex:  ID  Name  [title]  FED  rating  games  dd.mm.yy  flag
parse_fide_regex <- function(lines, period) {
  re <- "^\\s*(\\d+)\\s+(.+?)\\s{2,}(?:([a-z]{1,3})\\s+)?([A-Z]{3})\\s+(\\d{3,4})\\s+(\\d+)\\s*(.*)$"
  lines <- lines[grepl(re, lines, perl = TRUE)]
  m <- regmatches(lines, regexec(re, lines, perl = TRUE))
  m <- do.call(rbind, m)
  rest <- trimws(m[, 8])
  bd <- regmatches(rest, regexpr("\\d{2}\\.\\d{2}\\.\\d{2}", rest))
  has_bd <- grepl("\\d{2}\\.\\d{2}\\.\\d{2}", rest)
  born_raw <- rep(NA_character_, length(rest)); born_raw[has_bd] <- bd
  flag <- trimws(gsub("[0-9. ]+", " ", rest))
  data.table(id = m[, 2], name = m[, 3], title = m[, 4], fed = m[, 5],
             sex = NA_character_, rating = m[, 6], games = m[, 7],
             born_raw = born_raw, flag = flag)
}

parse_fide_file <- function(path, period) {
  lines <- readLines(path, warn = FALSE, encoding = "latin1")
  lines <- iconv(lines, "latin1", "UTF-8")
  yr <- as.integer(sub("^\\D*(\\d{2})\\D.*$", "20\\1", period))
  if (!is.na(yr) && yr <= 2005) {
    raw <- parse_fide_regex(lines, period)
    return(finish_fide(raw, period, has_sex = FALSE))
  }
  hi <- which(grepl("name", lines, ignore.case = TRUE))[1]
  header <- lines[hi]
  body <- lines[(hi + 1):length(lines)]
  body <- body[nchar(trimws(body)) > 0]

  starts <- c(
    id     = 1L,
    name   = locate(header, "name"),
    title  = locate(header, "tit"),
    fed    = locate(header, "fed|country"),
    sex    = locate(header, "\\bsex"),
    wtit   = locate(header, "wtit"),
    otit   = locate(header, "otit"),
    foa    = locate(header, "\\bfoa"),
    rating = locate(header, "[a-z]{3}\\d{2}\\b|srtng"),
    games  = locate(header, "games|gms|sgm"),
    k      = locate(header, "\\bk\\b|\\bsk\\b"),
    rrtng  = locate(header, "rrtng"),
    born   = locate(header, "birthday|born|b-day"),
    flag   = locate(header, "flag")
  )
  starts <- sort(starts[!is.na(starts)])
  ends <- c(starts[-1] - 1L, 10000L)
  names(ends) <- names(starts)

  # Right-aligned numbers can start left of their header token; numeric
  # fields therefore get extracted with a regex from a widened window.
  fld <- function(nm, pad_left = 0L) {
    if (!nm %in% names(starts)) return(rep(NA_character_, length(body)))
    trimws(substr(body, max(1L, starts[[nm]] - pad_left), ends[[nm]]))
  }
  raw <- data.table(id = fld("id"), name = fld("name"), title = fld("title"),
                    fed = fld("fed"), sex = fld("sex"), rating = fld("rating"),
                    games = fld("games"), born_raw = fld("born"), flag = fld("flag"))
  finish_fide(raw, period, has_sex = "sex" %in% names(starts))
}

finish_fide <- function(raw, period, has_sex) {
  num <- function(x) suppressWarnings(as.integer(sub("^\\D*(\\d+).*$", "\\1", ifelse(grepl("\\d", x), x, NA))))
  dt <- data.table(
    period    = period,
    fide_id   = num(raw$id),
    name      = raw$name,
    title     = raw$title,
    fed       = toupper(raw$fed),
    sex       = toupper(raw$sex),
    rating    = num(raw$rating),
    games     = num(raw$games),
    born_raw  = raw$born_raw,
    flag      = raw$flag
  )
  dt[fed == "", fed := NA]
  dt[title == "", title := NA]
  dt[!sex %in% c("M", "F"), sex := NA]
  # Before 2013 the lists have no sex column: women are flagged with "w".
  if (!has_sex) dt[, sex := fifelse(grepl("w", flag), "F", "M")]

  # Birth: full date dd.mm.yy (early files) or a 4-digit year.
  dt[, birth_date := as.IDate(NA)]
  full <- grepl("^\\d{2}\\.\\d{2}\\.\\d{2}$", dt$born_raw)
  if (any(full)) {
    yy <- as.integer(substr(dt$born_raw[full], 7, 8))
    pyy <- as.integer(sub("^\\D*(\\d{2})\\D.*$", "\\1", period))
    yyyy <- ifelse(yy > pyy, 1900L + yy, 2000L + yy)
    dt$birth_date[full] <- as.IDate(sprintf("%d-%s-%s", yyyy,
      substr(dt$born_raw[full], 4, 5), substr(dt$born_raw[full], 1, 2)), optional = TRUE)
  }
  dt[, birth_year := fifelse(!is.na(birth_date), year(birth_date),
                             suppressWarnings(as.integer(sub("^.*?(\\d{4}).*$", "\\1",
                               fifelse(grepl("\\d{4}", born_raw), born_raw, NA_character_)))))]
  dt[birth_year == 0L | birth_year < 1880L, birth_year := NA]
  dt[, inactive := grepl("i", flag)]
  dt[rating == 0L, rating := NA]
  dt[, c("born_raw", "flag") := NULL]
  dt[!is.na(fide_id)]
}
