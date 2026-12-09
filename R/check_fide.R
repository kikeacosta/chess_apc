# Sanity check: parse every downloaded FIDE list and print field coverage.
source("R/parse_fide.R")
for (d in list.dirs("raw/fide", recursive = FALSE)) {
  f <- list.files(d, full.names = TRUE, pattern = "[.]txt$", ignore.case = TRUE)[1]
  x <- parse_fide_file(f, basename(d))
  cat(sprintf("%-22s n=%7d rated=%.3f rng=%s-%s fed3=%.3f sexF=%.3f by=%.3f bd=%.3f\n", basename(d), nrow(x),
    mean(!is.na(x$rating)), min(x$rating, na.rm = TRUE), max(x$rating, na.rm = TRUE),
    mean(grepl("^[A-Z]{3}$", x$fed)), mean(x$sex == "F", na.rm = TRUE),
    mean(!is.na(x$birth_year)), mean(!is.na(x$birth_date))))
}
