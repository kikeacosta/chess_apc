# Spot checks and coverage summary of the built database.
suppressPackageStartupMessages({ library(data.table); library(arrow) })
p <- as.data.table(read_parquet("data/players.parquet"))
y <- as.data.table(read_parquet("data/ratings_yearly.parquet"))

cat("Players:", nrow(p), " with FIDE ID:", sum(!is.na(p$fide_id)), "\n")
cat("Coverage  sex:", mean(!is.na(p$sex)), " birth_year:", mean(!is.na(p$birth_year)),
    " birth_date:", mean(!is.na(p$birth_date)), " federation:", mean(!is.na(p$federation)), "\n")
print(p[, .N, by = sex])
print(y[, .(players = .N), by = year][order(year)][, paste(year, players, sep = ":")], quote = FALSE)

for (id in c("4100018", "1503014", "700070", "2016192")) {  # Kasparov, Carlsen, J. Polgar, Nakamura
  cat("\n"); print(p[player_id == id, .(name, sex, birth_date, birth_year, federation, first_year, peak_rating, peak_year)])
  cat(y[player_id == id, paste(year, rating, sep = ":")], "\n")
}
cat("\nTop 10 by peak:\n"); print(p[1:10, .(name, federation, birth_year, peak_rating, peak_year)])
cat("\nPre-1990-only players without FIDE ID:", sum(is.na(p$fide_id)), "\n")
