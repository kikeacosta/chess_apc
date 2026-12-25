# Level counterpart of R/fit_tc_pairs.R: at the same age, do later-born players stand higher relative to
# the 40-49-year-olds of their own year and country, and is that advantage larger in rapid and blitz?
# Outcome: rating minus the mean rating of active 40-49-year-olds of the same federation and January list
# (as decline_cohort_level_rel.png), regressed on single-year age and birth decade (linear), ages 50-85,
# 2013-2026, 2024 reform undone. Age-group reference years need 40+ players.
#   sample "pool": every active player of each system; "same": player-years active in both systems.
# The 40-49 reference is an assumption: if it falls over time, later cohorts look better.
# Bootstrap over players, 95% intervals (reference held fixed). Output: intermediate/tc_level.csv
# Usage: Rscript R/fit_tc_level.R [B=200]
source("R/plot_common.R"); stopifnot(time_control == "")
opt <- list(B = 200, seed = 1); for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
get <- function(tc) {
  s <- if (tc == "standard") "" else paste0("_", tc)
  y <- merge(load_tbl(paste0("ratings_yearly", s))[year >= 2013 & inactive == FALSE, .(player_id, year, r = as.numeric(rating))],
             load_tbl(paste0("players", s))[!is.na(birth_year) & !is.na(federation), .(player_id, birth_year, federation)], by = "player_id")
  y[year >= 2025 & r < 2000, r := (r - 800) / 0.6][, age := year - birth_year][between(age, 40, 85)]
}
P <- lapply(c(standard = "standard", rapid = "rapid", blitz = "blitz"), get)
slope <- function(d) {
  ref <- d[age <= 49, .(ref = mean(r), nr = .N), by = .(federation, year)][nr >= 40]
  d <- merge(d, ref, by = c("federation", "year"))[age >= 50]
  d[, `:=`(y = r - ref, coh = (birth_year - 1950) / 10, pid = as.integer(factor(player_id)))]
  f <- function(w) { dm <- function(v) v - (rowsum(v * w, d$age) / pmax(rowsum(w, d$age), 1e-9))[as.character(d$age), 1]
    x <- dm(d$coh); sum(w * x * dm(d$y)) / sum(w * x^2) }
  set.seed(opt$seed); np <- max(d$pid)
  b <- replicate(opt$B, f(as.numeric(rpois(np, 1))[d$pid]))
  data.table(players = np, player_years = nrow(d), per_decade = f(rep(1, nrow(d))), lo = quantile(b, .025), hi = quantile(b, .975))
}
out <- rbindlist(c(
  lapply(names(P), function(k) cbind(sample = "pool", compared_with = "", system = k, slope(P[[k]]))),
  unlist(lapply(c("rapid", "blitz"), function(k) {
    ids <- fintersect(P$standard[, .(player_id, year)], P[[k]][, .(player_id, year)])
    lapply(c("standard", k), function(z) cbind(sample = "same", compared_with = k, system = z, slope(P[[z]][ids, on = c("player_id", "year")])))
  }), recursive = FALSE)))
fwrite(out, "intermediate/tc_level.csv"); print(out)
