# Shared helpers for the APC scripts (sourced after R/plot_common.R).
suppressPackageStartupMessages({ library(splines); library(countrycode) })

# FIDE federation code -> ISO3 country. Defunct federations go to the main successor
# (URS -> RUS, YUG/SCG -> SRB, TCH/CSR -> CZE, GDR/FRG -> DEU), England/Scotland/Wales -> GBR,
# the neutral FIDE flag (FID) -> RUS; other codes via countrycode's IOC table.
fed_fix <- c(ENG = "GBR", SCO = "GBR", WLS = "GBR", FAI = "FRO", KOS = "XKX", AHO = "CUW", MNC = "MCO",
             IOM = "IMN", JCI = "JEY", GCI = "GGY", NCL = "NCL", MAC = "MAC", URS = "RUS", FID = "RUS",
             YUG = "SRB", SCG = "SRB", TCH = "CZE", CSR = "CZE", GDR = "DEU", FRG = "DEU",
             ROM = "ROU", SIN = "SGP", LIB = "LBN", TRI = "TTO")
fed_iso3 <- function(fed) fifelse(fed %in% names(fed_fix), fed_fix[fed], suppressWarnings(countrycode(fed, "ioc", "iso3c")))

# Natural-spline basis on `grid` with its constant and linear parts projected out, orthonormalized.
nl_basis <- function(grid, df) {
  B <- unclass(ns(grid, df = df)); attributes(B) <- list(dim = dim(B))
  X <- cbind(1, grid)
  R <- B - X %*% solve(crossprod(X), crossprod(X, B))
  s <- svd(R); s$u[, s$d > 1e-8 * max(s$d), drop = FALSE]
}

# Player-weighted population exposure by year and single age, from WPP 2024 (data/wpp_pop.parquet).
#   iso3: country of each player-year in the reference sample (sets the country weights w_c,
#         each country's share of player-years, fixed over time)
#   sex:  "all", "F" or "M"
# E(a, t) = S * sum_c w_c * Pop_c(a, t). The weighted sum follows the age structure and growth
# of the player-producing populations without absorbing shifts in where players come from.
# S rescales it so that, summed over all ages and years, it equals the total population of
# the countries with players: E is then a population in persons, not a weighted average.
# year_of (optional, robustness): the year of each player-year; weights are then each country's
# share of that year's player-years (w_ct), so E also follows shifts in where players come from.
player_weighted_exposure <- function(iso3, sex, ages, years, year_of = NULL) {
  wpp <- as.data.table(read_parquet("data/wpp_pop.parquet"))[age %in% ages & year %in% years]
  wpp[, pop := switch(sex, all = pop_m + pop_f, F = pop_f, M = pop_m)]
  if (is.null(year_of)) {
    wts <- data.table(iso3 = iso3)[!is.na(iso3) & iso3 %in% wpp$iso3, .N, by = iso3][, w := N / sum(N)]
    m <- merge(wpp, wts[, .(iso3, w)], by = "iso3")
  } else {
    wts <- data.table(iso3 = iso3, year = year_of)[!is.na(iso3) & iso3 %in% wpp$iso3, .N, by = .(iso3, year)][, w := N / sum(N), by = year]
    m <- merge(wpp, wts[, .(iso3, year, w)], by = c("iso3", "year"), all.x = TRUE)[, w := fcoalesce(w, 0)]
    m <- m[iso3 %in% wts$iso3]
  }
  E <- m[, .(Ew = sum(w * pop), Etot = sum(pop)), by = .(year, age)]
  S <- sum(E$Etot) / sum(E$Ew)
  list(E = E[, .(year, age, E = S * Ew)], weights = wts, scale = S)
}
