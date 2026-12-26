# Decline after 40 in rapid and blitz against standard, for the SAME players in the same lists.
#
# R/fit_decline40.R run with TIME_CONTROL=rapid|blitz compares whole rating pools, which contain different
# people. Here the sample is the player-years active in both systems in two consecutive January lists, and
# the model of fit_decline40.R (annual change = g(age) + cohort x k(age) + women + country x year shocks
# without the mean and linear trend common to all countries) is fitted to three outcomes on identical rows:
#   standard, fast (rapid or blitz), and diff = fast change - standard change.
# In diff everything that moves both ratings of a player alike (talent, health, who stays in the lists,
# selection by cohort) cancels.
#
# Identification, as in fit_decline40.R: the level of g depends on pool-wide rating drift (for diff, the
# difference in drift between the pools), and a linear trend in that drift shifts k uniformly. So k is
# reported raw (drift0) and relative to its mean at ages 40-49 (anchor40); only the second, i.e. how the
# cohort change varies with age, is free of the drift assumption.
#   k > 0: later-born cohorts decline more slowly at that age.
#
# Lists 2013-2026, 2024 reform undone (it was applied identically to the three systems). The changes into
# the 2021 and 2022 lists (pandemic: 40-70% of ratings unchanged) are dropped unless covid=1.
# In October 2022 FIDE moved every fast rating more than 100 points below the standard one up to 100 below. The fast
# change into the 2023 list is measured without that rise (undo_rise in R/plot_common.R); rise=keep leaves it in, as
# until 26 December 2026. skip2023=1 drops the changes into that list instead.
# played=1 keeps only changes in which both ratings moved.
# The fast pools were new: first ratings were seeded near the standard rating, and with few games a rating
# lags behind strength, so decline is understated at first, most where it is steepest (old ages). That
# start-up effect fades with calendar time and so looks like a cohort effect. from=Y keeps changes that
# start in list Y or later; tenure=T keeps players first listed in the fast system T+ years earlier.
# to=2020 keeps only the pre-pandemic lists: a cohort effect should be there too, an age-specific period
# effect that started after the pandemic should not.
#
# Games (games=). data/player_year_activity{,_rapid,_blitz}.parquet (R/build_fide_monthly.R) has the rated games
# behind each annual change in each system. A rating moves only with games, so if older players now play more
# rapid, their rapid ratings could be catching up with a decline that had already happened.
#   games=count    keeps everyone and adds the games of the year in both systems as controls: log games and its
#                  square, and how the effect of log games varies with age (as play=games in fit_decline40.R).
#                  The rates are then those at 10 games a year in each system;
#   games=regular  keeps the changes of people with min_games= or more games in each of the two systems, in that year
#                  and in the year before: both ratings are up to date at both ends, so there is little left to
#                  catch up. The year before is known from the changes into 2015 on (fast lists from Jul 2012).
# With either, data/tc_pairs_games[...].csv has the mean games by year and age of the same players.
# Bootstrap over players (Poisson weights), 95% intervals.
# Outputs: data/tc_pairs_{effects,fit}[_covid][_played][_fromY][_tenT][_toY][_rise][_skip2023][_games|_regularN].csv
# Usage: Rscript R/fit_tc_pairs.R [B=100] [covid=0] [played=0] [from=2013] [tenure=0] [to=2026]
#        [games=none|count|regular] [min_games=10] [rise=undo|keep] [skip2023=0] [seed=1]
source("R/plot_common.R"); suppressPackageStartupMessages(library(splines))
stopifnot(time_control == "")
opt <- list(B = 100, covid = 0, played = 0, from = 2013, tenure = 0, to = 2026, games = "none", min_games = 10,
            rise = "undo", skip2023 = 0, seed = 1)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in setdiff(names(opt), c("games", "rise"))) opt[[k]] <- as.numeric(opt[[k]])
stopifnot(opt$games %in% c("none", "count", "regular"), opt$rise %in% c("undo", "keep"))
tag <- paste0(if (opt$covid == 1) "_covid", if (opt$played == 1) "_played", if (opt$from > 2013) sprintf("_from%d", as.integer(opt$from)), if (opt$tenure > 0) sprintf("_ten%d", as.integer(opt$tenure)), if (opt$to < 2026) sprintf("_to%d", as.integer(opt$to)),
              if (opt$rise == "keep") "_rise", if (opt$skip2023 == 1) "_skip2023",
              if (opt$games == "count") "_games", if (opt$games == "regular") sprintf("_regular%d", as.integer(opt$min_games))); if (!length(tag)) tag <- ""

panel <- function(tc) {
  y <- load_tbl(paste0("ratings_yearly", if (tc != "standard") paste0("_", tc)))[year >= 2013][, first := min(year), by = player_id][inactive == FALSE, .(player_id, year, r = as.numeric(rating), first)]
  y[year >= 2025 & r < 2000, r := (r - 800) / 0.6][]
  if (opt$rise == "undo") undo_rise(y, tc, "r") else y
}
std <- panel("standard")
pl <- load_tbl("players")[!is.na(birth_year) & sex %in% c("M", "F") & !is.na(federation), .(player_id, sex, birth_year, federation)]
ages <- 40:85
Ba <- cbind(1, unclass(ns(ages, df = 4))); Bk <- cbind(1, unclass(ns(ages, df = 2)))

# As in the pooled fit of fit_decline40.R: each country's own level and trend of drift are absorbed with its
# year shocks, and only what is common to all stays (kept = one group for everyone). Until 26 December 2026 each
# country's level and trend were left in the model, where they went into the age and cohort terms.
#
# Weighted cross-products of the columns of M after that: w = weights, t = year. t is constant within a cell, so
# everything follows from M'WM and the weighted cell sums (one pass over the rows per bootstrap replicate).
cross_out <- function(M, cell, t, w) {
  A <- rowsum(cbind(w, w * t, w * M), cell); wc <- A[, 1]; tc <- A[, 2] / pmax(wc, 1e-12); S <- A[, -(1:2), drop = FALSE]
  W <- sum(wc); tc <- (tc - sum(wc * tc) / W) * (wc > 0); s2 <- sum(wc * tc^2)
  crossprod(M, w * M) - crossprod(S / sqrt(pmax(wc, 1e-12))) + tcrossprod(colSums(S)) / W + tcrossprod(colSums(S * tc)) / s2
}

res <- lapply(c("rapid", "blitz"), function(tc) {
  set.seed(opt$seed)
  m <- merge(merge(std, panel(tc), by = c("player_id", "year"), suffixes = c("_s", "_f")), pl, by = "player_id")
  setkey(m, player_id, year)
  m[, `:=`(s = r_s - shift(r_s), f = r_f - shift(r_f), py = shift(year), same = player_id == shift(player_id))]
  d <- m[same & py == year - 1 & between(py - birth_year, min(ages), max(ages))][, age := py - birth_year]
  d <- d[py >= opt$from & year <= opt$to & py - first_f >= opt$tenure]
  if (opt$covid == 0) d <- d[!year %in% c(2021, 2022)]
  if (opt$skip2023 == 1) d <- d[year != 2023]
  if (opt$played == 1) d <- d[s != 0 & f != 0]
  C <- NULL; games <- NULL
  if (opt$games != "none") {     # the few changes without a count are dropped
    act <- function(n) load_tbl(n)[player_id %in% d$player_id, .(player_id, year, games)]
    a <- list(s = act("player_year_activity"), f = act(paste0("player_year_activity_", tc)))
    for (k in c("s", "f")) d <- merge(d, setnames(copy(a[[k]]), "games", paste0("games_", k)), by = c("player_id", "year"))
    if (opt$games == "regular") for (k in c("s", "f")) {
      before <- a[[k]][, .(player_id, year = year + 1L, before = games)]
      d <- merge(d, before, by = c("player_id", "year"))[pmin(before, get(paste0("games_", k))) >= opt$min_games][, before := NULL]
    }
    setkey(d, player_id, year)
    games <- d[, .(tc = tc, changes = .N, standard = mean(games_s), fast = mean(games_f), fast_median = as.numeric(median(games_f)),
                   fast_none = mean(games_f == 0)), keyby = .(year, band = cut(age, c(39, 49, 59, 69, 85), labels = c("40-49", "50-59", "60-69", "70-85")))]
  }
  if (opt$games == "count") {
    a10 <- (d$age - 60) / 10
    C <- do.call(cbind, lapply(list(d$games_s, d$games_f), function(g) {
      lg <- log(pmax(g, 1) / 10); no <- as.numeric(g == 0)
      cbind(lg, lg^2, lg * a10, lg * a10^2, if (sum(no) >= 200) cbind(no, no * a10))
    }))
  }
  big <- d[, .N, by = federation][N >= 500, federation]
  d[, cty := as.integer(factor(fifelse(federation %in% big, federation, "other")))]
  d[, `:=`(cell = as.integer(factor(paste(cty, year))), pid = as.integer(factor(player_id)), coh = (birth_year - 1950) / 10)]
  ia <- match(d$age, ages)
  X <- cbind(Ba[ia, ], d$coh * Bk[ia, ], as.numeric(d$sex == "F"), C)
  Y <- cbind(standard = d$s, fast = d$f, diff = d$f - d$s); M <- cbind(Y, X)
  n_age <- tabulate(ia, length(ages)); b40 <- ages < 50; ig <- 1:ncol(Ba); ik <- ncol(Ba) + 1:ncol(Bk)
  one <- function(w) {
    P <- cross_out(M, d$cell, as.numeric(d$year), w)
    b <- solve(P[-(1:3), -(1:3)], P[-(1:3), 1:3])
    g <- Ba %*% b[ig, ]; k <- Bk %*% b[ik, ]
    as.vector(rbind(g, k, sweep(k, 2, colSums(k[b40, ] * n_age[b40]) / sum(n_age[b40]))))
  }
  est <- one(rep(1, nrow(d))); np <- max(d$pid)
  bt <- vapply(seq_len(opt$B), function(b) one(as.numeric(rpois(np, 1))[d$pid]), est)
  eff <- CJ(outcome = colnames(Y), quantity = c("rate", "k_drift0", "k_anchor40"), age = ages, sorted = FALSE)
  eff[, `:=`(tc = tc, value = est, lo = apply(bt, 1, quantile, 0.025), hi = apply(bt, 1, quantile, 0.975))]
  raw <- d[, .(tc = tc, changes = .N, players = uniqueN(pid), standard = mean(s), fast = mean(f), diff = mean(f - s),
               se = sd(f - s) / sqrt(uniqueN(pid))), keyby = .(band = cut(age, c(39, 49, 59, 69, 85), labels = c("40-49", "50-59", "60-69", "70-85")))]
  message(sprintf("%s: %s paired changes, %s players", tc, comma(nrow(d)), comma(np)))
  list(eff = eff, raw = raw, games = games)
})
eff <- rbindlist(lapply(res, `[[`, "eff")); raw <- rbindlist(lapply(res, `[[`, "raw"))
fwrite(eff, sprintf("data/tc_pairs_effects%s.csv", tag)); fwrite(raw, sprintf("data/tc_pairs_fit%s.csv", tag))
if (opt$games != "none") fwrite(rbindlist(lapply(res, `[[`, "games")), sprintf("data/tc_pairs_games%s.csv", tag))
print(raw)
print(eff[age %in% c(45, 55, 65, 75, 80), .(tc, outcome, quantity, age, est = sprintf("%.1f [%.1f, %.1f]", value, lo, hi))][
  , dcast(.SD, tc + quantity + outcome ~ age, value.var = "est")])
