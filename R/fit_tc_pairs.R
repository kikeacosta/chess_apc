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
# played=1 keeps only changes in which both ratings moved.
# The fast pools were new: first ratings were seeded near the standard rating, and with few games a rating
# lags behind strength, so decline is understated at first, most where it is steepest (old ages). That
# start-up effect fades with calendar time and so looks like a cohort effect. from=Y keeps changes that
# start in list Y or later; tenure=T keeps players first listed in the fast system T+ years earlier.
# to=2020 keeps only the pre-pandemic lists: a cohort effect should be there too, an age-specific period
# effect that started after the pandemic should not.
# Bootstrap over players (Poisson weights), 95% intervals.
# Outputs: data/tc_pairs_{effects,fit}[_covid][_played][_fromY][_tenT][_toY].csv
# Usage: Rscript R/fit_tc_pairs.R [B=100] [covid=0] [played=0] [from=2013] [tenure=0] [to=2026] [seed=1]
source("R/plot_common.R"); suppressPackageStartupMessages(library(splines))
stopifnot(time_control == "")
opt <- list(B = 100, covid = 0, played = 0, from = 2013, tenure = 0, to = 2026, seed = 1)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
tag <- paste0(if (opt$covid == 1) "_covid", if (opt$played == 1) "_played", if (opt$from > 2013) sprintf("_from%d", as.integer(opt$from)), if (opt$tenure > 0) sprintf("_ten%d", as.integer(opt$tenure)), if (opt$to < 2026) sprintf("_to%d", as.integer(opt$to))); if (!length(tag)) tag <- ""

panel <- function(n) {
  y <- load_tbl(n)[year >= 2013][, first := min(year), by = player_id][inactive == FALSE, .(player_id, year, r = as.numeric(rating), first)]
  y[year >= 2025 & r < 2000, r := (r - 800) / 0.6][]
}
std <- panel("ratings_yearly")
pl <- load_tbl("players")[!is.na(birth_year) & sex %in% c("M", "F") & !is.na(federation), .(player_id, sex, birth_year, federation)]
ages <- 40:85
Ba <- cbind(1, unclass(ns(ages, df = 4))); Bk <- cbind(1, unclass(ns(ages, df = 2)))

# As in the pooled fit of fit_decline40.R: each country's own level and trend of drift are absorbed with its
# year shocks, and only what is common to all stays (kept = one group for everyone). Until 26 December 2026 each
# country's level and trend were left in the model, where they went into the age and cohort terms.
partial_out <- function(M, cell, cty, t, w) {   # cty: the group whose level and trend stay in the model
  mc <- rowsum(M * w, cell) / pmax(rowsum(w, cell)[, 1], 1e-12)
  sc <- pmax(rowsum(w, cty)[, 1], 1e-12); tc <- t - (rowsum(w * t, cty)[, 1] / sc)[cty]
  bv <- rowsum(M * (w * tc), cty) / pmax(rowsum(w * tc^2, cty)[, 1], 1e-12)
  M - mc[cell, , drop = FALSE] + (rowsum(M * w, cty) / sc)[cty, , drop = FALSE] + bv[cty, , drop = FALSE] * tc
}

res <- lapply(c("rapid", "blitz"), function(tc) {
  set.seed(opt$seed)
  m <- merge(merge(std, panel(paste0("ratings_yearly_", tc)), by = c("player_id", "year"), suffixes = c("_s", "_f")), pl, by = "player_id")
  setkey(m, player_id, year)
  m[, `:=`(s = r_s - shift(r_s), f = r_f - shift(r_f), py = shift(year)), by = player_id]
  d <- m[py == year - 1 & between(py - birth_year, min(ages), max(ages))][, age := py - birth_year]
  d <- d[py >= opt$from & year <= opt$to & py - first_f >= opt$tenure]
  if (opt$covid == 0) d <- d[!year %in% c(2021, 2022)]
  if (opt$played == 1) d <- d[s != 0 & f != 0]
  big <- d[, .N, by = federation][N >= 500, federation]
  d[, cty := as.integer(factor(fifelse(federation %in% big, federation, "other")))]
  d[, `:=`(cell = as.integer(factor(paste(cty, year))), pid = as.integer(factor(player_id)), coh = (birth_year - 1950) / 10)]
  ia <- match(d$age, ages)
  X <- cbind(Ba[ia, ], d$coh * Bk[ia, ], as.numeric(d$sex == "F"))
  Y <- cbind(standard = d$s, fast = d$f, diff = d$f - d$s)
  n_age <- tabulate(ia, length(ages)); b40 <- ages < 50; ig <- 1:ncol(Ba); ik <- ncol(Ba) + 1:ncol(Bk)
  one <- function(w) {
    M <- partial_out(cbind(Y, X), d$cell, rep(1L, nrow(d)), as.numeric(d$year), w); Z <- M[, -(1:3)]
    b <- solve(crossprod(Z * w, Z), crossprod(Z * w, M[, 1:3]))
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
  list(eff = eff, raw = raw)
})
eff <- rbindlist(lapply(res, `[[`, "eff")); raw <- rbindlist(lapply(res, `[[`, "raw"))
fwrite(eff, sprintf("data/tc_pairs_effects%s.csv", tag)); fwrite(raw, sprintf("data/tc_pairs_fit%s.csv", tag))
print(raw)
print(eff[age %in% c(45, 55, 65, 75, 80), .(tc, outcome, quantity, age, est = sprintf("%.1f [%.1f, %.1f]", value, lo, hi))][
  , dcast(.SD, tc + quantity + outcome ~ age, value.var = "est")])
