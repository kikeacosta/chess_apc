# Elo decline after 40 and how it changes across birth cohorts: a model of within-player
# annual rating changes, with dropout diagnostics.
#
# Unit: d_it = R_it - R_i,t-1 for a player active in the Jan lists of both t-1 and t, at age
# a = (t-1) - birth year, cohort c = (birth year - 1950) / 10 (decades). Taking differences removes
# each player's level (talent, cohort level, country, sex), so as in R/fit_apc_fe_spline.R only
# changes within careers are used, and players re-entering after a gap add no change across the gap.
#
#   d_it = g(a) + c * k(a) + w * female + S_country(t) [+ exit terms] + e_it
#
#   g(a)  annual Elo change at age a for the 1950 cohort (natural spline with intercept)
#   k(a)  change in that annual rate per decade of birth at age a (cohort x age interaction:
#         k > 0 = later cohorts decline more slowly at that age), = c * (1 + spline in a)
#   S(t)  country-specific year shocks: year dummies with each country's mean and linear trend
#         projected out (COVID lists, the 2024 reform, Russia after 2022 ...)
#
# Identification. In annual changes, year = age + cohort + const, so two quantities need an
# assumption, both about pool-wide rating drift D(t) (inflation/deflation that hits every age):
#   - its mean level d0 shifts every rate g(a) by the same amount (the familiar linear age/period
#     confound of the level models). Assumed d0 = 0 throughout, as in the other within-player model;
#     a true inflation of x Elo/yr makes the real age decline x Elo/yr steeper at all ages.
#   - its linear trend delta trades off one-for-one against a uniform shift of k(a): k(a) - delta.
#     Two variants are reported:
#       drift0    delta = 0: no trend in pool-wide drift over the window;
#       anchor40  delta set so that k = 0 on average at ages 40-49: decline at 40-49 is assumed not
#                 to change across cohorts, and that age band absorbs the drift trend.
#   Differences in k across ages (does cohort change differ at 60 vs 80?) and the curvature of g
#   need neither assumption, nor does the shape of the decline.
#
# Dropout. A second fit adds terms for the changes into a player's last three active lists (exit
# year, 1 and 2 years before) by age band, for players whose last active list is <= exit_max (and
# who never come back): if decline steepens before players stop, those who stay make the
# age curve look flatter than for everyone. Exit-year terms are reported as extra Elo/yr.
#
# Rating level (level=lag|base). Later cohorts of older players include more low-rated amateurs, and
# annual changes depend on rating level (K-factor, the floor, who one meets, regression to the mean),
# so cohort differences in k(a) may partly be composition. level= adds
#   h(R) + v * (R - 1800)/100 * (age - 60)/10
# with h a natural spline (df_level) in rating R, centred so that h(1800) = 0, and v the change in the
# age gradient per 100 Elo of level (v > 0: stronger players' decline steepens less with age). g(a)
# is then the rate at R = 1800. lag: R = the rating on the earlier list of the change (current level;
# its slope includes regression to the mean). base: R = the player's rating before their first change
# in the window (fixed per player, measured at different ages for different cohorts). Outputs get
# the suffix _lag or _base; quantity "level" (h(R) - h(1800) on a grid) and "levxage" (v) are added.
#
# Groups: each federation in feds= separately, plus "Pooled" = all federations with year shocks
# by country (federations with < 500 changes share one "other" set of shocks).
# Years 2006-2026 changes (lists 2005-2026); 2024 reform boost undone in 2025-26 lists.
# Uncertainty: Poisson bootstrap over players (B replicates), 95% intervals.
#
# Output: data/decline40_effects.csv, data/decline40_fit.csv; plots via R/plot_decline40.R.
# Usage: Rscript R/fit_decline40.R [feds=ESP,GER,FRA,RUS,CZE] [pooled=1] [age_min=40] [age_max=89]
#        [df_age=6] [df_k=3] [exit_max=2023] [B=100] [seed=1] [min_n=200] [level=none|lag|base] [df_level=5]
source("R/plot_common.R"); suppressPackageStartupMessages(library(splines))
opt <- list(feds = "ESP,GER,FRA,RUS,CZE", pooled = 1, age_min = 40, age_max = 89, df_age = 6, df_k = 3,
            exit_max = 2023, B = 100, seed = 1, min_n = 200, year_min = 2005,
            level = "none", df_level = 5)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in setdiff(names(opt), c("feds", "level"))) opt[[k]] <- as.numeric(opt[[k]])
feds <- strsplit(opt$feds, ",")[[1]]
set.seed(opt$seed)

# Data -------------------------------------------------------------------------------------
p <- active_panel()[!is.na(birth_year) & year >= opt$year_min & sex %in% c("M", "F"),
                    .(player_id, federation, sex, birth_year, year, rating = as.numeric(rating))]
p[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
setkey(p, player_id, year)
p[, `:=`(prev = shift(rating), prev_year = shift(year), last_year = rep(max(year), .N)), by = player_id]
d <- p[!is.na(prev) & prev_year == year - 1]
d[, `:=`(age = (year - 1) - birth_year, change = rating - prev)]
d <- d[between(age, opt$age_min, opt$age_max) & !is.na(federation)]
d[, `:=`(coh = (birth_year - 1950) / 10, female = as.numeric(sex == "F"),
         to_exit = fifelse(last_year <= opt$exit_max, last_year - year, NA_real_))]
d[, pid := as.integer(factor(player_id))]
# Rating level (level= option): lag = rating on the earlier list of each change; base = the player's
# rating on the list before their first change in the window (fixed per player).
if (opt$level == "lag") d[, lev := prev]
if (opt$level == "base") { setkey(d, pid, year); d[, lev := prev[1], by = pid] }
tag <- if (opt$level == "none") "" else paste0("_", opt$level)
lev_grid <- seq(1000, 2700, 50)
if (opt$level != "none") {
  d[, lev := pmin(pmax(lev, 1000), 2700)]
  Lb <- ns(d$lev, df = opt$df_level)                                 # knots from the pooled sample
  L1800 <- predict(Lb, 1800)
  Lgrid <- sweep(predict(Lb, lev_grid), 2, L1800)                   # h(R) - h(1800)
  d[, paste0("L", seq_len(opt$df_level)) := as.data.table(sweep(unclass(Lb)[, seq_len(opt$df_level), drop = FALSE], 2, L1800))]
  d[, levxage := (lev - 1800) / 100 * (age - 60) / 10]
}
rm(p); invisible(gc())
message(sprintf("%s annual changes, %s players, ages %d-%d", comma(nrow(d)), comma(uniqueN(d$pid)), opt$age_min, opt$age_max))

ages <- opt$age_min:opt$age_max
Ba <- cbind(1, unclass(ns(ages, df = opt$df_age - 1)))             # g(a), with intercept
Bk <- cbind(1, unclass(ns(ages, df = opt$df_k)))                     # k(a)
bands <- c("40-59", "60-69", "70+")
band_of <- function(a) fifelse(a < 60, 1L, fifelse(a < 70, 2L, 3L))

design <- function(dd) {
  ia <- match(dd$age, ages)
  X <- cbind(Ba[ia, , drop = FALSE], dd$coh * Bk[ia, , drop = FALSE], dd$female)
  colnames(X) <- c(paste0("g", seq_len(ncol(Ba))), paste0("k", seq_len(ncol(Bk))), "female")
  if (opt$level != "none") {
    Lm <- as.matrix(dd[, c(paste0("L", seq_len(opt$df_level)), "levxage"), with = FALSE])
    X <- cbind(X, Lm)
  }
  ex <- matrix(unlist(lapply(0:2, function(j) lapply(1:3, function(b)
    as.numeric(!is.na(dd$to_exit) & dd$to_exit == j & band_of(dd$age) == b)))), nrow = nrow(dd))
  colnames(ex) <- paste0("exit", rep(0:2, each = 3), "_", rep(1:3, 3))
  cbind(X, ex)
}

# Partial out country-specific year shocks: residual = v - (cell means) + (within-country linear
# fit on year), i.e. projection off span(country x year dummies) minus span(country x [1, t]).
partial_out <- function(M, cell, cty, t, w) {
  sw_cell <- pmax(rowsum(w, cell)[, 1], 1e-12); mc <- rowsum(M * w, cell) / sw_cell   # zero-weight cells (bootstrap) have no effect
  sw_c <- pmax(rowsum(w, cty)[, 1], 1e-12); tbar <- (rowsum(w * t, cty)[, 1] / sw_c)[cty]
  tc <- t - tbar; stt <- pmax(rowsum(w * tc^2, cty)[, 1], 1e-12)
  mv <- rowsum(M * w, cty) / sw_c; bv <- rowsum(M * (w * tc), cty) / stt
  M - mc[cell, , drop = FALSE] + mv[cty, , drop = FALSE] + bv[cty, , drop = FALSE] * tc
}

fit_group <- function(dd, label) {
  ok <- range(dd[, .N, by = age][N >= opt$min_n, age]); dd <- dd[between(age, ok[1], ok[2])]
  dd[, pid2 := as.integer(factor(pid))]
  cty <- as.integer(factor(dd$cty)); cell <- as.integer(factor(paste(dd$cty, dd$year)))
  t <- as.numeric(dd$year)
  X <- design(dd); y <- dd$change
  keep_ex <- colSums(X[, grep("^exit", colnames(X)), drop = FALSE]) >= 30
  X <- X[, c(rep(TRUE, sum(!grepl("^exit", colnames(X)))), keep_ex), drop = FALSE]
  if (sum(dd$female) < 500) X <- X[, colnames(X) != "female", drop = FALSE]
  base <- !grepl("^exit", colnames(X))
  ig <- grep("^g", colnames(X)); ik <- grep("^k", colnames(X))
  a_in <- ages[between(ages, ok[1], ok[2])]; ia <- match(a_in, ages)
  n_age <- dd[, .N, by = age][match(a_in, age), N]
  band40 <- a_in < 50
  tbar <- mean(t)

  one_fit <- function(wp) {
    w <- wp[dd$pid2]
    Mt <- partial_out(cbind(y, X), cell, cty, t, w)
    yt <- Mt[, 1]; Xt <- Mt[, -1, drop = FALSE]
    sol <- function(cols) { Z <- Xt[, cols, drop = FALSE]; solve(crossprod(Z * w, Z), crossprod(Z * w, yt))[, 1] }
    b_base <- sol(base); b_ex <- sol(rep(TRUE, ncol(X)))
    out <- function(b, cols) {
      bb <- setNames(numeric(ncol(X)), colnames(X)); bb[colnames(X)[cols]] <- b
      g0 <- as.vector(Ba[ia, ] %*% bb[ig]); k0 <- as.vector(Bk[ia, ] %*% bb[ik])
      delta <- weighted.mean(k0[band40], n_age[band40])
      gA <- g0 - (delta / 10) * (a_in + 1951 - tbar)   # g net of the anchor40 drift trend (delta is per decade)
      kA <- k0 - delta
      extra <- bb[grep("^exit|female|levxage", colnames(X))]
      if (opt$level != "none") extra <- c(extra, setNames(as.vector(Lgrid %*% bb[grep("^L\\d", colnames(X))]), paste0("level_", lev_grid)))
      c(g0, k0, gA, kA, delta, extra)
    }
    list(base = out(b_base, base), ex = out(b_ex, rep(TRUE, ncol(X))))
  }
  est <- one_fit(rep(1, max(dd$pid2)))
  boot <- lapply(seq_len(opt$B), function(b) one_fit(rpois(max(dd$pid2), 1)))
  na <- length(a_in)
  summarise <- function(which) {
    e <- est[[which]]; bm <- sapply(boot, `[[`, which)
    lo <- apply(bm, 1, quantile, 0.025); hi <- apply(bm, 1, quantile, 0.975)
    nm <- c(rep(c("rate", "cohort_slope"), each = na), rep(c("rate", "cohort_slope"), each = na), "delta", names(e)[-(1:(4 * na + 1))])
    variant <- c(rep("drift0", 2 * na), rep("anchor40", 2 * na), "anchor40", rep("both", length(e) - 4 * na - 1))
    x <- c(rep(a_in, 4), NA, rep(NA, length(e) - 4 * na - 1))
    data.table(group = label, model = which, quantity = nm, variant = variant, age = x, value = e, lo = lo, hi = hi)
  }
  eff <- rbind(summarise("base"), summarise("ex"))
  eff[, n := n_age[match(age, a_in)]]
  eff[grepl("^level_", quantity), `:=`(lev = as.numeric(sub("level_", "", quantity)), quantity = "level")]
  if (!"lev" %in% names(eff)) eff[, lev := NA_real_]
  eff[, level_control := opt$level]
  dl <- eff[model == "base" & quantity == "delta"]
  fit <- data.table(group = label, changes = nrow(dd), players = max(dd$pid2), exits = uniqueN(dd[!is.na(to_exit), pid2]),
                    women = uniqueN(dd[female == 1, pid2]), ages = sprintf("%d-%d", ok[1], ok[2]),
                    cohorts = sprintf("%d-%d", min(dd$birth_year), max(dd$birth_year)),
                    mean_change = mean(y), anchor_delta = dl$value, anchor_delta_lo = dl$lo, anchor_delta_hi = dl$hi)
  message(sprintf("%-8s %s changes, %s players; anchor40 drift trend %+.2f Elo/yr per decade [%+.2f, %+.2f]",
                  label, comma(nrow(dd)), comma(max(dd$pid2)), dl$value, dl$lo, dl$hi))
  list(eff = eff, fit = fit)
}

res <- list()
for (f in feds) res[[f]] <- fit_group(d[federation == f][, cty := federation], f)
if (opt$pooled == 1) {
  big <- d[, .N, by = federation][N >= 500, federation]
  res[["Pooled"]] <- fit_group(copy(d)[, cty := fifelse(federation %in% big, federation, "other")], "Pooled")
}
fwrite(rbindlist(lapply(res, `[[`, "eff")), paste0("data/decline40_effects", tag, ".csv"))
fwrite(rbindlist(lapply(res, `[[`, "fit")), paste0("data/decline40_fit", tag, ".csv"))
message("wrote data/decline40_{effects,fit}", tag, ".csv")
