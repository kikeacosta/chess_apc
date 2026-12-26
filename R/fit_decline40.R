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
#         projected out (COVID lists, the 2024 reform, Russia after 2022 ...); in the pooled fit only the
#         mean and trend common to all countries are projected out (see Groups)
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
# Selection into the lists (entry=1, sel=). The floor fell from about 2200 (1971) and 2000 (1990s) to
# 1000 (2013+), so later cohorts reach old age in the lists with a less selective entry. Entry is
# taken from the full panel (1967+, inactive years included): first_year = first listed year, entry
# rating = rating on that list, floor = 0.5% quantile of that year's ratings (reform undone).
#   entry=1 adds, as controls: f(tenure), tenure = years since first listing capped at 15 (natural
#     spline, 4 df, f(15) = 0: the newcomer path); entry-age bands 40-54, 55-64, 65+ (reference < 40);
#     m(gap), gap = entry rating - floor at entry clamped to 0-1000 (spline, 3 df, m(300) = 0).
#     Tenure + entry age = age, so tenure is capped and entry age banded to keep them identified.
#   sel=r2000 | r2200 keeps only players whose entry rating was >= 2000 | 2200: the same entry rule
#     for every cohort (2200 = the original floor, 2000 = the floor of the 1990s lists).
# Quantities "tenure", "gap" (on a grid, in column lev) and "ea40", "ea55", "ea65" are added; the
# output suffix lists the options, e.g. _entry, _r2000, _lag_entry.
#
# Player-specific rates (fe=1). The model above lets the rate depend on age, cohort, sex and year
# only; a player who declines faster throughout (health, how much they play) puts that difference
# into k(a) if such players are more common in some cohorts. fe=1 adds a player fixed effect to
# the annual change, d_it = u_i + g(a) + c * k(a) + S_country(t) [+ exit terms] + e_it, a model of
# second differences: each player's own constant rate u_i is removed, along with everything
# constant within a player (the intercept of g, the uniform part of k, sex). What is left is
# identified from how each player's rate changes as they age:
#   - the age profile of the rate up to a constant: reported as g(a) - g(50) ("rate_rel50") and as
#     the acceleration 10 * g'(a) ("accel", Elo/yr per decade of age). Within a player, age and year
#     move together, so the linear part of g trades one-for-one with a linear trend in pool-wide
#     drift; as in drift0, the shocks carry no linear trend, so no drift trend is assumed. In the
#     pooled fit each country's trend relative to the common one is absorbed (only the common drift
#     trend is assumed zero): otherwise country differences in drift trend, an age slope within a
#     player, load onto the cohort x age term wherever cohort mixes differ by country. Run the pooled
#     fixed-effect fit with pool_min=5000 (federations with fewer changes share one "other" set of
#     shocks and trend): with a trend per small federation some bootstrap replicates jump.
#   - how the cohort change varies with age: k(a) minus its average over 40-49 ("cohort_rel40"),
#     comparable with the anchor40 cohort change of the main model.
#   Both are integrals of slopes: g at ages a cohort is never seen at, and k chained over more ages
#   than any cohort spans, so they lean on the linear-in-cohort spline form. The local, well
#   identified quantities are also reported: "accel_obs" = 10 * [g'(a) + cbar(a) k'(a)], the
#   acceleration averaged over the cohorts actually observed at age a, and "kprime" = 10 * k'(a),
#   how that acceleration differs per decade of birth among cohorts seen at the same age.
# Only players with 2+ changes contribute. The same quantities are computed for the main model on
# the same sample (model "ols"), so the comparison is not one of samples; "fe_ex" adds the exit
# terms. Regressors constant within a player (sex, entry age, entry gap, rating at entry) are
# absorbed by u_i and dropped automatically; with entry=1 the newcomer path f(tenure), which varies
# within a player, stays in. Late entrants gain for a few years and then settle, a within-player
# "acceleration" the fixed effect would otherwise attribute to age and cohort. level=lag is refused.
# Outputs: data/decline40_{effects,fit}_fe[_entry][_sel].csv.
#
# Sensitivity runs (environment variable DECLINE_SENS, see R/plot_common.R): age_min < 40 adds spline knots
# below 40 and leaves the knots above 40 as they are, so the 40+ part is as flexible as in the main run; the
# anchor stays at 40-49, and the exit terms get two more age bands (under 20, 20-39). rmin keeps changes
# whose rating rlag lists before the later one is >= rmin; the level control is then centred at 2200.
# young = 20 (DECLINE_SENS=allages): ages under 20 get their own year shocks (each age group's mean and linear
# trend stay in the model, as for countries) and their own level, tenure and entry-gap curves.
# Quantity "rate_obs" (in column age) = g(a) + cbar(a) k(a), the rate at the mean cohort observed at age a:
# at young ages g(a) alone is an extrapolation (nobody born in 1950 is seen at 15 in 2005-2026).
#
# Practice (play=, skip=, year_min=). Ratings move only with games, and how far depends on the K-factor.
# data/player_year_activity.parquet (R/build_fide_monthly.R) has the rated games behind each annual change.
#   play=played  drops the changes of people without rated games that year, whose rating could not move (about
#                20% of the changes into the lists of 2006-08 and 35-39% of those into 2021-22, almost none otherwise);
#   play=games   keeps everyone and adds the number of games as a control: log games and its square, how both
#                effects vary with age, and an indicator of no games. g(a) is then the rate at 10 games a year;
#   skip=2021,2022  drops the changes into those lists (pandemic); year_min=2015 keeps the changes from 2015-16
#                on, all under one K-factor rule (K after 40, weighted by games, rose from about 15.5 to 21 in 2014-15).
# Suffixes _played, _games, _from2015, _skip2021-2022.
#
# Groups: each federation in feds= separately, plus "Pooled" = all federations with year shocks
# by country (federations with < pool_min changes, default 500, share one "other" set of shocks).
# In the pooled fit each federation also has its own level and its own linear trend of drift; only the
# common level and the common trend stay in the model, as g(a) and as the shift of k(a) that drift0 and
# anchor40 split. The trends differ a lot (anchor40: about +0.6 Elo/yr per decade in Spain, -8.3 in Russia), and
# so does the mix of federations by age and cohort. With one trend for all, those differences go into k(a):
# until 26 December 2026 the pooled cohort change at 70 was estimated in that way, about 0.8 too small.
# Years 2006-2026 changes (lists 2005-2026); 2024 reform boost undone in 2025-26 lists, and in rapid and blitz the
# one-off rise of October 2022 (undo_rise in R/plot_common.R).
# Uncertainty: Poisson bootstrap over players (B replicates), 95% intervals.
#
# Output: data/decline40_effects.csv, data/decline40_fit.csv; plots via R/plot_decline40.R.
# Usage: Rscript R/fit_decline40.R [feds=ESP,GER,FRA,RUS,CZE,IND,BRA,ARG,TUR] [pooled=1] [age_min=40] [age_max=89]
#        [df_age=6] [df_k=3] [exit_max=2023] [B=100] [seed=1] [min_n=200] [min_n_small=50] [level=none|lag|base] [df_level=5]
#        [entry=0|1] [sel=none|r2000|r2200] [fe=0|1] [play=none|played|games] [skip=2021,2022] [year_min=2005]
#        [pool_min=500] [dump=path] [write=0|1]
source("R/plot_common.R"); suppressPackageStartupMessages(library(splines))
opt <- list(feds = "ESP,GER,FRA,RUS,CZE,IND,BRA,ARG,TUR", pooled = 1, age_min = sens$age_min, rmin = sens$rmin, rlag = sens$rlag, young = sens$young, age_max = 89, df_age = 6, df_k = 3,
            exit_max = 2023, B = 100, seed = 1, min_n = 200, min_n_small = 50, year_min = 2005,
            level = "none", lev_ref = if (sens$rmin >= 2000) 2200 else 1800, df_level = 5, entry = 0, sel = "none", play = "none", skip = "", fe = 0, pool_min = 500, write = 1)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in setdiff(names(opt), c("feds", "level", "sel", "play", "skip", "dump"))) opt[[k]] <- as.numeric(opt[[k]])
feds <- strsplit(opt$feds, ",")[[1]]
set.seed(opt$seed)
if (opt$fe == 1 && opt$level == "lag") stop("fe=1 is not combined with level=lag (the lagged rating is correlated with the within-player error)")

# Data -------------------------------------------------------------------------------------
p <- active_panel()[!is.na(birth_year) & year >= opt$year_min & sex %in% c("M", "F"),
                    .(player_id, federation, sex, birth_year, year, rating = as.numeric(rating))]
p[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
p <- undo_rise(p)                      # rapid and blitz: without the one-off rise of October 2022
setkey(p, player_id, year)
p[, `:=`(prev = shift(rating), prev_year = shift(year), prev2 = shift(rating, 2), prev2_year = shift(year, 2), last_year = rep(max(year), .N)), by = player_id]
d <- p[!is.na(prev) & prev_year == year - 1]
d[, `:=`(age = (year - 1) - birth_year, change = rating - prev)]
d <- d[between(age, opt$age_min, opt$age_max) & !is.na(federation)]
if (opt$rmin > 0) d <- if (opt$rlag == 2) d[!is.na(prev2) & prev2_year == year - 2 & prev2 >= opt$rmin] else d[prev >= opt$rmin]
d[, `:=`(coh = (birth_year - 1950) / 10, female = as.numeric(sex == "F"),
         to_exit = fifelse(last_year <= opt$exit_max, last_year - year, NA_real_))]
# Entry into the lists (entry=, sel=): first listed year and rating from the full panel, and the floor then.
if (opt$entry == 1 || opt$sel != "none") {
  yl <- load_tbl("ratings_yearly")[, .(player_id, year, rating = as.numeric(rating))]
  yl[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
  fl <- yl[, .(floor = as.numeric(quantile(rating, 0.005))), by = .(first_year = year)]
  setkey(yl, player_id, year)
  en <- yl[, .(first_year = year[1], entry_rating = rating[1]), by = player_id][fl, on = "first_year", nomatch = 0]
  d <- merge(d, en, by = "player_id")
  rm(yl, en); invisible(gc())
  if (opt$sel == "r2000") d <- d[entry_rating >= 2000]
  if (opt$sel == "r2200") d <- d[entry_rating >= 2200]
}
if (nzchar(opt$skip)) d <- d[!year %in% as.integer(strsplit(opt$skip, ",")[[1]])]
# Rated games behind each change (play=); the few changes without a count are dropped.
if (opt$play != "none") {
  stopifnot(opt$play %in% c("played", "games"), time_control %in% c("", "standard"))
  d <- merge(d, load_tbl("player_year_activity")[, .(player_id, year, games)], by = c("player_id", "year"))[!is.na(games)]
  if (opt$play == "played") d <- d[games > 0]
}
d[, pid := as.integer(factor(player_id))]
setkey(d, pid, year)

# Spline controls: columns <name>_b1.. centred at ref; G gives the curve minus its value at ref on grid.
smooths <- list()
add_smooth <- function(name, x, df, ref, grid, knots = NULL) {
  B <- if (is.null(knots)) ns(x, df = df) else ns(x, knots = knots, Boundary.knots = range(grid)); r <- predict(B, ref)
  cols <- paste0(name, "_b", seq_len(df))
  d[, (cols) := as.data.table(sweep(unclass(B)[, seq_len(df), drop = FALSE], 2, r))]
  smooths[[name]] <<- list(cols = cols, grid = grid, G = sweep(predict(B, grid), 2, r))
}
ctrl <- character(0)
# Rating level (level= option): lag = rating on the earlier list of each change; base = the player's
# rating on the list before their first change in the window (fixed per player).
if (opt$level != "none") {
  if (opt$level == "lag") d[, lev := prev]
  if (opt$level == "base") d[, lev := prev[1], by = pid]
  d[, lev := pmin(pmax(lev, 1000), 2700)]
  add_smooth("level", d$lev, opt$df_level, opt$lev_ref, seq(max(1000, opt$rmin), 2700, 50))    # knots from the pooled sample
  d[, levxage := (lev - opt$lev_ref) / 100 * (age - 60) / 10]
  ctrl <- c(ctrl, "levxage")
}
if (opt$entry == 1) {
  d[, `:=`(tenure = pmin(pmax((year - 1) - first_year, 0), 15), entry_age = first_year - birth_year,
           gap = pmin(pmax(entry_rating - floor, 0), 1000))]
  d[, `:=`(ea40 = as.numeric(entry_age >= 40 & entry_age < 55), ea55 = as.numeric(entry_age >= 55 & entry_age < 65),
           ea65 = as.numeric(entry_age >= 65))]
  add_smooth("tenure", d$tenure, 4, 15, 0:15, knots = c(1, 3, 7))
  add_smooth("gap", d$gap, 3, 300, seq(0, 1000, 50))
  ctrl <- c(ctrl, "ea40", "ea55", "ea65")
}
if (opt$play == "games") {
  d[, `:=`(lg = log(pmax(games, 1) / 10), nogames = as.numeric(games == 0), a10 = (age - 60) / 10)]
  d[, `:=`(lg2 = lg^2, lgxage = lg * a10, lgxage2 = lg * a10^2, nogamesxage = nogames * a10)]
  ctrl <- c(ctrl, "lg", "lg2", "lgxage", "lgxage2", "nogames", "nogamesxage")
}
ctrl <- c(unlist(lapply(smooths, `[[`, "cols"), use.names = FALSE), ctrl)
if (opt$young > 0 && length(ctrl)) {
  cy <- setdiff(ctrl, c("ea40", "ea55", "ea65"))
  d[, paste0("young_", cy) := lapply(.SD, function(x) x * (age < opt$young)), .SDcols = cy]
  ctrl <- c(ctrl, paste0("young_", cy))
}
parts <- c(if (opt$fe == 1) "fe", if (opt$level != "none") opt$level, if (opt$entry == 1) "entry", if (opt$sel != "none") opt$sel,
           if (opt$play != "none") opt$play, if (opt$year_min > 2005 && !nzchar(time_control)) paste0("from", opt$year_min), if (nzchar(opt$skip)) paste0("skip", gsub(",", "-", opt$skip)))
tag <- paste0(tc_tag, if (length(parts)) paste0("_", paste(parts, collapse = "_")))
rm(p); invisible(gc())
message(sprintf("%s annual changes, %s players, ages %d-%d", comma(nrow(d)), comma(uniqueN(d$pid)), opt$age_min, opt$age_max))

ages <- opt$age_min:opt$age_max
age_basis <- function(df, young) {   # knots above 40 as in the main run; age_min < 40 adds those in young, and 40
  if (opt$age_min >= 40) return(unclass(ns(ages, df = df)))
  kn <- c(young[young > opt$age_min + 2], 40, attr(ns(40:opt$age_max, df = df), "knots"))
  unclass(ns(ages, knots = kn))
}
Ba <- cbind(1, age_basis(opt$df_age - 1, c(10, 13, 16, 19, 24, 30)))   # g(a), with intercept
Bk <- cbind(1, age_basis(opt$df_k, c(12, 16, 20, 30)))                 # k(a)
nb <- if (opt$age_min < 40) 5 else 3                                 # exit bands: 40-59, 60-69, 70+, under 20, 20-39
band_of <- function(a) fifelse(a < 20, 4L, fifelse(a < 40, 5L, fifelse(a < 60, 1L, fifelse(a < 70, 2L, 3L))))

design <- function(dd) {
  ia <- match(dd$age, ages)
  X <- cbind(Ba[ia, , drop = FALSE], dd$coh * Bk[ia, , drop = FALSE], dd$female)
  colnames(X) <- c(paste0("g", seq_len(ncol(Ba))), paste0("k", seq_len(ncol(Bk))), "female")
  if (length(ctrl)) X <- cbind(X, as.matrix(dd[, ctrl, with = FALSE]))
  ex <- matrix(unlist(lapply(0:2, function(j) lapply(seq_len(nb), function(b)
    as.numeric(!is.na(dd$to_exit) & dd$to_exit == j & band_of(dd$age) == b)))), nrow = nrow(dd))
  colnames(ex) <- paste0("exit", rep(0:2, each = nb), "_", rep(seq_len(nb), 3))
  cbind(X, ex)
}

# Weighted cross-products for all bootstrap replicates at once. W: players x replicates (column 1 = ones, the
# estimate). Bootstrap weights are constant within a player, so M'wM is a weighted sum of per-player
# cross-products, computed once (in blocks of players) instead of once per replicate.
# Returns gram (pairs of columns x replicates), cs[[cell]] = M'w within cell (columns x replicates), and
# cw = weight per cell (cells x replicates).
replicate_sums <- function(M, pid, cell, W, block = 4000) {
  p <- ncol(M); ij <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  gram <- matrix(0, nrow(ij), ncol(W))
  for (rows in split(seq_along(pid), (pid - 1) %/% block)) {
    m <- M[rows, , drop = FALSE]; pp <- pid[rows]
    P <- do.call(cbind, lapply(seq_len(p), function(j) rowsum(m[, seq_len(j), drop = FALSE] * m[, j], pp)))
    gram <- gram + crossprod(P, W[as.integer(rownames(P)), , drop = FALSE])
  }
  ix <- split(seq_along(cell), cell)
  cs <- lapply(ix, function(r) crossprod(M[r, , drop = FALSE], W[pid[r], , drop = FALSE]))
  cw <- t(sapply(ix, function(r) colSums(W[pid[r], , drop = FALSE])))
  list(ij = ij, p = p, gram = gram, cs = cs, cw = cw)
}
gram_of <- function(rs, b) { A <- matrix(0, rs$p, rs$p); A[rs$ij] <- rs$gram[, b]; A[rs$ij[, 2:1]] <- rs$gram[, b]; A }
cells_of <- function(rs, b) t(vapply(rs$cs, function(x) x[, b], numeric(rs$p)))

# Partial out country-specific year shocks: residual = v - (cell means) + (linear fit on year within
# `kept`), i.e. projection off span(country x year dummies) minus span(kept x [1, t]). `kept` holds the groups
# whose level and linear trend stay in the model: the country itself in a single-country fit, one group for
# all in the pooled fit (kept_group), so that each country's own level and trend are absorbed there.
# Returns the cross-products of the residuals for replicate b.
shock_gram <- function(rs, b, cell_cty, cell_t) {      # cell_cty: the `kept` group of each cell
  cs <- cells_of(rs, b); cw <- rs$cw[, b]
  sw_cell <- pmax(cw, 1e-12)                                    # zero-weight cells (bootstrap) have no effect
  sw_c <- pmax(rowsum(cw, cell_cty)[, 1], 1e-12); tc <- cell_t - (rowsum(cw * cell_t, cell_cty)[, 1] / sw_c)[cell_cty]
  stt <- pmax(rowsum(cw * tc^2, cell_cty)[, 1], 1e-12)
  gram_of(rs, b) - crossprod(cs / sqrt(sw_cell)) + crossprod(rowsum(cs, cell_cty) / sqrt(sw_c)) +
    crossprod(rowsum(cs * tc, cell_cty) / sqrt(stt))
}
# WLS from the cross-products of [y, X]; pivoted QR if the age splines are nearly collinear over a short age range.
solve_gram <- function(A, cols) {
  i <- 1 + which(cols); Z <- A[i, i, drop = FALSE]; r <- A[i, 1, drop = FALSE]
  tryCatch(solve(Z, r)[, 1], error = function(e) { cf <- qr.coef(qr(Z, tol = 1e-9), r)[, 1]; cf[is.na(cf)] <- 0; cf })
}

# Ages fitted: from the youngest to the oldest age with at least mn changes, where mn = min_n (200) for
# large groups and 1% of the group's changes, but at least min_n_small (50), for small ones: a group with
# < 20,000 changes would otherwise lose most of its older ages. Groups with 20,000+ changes use min_n.
age_range <- function(dd, label) {
  mn <- min(opt$min_n, max(opt$min_n_small, round(0.01 * nrow(dd))))
  ok_ages <- dd[, .N, by = age][N >= mn, age]
  if (length(ok_ages) < 10) { message(sprintf("%-8s skipped: fewer than 10 ages with %d+ changes", label, mn)); return(NULL) }
  range(ok_ages)
}

# Year shocks are shared within these groups: country, or country x (under `young` or not).
shock_group <- function(dd) if (opt$young > 0) paste(dd$cty, dd$age < opt$young) else dd$cty
# Groups whose level and linear trend stay in the model (see shock_gram): one for all in the pooled fit.
kept_group <- function(dd) as.integer(factor(if (uniqueN(dd$cty) == 1) shock_group(dd) else if (opt$young > 0) dd$age < opt$young else rep(1, nrow(dd))))

fit_group <- function(dd, label) {
  ok <- age_range(dd, label); if (is.null(ok)) return(NULL)
  dd <- dd[between(age, ok[1], ok[2])]
  dd[, pid2 := as.integer(factor(pid))]
  sg <- shock_group(dd); cty <- as.integer(factor(sg)); cell <- as.integer(factor(paste(sg, dd$year)))
  t <- as.numeric(dd$year)
  X <- design(dd); y <- dd$change
  keep_ex <- colSums(X[, grep("^exit", colnames(X)), drop = FALSE]) >= 30
  X <- X[, c(rep(TRUE, sum(!grepl("^exit", colnames(X)))), keep_ex), drop = FALSE]
  if (sum(dd$female) < 500) X <- X[, colnames(X) != "female", drop = FALSE]
  base <- !grepl("^exit", colnames(X))
  ig <- grep("^g\\d", colnames(X)); ik <- grep("^k\\d", colnames(X))
  a_in <- ages[between(ages, ok[1], ok[2])]; ia <- match(a_in, ages)
  n_age <- dd[, .N, by = age][match(a_in, age), N]
  band40 <- between(a_in, 40, 49)
  cbar <- dd[, .(cb = mean(coh)), by = age][match(a_in, age), cb]   # mean cohort observed at each age
  tbar <- mean(t)

  first <- match(seq_len(max(cell)), cell); cell_kept <- kept_group(dd)[first]; cell_t <- t[first]
  W <- cbind(1, matrix(rpois(max(dd$pid2) * opt$B, 1), ncol = opt$B))
  rs <- replicate_sums(cbind(y, X), dd$pid2, cell, W)
  one_fit <- function(r) {
    A <- shock_gram(rs, r, cell_kept, cell_t)
    b_base <- solve_gram(A, base); b_ex <- solve_gram(A, rep(TRUE, ncol(X)))
    out <- function(b, cols) {
      bb <- setNames(numeric(ncol(X)), colnames(X)); bb[colnames(X)[cols]] <- b
      g0 <- as.vector(Ba[ia, ] %*% bb[ig]); k0 <- as.vector(Bk[ia, ] %*% bb[ik])
      delta <- weighted.mean(k0[band40], n_age[band40])
      gA <- g0 - (delta / 10) * (a_in + 1951 - tbar)   # g net of the anchor40 drift trend (delta is per decade)
      kA <- k0 - delta
      extra <- bb[grep("^exit|female|^levxage|^ea\\d", colnames(X))]
      for (s in names(smooths)) extra <- c(extra, setNames(as.vector(smooths[[s]]$G %*% bb[smooths[[s]]$cols]), paste0(s, "_", smooths[[s]]$grid)))
      extra <- c(extra, setNames(g0 + cbar * k0, paste0("rateobs_", a_in)))
      c(g0, k0, gA, kA, delta, extra)
    }
    list(base = out(b_base, base), ex = out(b_ex, rep(TRUE, ncol(X))))
  }
  est <- one_fit(1)
  boot <- lapply(seq_len(opt$B), function(b) one_fit(b + 1))
  if (!is.null(opt$dump)) saveRDS(list(est = est, boot = boot, ages = a_in, n = n_age), sprintf("%s_%s.rds", opt$dump, label))   # dump=path: raw replicates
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
  eff[, lev := NA_real_]
  sm <- grepl("^(level|tenure|gap)_[0-9.]+$", eff$quantity)
  eff[sm, `:=`(lev = as.numeric(sub(".*_", "", quantity)), quantity = sub("_.*", "", quantity))]
  ro <- grepl("^rateobs_", eff$quantity)
  eff[ro, `:=`(age = as.numeric(sub(".*_", "", quantity)), quantity = "rate_obs", variant = "drift0")]
  eff[ro, n := n_age[match(age, a_in)]]
  eff[, `:=`(level_control = opt$level, entry_control = opt$entry, selection = opt$sel)]
  dl <- eff[model == "base" & quantity == "delta"]
  fit <- data.table(group = label, changes = nrow(dd), players = max(dd$pid2), exits = uniqueN(dd[!is.na(to_exit), pid2]),
                    women = uniqueN(dd[female == 1, pid2]), ages = sprintf("%d-%d", ok[1], ok[2]),
                    cohorts = sprintf("%d-%d", min(dd$birth_year), max(dd$birth_year)),
                    mean_change = mean(y), anchor_delta = dl$value, anchor_delta_lo = dl$lo, anchor_delta_hi = dl$hi)
  message(sprintf("%-8s %s changes, %s players; anchor40 drift trend %+.2f Elo/yr per decade [%+.2f, %+.2f]",
                  label, comma(nrow(dd)), comma(max(dd$pid2)), dl$value, dl$lo, dl$hi))
  list(eff = eff, fit = fit)
}

# Player fixed effects (fe=1) ------------------------------------------------------------------
# Projection off span(player dummies) + W, W = country x year shocks without each country's mean and
# linear trend (the space shock_gram removes), plus, when pooled, country trends net of the common
# trend. Players are nested in countries, so after removing
# player means the shock coefficients solve a small system: with S the player x cell indicator,
# D~'wD~ = diag(cell weight) - S' diag(w_i / n_i) S, restricted to W by a per-country null-space
# basis G of the weighted [1, t] constraints, and D~'w M~ = rowsum(w M~, cell) because M~ is
# orthogonal to player dummies. Bootstrap weights are constant within a player, so player means
# need no weights.
# M is already in deviations from player means (Mt); returns the cross-products of the projected residuals.
fe_gram <- function(rs, b, cell_cty, cell_t, wi, S, n_i, pooled) {
  cw <- rs$cw[, b]
  blocks <- lapply(split(seq_along(cw), cell_cty), function(ix) {
    q <- qr(cbind(cw[ix], cw[ix] * (cell_t[ix] - mean(cell_t[ix]))))
    list(ix = ix, G = qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE])
  })
  nG <- sapply(blocks, function(b) ncol(b$G)); off <- cumsum(c(0, nG))
  G <- sparseMatrix(i = unlist(lapply(blocks, function(b) rep(b$ix, ncol(b$G)))),
                    j = unlist(lapply(seq_along(blocks), function(k) off[k] + rep(seq_len(nG[k]), each = length(blocks[[k]]$ix)))),
                    x = unlist(lapply(blocks, function(b) as.vector(b$G))), dims = c(length(cw), sum(nG)))
  # Pooled: each country's linear trend relative to the common one is absorbed too, so only the common
  # drift trend is assumed zero. Within a player, a country's trend is an age slope; left in, country
  # differences in drift trend load onto the cohort x age term wherever cohort mixes differ by country.
  if (pooled) {
    Tm <- sapply(blocks, function(b) { v <- numeric(length(cw)); sw <- sum(cw[b$ix])
      v[b$ix] <- cell_t[b$ix] - (if (sw > 0) sum(cw[b$ix] * cell_t[b$ix]) / sw else mean(cell_t[b$ix])); v })
    Ta <- rowSums(Tm)
    Tm <- Tm - outer(Ta, colSums(Tm * cw * Ta) / sum(cw * Ta^2))     # remove the common trend direction
    # The contrasts sum to zero (one exact dependency): drop the heaviest country and any country
    # without weight, a fixed rule rather than a rank tolerance (which flipped in some replicates).
    cwc <- sapply(blocks, function(b) sum(cw[b$ix]))
    keep <- which(cwc > 0); keep <- setdiff(keep, keep[which.max(cwc[keep])])
    G <- cbind(G, Matrix(Tm[, keep, drop = FALSE], sparse = TRUE))
  }
  A <- as.matrix(crossprod(G, (Diagonal(x = cw) - crossprod(S, Diagonal(x = wi / n_i) %*% S)) %*% G))
  rhs <- as.matrix(crossprod(G, cells_of(rs, b)))
  cf <- tryCatch(solve(A, rhs), error = function(e) { z <- qr.coef(qr(A, tol = 1e-9), rhs); z[is.na(z)] <- 0; z })
  gram_of(rs, b) - crossprod(rhs, cf)
}

fit_group_fe <- function(dd, label) {
  two <- function(x) x[pid %in% x[, .N, by = pid][N >= 2, pid]]   # players with 2+ changes
  dd <- two(dd)
  ok <- age_range(dd, label); if (is.null(ok)) return(NULL)
  dd <- two(dd[between(age, ok[1], ok[2])])
  setkey(dd, pid, year)
  dd[, pid2 := as.integer(factor(pid))]
  sg <- shock_group(dd); cty <- as.integer(factor(sg)); cellf <- factor(paste(sg, dd$year)); cell <- as.integer(cellf)
  t <- as.numeric(dd$year)
  first <- match(seq_len(nlevels(cellf)), cell); cell_cty <- cty[first]; cell_kept <- kept_group(dd)[first]; cell_t <- t[first]
  np <- max(dd$pid2); n_i <- tabulate(dd$pid2, np)
  S <- sparseMatrix(i = dd$pid2, j = cell, x = 1, dims = c(np, nlevels(cellf)))
  X <- design(dd); y <- dd$change
  keep_ex <- colSums(X[, grep("^exit", colnames(X)), drop = FALSE]) >= 30
  X <- X[, c(rep(TRUE, sum(!grepl("^exit", colnames(X)))), keep_ex), drop = FALSE]
  if (sum(dd$female) < 500) X <- X[, colnames(X) != "female", drop = FALSE]
  base <- !grepl("^exit", colnames(X))
  wss <- colSums((X - rowsum(X, dd$pid2)[dd$pid2, , drop = FALSE] / n_i[dd$pid2])^2)
  fe_cols <- wss > 1e-6 * pmax(colSums(sweep(X, 2, colMeans(X))^2), 1e-12)   # constant within a player: absorbed by u_i
  ig <- grep("^g\\d", colnames(X)); ik <- grep("^k\\d", colnames(X))
  a_in <- ages[between(ages, ok[1], ok[2])]; ia <- match(a_in, ages)
  n_age <- dd[, .N, by = age][match(a_in, age), N]
  band40 <- between(a_in, 40, 49); i50 <- which(a_in == 50)
  cbar <- dd[, .(cb = mean(coh)), by = age][match(a_in, age), cb]   # mean cohort observed at each age

  derived <- function(b, cols) {
    bb <- setNames(numeric(ncol(X)), colnames(X)); bb[colnames(X)[cols]] <- b
    g <- as.vector(Ba[ia, ] %*% bb[ig]); k <- as.vector(Bk[ia, ] %*% bb[ik]); L <- length(g)
    der <- function(v) 10 * c(v[2] - v[1], (v[3:L] - v[1:(L - 2)]) / 2, v[L] - v[L - 1])
    acc <- der(g); kp <- der(k)
    c(g - g[i50], acc, k - weighted.mean(k[band40], n_age[band40]), acc + cbar * kp, kp, bb[grep("^exit", colnames(X))])
  }
  W <- cbind(1, matrix(rpois(np * opt$B, 1), ncol = opt$B))
  M <- cbind(y, X)
  rso <- replicate_sums(M, dd$pid2, cell, W)
  rsf <- replicate_sums(M - rowsum(M, dd$pid2)[dd$pid2, , drop = FALSE] / n_i[dd$pid2], dd$pid2, cell, W)
  one_fit <- function(r) {
    Ao <- shock_gram(rso, r, cell_kept, cell_t); Af <- fe_gram(rsf, r, cell_cty, cell_t, W[, r], S, n_i, uniqueN(dd$cty) > 1)
    list(ols = derived(solve_gram(Ao, base), base),
         fe = derived(solve_gram(Af, base & fe_cols), base & fe_cols),
         fe_ex = derived(solve_gram(Af, fe_cols), fe_cols))
  }
  est <- one_fit(1)
  boot <- lapply(seq_len(opt$B), function(b) one_fit(b + 1))
  if (!is.null(opt$dump)) saveRDS(list(est = est, boot = boot, ages = ages[between(ages, ok[1], ok[2])]), sprintf("%s_%s.rds", opt$dump, label))   # dump=path: raw replicates
  na <- length(a_in)
  eff <- rbindlist(lapply(names(est), function(m) {
    e <- est[[m]]; bm <- sapply(boot, `[[`, m); ne <- length(e) - 5 * na
    data.table(group = label, model = m, quantity = c(rep(c("rate_rel50", "accel", "cohort_rel40", "accel_obs", "kprime"), each = na), names(e)[-seq_len(5 * na)]),
               age = c(rep(a_in, 5), rep(NA, ne)), value = e,
               lo = apply(bm, 1, quantile, 0.025), hi = apply(bm, 1, quantile, 0.975))
  }))
  eff[, `:=`(n = n_age[match(age, a_in)], selection = opt$sel)]
  fit <- data.table(group = label, changes = nrow(dd), players = np, ages = sprintf("%d-%d", ok[1], ok[2]),
                    cohorts = sprintf("%d-%d", min(dd$birth_year), max(dd$birth_year)),
                    changes_per_player = nrow(dd) / np, mean_change = mean(y))
  message(sprintf("%-8s %s changes, %s players with 2+ changes", label, comma(nrow(dd)), comma(np)))
  list(eff = eff, fit = fit)
}

fitter <- if (opt$fe == 1) { suppressPackageStartupMessages(library(Matrix)); fit_group_fe } else fit_group
res <- list()
for (f in feds) res[[f]] <- fitter(d[federation == f][, cty := federation], f)
if (opt$pooled == 1) {
  big <- d[, .N, by = federation][N >= opt$pool_min, federation]
  res[["Pooled"]] <- fitter(copy(d)[, cty := fifelse(federation %in% big, federation, "other")], "Pooled")
}
if (opt$write == 0) quit(save = "no")                              # write=0: only the dump, tables untouched
fwrite(rbindlist(lapply(res, `[[`, "eff")), fit_path("effects", tag))
fwrite(rbindlist(lapply(res, `[[`, "fit")), fit_path("fit", tag))
message("wrote ", fit_path("{effects,fit}", tag))
