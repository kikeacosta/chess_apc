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
# Groups: each federation in feds= separately, plus "Pooled" = all federations with year shocks
# by country (federations with < pool_min changes, default 500, share one "other" set of shocks).
# Years 2006-2026 changes (lists 2005-2026); 2024 reform boost undone in 2025-26 lists.
# Uncertainty: Poisson bootstrap over players (B replicates), 95% intervals.
#
# Output: data/decline40_effects.csv, data/decline40_fit.csv; plots via R/plot_decline40.R.
# Usage: Rscript R/fit_decline40.R [feds=ESP,GER,FRA,RUS,CZE,IND,BRA,ARG,TUR] [pooled=1] [age_min=40] [age_max=89]
#        [df_age=6] [df_k=3] [exit_max=2023] [B=100] [seed=1] [min_n=200] [min_n_small=50] [level=none|lag|base] [df_level=5]
#        [entry=0|1] [sel=none|r2000|r2200] [fe=0|1] [pool_min=500] [dump=path]
source("R/plot_common.R"); suppressPackageStartupMessages(library(splines))
opt <- list(feds = "ESP,GER,FRA,RUS,CZE,IND,BRA,ARG,TUR", pooled = 1, age_min = 40, age_max = 89, df_age = 6, df_k = 3,
            exit_max = 2023, B = 100, seed = 1, min_n = 200, min_n_small = 50, year_min = 2005,
            level = "none", df_level = 5, entry = 0, sel = "none", fe = 0, pool_min = 500)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in setdiff(names(opt), c("feds", "level", "sel", "dump"))) opt[[k]] <- as.numeric(opt[[k]])
feds <- strsplit(opt$feds, ",")[[1]]
set.seed(opt$seed)
if (opt$fe == 1 && opt$level == "lag") stop("fe=1 is not combined with level=lag (the lagged rating is correlated with the within-player error)")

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
  add_smooth("level", d$lev, opt$df_level, 1800, seq(1000, 2700, 50))    # knots from the pooled sample
  d[, levxage := (lev - 1800) / 100 * (age - 60) / 10]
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
ctrl <- c(unlist(lapply(smooths, `[[`, "cols"), use.names = FALSE), ctrl)
parts <- c(if (opt$fe == 1) "fe", if (opt$level != "none") opt$level, if (opt$entry == 1) "entry", if (opt$sel != "none") opt$sel)
tag <- paste0(tc_tag, if (length(parts)) paste0("_", paste(parts, collapse = "_")))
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
  if (length(ctrl)) X <- cbind(X, as.matrix(dd[, ctrl, with = FALSE]))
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

# Ages fitted: from the youngest to the oldest age with at least mn changes, where mn = min_n (200) for
# large groups and 1% of the group's changes, but at least min_n_small (50), for small ones: a group with
# < 20,000 changes would otherwise lose most of its older ages. Groups with 20,000+ changes use min_n.
age_range <- function(dd, label) {
  mn <- min(opt$min_n, max(opt$min_n_small, round(0.01 * nrow(dd))))
  ok_ages <- dd[, .N, by = age][N >= mn, age]
  if (length(ok_ages) < 10) { message(sprintf("%-8s skipped: fewer than 10 ages with %d+ changes", label, mn)); return(NULL) }
  range(ok_ages)
}

fit_group <- function(dd, label) {
  ok <- age_range(dd, label); if (is.null(ok)) return(NULL)
  dd <- dd[between(age, ok[1], ok[2])]
  dd[, pid2 := as.integer(factor(pid))]
  cty <- as.integer(factor(dd$cty)); cell <- as.integer(factor(paste(dd$cty, dd$year)))
  t <- as.numeric(dd$year)
  X <- design(dd); y <- dd$change
  keep_ex <- colSums(X[, grep("^exit", colnames(X)), drop = FALSE]) >= 30
  X <- X[, c(rep(TRUE, sum(!grepl("^exit", colnames(X)))), keep_ex), drop = FALSE]
  if (sum(dd$female) < 500) X <- X[, colnames(X) != "female", drop = FALSE]
  base <- !grepl("^exit", colnames(X))
  ig <- grep("^g\\d", colnames(X)); ik <- grep("^k\\d", colnames(X))
  a_in <- ages[between(ages, ok[1], ok[2])]; ia <- match(a_in, ages)
  n_age <- dd[, .N, by = age][match(a_in, age), N]
  band40 <- a_in < 50
  tbar <- mean(t)

  one_fit <- function(wp) {
    w <- wp[dd$pid2]
    Mt <- partial_out(cbind(y, X), cell, cty, t, w)
    yt <- Mt[, 1]; Xt <- Mt[, -1, drop = FALSE]
    sol <- function(cols) {   # pivoted QR if the age splines are nearly collinear over a short age range
      Z <- Xt[, cols, drop = FALSE]; A <- crossprod(Z * w, Z); r <- crossprod(Z * w, yt)
      tryCatch(solve(A, r)[, 1], error = function(e) { cf <- qr.coef(qr(A, tol = 1e-9), r)[, 1]; cf[is.na(cf)] <- 0; cf })
    }
    b_base <- sol(base); b_ex <- sol(rep(TRUE, ncol(X)))
    out <- function(b, cols) {
      bb <- setNames(numeric(ncol(X)), colnames(X)); bb[colnames(X)[cols]] <- b
      g0 <- as.vector(Ba[ia, ] %*% bb[ig]); k0 <- as.vector(Bk[ia, ] %*% bb[ik])
      delta <- weighted.mean(k0[band40], n_age[band40])
      gA <- g0 - (delta / 10) * (a_in + 1951 - tbar)   # g net of the anchor40 drift trend (delta is per decade)
      kA <- k0 - delta
      extra <- bb[grep("^exit|female|levxage|^ea\\d", colnames(X))]
      for (s in names(smooths)) extra <- c(extra, setNames(as.vector(smooths[[s]]$G %*% bb[smooths[[s]]$cols]), paste0(s, "_", smooths[[s]]$grid)))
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
  eff[, lev := NA_real_]
  sm <- grepl("^(level|tenure|gap)_[0-9.]+$", eff$quantity)
  eff[sm, `:=`(lev = as.numeric(sub(".*_", "", quantity)), quantity = sub("_.*", "", quantity))]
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
# linear trend (the space partial_out removes), plus, when pooled, country trends net of the common
# trend. Players are nested in countries, so after removing
# player means the shock coefficients solve a small system: with S the player x cell indicator,
# D~'wD~ = diag(cell weight) - S' diag(w_i / n_i) S, restricted to W by a per-country null-space
# basis G of the weighted [1, t] constraints, and D~'w M~ = rowsum(w M~, cell) because M~ is
# orthogonal to player dummies. Bootstrap weights are constant within a player, so player means
# need no weights.
fe_project <- function(M, pid, cell, cell_cty, cell_t, w, S, n_i) {
  Mt <- M - rowsum(M, pid)[pid, , drop = FALSE] / n_i[pid]
  cw <- rowsum(w, cell)[, 1]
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
  if (length(blocks) > 1) {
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
  wi <- rowsum(w, pid)[, 1] / n_i                    # player weight (constant within player)
  A <- as.matrix(crossprod(G, (Diagonal(x = cw) - crossprod(S, Diagonal(x = wi / n_i) %*% S)) %*% G))
  rhs <- as.matrix(crossprod(G, rowsum(Mt * w, cell)))
  cf <- tryCatch(solve(A, rhs), error = function(e) { z <- qr.coef(qr(A, tol = 1e-9), rhs); z[is.na(z)] <- 0; z })
  E <- as.matrix(G %*% cf)[cell, , drop = FALSE]
  Mt - (E - rowsum(E, pid)[pid, , drop = FALSE] / n_i[pid])
}

fit_group_fe <- function(dd, label) {
  two <- function(x) x[pid %in% x[, .N, by = pid][N >= 2, pid]]   # players with 2+ changes
  dd <- two(dd)
  ok <- age_range(dd, label); if (is.null(ok)) return(NULL)
  dd <- two(dd[between(age, ok[1], ok[2])])
  setkey(dd, pid, year)
  dd[, pid2 := as.integer(factor(pid))]
  cty <- as.integer(factor(dd$cty)); cellf <- factor(paste(dd$cty, dd$year)); cell <- as.integer(cellf)
  t <- as.numeric(dd$year)
  first <- match(seq_len(nlevels(cellf)), cell); cell_cty <- cty[first]; cell_t <- t[first]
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
  band40 <- a_in < 50; i50 <- which(a_in == 50)
  cbar <- dd[, .(cb = mean(coh)), by = age][match(a_in, age), cb]   # mean cohort observed at each age

  sol <- function(Xt, yt, w, cols) {
    Z <- Xt[, cols, drop = FALSE]; A <- crossprod(Z * w, Z); r <- crossprod(Z * w, yt)
    tryCatch(solve(A, r)[, 1], error = function(e) { cf <- qr.coef(qr(A, tol = 1e-9), r)[, 1]; cf[is.na(cf)] <- 0; cf })
  }
  derived <- function(b, cols) {
    bb <- setNames(numeric(ncol(X)), colnames(X)); bb[colnames(X)[cols]] <- b
    g <- as.vector(Ba[ia, ] %*% bb[ig]); k <- as.vector(Bk[ia, ] %*% bb[ik]); L <- length(g)
    der <- function(v) 10 * c(v[2] - v[1], (v[3:L] - v[1:(L - 2)]) / 2, v[L] - v[L - 1])
    acc <- der(g); kp <- der(k)
    c(g - g[i50], acc, k - weighted.mean(k[band40], n_age[band40]), acc + cbar * kp, kp, bb[grep("^exit", colnames(X))])
  }
  one_fit <- function(wp) {
    w <- wp[dd$pid2]
    Mo <- partial_out(cbind(y, X), cell, cty, t, w)
    Mf <- fe_project(cbind(y, X), dd$pid2, cell, cell_cty, cell_t, w, S, n_i)
    list(ols = derived(sol(Mo[, -1, drop = FALSE], Mo[, 1], w, base), base),
         fe = derived(sol(Mf[, -1, drop = FALSE], Mf[, 1], w, base & fe_cols), base & fe_cols),
         fe_ex = derived(sol(Mf[, -1, drop = FALSE], Mf[, 1], w, fe_cols), fe_cols))
  }
  est <- one_fit(rep(1, np))
  boot <- lapply(seq_len(opt$B), function(b) one_fit(rpois(np, 1)))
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
fwrite(rbindlist(lapply(res, `[[`, "eff")), paste0("data/decline40_effects", tag, ".csv"))
fwrite(rbindlist(lapply(res, `[[`, "fit")), paste0("data/decline40_fit", tag, ".csv"))
message("wrote data/decline40_{effects,fit}", tag, ".csv")
