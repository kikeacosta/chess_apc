# Lexis surfaces of the within-player decline rate after 40, and their period differences as a
# check for nonlinear cohort effects.
#
# Rate surface: r(a, t) = mean within-player annual change d = R[t] - R[t-1] of players active in
# the Jan lists of both t-1 and t, at age a = (t-1) - birth year, per country (current federation).
# Period difference: D(a, t) = r(a, t) - r(a, t-1). At a fixed age the two cells hold adjacent birth
# cohorts (c = t - 1 - a and c - 1), so if r = f(a) + P(t) + C(c) + noise, the age profile cancels
# and D = [P(t) - P(t-1)] + [C(c) - C(c-1)]. Removing each year's mean over ages (the shared period
# part) leaves the cohort steps minus their average in that year:
#   - a linear cohort trend in the rate is a constant step, removed with the year mean: it does not
#     show (it cannot be told apart from a linear period trend, the APC identification problem);
#   - a nonlinear cohort effect (one cohort declining faster than its neighbours, a break between
#     cohorts) shows as diagonal streaks along year - age = cohort;
#   - vertical streaks would be age x period interactions (a year hitting some ages more).
# Cohort curve: per country, D(a, t) ~ year + cohort fixed effects on single-year cells (weights
# n1 n0 / (n1 + n0)), the cohort steps cumulated and linearly detrended (weighted by changes):
# the nonlinear part of C(c), identified without any APC assumption. "All federations" uses
# country x year effects and a common cohort effect. Bands: Poisson bootstrap over players.
#
# Plots: plots/decline_lexis.png (rate surface + detrended period differences, by country),
#        plots/decline_lexis_cohort.png (nonlinear cohort effect in the annual change).
# Table: intermediate/decline_lexis_cells.csv (country x age x year: n, mean change).
# Country = current federation; years 2006-2026 changes (lists 2005-2026), 2024 reform boost undone.
# Panel A is smoothed over ages (weighted moving average of width k), panel B along cohort diagonals
# (width kd, from unsmoothed cells); cells with fewer than min_n
# changes are blank. The cohort curve uses unsmoothed cells with at least min_n changes in both years.
# Usage: Rscript R/plot_decline_lexis.R [feds=ESP,GER,FRA,RUS,CZE,IND,BRA,ARG,TUR] [age_min=40] [age_max=89] [k=3]
#        [kd=5] [min_n=30] [B=100] [seed=1]
source("R/plot_common.R")
opt <- list(feds = paste(decline_feds, collapse = ","), age_min = sens$age_min, rmin = sens$rmin, age_max = 89, k = 3, kd = 5, min_n = 30, B = 100, seed = 1, year_min = 2005)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in setdiff(names(opt), "feds")) opt[[k]] <- as.numeric(opt[[k]])
feds <- strsplit(opt$feds, ",")[[1]]
set.seed(opt$seed)
lab <- fed_label

# Within-player annual changes (all federations; the five are subsets) ------------------------
p <- active_panel()[!is.na(birth_year) & !is.na(federation) & year >= opt$year_min,
                    .(player_id, federation, birth_year, year, rating = as.numeric(rating))]
p[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
setkey(p, player_id, year)
p[, `:=`(prev = shift(rating), prev_year = shift(year)), by = player_id]
d <- p[!is.na(prev) & prev_year == year - 1 & prev >= opt$rmin]
d[, `:=`(age = (year - 1) - birth_year, change = rating - prev)]
d <- d[between(age, opt$age_min, opt$age_max)]
d[, pid := as.integer(factor(player_id))]
rm(p); invisible(gc())
message(sprintf("%s annual changes, %s players", comma(nrow(d)), comma(max(d$pid))))
d[, cellid := .GRP, by = .(federation, age, year)]
cells0 <- unique(d[, .(cellid, federation, age, year)])[order(cellid)]

# Cell sums under player weights wp (all 1 = the estimate).
cell_means <- function(wp) {
  w <- wp[d$pid]
  data.table(cells0, n = rowsum(w, d$cellid)[, 1], s = rowsum(w * d$change, d$cellid)[, 1])
}

# Period differences at single-year cells; the year mean over ages is removed per country.
pdiff <- function(cm) {
  cm <- cm[n > 0][, m := s / n]
  x <- merge(cm, cm[, .(federation, age, year = year + 1, m0 = m, n0 = n)], by = c("federation", "age", "year"))
  x <- x[n >= opt$min_n & n0 >= opt$min_n]
  x[, `:=`(young = age < sens$young, D = m - m0, wD = n * n0 / (n + n0), cohort = year - 1 - age)]
  x
}

# Nonlinear cohort effect: D ~ (country x) year + cohort, cumulate the cohort steps, detrend.
# Year effects are absorbed by weighted demeaning within (country, year) (Frisch-Waugh), so only the
# cohort dummies (first cohort = reference) are solved for.
cohort_curve <- function(x, cohorts, wc) {
  x <- x[cohort %in% cohorts]
  if (nrow(x) < 50) return(NULL)
  fy <- as.integer(factor(paste(x$federation, x$year, x$young)))
  X <- outer(x$cohort, cohorts[-1], `==`) * 1
  M <- cbind(x$D, X); sw <- rowsum(x$wD, fy)[, 1]
  M <- M - (rowsum(M * x$wD, fy) / sw)[fy, , drop = FALSE]
  A <- crossprod(M[, -1] * x$wD, M[, -1]); r <- crossprod(M[, -1] * x$wD, M[, 1])
  ok <- diag(A) > 1e-9
  b <- rep(NA_real_, ncol(X)); b[ok] <- tryCatch(solve(A[ok, ok], r[ok]), error = function(e) qr.coef(qr(A[ok, ok]), r[ok]))
  gap <- is.na(b); b[gap] <- mean(b[!gap])               # a cohort with no cells: bridged with the average step (no curvature)
  C <- cumsum(c(0, b))                                   # steps C(c) - C(c-1) cumulated
  k <- !is.na(C) & wc > 0
  tr <- lm.wfit(cbind(1, cohorts[k]), C[k], wc[k])$coefficients
  C - tr[1] - tr[2] * cohorts
}

groups <- c(feds, "ALL")
est_cells <- cell_means(rep(1, max(d$pid)))
x_est <- pdiff(est_cells)
# Cohorts kept per group: from the first to the last with at least 8 period-difference cells.
coh_of <- function(g, x) { xx <- if (g == "ALL") x else x[federation == g]
  cc <- xx[, .N, by = cohort][N >= 8, sort(cohort)]; if (length(cc) < 5) integer(0) else seq(min(cc), max(cc)) }
coh_sets <- setNames(lapply(groups, coh_of, x = x_est), groups)
# Groups with too few period-difference cells (small federations) get no cohort curve.
cgroups <- groups[lengths(coh_sets) > 0]
if (length(setdiff(groups, cgroups))) message("no cohort curve (too few cells): ", paste(setdiff(groups, cgroups), collapse = ", "))
# Detrending weights: changes per birth year (cohort = year - 1 - age = birth year).
coh_w <- lapply(setNames(cgroups, cgroups), function(g) {
  n <- (if (g == "ALL") d else d[federation == g])[, .N, by = birth_year]
  w <- n[match(coh_sets[[g]], birth_year), N]; w[is.na(w)] <- 0; w })
curve_for <- function(g, x) {
  xx <- if (g == "ALL") x else x[federation == g]
  cohort_curve(xx, coh_sets[[g]], coh_w[[g]])
}
est <- lapply(cgroups, curve_for, x = x_est)
boot <- lapply(seq_len(opt$B), function(b) { xb <- pdiff(cell_means(rpois(max(d$pid), 1))); lapply(cgroups, curve_for, x = xb) })
keep <- !vapply(est, is.null, logical(1))
cc <- rbindlist(lapply(which(keep), function(i) {
  g <- cgroups[i]; bm <- sapply(boot, function(r) { v <- r[[i]]; if (is.null(v)) rep(NA, length(est[[i]])) else v })
  data.table(group = g, cohort = coh_sets[[g]], value = est[[i]],
             lo = apply(bm, 1, quantile, 0.025, na.rm = TRUE), hi = apply(bm, 1, quantile, 0.975, na.rm = TRUE))
}))
cc[, grp := factor(lab(group), levels = lab(groups))]
fwrite(cc, inter_path("decline_lexis_cohort.csv"))

# Surfaces -------------------------------------------------------------------------------------
years <- (opt$year_min + 1):max(d$year); ages <- opt$age_min:opt$age_max
smooth_age <- function(cm) {   # weighted moving average over ages within (group, year)
  g <- CJ(group = groups, year = years, age = ages)
  cm <- cm[g, on = .(group, year, age)][is.na(n), `:=`(n = 0, s = 0)]
  setorder(cm, group, year, age)
  cm[, `:=`(ns = frollsum(n, opt$k, align = "center", fill = NA), ss = frollsum(s, opt$k, align = "center", fill = NA)), by = .(group, year)]
  cm[is.na(ns), `:=`(ns = n, ss = s)]
  cm[, `:=`(rate = fifelse(ns >= opt$min_n, ss / ns, NA_real_), nraw = n)]
}
gc_ <- rbind(est_cells[federation %in% feds, .(group = federation, age, year, n, s)],
             est_cells[, .(group = "ALL", n = sum(n), s = sum(s)), by = .(age, year)])
sf <- smooth_age(gc_)
fwrite(sf[, .(group, age, year, n = nraw, mean_change = fifelse(nraw > 0, s / nraw, NA_real_), rate_smoothed = rate)],
       inter_path("decline_lexis_cells.csv"))

# B: period differences of the unsmoothed cells (x_est, both cells with min_n+ changes), minus each
# country-year's weighted mean over ages, then smoothed along the cohort diagonal (weighted moving
# average over kd adjacent years of the same birth year), which keeps cohort structure and averages
# out cell noise. All federations: country-level values averaged by (age, year) with weights wD.
xb <- copy(x_est)[, Dd := D - weighted.mean(D, wD), by = .(federation, year, young)]
xb <- rbind(xb[federation %in% feds, .(group = federation, age, year, cohort, Dd, wD)],
            xb[, .(group = "ALL", Dd = weighted.mean(Dd, wD), wD = sum(wD)), by = .(age, year, cohort)])
g <- CJ(group = groups, year = years, age = ages)[, cohort := year - 1 - age]
xb <- xb[g, on = .(group, year, age, cohort)][is.na(wD), `:=`(wD = 0, Dd = 0)]
setorder(xb, group, cohort, year)
xb[, `:=`(sw = frollsum(wD, opt$kd, align = "center", fill = NA), swd = frollsum(wD * Dd, opt$kd, align = "center", fill = NA)), by = .(group, cohort)]
xb[is.na(sw), `:=`(sw = wD, swd = wD * Dd)]
xb[, Dds := fifelse(wD > 0 & sw > 0, swd / sw, NA_real_)]

lexis_panel <- function(dat, var, title, pal, lim, name, show_y) {
  ggplot(dat[!is.na(get(var))], aes(year, age, fill = .data[[var]])) +
    geom_raster() +
    scale_fill_gradientn(colours = pal, values = rescale(c(seq(lim[1], 0, length.out = 6), seq(0, lim[2], length.out = 4)[-1])),
                         limits = lim, oob = squish, name = name,
                         guide = guide_colourbar(title.position = "top", title.hjust = 0.5, barwidth = 16, barheight = 0.6)) +
    lexis_cohort_layers(years, ages, step = 10) +
    scale_x_continuous(breaks = seq(2010, 2025, 5)) + scale_y_continuous(breaks = seq(0, 90, 10)) +
    labs(title = title, x = NULL, y = if (show_y) "Age" else NULL) +
    theme(panel.grid = element_blank(), panel.background = element_rect(fill = "grey92", colour = NA),
          plot.title = element_text(size = 11, margin = margin(b = 18)), plot.margin = margin(5, 22, 5, 5),
          axis.text.x = element_text(angle = 90, vjust = 0.5))
}
pal_rate <- c("#67001F", "#B2182B", "#D6604D", "#F4A582", "#FDDBC7", "#F7F7F7", "#D1E5F0", "#4393C3", "#053061")
pal_diff <- c("#40004B", "#762A83", "#9970AB", "#C2A5CF", "#E7D4E8", "#F7F7F7", "#A6DBA0", "#5AAE61", "#00441B")
rowA <- lapply(seq_along(groups), function(i) lexis_panel(sf[group == groups[i]], "rate", lab(groups[i]), pal_rate, if (opt$age_min < 20) c(-35, 80) else c(-35, 10),
                                                          "Mean annual Elo change (Elo/yr)", i == 1))
rowB <- lapply(seq_along(groups), function(i) lexis_panel(xb[group == groups[i]], "Dds", lab(groups[i]), pal_diff, c(-6, 6),
                                                          "Change in the annual rate from the previous year, minus that year's mean over ages (Elo/yr)", i == 1))
prow <- ceiling(length(groups) / 5)   # up to five panels per row
pa <- wrap_plots(rowA, nrow = prow) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
pb <- wrap_plots(rowB, nrow = prow) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
p <- (wrap_elements(pa + plot_annotation(title = "A. Within-player annual Elo change by age and year")) /
      wrap_elements(pb + plot_annotation(title = "B. Period difference of A (same age, adjacent birth cohorts), year mean over ages removed: diagonal streaks = nonlinear cohort effects"))) +
  plot_annotation(
    title = "Decline after 40 on the Lexis surface",
    subtitle = paste0("Mean within-player annual change (Jan list to next Jan list, players active in both, country = current federation, 2024 reform boost undone), ",
                      "A smoothed over ", opt$k, " single-year ages; cells with fewer than ", opt$min_n, " changes blank.\n",
                      "Diagonals: birth cohorts (year - age). B removes the age profile and every shock shared by all ages in a year; ",
                      "a linear cohort trend becomes a constant and is removed too, so what is left on the diagonals is cohort curvature.\n",
                      "B uses unsmoothed single-year cells (", opt$min_n, "+ changes in both years), smoothed along each cohort diagonal over ", opt$kd,
                      " adjacent years: diagonal streaks survive, cell noise and vertical (age x period) streaks are damped."),
    theme = theme(plot.title = element_text(face = "bold", size = 17)))
save_plot(p, "decline_lexis.png", w = 20, h = 2 + 15 * prow)

# Cohort curve -----------------------------------------------------------------------------------
pal <- fed_pal
pc <- ggplot(cc, aes(cohort, value, colour = grp, fill = grp)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~grp, nrow = 2) +
  scale_colour_manual(values = pal, aesthetics = c("colour", "fill"), guide = "none") +
  scale_x_continuous(breaks = seq(1920, 2020, if (opt$age_min < 40) 20 else 10)) +
  labs(title = "Nonlinear cohort effect in the annual Elo change after 40",
       subtitle = paste0("From the period differences of the Lexis surface (panel B of decline_lexis.png): D(age, year) ~ year + cohort fixed effects ",
                         "(country x year for all federations), cohort steps cumulated and linearly detrended.\n",
                         "Positive = that cohort declines more slowly than the linear cohort trend implies; the linear trend itself is not identified. ",
                         "Single-year cohorts, unsmoothed cells with ", opt$min_n, "+ changes (a cohort with no cells is bridged with the average step); bands: 95% player bootstrap (B = ", opt$B, ")."),
       x = "Birth year", y = "Elo/yr, deviation from linear cohort trend")
save_plot(pc, "decline_lexis_cohort.png", w = 16, h = 8)
