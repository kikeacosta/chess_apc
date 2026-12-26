# Sensitivity of the REVES cohort result to the reference ages (docs/S2_decline_after_40.html, section 10.5). anchor40 assumes no
# cohort change in the annual rate at 40-49. A different reference band only shifts the curve k(age) by a constant, so
# it changes the level of the cohort gap at 70 but not its shape. Computed from the replicates of R/fit_decline40.R:
#   gap    k(70) minus the mean of k over the band (weighted by annual changes, as in the main fit)
#   slope  gap divided by the distance between 70 and the mean age of the band, per 10 years of age: a later band is
#          closer to 70, so the gap shrinks by construction even if k falls at a constant pace
# Output: plots/reves_anchor.png, intermediate/reves_anchor.csv
# Usage: F="feds=ESP,GER,FRA,RUS,CZE pooled=0 write=0"; Rscript R/fit_decline40.R $F dump=data/anchor_none;
#        Rscript R/fit_decline40.R $F level=lag entry=1 dump=data/anchor_lag_entry; both again with DECLINE_SENS=elo2000,
#        min_n=50 and _elo2000 added to the dump name; then Rscript R/plot_reves_anchor.R
source("R/plot_common.R")
grp <- c("ESP", "GER", "FRA", "RUS", "CZE"); lab <- fed_label(grp)
bands <- list(`40-49` = 40:49, `45-54` = 45:54, `50-59` = 50:59)
ctl <- c(none = "No controls", lag_entry = "Rating + entry controls"); smp <- c("Main: all ratings", "Rated 2000+"); sfx <- c("", "_elo2000")
out <- list(); crv <- list()
for (i in 1:2) for (c0 in names(ctl)) for (g in grp) {
  x <- readRDS(sprintf("data/anchor_%s%s_%s.rds", c0, sfx[i], g)); na <- length(x$ages); j <- na + seq_len(na)
  K <- cbind(x$est$base[j], sapply(x$boot, function(b) b$base[j]))                     # k(age), drift0: estimate, then replicates
  id <- list(country = fed_label(g), sample = smp[i], control = ctl[[c0]]); q <- function(v) quantile(v[-1], c(.025, .975))
  for (b in names(bands)) { s <- x$ages %in% bands[[b]]; w <- x$n[s] / sum(x$n[s]); ref <- colSums(K[s, ] * w); m <- sum(x$ages[s] * w)
    z <- K[x$ages == 70, ] - ref; sl <- z / (70 - m) * 10
    out[[length(out) + 1]] <- data.table(as.data.table(id), band = b, band_age = m, gap = z[1], lo = q(z)[1], hi = q(z)[2], slope = sl[1], slope_lo = q(sl)[1], slope_hi = q(sl)[2])
    if (i == 1 && b != "50-59") { d <- sweep(K, 2, ref); crv[[length(crv) + 1]] <- data.table(as.data.table(id), band = b, age = x$ages, k = d[, 1], lo = apply(d, 1, function(v) q(v)[1]), hi = apply(d, 1, function(v) q(v)[2])) } }
}
o <- rbindlist(out); cv <- rbindlist(crv); fwrite(o, "intermediate/reves_anchor.csv")
# The 40-49 band must reproduce the published anchor40 estimates
for (i in 1:2) for (c0 in names(ctl)) { m <- fread(sprintf("data/decline40_effects%s%s.csv", if (c0 == "none") "" else "_lag_entry", sfx[i]))[model == "base" & quantity == "cohort_slope" & variant == "anchor40" & age == 70 & group %in% grp, .(country = fed_label(group), v = value)]
  e <- merge(o[band == "40-49" & sample == smp[i] & control == ctl[[c0]]], m, by = "country"); stopifnot(nrow(e) == 5, max(abs(e$gap - e$v)) < 1e-6) }
fc <- function(x) factor(x, levels = lab)
gA <- ggplot(o[, `:=`(country = fc(country))], aes(gap, band, colour = control)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.3) + facet_grid(sample ~ country) + scale_y_discrete(limits = rev(names(bands))) +
  scale_colour_manual(values = c("grey55", "#3B6FB6"), name = NULL) + coord_cartesian(xlim = c(-6, 7)) +
  labs(title = "A. Cohort gap at 70 by reference ages", x = "Elo/yr per decade of birth (negative = later cohorts decline faster)", y = "Reference ages")
gB <- ggplot(cv[control == ctl[[2]]][, country := fc(country)], aes(age, k, colour = band, fill = band)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.13, colour = NA) + geom_line(linewidth = 0.8) + facet_wrap(~country, nrow = 1) + coord_cartesian(ylim = c(-9, 5)) +
  scale_colour_manual(values = c("#3B6FB6", "#E8A33D"), aesthetics = c("colour", "fill"), name = "Reference ages") + labs(title = "B. Cohort gap at every age, main sample, rating and entry controls", x = "Age", y = "Elo/yr per decade of birth")
save_plot(gA / gB + plot_layout(heights = c(1.3, 1)) + plot_annotation(title = "Does the cohort result depend on the reference ages?", subtitle = "Bars and bands: 95% player bootstrap.",
  theme = theme(plot.title = element_text(face = "bold", size = 15))), "reves_anchor.png", w = 17, h = 11)
f <- function(a, b, c) sprintf("%.1f [%.1f, %.1f]", a, b, c); options(width = 220)
print(dcast(o[, .(country, sample, control, band, s = f(gap, lo, hi))], sample + control + band ~ country, value.var = "s"))
print(dcast(o[, .(country, sample, control, band, s = f(slope, slope_lo, slope_hi))], sample + control + band ~ country, value.var = "s")); print(o[control == ctl[[1]] & sample == smp[1], .(country, band, band_age)])
