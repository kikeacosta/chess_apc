# Robustness of the fixed-population-rank APC model (R/fit_apc_toprank_spline.R): overlays the
# main fit with its variants (run each with the tag below first):
#   base          best 0.2 per million (women 0.1), single k-th player, active players, fixed country weights
#   qhalf/q2x/q5x rank depth x0.5 / x2 / x5
#   smooth        mean of ranks k..2k
#   inactive      inactive players included in the ranking
#   wyear         country weights from each year's player-years
# Rows: All, Women, Men. Columns: age (Elo relative to age 30, since deeper ranks sit lower),
# detrended period, detrended cohort, and the drift with its 95% bootstrap interval per variant.
# Fits with fewer than 200 cells are left out (women at x5 depth).
# Output: plots/apc_toprank_robust.png, data/apc_toprank_robust_drift.csv
# Usage: Rscript R/plot_apc_toprank_robust.R
source("R/plot_common.R")
vars <- data.table(tag = c("", "_qhalf", "_q2x", "_q5x", "_smooth", "_inactive", "_wyear"),
                   variant = c("Main (k-th player, 1 per 5M; women 1 per 10M)", "Rank depth x0.5", "Rank depth x2",
                               "Rank depth x5", "Mean of ranks k..2k", "Inactive players included",
                               "Country weights by year"))
cols <- setNames(c("black", "#9ecae1", "#4292c6", "#08519c", "#E08214", "#1B9E77", "#7570B3"), vars$variant)
groups <- c("All", "Women", "Men")

eff <- rbindlist(lapply(seq_len(nrow(vars)), function(i)
  fread(sprintf("data/apc_toprank_effects%s.csv", vars$tag[i]))[, variant := vars$variant[i]]))
fit <- rbindlist(lapply(seq_len(nrow(vars)), function(i)
  fread(sprintf("data/apc_toprank_fit%s.csv", vars$tag[i]))[, variant := vars$variant[i]]), fill = TRUE)
keep <- fit[cells >= 200, .(group, variant)]
eff <- merge(eff, keep, by = c("group", "variant")); fit <- merge(fit, keep, by = c("group", "variant"))
fwrite(fit[, .(variant, group, q_per_million, cells, r2, drift_elo, drift_elo_lo, drift_elo_hi, drift_pct = net_drift_pct)],
       "data/apc_toprank_robust_drift.csv")

ref <- eff[dim == "Age" & x == 30, .(group, variant, ref = value)]
eff <- merge(eff, ref, by = c("group", "variant"))
eff[dim == "Age", `:=`(value = value - ref, lo = lo - ref, hi = hi - ref)]
eff[, variant := factor(variant, vars$variant)]; fit[, `:=`(variant = factor(variant, vars$variant), yv = factor(variant, rev(vars$variant)))]
xl <- eff[, .(lo = min(x), hi = max(x)), by = dim]
xlim_of <- function(dm) unlist(xl[dim == dm, .(lo, hi)])
main <- vars$variant[1]

panel <- function(e, ttl, ylab, leg = FALSE) ggplot(e, aes(x, value, colour = variant)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_ribbon(data = e[variant == main], aes(ymin = lo, ymax = hi), fill = "grey60", alpha = 0.25, colour = NA) +
  geom_line(data = e[variant != main], linewidth = 0.6, show.legend = leg) +
  geom_line(data = e[variant == main], linewidth = 1.1, show.legend = leg) +
  scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
  labs(title = ttl, x = NULL, y = ylab) + theme(plot.title = element_text(size = 12))
drift_panel <- function(f, g) ggplot(f, aes(drift_elo, yv, colour = variant)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_errorbar(aes(xmin = drift_elo_lo, xmax = drift_elo_hi), orientation = "y", width = 0.25, linewidth = 0.7, show.legend = FALSE) +
  geom_point(size = 2.6, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%+.2f", drift_elo)), vjust = -0.9, size = 3.4, show.legend = FALSE) +
  scale_colour_manual(values = cols, guide = "none") +
  labs(title = paste(g, "- Drift (Elo/yr)"), x = "Elo per year", y = NULL) +
  theme(plot.title = element_text(size = 12), axis.text.y = element_blank(), legend.position = "none")

rows <- lapply(groups, function(g) {
  e <- eff[group == g]
  (panel(e[dim == "Age"], paste(g, "- Age (Elo relative to age 30)"), "Elo", leg = g == "All") + scale_x_continuous(limits = xlim_of("Age"), breaks = seq(10, 90, 10))) |
  (panel(e[dim == "Period"], paste(g, "- Period (detrended)"), "Elo points") + scale_x_continuous(limits = xlim_of("Period"))) |
  (panel(e[dim == "Cohort"], paste(g, "- Cohort (detrended)"), "Elo points") + scale_x_continuous(limits = xlim_of("Cohort"))) |
  drift_panel(fit[group == g], g)
})
p <- wrap_plots(rows, ncol = 1) + plot_layout(guides = "collect") +
  plot_annotation(
    title = "Robustness of the APC model of the Elo of the top players per head of population",
    subtitle = paste0("Main fit thick black with its 95% band; variants change one choice each. Women at depth x5 are left out (40 cells).\n",
                      "Drift = linear period + cohort trend (not separable). Drift intervals: 95% player bootstrap (they sit low around the estimate: ",
                      "a resampled k-th player tends to be weaker, so read the spread across variants too)."),
    theme = theme(plot.title = element_text(face = "bold", size = 16))) &
  theme(legend.position = "bottom") & guides(colour = guide_legend(nrow = 2))
save_plot(p, "apc_toprank_robust.png", w = 20, h = 15)
print(fit[order(group, variant), .(group, variant, cells, drift = sprintf("%+.2f [%+.2f, %+.2f]", drift_elo, drift_elo_lo, drift_elo_hi))])
