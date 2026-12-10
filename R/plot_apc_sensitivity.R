# Sensitivity check of the spline APC model of Elo to the rating threshold.
# Overlays fits from R/fit_apc_elo_spline.R (run each first):
#   2200+ 1971-2026          floor=2200                (reference)
#   2200+ 1993-2026          floor=2200 year_min=1993  (same window as the 2000+ fit)
#   2000+ 1993-2026          floor=2000 year_min=1993  (2000 is a consistent cut only since 1993)
# Rows: All, Women, Men. Columns: age (Elo relative to age 30, so a lower threshold's lower
# levels do not hide the shape), detrended period, detrended cohort. Each fit's drift
# (linear period + cohort trend, % of mean Elo per year) is labelled in its colour.
# Output: plots/apc_sensitivity.png, data/apc_sensitivity_drift.csv
# Usage: Rscript R/plot_apc_sensitivity.R
source("R/plot_common.R")
fits <- data.table(tag = c("_floor2200", "_floor2200_from1993", "_floor2000_from1993"),
                   sample = c("2200+, 1971-2026", "2200+, 1993-2026", "2000+, 1993-2026"))
cols <- setNames(c("grey55", "#1B7F79", "#D9822B"), fits$sample)
groups <- c("All", "Women", "Men")

eff <- rbindlist(lapply(seq_len(nrow(fits)), function(i)
  fread(sprintf("data/apc_elo_spline_effects%s.csv", fits$tag[i]))[, sample := fits$sample[i]]), fill = TRUE)
dr <- rbindlist(lapply(seq_len(nrow(fits)), function(i)
  fread(sprintf("data/apc_elo_spline_fit%s.csv", fits$tag[i]))[, sample := fits$sample[i]]), fill = TRUE)
dr <- dr[, .(sample, group, player_years, mean_elo, r2, pct = net_drift_pct, pct_lo = drift_pct_lo, pct_hi = drift_pct_hi)]
fwrite(dr, "data/apc_sensitivity_drift.csv")

# Age: relative to each curve's value at age 30.
ref <- eff[dim == "Age" & x == 30, .(sample, group, ref = value)]
eff <- merge(eff, ref, by = c("sample", "group"), all.x = TRUE)
eff[dim == "Age", `:=`(value = value - ref, lo = lo - ref, hi = hi - ref)]
eff[, sample := factor(sample, fits$sample)]
xl <- eff[, .(lo = min(x), hi = max(x)), by = dim]
xlim_of <- function(dm) unlist(xl[dim == dm, .(lo, hi)])

panel <- function(e, ttl, ylab) ggplot(e, aes(x, value, colour = sample, fill = sample)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(aes(linetype = sample), linewidth = 0.8) +
  scale_colour_manual(values = cols, name = NULL, aesthetics = c("colour", "fill")) +
  scale_linetype_manual(values = c("dashed", "solid", "solid"), name = NULL) +
  labs(title = ttl, x = NULL, y = ylab) + theme(plot.title = element_text(size = 13))

drift_labels <- function(d) {
  d <- d[order(match(sample, fits$sample))][, rank := .I]
  d[, `:=`(lab = sprintf("%s: %+.3f%%/yr [%+.3f, %+.3f]", sample, pct, pct_lo, pct_hi),
           sample = factor(sample, fits$sample))]
  geom_label(data = d, aes(x = Inf, y = Inf, label = lab, colour = sample), inherit.aes = FALSE,
             hjust = 1.02, vjust = 1.3 + (d$rank - 1) * 1.55, size = 4, fontface = "bold",
             fill = alpha("white", 0.85), linewidth = 0, show.legend = FALSE)
}

rows <- lapply(groups, function(g) {
  e <- eff[group == g]
  (panel(e[dim == "Age"], paste(g, "- Age (Elo relative to age 30)"), "Elo") + scale_x_continuous(limits = xlim_of("Age"), breaks = seq(10, 90, 10))) |
  (panel(e[dim == "Period"], paste(g, "- Period (detrended)"), "Elo points") + scale_x_continuous(limits = xlim_of("Period")) +
     drift_labels(dr[group == g])) |
  (panel(e[dim == "Cohort"], paste(g, "- Cohort (detrended)"), "Elo points") + scale_x_continuous(limits = xlim_of("Cohort")))
})
p <- wrap_plots(rows, ncol = 1) + plot_layout(guides = "collect") +
  plot_annotation(
    title = "Sensitivity of the spline APC model of Elo to the rating threshold",
    subtitle = paste0("2000 is a consistent cut only since 1993 (before, men's lists stopped at 2200), so it is compared with 2200+ over the same years; ",
                      "dashed = 2200+ over 1971-2026.\nDetrended effects are relative to each fit's own linear trend, so curves over different windows can differ by a tilt. ",
                      "Drift = linear period + cohort trend, % of mean Elo per year. Bands: 95% player bootstrap."),
    theme = theme(plot.title = element_text(face = "bold", size = 16))) &
  theme(legend.position = "bottom")
save_plot(p, "apc_sensitivity.png", w = 17, h = 16)
print(dr[, .(sample, group, player_years, mean_elo = round(mean_elo), r2 = round(r2, 3),
             drift = sprintf("%+.3f [%+.3f, %+.3f]", pct, pct_lo, pct_hi))])
