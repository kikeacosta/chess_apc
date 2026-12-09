# Plots for the APC models of Elo, drawn from their saved results (no refitting):
#   spline APC (R/fit_apc_elo_spline.R) -> plots/apc_elo_spline_floorXXXX.png
#   hierarchical APC (R/fit_hapc_elo.R)  -> plots/hapc_elo_floorXXXX.png
# Layout (Carstensen-style): age effect in Elo values, detrended period and cohort effects,
# and one drift per group (linear period + cohort trend, % of mean Elo per year) printed in
# large coloured labels inside the period panel.
# Usage: Rscript R/plot_apc_models.R [floor=2200] [which=both|spline|hapc]
source("R/plot_common.R")
opt <- list(floor = "2200", which = "both")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
tag <- sprintf("_floor%d", as.integer(opt$floor))
groups <- c("All", "Women", "Men")
pal <- c(All = "grey15", Women = "#C4456B", Men = "#3B6FB6")

panel_plot <- function(e, ttl, ylab, zero = TRUE) {
  ggplot(e, aes(x, value, colour = group, fill = group)) +
    (if (zero) geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 0.8) +
    scale_colour_manual(values = pal, name = NULL, aesthetics = c("colour", "fill")) +
    labs(title = ttl, x = NULL, y = ylab) +
    theme(plot.title = element_text(size = 13))
}

# Drift labels stacked in the top-right corner of a panel, one line per group in its colour.
drift_labels <- function(dr) {
  dr <- dr[match(groups, group)][!is.na(group)]
  dr[, `:=`(lab = sprintf("%s drift %+.3f%%/yr [%+.3f, %+.3f]", group, pct, pct_lo, pct_hi),
            rank = .I, group = factor(group, groups))]
  list(
    geom_label(data = dr, aes(x = Inf, y = Inf, label = lab, colour = group),
               inherit.aes = FALSE, hjust = 1.02, vjust = 1.3 + (dr$rank - 1) * 1.55,
               size = 4.6, fontface = "bold", fill = alpha("white", 0.85), label.size = 0, show.legend = FALSE))
}

three_panels <- function(eff, dr, age_title, per_title, coh_title) {
  eff[, group := factor(group, groups)]
  pa <- panel_plot(eff[dim == "Age"], age_title, "Elo", zero = FALSE)
  pp <- panel_plot(eff[dim == "Period"], per_title, "Elo points") + drift_labels(dr)
  pc <- panel_plot(eff[dim == "Cohort"], coh_title, "Elo points")
  (pa | pp | pc) + plot_layout(guides = "collect")
}

if (opt$which %in% c("both", "spline")) {
  eff <- fread(sprintf("data/apc_elo_spline_effects%s.csv", tag))
  fit <- fread(sprintf("data/apc_elo_spline_fit%s.csv", tag))
  dr <- fit[, .(group, pct = net_drift_pct, pct_lo = drift_pct_lo, pct_hi = drift_pct_hi)]
  p <- three_panels(eff, dr, "Age (Elo values)", "Period (detrended)", "Cohort (detrended)") +
    plot_annotation(
      title = sprintf("Age-period-cohort spline model of FIDE Elo, active players rated %s+", opt$floor),
      subtitle = paste0("Natural splines for age, period and cohort; weighted by players. Bands: 95% player bootstrap. ",
                        paste(fit[, sprintf("%s R2 = %.3f", group, r2)], collapse = ", "),
                        ".\nDrift = linear period + cohort trend (not separable), % of mean Elo per year."),
      theme = theme(plot.title = element_text(face = "bold", size = 16))) &
    theme(legend.position = "bottom")
  save_plot(p, sprintf("apc_elo_spline%s.png", tag), w = 16, h = 6.5)
}

if (opt$which %in% c("both", "hapc")) {
  eff <- fread(sprintf("data/hapc_elo_effects%s.csv", tag))
  setnames(eff, "est", "value")
  dr <- fread(sprintf("data/hapc_elo_drift%s.csv", tag))
  vc <- fread(sprintf("data/hapc_elo_variance%s.csv", tag))
  vc_txt <- paste(vc[, .(txt = sprintf("%s: player %.0f%%, period %.1f%%, cohort %.1f%%, residual %.0f%%",
                                       group[1], 100 * share[component == "Player"], 100 * share[component == "Period"],
                                       100 * share[component == "Cohort"], 100 * share[component == "Residual"])),
                     by = group]$txt, collapse = "  |  ")
  fem <- vc[group == "All", female_coef[1]]
  p <- three_panels(eff, dr, "Age (Elo values)", "Period (random intercepts, detrended)", "Cohort (random intercepts, detrended)") +
    plot_annotation(
      title = sprintf("Hierarchical APC model of FIDE Elo, active players rated %s+", opt$floor),
      subtitle = paste0(sprintf("Elo ~ ns(age) + (1|year) + (1|cohort) + (1|player); All also has a sex effect (women %+.0f). ", fem),
                        "Bands: 95% CI (age), +/- 1.96 conditional SD (period, cohort).\nVariance shares - ", vc_txt,
                        "\nDrift = linear period + cohort trend (not separable), % of mean Elo per year."),
      theme = theme(plot.title = element_text(face = "bold", size = 16))) &
    theme(legend.position = "bottom")
  save_plot(p, sprintf("hapc_elo%s.png", tag), w = 16, h = 7)
}
