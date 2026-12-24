# Plot for the spline APC model of Elo, drawn from its saved results (no refitting):
#   spline APC (R/fit_apc_elo_spline.R) -> plots/apc_elo_spline_total_floorXXXX.png (all players)
#                                          plots/apc_elo_spline_sex_floorXXXX.png (women and men rows)
# Layout (Carstensen-style), one row per group (All, Women, Men): age effect in Elo values,
# detrended period and cohort effects, and the group's drift (linear period + cohort trend,
# % of mean Elo per year) in a large coloured label inside its period panel.
# model=toprank draws the fixed-population-rank model (R/fit_apc_toprank_spline.R) instead:
#   plots/apc_toprank_total.png and plots/apc_toprank_sex.png
# Usage: Rscript R/plot_apc_models.R [floor=2200] [year_min=0] [model=elo|toprank]
source("R/plot_common.R")
opt <- list(floor = "2200", year_min = "0", model = "elo")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
tag <- paste0(sprintf("_floor%d", as.integer(opt$floor)), if (as.integer(opt$year_min) > 0) sprintf("_from%d", as.integer(opt$year_min)) else "")
win <- if (as.integer(opt$year_min) > 0) sprintf(", %s-2026", opt$year_min) else ""
toprank <- opt$model == "toprank"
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
  if (!"lab" %in% names(dr)) dr[, lab := sprintf("%s drift %+.3f%%/yr [%+.3f, %+.3f]", group, pct, pct_lo, pct_hi)]
  dr[, `:=`(
            rank = .I, group = factor(group, groups))]
  list(
    geom_label(data = dr, aes(x = Inf, y = Inf, label = lab, colour = group),
               inherit.aes = FALSE, hjust = 1.02, vjust = 1.3 + (dr$rank - 1) * 1.55,
               size = 4.6, fontface = "bold", fill = alpha("white", 0.85), linewidth = 0, show.legend = FALSE))
}

# One row per group (All, Women, Men), each with its own y scales; x ranges shared within
# each column so rows line up. The group's drift is printed in the period panel.
three_panels <- function(eff, dr, age_title, per_title, coh_title, rows_of = groups) {
  eff[, group := factor(group, groups)]
  xl <- eff[, .(lo = min(x), hi = max(x)), by = dim]
  xlim_of <- function(dm) unlist(xl[dim == dm, .(lo, hi)])
  rows <- lapply(rows_of, function(g) {
    e <- eff[group == g]
    pa <- panel_plot(e[dim == "Age"], paste(g, "-", age_title), "Elo", zero = FALSE) +
      scale_x_continuous(limits = xlim_of("Age"), breaks = seq(10, 90, 10))
    pp <- panel_plot(e[dim == "Period"], paste(g, "-", per_title), "Elo points") +
      scale_x_continuous(limits = xlim_of("Period")) + drift_labels(dr[group == g])
    pc <- panel_plot(e[dim == "Cohort"], paste(g, "-", coh_title), "Elo points") +
      scale_x_continuous(limits = xlim_of("Cohort"))
    (pa | pp | pc)
  })
  wrap_plots(rows, ncol = 1) & theme(legend.position = "none")
}

eff <- fread(if (toprank) "data/apc_toprank_effects.csv" else sprintf("data/apc_elo_spline_effects%s%s.csv", tag, tc_tag))
fit <- fread(if (toprank) "data/apc_toprank_fit.csv" else sprintf("data/apc_elo_spline_fit%s%s.csv", tag, tc_tag))
dr <- fit[, .(group, pct = net_drift_pct, pct_lo = drift_pct_lo, pct_hi = drift_pct_hi)]
if (toprank) dr[, lab := fit[, sprintf("%s drift %+.2f Elo/yr [%+.2f, %+.2f]", group, drift_elo, drift_elo_lo, drift_elo_hi)]]
r2_of <- function(gs) paste(fit[group %in% gs, sprintf("%s R2 = %.3f", group, r2)], collapse = ", ")
ttl <- theme(plot.title = element_text(face = "bold", size = 16))
if (toprank) {
  q_of <- function(gs) paste(fit[group %in% gs, sprintf("%s: best %s per million", group,
                                                         format(q_per_million, drop0trailing = TRUE))], collapse = "; ")
  title_all <- "APC model of the Elo of the top players per head of population, all players"
  title_sex <- "APC model of the Elo of the top players per head of population, by sex"
  sub_of <- function(gs) paste0(
    "Outcome: rating of the k-th best active player of each age and year, k = fixed number per million people (player-weighted WPP 2024 population). ",
    q_of(gs), ".\nCells where that player would be below 2200 are censored and dropped. Natural splines (women: 6 df each). ", r2_of(gs),
    ".\nDrift = linear period + cohort trend (not separable), Elo per year. Bands: 95% player bootstrap.")
  out_total <- "apc_toprank_total.png"; out_sex <- "apc_toprank_sex.png"
} else {
  note <- "\nDrift = linear period + cohort trend (not separable), % of mean Elo per year. Bands: 95% player bootstrap."
  title_all <- sprintf("Age-period-cohort spline model of FIDE Elo, all active players rated %s+%s", opt$floor, win)
  title_sex <- sprintf("Age-period-cohort spline model of FIDE Elo by sex, active players rated %s+%s", opt$floor, win)
  sub_of <- function(gs) paste0("Natural splines for age, period and cohort", if (length(gs) > 1) " (women: stiffer, 6 df each)" else "",
                                "; weighted by players. ", r2_of(gs), ".", note)
  out_total <- sprintf("apc_elo_spline_total%s.png", tag); out_sex <- sprintf("apc_elo_spline_sex%s.png", tag)
}

# 1. Total (all players).
p <- three_panels(eff, dr, "Age (Elo values)", "Period (detrended)", "Cohort (detrended)", rows_of = "All") +
  plot_annotation(title = title_all, subtitle = sub_of("All"), theme = ttl)
save_plot(p, out_total, w = 16, h = 6)

# 2. Women and men, one row each.
p <- three_panels(eff, dr, "Age (Elo values)", "Period (detrended)", "Cohort (detrended)", rows_of = c("Women", "Men")) +
  plot_annotation(title = title_sex, subtitle = sub_of(c("Women", "Men")), theme = ttl)
save_plot(p, out_sex, w = 16, h = 11)
