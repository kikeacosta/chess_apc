# Plot of the country APC models (R/fit_apc_country.R), from their saved results:
#   plots/apc_country_floorXXXX.png
# Row 1, mean Elo: age in Elo values, period and cohort detrended (Elo points).
# Row 2, rate per own population: age in players per million (log), period and cohort as detrended
# rate ratios (log). Each country's drift is listed in its row's period panel.
# Usage: Rscript R/plot_apc_country.R [floor=2200]
source("R/plot_common.R")
opt <- list(floor = "2200")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
tag <- sprintf("_floor%d", as.integer(opt$floor))
eff <- fread(sprintf("data/apc_country_effects%s.csv", tag))
fit <- fread(sprintf("data/apc_country_fit%s.csv", tag))
feds <- unique(fit$federation)
pal <- setNames(c("#C0392B", "#2C3E50", "#E67E22", "#8E44AD", "#2E86C1", "#16A085", "#7F8C8D")[seq_along(feds)], feds)
eff[, federation := factor(federation, feds)]; fit[, federation := factor(federation, feds)]
xl <- eff[, .(lo = min(x), hi = max(x)), by = dim]
xlim_of <- function(dm) unlist(xl[dim == dm, .(lo, hi)])

panel <- function(e, ttl, ylab, ref = NULL, log = FALSE) {
  ggplot(e, aes(x, value, colour = federation, fill = federation)) +
    (if (!is.null(ref)) geom_hline(yintercept = ref, colour = "grey60", linewidth = 0.3)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.8) +
    (if (log) scale_y_log10(labels = function(v) formatC(v, digits = 2, format = "fg", big.mark = ","))) +
    scale_colour_manual(values = pal, name = NULL, aesthetics = c("colour", "fill")) +
    labs(title = ttl, x = NULL, y = ylab) + theme(plot.title = element_text(size = 13))
}
drift_labels <- function(f, unit) {
  f <- copy(f)[order(federation)][, `:=`(rank = .I, lab = sprintf("%s %+.3f%s [%+.3f, %+.3f]", federation, drift, unit, drift_lo, drift_hi))]
  geom_label(data = f, aes(x = Inf, y = Inf, label = lab, colour = federation), inherit.aes = FALSE,
             hjust = 1.02, vjust = 1.3 + (f$rank - 1) * 1.45, size = 3.6, fontface = "bold",
             fill = alpha("white", 0.85), linewidth = 0, show.legend = FALSE)
}
row_of <- function(m) {
  e <- eff[model == m]; rate <- m == "rate"
  lab <- if (rate) "Rate" else "Mean Elo"
  (panel(e[dim == "Age"], paste(lab, if (rate) "- Age (players per million)" else "- Age (Elo values)"),
         if (rate) "Rate per million" else "Elo", log = rate) +
     scale_x_continuous(limits = xlim_of("Age"), breaks = seq(10, 90, 10))) |
  (panel(e[dim == "Period"], paste(lab, "- Period (detrended)"), if (rate) "Rate ratio" else "Elo points",
         ref = if (rate) 1 else 0, log = rate) +
     scale_x_continuous(limits = xlim_of("Period")) + drift_labels(fit[model == m], "%/yr")) |
  (panel(e[dim == "Cohort"], paste(lab, "- Cohort (detrended)"), if (rate) "Rate ratio" else "Elo points",
         ref = if (rate) 1 else 0, log = rate) +
     scale_x_continuous(limits = xlim_of("Cohort")))
}
stats <- fit[, paste(sprintf("%s %s players", federation[1], comma(players[model == "elo"])), collapse = ""), by = federation]$V1
p <- wrap_plots(lapply(c("elo", "rate"), row_of), ncol = 1, guides = "collect") +
  plot_annotation(
    title = sprintf("Age-period-cohort models by country, active FIDE players rated %s+ (%d-2026)",
                    opt$floor, min(eff[dim == "Period", x])),
    subtitle = paste0(
      "Country = current federation, applied to the whole career. Sexes pooled. Natural splines; 95% player-bootstrap bands.\n",
      "Top: mean Elo of players above the floor. Bottom: players per million of the country's own population (WPP 2024).\n",
      "Drift = linear period + cohort trend (not separable): % of mean Elo per year (top), % change in the rate per year (bottom). ",
      paste(stats, collapse = ", "), "."),
    theme = theme(plot.title = element_text(face = "bold", size = 16))) &
  theme(legend.position = "bottom")
save_plot(p, sprintf("apc_country%s.png", tag), w = 16, h = 11)
