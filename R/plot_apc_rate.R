# Plots for the APC rate model (R/fit_apc_rate_spline.R), from its saved results:
#   plots/apc_rate_total_floorXXXX.png (all players) and plots/apc_rate_sex_floorXXXX.png (women, men rows)
# Carstensen-style: age = players per million of the player-weighted population (log scale),
# period and cohort = detrended rate ratios (log scale), drift labelled in the period panel.
# Usage: Rscript R/plot_apc_rate.R [floor=2200]
source("R/plot_common.R")
opt <- list(floor = "2200")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
tag <- sprintf("_floor%d", as.integer(opt$floor))
eff <- fread(sprintf("data/apc_rate_effects%s.csv", tag))
fit <- fread(sprintf("data/apc_rate_fit%s.csv", tag))
pal <- c(All = "grey15", Women = "#C4456B", Men = "#3B6FB6")
xl <- eff[, .(lo = min(x), hi = max(x)), by = dim]
xlim_of <- function(dm) unlist(xl[dim == dm, .(lo, hi)])

panel <- function(e, ttl, ylab, rr = TRUE) {
  ggplot(e, aes(x, value, colour = group, fill = group)) +
    (if (rr) geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
    geom_line(linewidth = 0.8) +
    scale_y_log10(labels = function(v) formatC(v, digits = 2, format = "fg", big.mark = ",")) +
    scale_colour_manual(values = pal, name = NULL, aesthetics = c("colour", "fill")) +
    labs(title = ttl, x = NULL, y = ylab) + theme(plot.title = element_text(size = 13), legend.position = "none")
}
drift_label <- function(f) geom_label(
  data = f, aes(x = Inf, y = Inf, label = sprintf("%s drift %+.2f%%/yr [%+.2f, %+.2f]", group, drift_pct, drift_lo, drift_hi),
                colour = group), inherit.aes = FALSE, hjust = 1.02, vjust = 1.3, size = 4.8, fontface = "bold",
  fill = alpha("white", 0.85), linewidth = 0, show.legend = FALSE)

row_of <- function(g) {
  e <- eff[group == g]
  (panel(e[dim == "Age"], paste(g, "- Age (players per million)"), "Rate per million", rr = FALSE) +
     scale_x_continuous(limits = xlim_of("Age"), breaks = seq(10, 90, 10))) |
  (panel(e[dim == "Period"], paste(g, "- Period (detrended RR)"), "Rate ratio") +
     scale_x_continuous(limits = xlim_of("Period")) + drift_label(fit[group == g])) |
  (panel(e[dim == "Cohort"], paste(g, "- Cohort (detrended RR)"), "Rate ratio") +
     scale_x_continuous(limits = xlim_of("Cohort")))
}
sub_txt <- function(gs) paste0(
  "Poisson model of active players per player-weighted population (WPP 2024 single ages; countries weighted by their share of player-years). ",
  "Natural splines; 95% player-bootstrap bands.\nAge: rate at the average period and cohort. Period and cohort: rate ratios around their linear trends. ",
  "Drift = linear period + cohort trend (not separable), % per year. Deviance explained: ",
  paste(fit[group %in% gs, sprintf("%s %.3f", group, dev_explained)], collapse = ", "), ".")
ttl <- theme(plot.title = element_text(face = "bold", size = 16))

p <- row_of("All") + plot_annotation(title = sprintf("APC model of the rate of active FIDE players rated %s+, all players", opt$floor),
                                     subtitle = sub_txt("All"), theme = ttl)
save_plot(p, sprintf("apc_rate_total%s.png", tag), w = 16, h = 6)
p <- wrap_plots(lapply(c("Women", "Men"), row_of), ncol = 1) +
  plot_annotation(title = sprintf("APC model of the rate of active FIDE players rated %s+, by sex", opt$floor),
                  subtitle = sub_txt(c("Women", "Men")), theme = ttl)
save_plot(p, sprintf("apc_rate_sex%s.png", tag), w = 16, h = 11)
