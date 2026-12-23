# Plots for the within-player (player fixed effects) model, R/fit_apc_fe_spline.R:
#   plots/apc_fe_total.png (all players) and plots/apc_fe_sex.png (women and men rows)
# Columns: within-player age curve (Elo relative to age 30, including the linear age + period
# slope) and the detrended period curve (Elo points), with the slope labelled.
# Usage: Rscript R/plot_apc_fe.R [min_mean=0]  (min_mean=2000 -> plots/apc_fe_{total,sex}_mean2000.png)
source("R/plot_common.R")
opt <- list(min_mean = 0)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
ptag <- if (opt$min_mean > 0) sprintf("_mean%d", as.integer(opt$min_mean)) else ""
tag <- paste0(tc_tag, ptag)   # results files; save_plot adds the time control to plot names itself
who <- if (opt$min_mean > 0) sprintf("players averaging %d+", as.integer(opt$min_mean)) else "all players"
eff <- fread(sprintf("data/apc_fe_effects%s.csv", tag)); fit <- fread(sprintf("data/apc_fe_fit%s.csv", tag))
pal <- c(All = "grey15", Women = "#C4456B", Men = "#3B6FB6")
xl <- eff[, .(lo = min(x), hi = max(x)), by = dim]
xlim_of <- function(dm) unlist(xl[dim == dm, .(lo, hi)])

panel <- function(e, ttl, ylab) ggplot(e, aes(x, value, colour = group, fill = group)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = pal, name = NULL, aesthetics = c("colour", "fill")) +
  labs(title = ttl, x = NULL, y = ylab) + theme(plot.title = element_text(size = 13), legend.position = "none")
slope_label <- function(f) geom_label(
  data = f, aes(x = Inf, y = Inf, colour = group,
                label = sprintf("%s within-player trend %+.2f Elo/yr [%+.2f, %+.2f]", group, slope, slope_lo, slope_hi)),
  inherit.aes = FALSE, hjust = 1.02, vjust = 1.3, size = 4.6, fontface = "bold",
  fill = alpha("white", 0.85), linewidth = 0, show.legend = FALSE)

row_of <- function(g) {
  e <- eff[group == g]
  (panel(e[dim == "Age"], paste(g, "- Age (within-player, Elo relative to age 30)"), "Elo") +
     scale_x_continuous(limits = xlim_of("Age"), breaks = seq(10, 90, 10)) + slope_label(fit[group == g])) |
  (panel(e[dim == "Period"], paste(g, "- Period (detrended)"), "Elo points") +
     scale_x_continuous(limits = xlim_of("Period"), breaks = seq(2005, 2025, 5)))
}
sub_of <- function(gs) paste0(
  "rating = player fixed effect + spline age + spline period, active ", who, " (any rating), ", fit$years[1],
  "; 2024 reform boost undone for 2025-26. Within R2: ",
  paste(fit[group %in% gs, sprintf("%s %.3f", group, within_r2)], collapse = ", "), ".\n",
  "Only changes within each career are used, so who enters or leaves the lists does not move the curves. Age and period trends rise together within a career:\n",
  "their linear sum (trend) is put in the age curve, i.e. assuming no linear rating inflation. Cohort effects are absorbed by the player effects. Bands: 95% player bootstrap.")
ttl <- theme(plot.title = element_text(face = "bold", size = 16))
p <- row_of("All") + plot_annotation(title = paste0("Within-player age and period effects on Elo, ", who),
                                     subtitle = sub_of("All"), theme = ttl)
save_plot(p, sprintf("apc_fe_total%s.png", ptag), w = 14, h = 6.5)
p <- wrap_plots(lapply(c("Women", "Men"), row_of), ncol = 1) +
  plot_annotation(title = paste0("Within-player age and period effects on Elo by sex, ", who), subtitle = sub_of(c("Women", "Men")), theme = ttl)
save_plot(p, sprintf("apc_fe_sex%s.png", ptag), w = 14, h = 11.5)
