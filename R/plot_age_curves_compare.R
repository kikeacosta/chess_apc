# Age curves of strength from the three models, on one scale (Elo relative to age 30):
#   top players per head of population (R/fit_apc_toprank_spline.R): the best players of each age
#     group; understates individual decline (the strongest old players are the ones still active)
#   within-player, all players (R/fit_apc_fe_spline.R): average career trajectory; puts any linear
#     rating deflation 2005-2026 into age, so overstates decline
#   within-player, players averaging 2000+ (min_mean=2000): same, for strong players
# Output: plots/apc_age_curves_compare.png
# Usage: Rscript R/plot_age_curves_compare.R
source("R/plot_common.R")
src <- list(
  "Top players per head of population (APC)" = fread("data/apc_toprank_effects.csv"),
  "Within-player, all players" = fread("data/apc_fe_effects.csv"),
  "Within-player, players averaging 2000+" = fread("data/apc_fe_effects_mean2000.csv"))
e <- rbindlist(lapply(names(src), function(n) src[[n]][dim == "Age"][, model := n]), fill = TRUE)
e <- merge(e, e[x == 30, .(group, model, ref = value)], by = c("group", "model"))
e[, `:=`(value = value - ref, lo = lo - ref, hi = hi - ref)]
e[, `:=`(model = factor(model, names(src)), group = factor(group, c("All", "Women", "Men")))]
pk <- e[, .SD[which.max(value)], by = .(group, model)]
pl <- pk[order(group, model)][, .(lab = paste0("Peak age: ", paste(sprintf("%s %d", c("top-per-head", "within all", "within 2000+")[as.integer(model)], x), collapse = ", "))), by = group]
cols <- setNames(c("black", "#E08214", "#1B9E77"), names(src))

p <- ggplot(e, aes(x, value, colour = model, fill = model)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(data = pk, size = 2.4, show.legend = FALSE) +
  geom_text(data = pl, aes(x = Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = 1.02, vjust = 1.6, size = 3.6) +
  coord_cartesian(ylim = c(-700, 60)) +
  facet_wrap(~group, nrow = 1) +
  scale_colour_manual(values = cols, name = NULL, aesthetics = c("colour", "fill")) +
  scale_x_continuous(breaks = seq(10, 90, 10)) +
  labs(title = "Age curves of chess strength from three models (Elo relative to age 30)",
       subtitle = paste0("Top-per-head APC: the best players of each age group, 1971-2026; understates individual decline (the strongest old players are the ones still active).\n",
                         "Within-player: average career trajectory, 2005-2026; any linear rating deflation over the window is counted as ageing, so decline is overstated. ",
                         "Bands: 95% player bootstrap."),
       x = "Age", y = "Elo relative to age 30") +
  theme(plot.title = element_text(size = 16), strip.text = element_text(face = "bold", size = 12))
save_plot(p, "apc_age_curves_compare.png", w = 17, h = 7)
print(dcast(e[x %in% c(15, 20, 25, 40, 50, 60, 70)], group + model ~ x, value.var = "value", fun.aggregate = function(v) if (length(v)) round(v[1]) else NA_real_))
