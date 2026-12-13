# Player-specific rates check for the 40+ annual-change model (R/fit_decline40.R fe=1):
# the main model (d = g(a) + c k(a) + shocks) against the same model with a player fixed effect on
# the annual change (each player's own constant rate removed, i.e. second differences), on players
# with 2+ changes. Variants, read from whichever outputs exist:
#   data/decline40_effects_fe.csv               main model ("ols") and fixed effect ("fe")
#   data/decline40_effects_fe_entry.csv         both with entry controls (newcomer path f(tenure) etc.)
#   data/decline40_effects_fe_entry_r2000.csv   fixed effect + entry controls, entry rating 2000+
# Plot: plots/decline40_fe.png (rows: acceleration of observed cohorts, its cohort difference k'(a),
# chained cohort change relative to 40-49; columns: groups). Table: intermediate/decline40_fe_summary.csv.
# Usage: Rscript R/plot_decline40_fe.R
source("R/plot_common.R")
src <- list(
  list(tag = "fe", model = "ols", label = "Main model"),
  list(tag = "fe_entry", model = "ols", label = "Main model + entry controls"),
  list(tag = "fe", model = "fe", label = "Player fixed effect"),
  list(tag = "fe_entry", model = "fe", label = "Player fixed effect + entry controls"),
  list(tag = "fe_entry_r2000", model = "fe", label = "Player fixed effect + entry controls, entry rating 2000+"))
src <- Filter(function(s) file.exists(sprintf("data/decline40_effects_%s.csv", s$tag)), src)
eff <- rbindlist(lapply(src, function(s) fread(sprintf("data/decline40_effects_%s.csv", s$tag))[model == s$model][, `:=`(variant = s$label, tag = s$tag)]))
fits <- rbindlist(lapply(unique(sapply(src, `[[`, "tag")), function(t) fread(sprintf("data/decline40_fit_%s.csv", t))[, tag := t]))
labs_v <- sapply(src, `[[`, "label")
eff[, variant := factor(variant, levels = labs_v)]
fed_names <- c(ESP = "Spain", GER = "Germany", FRA = "France", RUS = "Russia", CZE = "Czech Republic", Pooled = "All federations")
lab <- function(g) ifelse(g %in% names(fed_names), fed_names[g], g)
lv <- lab(c(setdiff(unique(eff$group), "Pooled"), "Pooled"))
eff[, grp := factor(lab(group), levels = lv)]
pal <- setNames(c("grey30", "grey65", "#C4456B", "#3B6FB6", "#5BA36B")[seq_along(src)], labs_v)
lty <- setNames(c("solid", "22", "solid", "solid", "42")[seq_along(src)], labs_v)

row_panel <- function(q, ttl, ylab, ylim) {
  ggplot(eff[quantity == q], aes(age, value, colour = variant, fill = variant, linetype = variant)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.10, colour = NA) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~grp, nrow = 1) +
    scale_colour_manual(values = pal, aesthetics = c("colour", "fill"), name = NULL) +
    scale_linetype_manual(values = lty, name = NULL) +
    scale_x_continuous(breaks = seq(40, 90, 10)) +
    coord_cartesian(ylim = ylim) +
    labs(title = ttl, x = "Age", y = ylab) + theme(plot.title = element_text(size = 12))
}
pA <- row_panel("accel_obs", "A. Acceleration of the cohorts observed at each age: how much the annual change steepens per decade of age (no drift trend assumed)",
                "Elo/yr per decade of age", c(-25, 20))
pB <- row_panel("kprime", "B. Difference in that acceleration per decade of birth, among cohorts observed at the same age (> 0: later cohorts' decline steepens less)",
                "Elo/yr per decade of age,\nper decade of birth", c(-15, 15))
pC <- row_panel("cohort_rel40", "C. Chained: shift in the annual change per decade of birth relative to 40-49, i.e. B summed over ages (model-dependent under the fixed effect)",
                "Elo/yr per decade of birth", c(-30, 50))
pl <- fits[tag == "fe", sprintf("%s %s", lab(group), comma(players))]
sub <- paste0(
  "Within-player annual change = g(age) + cohort x k(age) + country x year shocks (mean and linear trend removed), as in R/fit_decline40.R; ",
  "players with 2+ changes only.\n",
  "Player fixed effect: each player's own constant rate of change is removed, so the curves are identified only from how each player's rate changes as they age; ",
  "it absorbs the level of g and the uniform part of k.\nA and B are local (slopes at ages and cohorts actually observed); C chains B over more ages than any cohort spans in 21 years and so leans on the spline form.\n",
  "Entry controls: years since first listing (newcomer path), ",
  "plus entry age and entry gap in the main model (constant within a player, so absorbed by the fixed effect).\n",
  "Bands: 95% player bootstrap; axes clipped (single-federation fixed-effect bands run off the scale). Players: ", paste(pl, collapse = ", "), ".")
p <- (pA / pB / pC) + plot_layout(guides = "collect") +
  plot_annotation(title = "Decline after 40 with each player's own rate removed", subtitle = sub,
                  theme = theme(plot.title = element_text(face = "bold", size = 16))) & theme(legend.position = "bottom")
save_plot(p, "decline40_fe.png", w = 17, h = 12.5)

tb <- eff[quantity %in% c("rate_rel50", "accel", "cohort_rel40", "accel_obs", "kprime") & age %in% c(45, 50, 60, 70, 80),
          .(group, variant, quantity, age, value = round(value, 1), lo = round(lo, 1), hi = round(hi, 1))]
fwrite(tb[order(group, quantity, age, variant)], "intermediate/decline40_fe_summary.csv")
message("wrote intermediate/decline40_fe_summary.csv")
