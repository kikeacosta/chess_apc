# Dropout and entry models of R/fit_selection_models.R and R/fit_selection_levels.R (docs/S2_decline_after_40.html, section 11):
#   A  cohort change in the annual rate at 70 (beyond the gap at 40-49), unweighted and under each set of weights
#   B  how much entry differs between cohorts at the same age (60-74), before and after the entry weights
#   C  the cohort change at 70 if those who drop out had hidden losses that grow by x Elo/yr per decade of birth
#   D  gap in mean Elo at 58-62 between two cohorts, once the later one is given the entry of the earlier one
# Output: plots/reves_selection_models.png, intermediate/reves_selmodel_{effects,weights,balance,dropout,returners}.csv
# Usage: Rscript R/plot_reves_selection_models.R (after the fits)
source("R/plot_common.R")
grp <- c("ESP", "GER", "FRA", "RUS", "CZE"); lab <- fed_label(grp)
rd <- function(k) rbindlist(lapply(grp, function(g) fread(sprintf("data/selection_%s_%s.csv", k, g))), fill = TRUE)
eff <- rd("effects")[age %in% c(60, 65, 70, 75)]; wts <- rd("weights"); bal <- rd("balance"); drp <- rd("dropout"); ret <- fread("data/selection_returners.csv")[group %in% grp]
for (k in c("eff", "wts", "bal", "drp", "ret")) fwrite(get(k), sprintf("intermediate/reves_selmodel_%s.csv", c(eff = "effects", wts = "weights", bal = "balance", drp = "dropout", ret = "returners")[k]))
cty <- function(x) factor(fed_label(x), levels = lab)
sp <- c(none = "No weights (main model)", drop_step = "Dropout, year by year", drop_career = "Dropout, whole career", entry_age = "Entry: age and time listed only",
        entry_rating = "Entry: rating only", entry = "Entry: all", entry_cap = "Entry: all, weights capped at 10", entry_drop = "Entry: all + dropout")
a <- eff[variant == "anchor40" & age == 70 & spec %in% names(sp)]
a[, `:=`(spec = factor(sp[spec], levels = rev(sp)), country = cty(group), controls = fifelse(controls == "none", "No controls", "Rating and entry controls"))]
gA <- ggplot(a, aes(value, spec, colour = controls)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.25) + facet_wrap(~country, nrow = 1) + coord_cartesian(xlim = c(-9, 5)) +
  scale_colour_manual(values = c("grey55", "#3B6FB6"), name = NULL) +
  labs(title = "A. Cohort change at 70, by how the players are weighted", x = "Elo/yr per decade of birth (negative = later cohorts decline faster)", y = NULL)
b <- bal[spec %in% c("none", "entry", "entry_cap") & var != "Current rating"][, `:=`(spec = factor(c(none = "No weights", entry = "Entry weights", entry_cap = "Entry weights, capped")[spec], levels = c("No weights", "Entry weights, capped", "Entry weights")), country = cty(group))]
gB <- ggplot(b, aes(slope, country, colour = spec)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) + geom_point(size = 2) + facet_wrap(~var, nrow = 1, scales = "free_x") +
  scale_y_discrete(limits = rev) + scale_colour_manual(values = c("grey55", "#E8A33D", "#C4453C"), name = NULL) +
  labs(title = "B. Entry into the lists: change per decade of birth at the same age (60-74)", x = "Elo (rating) or % points (shares) per decade of birth", y = NULL)
kk <- dcast(eff[variant == "anchor40" & age == 70 & controls == "lag_entry" & spec %in% c("drop_step", "misscoh")], group ~ spec, value.var = c("value", "lo", "hi"))
cc <- kk[, .(x = seq(-10, 10, 0.5)), by = group][kk, on = "group"][, `:=`(country = cty(group), k = value_drop_step + x * value_misscoh)]
rs <- ret[ages == "60-89", .(country = cty(group), x0 = coh_slope - 1.96 * coh_se, x1 = coh_slope + 1.96 * coh_se)]
gC <- ggplot(cc, aes(x, k)) + geom_rect(data = rs, aes(xmin = x0, xmax = x1, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "#E8A33D", alpha = 0.2) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_ribbon(aes(ymin = k + lo_drop_step - value_drop_step, ymax = k + hi_drop_step - value_drop_step), fill = "#3B6FB6", alpha = 0.15) +
  geom_line(colour = "#3B6FB6", linewidth = 0.8) + facet_wrap(~country, nrow = 1) + coord_cartesian(xlim = c(-10, 10)) +
  labs(title = "C. Cohort change at 70 if those who drop out have hidden changes that differ by cohort (shaded: range among players who came back)",
       x = "Hidden annual change of those who drop out: Elo/yr per decade of birth", y = "Elo/yr per decade")
l <- fread("intermediate/reves_selmodel_levels.csv")
ml <- c(age = "Same age", entry_age = "+ same entry age", entry_rating = "+ same entry rating", both = "+ both")
l[, `:=`(country = factor(country, levels = lab), match = factor(ml[match], levels = rev(ml)), thin = fifelse(ess_late < 100, "Fewer than 100 effective player-years", "100 or more"))]
gD <- ggplot(l, aes(gap, match, shape = thin)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) + geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#5BA36B", size = 0.4, fill = "white") +
  facet_wrap(~country, nrow = 1) + scale_shape_manual(values = c(16, 21), name = NULL) + labs(title = "D. Mean Elo at 58-62: born 1960-64 (weighted) minus born 1945-49", x = "Elo", y = NULL)
g <- gA / gB / gC / gD + plot_layout(heights = c(1.5, 1, 1, 0.8)) + plot_annotation(title = "Do dropout and entry into the lists explain the cohort pattern?",
  subtitle = "Annual changes 2006-2026, ages 40-89. Bars and bands: 95% player bootstrap with the weights re-estimated.", theme = theme(plot.title = element_text(face = "bold", size = 15)))
save_plot(g, "reves_selection_models.png", w = 17, h = 17)
