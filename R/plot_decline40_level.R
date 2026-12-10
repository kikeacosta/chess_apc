# Rating-level check for the 40+ annual-change model (R/fit_decline40.R run with level=none, lag, base):
#   plots/decline40_level.png
#   top: cohort change in the annual rate, k(age), under both identifications, by control
#   middle: annual change by age at rating 1800 (1950 cohort, drift0), by control
#   bottom: the rating-level curve h(R) - h(1800) for the two level controls
# Usage: Rscript R/plot_decline40_level.R (after the three fits)
source("R/plot_common.R")
rd <- function(tag, lab) {
  f <- sprintf("data/decline40_effects%s.csv", tag)
  if (!file.exists(f)) stop("missing ", f)
  fread(f)[, control := lab]
}
eff <- rbind(rd("", "No level control"), rd("_lag", "Current rating"), rd("_base", "Rating at entry"), fill = TRUE)
fit <- rbind(fread("data/decline40_fit.csv")[, control := "No level control"],
             fread("data/decline40_fit_lag.csv")[, control := "Current rating"],
             fread("data/decline40_fit_base.csv")[, control := "Rating at entry"])
fed_names <- c(ESP = "Spain", GER = "Germany", FRA = "France", RUS = "Russia", CZE = "Czech Republic", Pooled = "All federations")
lv <- unname(fed_names[c(setdiff(unique(eff$group), "Pooled"), "Pooled")])
eff[, grp := factor(fed_names[group], levels = lv)]
ctl <- c("No level control", "Current rating", "Rating at entry")
eff[, control := factor(control, levels = ctl)]
pal <- setNames(c("grey35", "#3B6FB6", "#E8A33D"), ctl)

base_eff <- eff[model == "base"]
k <- base_eff[quantity == "cohort_slope"]
k[, variant := factor(variant, levels = c("drift0", "anchor40"),
                      labels = c("drift0: no drift trend", "anchor40: no cohort change at 40-49"))]
p1 <- ggplot(k, aes(age, value, colour = control, fill = control)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.7) +
  facet_grid(variant ~ grp) + coord_cartesian(ylim = c(-14, 4)) +
  scale_colour_manual(values = pal, aesthetics = c("colour", "fill"), name = NULL) +
  scale_x_continuous(breaks = seq(40, 90, 20)) +
  labs(title = "A. Cohort change in the annual Elo change, per decade of birth", x = "Age", y = "Elo/yr per decade of birth")
g <- base_eff[quantity == "rate" & variant == "drift0"]
p2 <- ggplot(g, aes(age, value, colour = control, fill = control)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.7) +
  facet_wrap(~grp, nrow = 1) +
  scale_colour_manual(values = pal, aesthetics = c("colour", "fill"), name = NULL) +
  scale_x_continuous(breaks = seq(40, 90, 20)) +
  labs(title = "B. Annual Elo change by age, 1950 cohort (at rating 1800 when level is controlled; drift0)", x = "Age", y = "Elo per year")
h <- base_eff[quantity == "level"]
p3 <- ggplot(h, aes(lev, value, colour = control, fill = control)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.7) +
  facet_wrap(~grp, nrow = 1) +
  scale_colour_manual(values = pal, limits = ctl, aesthetics = c("colour", "fill"), name = NULL) +
  scale_x_continuous(breaks = seq(1000, 2600, 400)) +
  labs(title = "C. Annual Elo change by rating level, relative to 1800", x = "Rating", y = "Elo per year")
v <- base_eff[quantity == "levxage", .(grp, control, txt = sprintf("%+.2f [%+.2f, %+.2f]", value, lo, hi))]
sub <- paste0(
  "Same model as decline40_model.png, adding h(rating) + v x (rating - 1800)/100 x (age - 60)/10. Current rating: the rating on the earlier list of each annual change ",
  "(its curve includes regression to the mean).\nRating at entry: the player's rating before their first change in 2005-2026 (fixed per player). ",
  "All federations, v (change in the age gradient per 100 Elo, Elo/yr per decade of age): ",
  v[control == "Current rating" & grp == "All federations", txt], " (current rating), ",
  v[control == "Rating at entry" & grp == "All federations", txt], " (rating at entry). Bands: 95% player bootstrap.")
p <- p1 / p2 / p3 + plot_layout(heights = c(2, 1, 1), guides = "collect") +
  plot_annotation(title = "Does the cohort pattern in Elo decline after 40 survive a control for rating level?",
                  subtitle = sub, theme = theme(plot.title = element_text(face = "bold", size = 15),
                                                plot.subtitle = element_text(size = 8.5))) &
  theme(legend.position = "bottom")
save_plot(p, "decline40_level.png", w = 16, h = 14)
