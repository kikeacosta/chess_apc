# Plots for the 40+ annual-change model, R/fit_decline40.R:
#   plots/decline40_model.png    age profile of the annual Elo change (1950 cohort), cohort change in
#                                that rate (k(a), both identifications), and the dropout diagnostics
#   plots/decline40_cohorts.png  implied annual change by age for birth cohorts 1930-1975, by group,
#                                over the ages each cohort is observed in 2005-2026
# Usage: Rscript R/plot_decline40.R
source("R/plot_common.R")
eff <- fread("data/decline40_effects.csv"); fit <- fread("data/decline40_fit.csv")
fed_names <- c(ESP = "Spain", GER = "Germany", FRA = "France", RUS = "Russia", CZE = "Czech Republic", Pooled = "All federations")
lab <- function(g) ifelse(g %in% names(fed_names), fed_names[g], g)
lv <- lab(c(setdiff(unique(eff$group), "Pooled"), "Pooled"))
eff[, grp := factor(lab(group), levels = lv)]; fit[, grp := factor(lab(group), levels = lv)]
pal <- setNames(c("#C4456B", "#E8A33D", "#3B6FB6", "#5BA36B", "#7A1F5C", "#1F2F5C", "grey15")[seq_along(lv)], lv)
pal[length(pal)] <- "grey15"
lw <- setNames(ifelse(lv == "All federations", 1.2, 0.7), lv)

curve_panel <- function(e, ttl, ylab) ggplot(e, aes(age, value, colour = grp, fill = grp)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
  geom_line(aes(linewidth = grp)) +
  scale_colour_manual(values = pal, aesthetics = c("colour", "fill"), name = NULL) +
  scale_linewidth_manual(values = lw, guide = "none") +
  scale_x_continuous(breaks = seq(40, 90, 10)) +
  labs(title = ttl, x = "Age", y = ylab) + theme(plot.title = element_text(size = 11.5))

pA <- curve_panel(eff[model == "base" & quantity == "rate" & variant == "drift0"],
                  "A. Annual Elo change by age, 1950 cohort", "Elo per year")
pB <- curve_panel(eff[model == "base" & quantity == "cohort_slope" & variant == "drift0"],
                  "B. Cohort change in that rate: no drift trend (drift0)", "Elo/yr per decade of birth")
pC <- curve_panel(eff[model == "base" & quantity == "cohort_slope" & variant == "anchor40"],
                  "C. Same, anchored: no cohort change at 40-49 (anchor40)", "Elo/yr per decade of birth")

# Dropout: extra change in the last three active lists before players stop.
ex <- eff[model == "ex" & grepl("^exit", quantity)]
ex[, `:=`(lag = as.integer(sub("exit(\\d)_.*", "\\1", quantity)), band = c("40-59", "60-69", "70+")[as.integer(sub(".*_", "", quantity))])]
ex[, when := factor(c("Last list", "1 year before", "2 years before")[lag + 1], levels = c("2 years before", "1 year before", "Last list"))]
pD <- ggplot(ex, aes(when, value, colour = grp)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.7), size = 0.25) +
  facet_wrap(~band, nrow = 1, labeller = labeller(band = function(x) paste("Age", x))) +
  scale_colour_manual(values = pal, name = NULL) +
  labs(title = "D. Extra Elo change in the changes into a player's last active lists (players who stop by 2023)",
       x = NULL, y = "Elo per year vs. continuing") + theme(plot.title = element_text(size = 11.5)) + guides(colour = "none")
# How much flatter the age curve gets once those pre-exit changes are modelled separately.
cmp <- merge(eff[model == "base" & quantity == "rate" & variant == "drift0", .(grp, age, base = value)],
             eff[model == "ex" & quantity == "rate" & variant == "drift0", .(grp, age, ex = value)], by = c("grp", "age"))
pE <- ggplot(cmp, aes(age, ex - base, colour = grp)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(aes(linewidth = grp)) +
  scale_colour_manual(values = pal, name = NULL) + scale_linewidth_manual(values = lw, guide = "none") +
  scale_x_continuous(breaks = seq(40, 90, 10)) +
  labs(title = "E. Rate in continuing years minus rate in all years (curve A)", x = "Age", y = "Elo per year") + guides(colour = "none") +
  theme(plot.title = element_text(size = 11.5))

fl <- fit[order(grp)]
sub <- paste0(
  "Within-player annual change (Jan list to next Jan list, 2005-2026, players active in both lists, 2024 reform boost undone) = g(age) + cohort x k(age) + women term\n",
  "+ country x year shocks with each country's mean and linear trend removed. Bands: 95% player bootstrap.\n",
  paste(fl[, sprintf("%s %s players", grp, comma(players))], collapse = ", "), ".\n",
  "Assumed throughout: no mean pool-wide rating inflation (an inflation of x Elo/yr would make every rate in A x Elo/yr more negative).\n",
  "B vs C: a linear trend in pool-wide drift is indistinguishable from a uniform shift of the cohort change. B assumes no trend; C assumes the 40-49 decline rate is the same for all cohorts.\n",
  "Differences between ages within B or C are free of this choice. Implied drift trend under C: ",
  paste(fl[, sprintf("%s %+.1f", grp, anchor_delta)], collapse = ", "), " Elo/yr per decade.")
bottom <- (pD | pE) + plot_layout(widths = c(2, 1))
p <- (pA | pB | pC) / bottom + plot_layout(guides = "collect", heights = c(1, 0.9)) +
  plot_annotation(title = "Elo decline after 40 and how it differs across birth cohorts", subtitle = sub,
                  theme = theme(plot.title = element_text(face = "bold", size = 16))) & theme(legend.position = "bottom")
save_plot(p, "decline40_model.png", w = 17, h = 11)

# Implied rates by cohort -------------------------------------------------------------------
w <- dcast(eff[model == "base" & quantity %in% c("rate", "cohort_slope") & variant != "both"],
           grp + variant + age ~ quantity, value.var = "value")
coh <- data.table(born = seq(1930, 1975, 5))
r <- w[, .(born = coh$born, rate = rate + (coh$born - 1950) / 10 * cohort_slope), by = .(grp, variant, age)]
r <- r[between(age, 2005 - born, 2025 - born)]
r[, variant := factor(variant, levels = c("drift0", "anchor40"),
                      labels = c("drift0 (no drift trend)", "anchor40 (no cohort change at 40-49)"))]
p2 <- ggplot(r, aes(age, rate, colour = born, group = interaction(born, variant), linetype = variant)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~grp, nrow = 2) +
  scale_colour_gradientn(colours = c("#7A1F5C", "#C4456B", "#E8A33D", "#5BA36B", "#3B6FB6", "#1F2F5C"),
                         name = "Born", breaks = seq(1930, 1970, 10)) +
  scale_linetype_manual(values = c("solid", "22"), name = NULL) +
  scale_x_continuous(breaks = seq(40, 90, 10)) +
  guides(colour = guide_colourbar(barwidth = 15, barheight = 0.6)) +
  labs(title = "Model-implied annual Elo change by age for 5-year birth cohorts",
       subtitle = paste0("g(age) + cohort x k(age) from R/fit_decline40.R, drawn over the ages each cohort reaches in 2005-2026 lists.\n",
                         "Solid: no trend in pool-wide drift. Dashed: decline at 40-49 assumed equal across cohorts. ",
                         "Lines that stay apart at the same age = cohorts declining at different speeds."),
       x = "Age", y = "Elo change per year")
save_plot(p2, "decline40_cohorts.png", w = 15, h = 9)
