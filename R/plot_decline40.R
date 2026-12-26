# Plots for the 40+ annual-change model, R/fit_decline40.R:
#   plots/decline40_model.png    age profile of the annual Elo change (1950 cohort), cohort change in
#                                that rate (k(a), both identifications), and the dropout diagnostics;
#                                one column per group, the pooled curve as a grey reference in each
#   plots/decline40_cohorts.png  implied annual change by age for birth cohorts 1930-1975, by group,
#                                over the ages each cohort is observed in 2005-2026
# Usage: Rscript R/plot_decline40.R
source("R/plot_common.R")
eff <- fread(fit_path("effects", tc_tag)); fit <- fread(fit_path("fit", tc_tag))
eff <- keep_feds(eff); fit <- keep_feds(fit)
lab <- fed_label
y0 <- if (nzchar(time_control)) 2013 else 2005   # first list used
lv <- lab(c(setdiff(unique(eff$group), "Pooled"), "Pooled"))
eff[, grp := factor(lab(group), levels = lv)]; fit[, grp := factor(lab(group), levels = lv)]
pal <- fed_pal[lv]

# A-C and E: rows = quantity, columns = group; pooled curve repeated as a grey dashed reference.
# All ages: nobody born in 1950 is seen young, so the profile is drawn at the mean cohort observed at each age.
rq <- if (sens$age_min < 40) "rate_obs" else "rate"
rows <- c(A = if (sens$age_min < 40) "A. Annual Elo change,\nmean cohort observed\nat each age (Elo/yr)" else "A. Annual Elo change,\n1950 cohort (Elo/yr)",
          B = "B. Cohort change, drift0:\nno drift trend (Elo/yr\nper decade of birth)",
          C = "C. Cohort change, anchor40:\nno cohort change at 40-49\n(Elo/yr per decade of birth)",
          E = "E. Continuing years minus\nall years (Elo/yr)")
base <- eff[model == "base" & variant %in% c("drift0", "anchor40")]
cmp <- merge(eff[model == "base" & quantity == rq & variant == "drift0", .(group, grp, age, b = value)],
             eff[model == "ex" & quantity == rq & variant == "drift0", .(group, grp, age, x = value)], by = c("group", "grp", "age"))
cv <- rbind(base[quantity == rq & variant == "drift0", .(group, grp, age, value, lo, hi, row = "A")],
            base[quantity == "cohort_slope" & variant == "drift0", .(group, grp, age, value, lo, hi, row = "B")],
            base[quantity == "cohort_slope" & variant == "anchor40", .(group, grp, age, value, lo, hi, row = "C")],
            cmp[, .(group, grp, age, value = x - b, lo = NA_real_, hi = NA_real_, row = "E")])
# Clip the widest bands of the small federations in B and C, so they do not set the row's scale.
if (sens$age_min >= 40) cv[row %in% c("B", "C"), `:=`(lo = pmax(lo, -16), hi = pmin(hi, 14))]
cv[, row := factor(rows[row], levels = rows)]
ref <- cv[group == "Pooled" & row != rows["E"], .(age, value, row)]
ref <- ref[, .(grp = factor(setdiff(lv, "All federations"), levels = lv)), by = .(age, value, row)]
pTop <- ggplot(cv, aes(age, value)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(data = ref, colour = "grey55", linewidth = 0.5, linetype = "22") +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = grp), alpha = 0.18, colour = NA) +
  geom_line(aes(colour = grp), linewidth = 0.9) +
  facet_grid(row ~ grp, scales = "free_y", switch = "y") +
  scale_colour_manual(values = pal, aesthetics = c("colour", "fill"), guide = "none") +
  scale_x_continuous(breaks = age_breaks(20)) +
  labs(x = "Age", y = NULL) +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, size = 9),
        strip.text.x = element_text(face = "bold"), panel.spacing.x = unit(0.8, "lines"))

# D. Dropout: extra change in the last three active lists before players stop.
ex <- eff[model == "ex" & grepl("^exit", quantity)]
ex[, `:=`(lag = as.integer(sub("exit(\\d)_.*", "\\1", quantity)), band = c("40-59", "60-69", "70+", "Under 20", "20-39")[as.integer(sub(".*_", "", quantity))])]
ex[, band := factor(band, levels = intersect(c("Under 20", "20-39", "40-59", "60-69", "70+"), band))]
ex[, when := factor(c("Last list", "1 year before", "2 years before")[lag + 1], levels = c("2 years before", "1 year before", "Last list"))]
pD <- ggplot(ex, aes(grp, value, colour = when)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.6), size = 0.25) +
  facet_wrap(~band, nrow = 1, labeller = labeller(band = function(x) ifelse(x == "Under 20", x, paste("Age", x)))) +
  scale_colour_manual(values = c(`2 years before` = "#9DB8D9", `1 year before` = "#3B6FB6", `Last list` = "#1F2F5C"), name = NULL) +
  labs(title = "D. Extra Elo change in the changes into a player's last active lists, vs. continuing players (players who stop by 2023)",
       x = NULL, y = "Elo per year") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(size = 11.5))

fl <- fit[order(grp)]
sub <- paste0(
  "Within-player annual change (Jan list to next Jan list, ", y0, "-2026, players active in both lists, 2024 reform boost undone) = g(age) + cohort x k(age) + women term ",
  "+ country x year shocks with each country's mean and linear trend removed.\nBands: 95% player bootstrap", if (sens$age_min >= 40) " (clipped at -16 and +14 in B and C)", ". ", if (nrow(ref) > 0) "Grey dashed: all federations, for reference. ",
  "Players: ", paste(fl[, sprintf("%s %s", grp, comma(players))], collapse = ", "), ".\n",
  "Assumed throughout: no mean pool-wide rating inflation (an inflation of x Elo/yr would make every rate in A x Elo/yr more negative).\n",
  "B vs C: a linear trend in pool-wide drift is indistinguishable from a uniform shift of the cohort change. B assumes no trend; C assumes the 40-49 decline rate is the same for all cohorts. ",
  "Differences between ages within B or C are free of this choice.\nImplied drift trend under C (Elo/yr per decade): ",
  paste(fl[, sprintf("%s %+.1f", grp, anchor_delta)], collapse = ", "), ".")
p <- pTop / pD + plot_layout(heights = c(3.2, 1)) +
  plot_annotation(title = "Elo decline after 40 and how it differs across birth cohorts", subtitle = sub,
                  theme = theme(plot.title = element_text(face = "bold", size = 16)))
save_plot(p, "decline40_model.png", w = 22, h = 16)

# Implied rates by cohort -------------------------------------------------------------------
w <- dcast(eff[model == "base" & quantity %in% c("rate", "cohort_slope") & variant != "both"],
           grp + variant + age ~ quantity, value.var = "value")
coh <- data.table(born = seq(1930, if (sens$age_min < 40) 2010 else 1975, 5))
r <- w[, .(born = coh$born, rate = rate + (coh$born - 1950) / 10 * cohort_slope), by = .(grp, variant, age)]
r <- r[between(age, y0 - born, 2025 - born)]
r[, variant := factor(variant, levels = c("drift0", "anchor40"),
                      labels = c("drift0 (no drift trend)", "anchor40 (no cohort change at 40-49)"))]
p2 <- ggplot(r, aes(age, rate, colour = born, group = interaction(born, variant), linetype = variant)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~grp, nrow = 2) +
  scale_colour_gradientn(colours = c("#7A1F5C", "#C4456B", "#E8A33D", "#5BA36B", "#3B6FB6", "#1F2F5C"),
                         name = "Born", breaks = seq(1930, 2010, if (sens$age_min < 40) 20 else 10)) +
  scale_linetype_manual(values = c("solid", "22"), name = NULL) +
  scale_x_continuous(breaks = age_breaks(10)) +
  guides(colour = guide_colourbar(barwidth = 15, barheight = 0.6)) +
  labs(title = "Model-implied annual Elo change by age for 5-year birth cohorts",
       subtitle = paste0("g(age) + cohort x k(age) from R/fit_decline40.R, drawn over the ages each cohort reaches in ", y0, "-2026 lists.\n",
                         "Solid: no trend in pool-wide drift. Dashed: decline at 40-49 assumed equal across cohorts. ",
                         "Lines that stay apart at the same age = cohorts declining at different speeds."),
       x = "Age", y = "Elo change per year")
save_plot(p2, "decline40_cohorts.png", w = 19, h = 9.5)
