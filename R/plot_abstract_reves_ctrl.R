# Two-panel figure for the REVES 2027 abstract: Elo decline after 40 by birth cohort in
# Spain, France, Germany, Russia and the United States (or the Czech Republic instead of the US).
#   A. Mean within-player annual Elo change by age, one line per birth decade (as decline_cohort_rate.png)
#   B. Model-implied annual change by age for 5-year cohorts, drift0 and anchor40, from the fit with
#      rating level and list entry controlled (level=lag entry=1). Its curves are for a reference
#      player: rated 1800, listed 15+ years, first listed before 40, entered 300 above the floor.
# A is computed here with the rules of R/plot_decline_cohorts.R (year shocks removed, 2-year age bins,
# cells with < min_n changes dropped). B reads one or more effects files (eff=, separated by ";"):
#   data/decline40_effects_lag_entry.csv       Rscript R/fit_decline40.R level=lag entry=1
#   data/decline40_effects_lag_entry_usa.csv   Rscript R/fit_decline40.R feds=USA pooled=0 level=lag entry=1
#                                              (writes data/decline40_{effects,fit}_lag_entry.csv: rename
#                                              both to *_usa.csv so they don't replace the 9-federation fit)
# Usage: Rscript R/plot_abstract_reves_ctrl.R [feds=ESP,FRA,GER,RUS,USA] [min_n=40] [eff=a.csv;b.csv] [out=abstract_reves_fig_ctrl.png]
# Czech version: Rscript R/plot_abstract_reves_ctrl.R feds=ESP,FRA,GER,RUS,CZE out=abstract_reves_fig_ctrl_cze.png
source("R/plot_common.R")
opt <- list(feds = "ESP,FRA,GER,RUS,USA", min_n = 40, age_min = 40, age_max = 89, year_min = 2005,
            eff = "data/decline40_effects_lag_entry.csv;data/decline40_effects_lag_entry_usa.csv",
            out = "abstract_reves_fig_ctrl.png")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in c("min_n", "age_min", "age_max", "year_min")) opt[[k]] <- as.numeric(opt[[k]])
feds <- strsplit(opt$feds, ",")[[1]]
names_all <- c(fed_names, USA = "United States")   # fed_names already has CZE
lab <- function(f) factor(names_all[f], levels = names_all[feds])

# Within-player annual changes, year shocks removed (same steps as R/plot_decline_cohorts.R)
p <- active_panel()[!is.na(birth_year) & year >= opt$year_min - 1 & federation %in% feds,
                    .(player_id, federation, birth_year, year, rating = as.numeric(rating))]
p[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
setkey(p, player_id, year)
p[, `:=`(prev = shift(rating), prev_year = shift(year)), by = player_id]
d <- p[!is.na(prev) & prev_year == year - 1 & year >= opt$year_min + 1]
d[, `:=`(age = (year - 1) - birth_year, change = rating - prev)]
d <- d[between(age, opt$age_min, opt$age_max)]
d[, `:=`(country = lab(federation), decade = 10 * (birth_year %/% 10), cohort5 = 5 * (birth_year %/% 5))]
shocks <- d[, {
  m <- lm(change ~ factor(age) + factor(year))
  cf <- coef(m)[grep("^factor\\(year\\)", names(coef(m)))]
  yrs <- sort(unique(year)); eff <- c(0, unname(cf)); w <- as.numeric(table(year))
  .(year = yrs, shock = unname(residuals(lm(eff ~ yrs, weights = w))))
}, by = country]
d <- merge(d, shocks, by = c("country", "year"))
d[, adj := change - shock]
print(d[, .(changes = .N, players = uniqueN(player_id)), by = country][order(country)])

# Sized for the abstract page: full text width of US Letter with 2 cm margins (6.7 in) and the
# height left under the text (3.1 in); drawn at print size so fonts are their true point size.
fig_w <- 6.7; fig_h <- 3.1
theme_set(theme_minimal(base_size = 7.5) +
  theme(panel.grid.minor = element_blank(), plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = 8, margin = margin(b = 1)),
        strip.text = element_text(face = "bold", size = 7.5, margin = margin(b = 1)),
        axis.text = element_text(size = 6.5), panel.spacing.x = unit(0.35, "lines"),
        plot.margin = margin(4, 2, 2, 2)))
cols <- c("#7A1F5C", "#C4456B", "#E8A33D", "#5BA36B", "#3B6FB6", "#1F2F5C")
born_scale <- scale_colour_gradientn(colours = cols, limits = c(1920, 1985), breaks = seq(1920, 1980, 10),
                                     name = "Born", aesthetics = c("colour", "fill"))
xs <- scale_x_continuous(breaks = seq(40, 80, 20), limits = c(40, 89))
zero <- geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.25)

# A. Annual change by age and birth decade
a <- d[, .(n = .N, mean = mean(adj), se = sd(adj) / sqrt(.N)), by = .(country, decade, age2 = 2 * (age %/% 2) + 0.5)][n >= opt$min_n]
a <- a[a[, .N, by = .(country, decade)][N >= 3], on = .(country, decade)]
a[, born := decade + 5]
gA <- ggplot(a, aes(age2, mean, colour = born, fill = born, group = decade)) + zero +
  geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.45) +
  facet_wrap(~country, nrow = 1) + born_scale + xs +
  coord_cartesian(ylim = c(-45, 5)) +
  labs(title = "A. Observed annual Elo change, by birth decade", x = NULL, y = "Elo per year")

# B. Model-implied annual change for 5-year cohorts
eff <- rbindlist(lapply(strsplit(opt$eff, ";")[[1]], fread), fill = TRUE)[group %in% feds & model == "base" &
                                            quantity %in% c("rate", "cohort_slope") & variant %in% c("drift0", "anchor40")]
w <- dcast(eff, group + variant + age ~ quantity, value.var = "value")
coh <- seq(1930, 1975, 5)
r <- w[, .(born = coh, rate = rate + (coh - 1950) / 10 * cohort_slope), by = .(group, variant, age)]
r <- r[between(age, 2005 - born, 2025 - born)]
r[, `:=`(country = lab(group), variant = factor(variant, c("drift0", "anchor40"),
          c("No trend in\nrating drift", "No cohort\nchange at 40-49")))]
gB <- ggplot(r, aes(age, rate, colour = born + 2.5, group = interaction(born, variant), linetype = variant)) + zero +
  geom_line(linewidth = 0.4) +
  facet_wrap(~country, nrow = 1) + born_scale + xs +
  scale_linetype_manual(values = c("solid", "22"), name = "Model") +
  labs(title = "B. Model-implied annual Elo change, 5-year cohorts, rating level and list entry controlled", x = "Age", y = "Elo per year")

fig <- (gA / gB) + plot_layout(guides = "collect") &
  theme(legend.position = "right", legend.title = element_text(size = 7.5, face = "bold"),
        legend.text = element_text(size = 6.5), legend.key.height = unit(0.9, "lines"),
        legend.key.width = unit(1.2, "lines"), legend.box.margin = margin(0, 0, 0, -4),
        legend.spacing.y = unit(0.6, "lines")) &
  guides(colour = guide_colourbar(barwidth = 0.5, barheight = 6, order = 1), fill = "none",
         linetype = guide_legend(order = 2, keywidth = unit(1.4, "lines"), keyheight = unit(1.9, "lines")))
ggsave(file.path("plots", opt$out), fig, width = fig_w, height = fig_h, dpi = 300, bg = "white")
message("saved plots/", opt$out)
