# Descriptive look at Elo decline after 40, by birth cohort, for the largest federations.
#
# Building block: the within-player annual change d = R[t] - R[t-1] of a player active in both
# year t-1 and year t (Jan lists), at age a = (t-1) - birth year. Averaging d over players at
# each age and cohort gives a decline rate that does not depend on who enters or leaves the
# lists between years (unlike mean Elo by age), only on who keeps playing from one year to the next.
# Every annual change also contains that year's pool-wide drift (rating inflation/deflation),
# which is shared by all ages: comparisons across ages within a year are free of it.
#
# Plots (plots/):
#   decline_cohort_rate.png        mean annual change by age, one line per birth decade, by country
#   decline_cohort_cumulative.png  chain-linked trajectories: cumulative change by age for 5-year
#                                  cohorts, each drawn from where the all-cohort curve stands at its
#                                  first observed age, so that diverging lines mean cohort differences
#   decline_cohort_fixed_age.png   mean annual change by calendar year at fixed ages (40-49 ... 70-79):
#                                  at a fixed age, later years = later cohorts. Bottom row: relative
#                                  to the 40-49 band of the same year and country, which removes the
#                                  shared yearly drift.
# Tables (intermediate/): decline_cohort_cells.csv (country x cohort x age cells).
#
# Country = current federation (players table). Years 2005-2026; the 2024 reform boost
# (R' = 0.6 R + 800 below 2000) is undone in the 2025-26 lists.
# Usage: Rscript R/plot_decline_cohorts.R [feds=ESP,GER,FRA,RUS,CZE,IND,BRA,ARG,TUR] [age_min=40] [age_max=89] [min_n=40]
source("R/plot_common.R")
opt <- list(feds = paste(decline_feds, collapse = ","), age_min = sens$age_min, rmin = sens$rmin, age_max = 89, min_n = 40, year_min = 2005)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in c("age_min", "rmin", "age_max", "min_n", "year_min")) opt[[k]] <- as.numeric(opt[[k]])
feds <- strsplit(opt$feds, ",")[[1]]
fed_names <- c(fed_names, ITA = "Italy", SRB = "Serbia", DEN = "Denmark", HUN = "Hungary", NED = "Netherlands",
               POL = "Poland", USA = "United States", ENG = "England")
lab_fed <- function(f) ifelse(f %in% names(fed_names), fed_names[f], f)
frow <- ceiling(length(feds) / 5)   # facet rows: up to five countries per row

# Within-player annual changes ------------------------------------------------------------
p <- active_panel()[!is.na(birth_year) & year >= opt$year_min - 1 & federation %in% feds,
                    .(player_id, federation, birth_year, year, rating = as.numeric(rating))]
p[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
p <- undo_rise(p)                      # rapid and blitz: without the one-off rise of October 2022
setkey(p, player_id, year)
p[, `:=`(prev = shift(rating), prev_year = shift(year)), by = player_id]
d <- p[!is.na(prev) & prev_year == year - 1 & year >= opt$year_min + 1 & prev >= opt$rmin]
d[, `:=`(age = (year - 1) - birth_year, change = rating - prev)]
d <- d[between(age, opt$age_min, opt$age_max)]
d[, `:=`(country = factor(lab_fed(federation), levels = lab_fed(feds)),
         decade = paste0(10 * (birth_year %/% 10), "s"), cohort5 = 5 * (birth_year %/% 5))]
message(sprintf("%s annual changes from %s players aged %d-%d", comma(nrow(d)), comma(uniqueN(d$player_id)),
                opt$age_min, opt$age_max))

# Year shocks. Annual changes move together in some years at every age (2021-22: almost no rated
# games under COVID; 2023-26: falls at all ages, strongest in Russia after 2022). Since each
# cohort's last ages fall in the last years, these shocks bend every cohort line at its end.
# Per country: change ~ age (single years) + year; the year effects minus their weighted linear
# trend are the shocks, subtracted from each change (adj_change). The linear trend is kept: in
# annual changes, a linear trend over years cannot be told apart from a linear trend across
# cohorts in the rate of decline (year = age + cohort), so removing it would assume the answer.
d[, young := age < sens$young]   # all ages: juniors have their own year shocks (R/plot_common.R)
shocks <- d[, {
  m <- lm(change ~ factor(age) + factor(year))
  cf <- coef(m)[grep("^factor\\(year\\)", names(coef(m)))]
  yrs <- sort(unique(year)); eff <- c(0, unname(cf))
  w <- as.numeric(table(year))
  tr <- lm(eff ~ yrs, weights = w)
  .(year = yrs, year_eff = eff - weighted.mean(eff, w), shock = unname(residuals(tr)))
}, by = .(country, young)]
d <- merge(d, shocks[, .(country, young, year, shock)], by = c("country", "young", "year"))
if (sens$young == 0) shocks[, young := NULL]
d[, adj_change := change - shock]
fwrite(shocks, inter_path("decline_year_shocks.csv"))
cell_stats <- function(x) list(n = length(x), mean = mean(x), se = sd(x) / sqrt(length(x)))

pal_dec <- function(levels) setNames(colorRampPalette(c("#7A1F5C", "#C4456B", "#E8A33D", "#5BA36B", "#3B6FB6", "#1F2F5C"))(length(levels)), levels)
note_raw <- paste0("Mean of within-player annual Elo changes (Jan list to next Jan list) of players active in both years, ",
               opt$year_min, "-2026; country = current federation; 2024 reform boost undone.")
note <- paste0(note_raw, " Year shocks removed (detrended year effects, see code).")

# 1. Annual change by age, per birth decade ------------------------------------------------
c1 <- d[, cell_stats(adj_change), by = .(country, decade, age2 = 2 * (age %/% 2) + 0.5)][n >= opt$min_n]
c1 <- c1[decade %in% c1[, .N, by = decade][N >= 3, decade]]
dec_lv <- sort(unique(c1$decade)); pd <- pal_dec(dec_lv)
g1 <- ggplot(c1, aes(age2, mean, colour = decade, fill = decade)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(size = 0.8) +
  facet_wrap(~country, nrow = frow) +
  scale_colour_manual(values = pd, aesthetics = c("colour", "fill"), name = "Born") +
  scale_x_continuous(breaks = age_breaks(10)) +
  guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)) +
  labs(title = "How fast does Elo fall after 40? Mean annual change by age and birth decade",
       subtitle = paste0(note, "\n2-year age bins, cells with fewer than ", opt$min_n,
                         " changes dropped; bands: 95% CI. Each decade covers the ages it reached in ", opt$year_min, "-2026."),
       x = "Age at start of year", y = "Elo change per year")
save_plot(g1, "decline_cohort_rate.png", w = 16, h = 1.2 + 4.6 * frow)

# 2. Chain-linked cumulative trajectories -------------------------------------------------
# All-cohort curve: cumulative sum of mean annual change by single age (0 at age_min).
ca <- d[, .(m = mean(adj_change), n = .N), by = .(country, age)][order(country, age)]
ca[, cum := c(0, head(cumsum(m), -1)), by = country]            # level at the start of age a
ca[, cum := cum - cum[age == 40], by = country]                 # 0 at 40 also when ages start earlier
cc <- d[, .(m = mean(adj_change), n = .N), by = .(country, cohort5, age)][n >= opt$min_n / 2][order(country, cohort5, age)]
cc <- cc[, .SD[age - min(age) == seq_len(.N) - 1], by = .(country, cohort5)]  # contiguous runs only
cc[, start_age := min(age), by = .(country, cohort5)]
cc <- merge(cc, ca[, .(country, start_age = age, start_level = cum)], by = c("country", "start_age"))
cc[, cum := start_level + c(0, head(cumsum(m), -1)), by = .(country, cohort5)]
cc <- cc[cohort5 %in% cc[, .(span = max(age) - min(age)), by = .(country, cohort5)][span >= 6, cohort5]]
end <- cc[, .(age = max(age) + 1, cum = cum[.N] + m[.N]), by = .(country, cohort5)]    # close each line
cc2 <- rbind(cc[, .(country, cohort5, age, cum)], end)
coh_lv <- sort(unique(cc2$cohort5))
g2 <- ggplot() +
  geom_line(data = rbind(ca[, .(country, age, cum)], ca[, .(age = max(age) + 1, cum = cum[.N] + m[.N]), by = country]),
            aes(age, cum), colour = "grey70", linewidth = 2.2, alpha = 0.6) +
  geom_line(data = cc2, aes(age, cum, colour = cohort5, group = cohort5), linewidth = 0.75) +
  facet_wrap(~country, nrow = frow) +
  scale_colour_gradientn(colours = c("#7A1F5C", "#C4456B", "#E8A33D", "#5BA36B", "#3B6FB6", "#1F2F5C"),
                         name = "Born (5-year cohort)", breaks = seq(1920, 2020, if (opt$age_min < 40) 20 else 10)) +
  scale_x_continuous(breaks = age_breaks(10)) +
  guides(colour = guide_colourbar(barwidth = 18, barheight = 0.6)) +
  labs(title = "Chain-linked Elo trajectories after 40, by 5-year birth cohort",
       subtitle = paste0(note, "\nGrey: cumulative mean change of all cohorts together (0 at age 40). Each cohort line starts on the grey curve at its first age and follows its own mean annual changes:\n",
                         "a line falling below the grey curve declines faster than the average cohort at those ages. Ages with fewer than ",
                         opt$min_n / 2, " changes in a cohort end its line."),
       x = "Age", y = "Cumulative Elo change since age 40")
save_plot(g2, "decline_cohort_cumulative.png", w = 16, h = 1.4 + 4.6 * frow)

# 3. Fixed ages over calendar time ---------------------------------------------------------
bands <- c(if (opt$age_min < 40) c(-Inf, 20), 40, 50, 60, 70, 80)
blab <- c(if (opt$age_min < 40) c("Under 20", "20-39"), "40-49", "50-59", "60-69", "70-79", "80+")
d[, band := cut(age, c(bands, Inf), right = FALSE, labels = blab)]
c3 <- d[, cell_stats(change), by = .(country, band, year)][n >= opt$min_n]
ref <- c3[band == "40-49", .(country, year, ref = mean, ref_se = se)]
c3 <- merge(c3, ref, by = c("country", "year"))
c3[, `:=`(rel = mean - ref, rel_se = sqrt(se^2 + ref_se^2))]
pb <- c(`Under 20` = "grey55", `20-39` = "#2A9D8F", `40-49` = "#5BA36B", `50-59` = "#3B6FB6", `60-69` = "#E8A33D", `70-79` = "#C4456B", `80+` = "#7A1F5C")
fixed_panel <- function(dat, y, se, ttl, ylab) ggplot(dat, aes(year, .data[[y]], colour = band, fill = band)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = .data[[y]] - 1.96 * .data[[se]], ymax = .data[[y]] + 1.96 * .data[[se]]), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(size = 0.7) +
  facet_wrap(~country, nrow = frow) +
  scale_colour_manual(values = pb, aesthetics = c("colour", "fill"), name = "Age", breaks = blab) +
  scale_x_continuous(breaks = seq(2005, 2025, 5)) +
  labs(title = ttl, x = "Year of the change (to Jan list of that year)", y = ylab)
g3 <- fixed_panel(c3, "mean", "se", "Mean annual change at fixed ages, by calendar year", "Elo change per year") /
  fixed_panel(c3[band != "40-49"], "rel", "rel_se", "Same, minus the 40-49 band of the same year (removes the yearly drift shared by all ages)",
              "Elo/yr vs age 40-49") +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Is late-life decline getting slower or faster over time?",
                  subtitle = paste0(note_raw, "\nAt a fixed age, later calendar years are later birth cohorts. Cells with fewer than ",
                                    opt$min_n, " changes dropped; bands: 95% CI. Dips in 2021-22 are COVID-era lists with few rated games."),
                  theme = theme(plot.title = element_text(face = "bold", size = 15))) &
  theme(legend.position = "bottom")
save_plot(g3, "decline_cohort_fixed_age.png", w = 16, h = 1.4 + 3.8 * 2 * frow)

fwrite(d[, .(n = .N, players = uniqueN(player_id), mean_change = mean(change), sd_change = sd(change)),
         by = .(federation, cohort5, age)][order(federation, cohort5, age)], inter_path("decline_cohort_cells.csv"))
message("wrote intermediate/decline_cohort_cells.csv")
