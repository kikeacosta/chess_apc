# Mean Elo level by age and birth decade, for the largest federations: the level counterpart of
# plots/decline_cohort_rate.png (R/plot_decline_cohorts.R), same countries, ages, years and layout.
#
# Each cell is the mean rating of all active player-years (Jan lists) of a birth decade at an age
# (2-year bins), age = list year - birth year. Unlike the within-player annual changes of
# decline_cohort_rate.png, mean levels change with who enters and leaves the lists (players who
# stop playing tend to be weaker or declining) and carry the pool-wide rating drift of each year.
#
# Plots (plots/):
#   decline_cohort_level.png       mean Elo by age (2-year bins), one line per birth decade, by country
#   decline_cohort_level_year.png  the same player-years by calendar year instead of age
#   decline_cohort_level_rel.png   as the first, each rating minus the mean of the 40-49s of the
#                                  same country and year (removes the calendar level, by assumption)
#   decline_cohort_level_rel_year.png  the same standardized ratings by calendar year (the counterpart of the second)
# Tables (intermediate/): decline_cohort_level.csv (country x decade x age-bin cells),
#   decline_cohort_level_year.csv (country x decade x year cells), decline_cohort_level_rel{,_year}.csv
#
# Country = current federation (players table). Years 2005-2026; the 2024 reform boost
# (R' = 0.6 R + 800 below 2000) is undone in the 2025-26 lists.
# Usage: Rscript R/plot_decline_cohort_level.R [feds=ESP,GER,FRA,RUS,CZE,IND,BRA,ARG,TUR] [age_min=40] [age_max=89] [min_n=40]
source("R/plot_common.R")
opt <- list(feds = paste(decline_feds, collapse = ","), age_min = 40, age_max = 89, min_n = 40, year_min = 2005)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in c("age_min", "age_max", "min_n", "year_min")) opt[[k]] <- as.numeric(opt[[k]])
feds <- strsplit(opt$feds, ",")[[1]]
fed_names <- c(fed_names, ITA = "Italy", SRB = "Serbia", DEN = "Denmark", HUN = "Hungary", NED = "Netherlands",
               POL = "Poland", USA = "United States", ENG = "England")
lab_fed <- function(f) ifelse(f %in% names(fed_names), fed_names[f], f)
frow <- ceiling(length(feds) / 5)   # facet rows: up to five countries per row

p <- active_panel()[!is.na(birth_year) & year >= opt$year_min & federation %in% feds &
                      between(age, opt$age_min, opt$age_max),
                    .(player_id, federation, birth_year, year, age, rating = as.numeric(rating))]
p[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
p[, `:=`(country = factor(lab_fed(federation), levels = lab_fed(feds)),
         decade = paste0(10 * (birth_year %/% 10), "s"))]
message(sprintf("%s player-years from %s players aged %d-%d", comma(nrow(p)), comma(uniqueN(p$player_id)),
                opt$age_min, opt$age_max))

c1 <- p[, .(n = .N, players = uniqueN(player_id), mean = mean(rating), se = sd(rating) / sqrt(.N)),
        by = .(country, decade, age2 = 2 * (age %/% 2) + 0.5)][n >= opt$min_n]
c1 <- c1[decade %in% c1[, .N, by = decade][N >= 3, decade]][order(country, decade, age2)]
dec_lv <- sort(unique(c1$decade))
pd <- setNames(colorRampPalette(c("#7A1F5C", "#C4456B", "#E8A33D", "#5BA36B", "#3B6FB6", "#1F2F5C"))(length(dec_lv)), dec_lv)

g1 <- ggplot(c1, aes(age2, mean, colour = decade, fill = decade)) +
  geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(size = 0.8) +
  facet_wrap(~country, nrow = frow) +
  scale_colour_manual(values = pd, aesthetics = c("colour", "fill"), name = "Born") +
  scale_x_continuous(breaks = seq(40, 90, 10)) +
  scale_y_continuous(labels = comma) +
  guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)) +
  labs(title = "Mean Elo after 40, by age and birth decade",
       subtitle = paste0("Mean rating of active players in the Jan lists, ", opt$year_min,
                         "-2026; country = current federation; 2024 reform boost undone.\n",
                         "2-year age bins, cells with fewer than ", opt$min_n,
                         " player-years dropped; bands: 95% CI. Each decade covers the ages it reached in ", opt$year_min, "-2026.\n",
                         "Levels depend on who keeps playing and on each year's rating drift; see decline_cohort_rate.png for within-player change."),
       x = "Age (list year - birth year)", y = "Mean Elo")
save_plot(g1, "decline_cohort_level.png", w = 16, h = 1.4 + 4.6 * frow)

# 2. Same cells by calendar year instead of age ---------------------------------------------
c2 <- p[, .(n = .N, players = uniqueN(player_id), mean = mean(rating), se = sd(rating) / sqrt(.N)),
        by = .(country, decade, year)][n >= opt$min_n]
c2 <- c2[decade %in% dec_lv][order(country, decade, year)]
g2 <- ggplot(c2, aes(year, mean, colour = decade, fill = decade)) +
  geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(size = 0.8) +
  facet_wrap(~country, nrow = frow) +
  scale_colour_manual(values = pd, aesthetics = c("colour", "fill"), name = "Born") +
  scale_x_continuous(breaks = seq(2005, 2025, 5)) +
  scale_y_continuous(labels = comma) +
  guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)) +
  labs(title = "Mean Elo after 40, by calendar year and birth decade",
       subtitle = paste0("Mean rating of active players aged ", opt$age_min, "-", opt$age_max, " in the Jan lists, ", opt$year_min,
                         "-2026; country = current federation; 2024 reform boost undone.\n",
                         "Cells with fewer than ", opt$min_n,
                         " players dropped; bands: 95% CI. Each decade enters at age ", opt$age_min,
                         " and ages along its line (10 years older every 10 years).\n",
                         "Levels depend on who keeps playing and on each year's rating drift; see decline_cohort_rate.png for within-player change."),
       x = "Year (Jan list)", y = "Mean Elo")
save_plot(g2, "decline_cohort_level_year.png", w = 16, h = 1.4 + 4.6 * frow)

# 3. Plot 1 relative to the 40-49s of the same year and country --------------------------------
# At a fixed age, an earlier cohort reached that age in an earlier year, so plot 1 mixes cohort
# with the calendar level. Subtracting the mean of all active 40-49-year-olds of the same country
# and year compares each cohort with its contemporaries instead. This is an assumption, not a
# measurement: it treats the 40-49 mean as the calendar level, so any change over time in how
# good 40-49-year-olds are counts as period, and shows up with the opposite sign in every cohort.
ref <- p[age <= 49, .(ref = mean(rating), ref_n = .N), by = .(country, year)][ref_n >= opt$min_n]
pr <- merge(p, ref, by = c("country", "year"))[, rel := rating - ref]
c3 <- pr[, .(n = .N, players = uniqueN(player_id), mean = mean(rel), se = sd(rel) / sqrt(.N)),
         by = .(country, decade, age2 = 2 * (age %/% 2) + 0.5)][n >= opt$min_n]
c3 <- c3[decade %in% dec_lv][order(country, decade, age2)]
g3 <- ggplot(c3, aes(age2, mean, colour = decade, fill = decade)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(size = 0.8) +
  facet_wrap(~country, nrow = frow) +
  scale_colour_manual(values = pd, aesthetics = c("colour", "fill"), name = "Born") +
  scale_x_continuous(breaks = seq(40, 90, 10)) +
  scale_y_continuous(labels = comma) +
  guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)) +
  labs(title = "Mean Elo after 40 relative to the 40-49s of the same year, by age and birth decade",
       subtitle = paste0("Each player-year's rating minus the mean of all active 40-49-year-olds of the same country and Jan list, then averaged as in decline_cohort_level.png; ",
                         opt$year_min, "-2026; 2024 reform boost undone.\n",
                         "Removes the calendar level, assuming the 40-49 mean tracks it: at a fixed age, a gap between decades is then a gap relative to contemporaries.\n",
                         "2-year age bins, cells or reference years with fewer than ", opt$min_n,
                         " player-years dropped; bands: 95% CI of the cell mean (reference uncertainty ignored)."),
       x = "Age (list year - birth year)", y = "Elo vs 40-49s of the same year")
save_plot(g3, "decline_cohort_level_rel.png", w = 16, h = 1.4 + 4.6 * frow)

# 4. Plot 2 relative to the 40-49s of the same year and country: the standardized counterpart of
# the by-year view, as plot 3 is of plot 1. The calendar level is removed by the same assumption, so
# in a given year the gaps between decades are what is left of age and cohort.
c4 <- pr[, .(n = .N, players = uniqueN(player_id), mean = mean(rel), se = sd(rel) / sqrt(.N)),
         by = .(country, decade, year)][n >= opt$min_n]
c4 <- c4[decade %in% dec_lv][order(country, decade, year)]
g4 <- ggplot(c4, aes(year, mean, colour = decade, fill = decade)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(size = 0.8) +
  facet_wrap(~country, nrow = frow) +
  scale_colour_manual(values = pd, aesthetics = c("colour", "fill"), name = "Born") +
  scale_x_continuous(breaks = seq(2005, 2025, 5)) +
  scale_y_continuous(labels = comma) +
  guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)) +
  labs(title = "Mean Elo after 40 relative to the 40-49s of the same year, by calendar year and birth decade",
       subtitle = paste0("Each player-year's rating minus the mean of all active 40-49-year-olds of the same country and Jan list, then averaged as in decline_cohort_level_year.png; ",
                         opt$year_min, "-2026; 2024 reform boost undone.\n",
                         "Removes the calendar level, assuming the 40-49 mean tracks it: in a given year, a gap between decades is then age plus any cohort difference.\n",
                         "Each decade enters at age ", opt$age_min, " and ages along its line. Cells or reference years with fewer than ", opt$min_n,
                         " player-years dropped; bands: 95% CI of the cell mean (reference uncertainty ignored)."),
       x = "Year (Jan list)", y = "Elo vs 40-49s of the same year")
save_plot(g4, "decline_cohort_level_rel_year.png", w = 16, h = 1.4 + 4.6 * frow)

fwrite(c1, sprintf("intermediate/decline_cohort_level%s.csv", tc_tag))
fwrite(c2, sprintf("intermediate/decline_cohort_level_year%s.csv", tc_tag))
fwrite(c3, sprintf("intermediate/decline_cohort_level_rel%s.csv", tc_tag))
fwrite(c4, sprintf("intermediate/decline_cohort_level_rel_year%s.csv", tc_tag))
message("wrote intermediate/decline_cohort_level{,_year,_rel,_rel_year}.csv")
