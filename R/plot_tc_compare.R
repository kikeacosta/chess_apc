# Standard vs rapid vs blitz: ageing and birth cohorts. Uses R/fit_tc_pairs.R (same players) and
# R/fit_decline40.R run with TIME_CONTROL=standard|rapid|blitz (whole pools). Lists 2013-2026.
#   plots/tc_active.png  active players and mean Elo by year in the three rating systems
#   plots/tc_pairs.png   same players: A mean annual change by age band; B how the decline differs per
#                        decade of birth, relative to ages 40-49; C the fast - standard difference of B
#                        in the main sample and six checks
#   plots/tc_gap.png     fast minus standard rating by age and birth decade (all and stable players)
#   plots/tc_pools.png   whole pools: B again, basic model, controlling for first rating (the player
#                        fixed-effect version is not drawn: over 13 years its intervals are too wide to use)
# Tables: intermediate/tc_active.csv, tc_gap.csv
# Usage: Rscript R/plot_tc_compare.R
source("R/plot_common.R")
stopifnot(time_control == "")
pal <- c(Standard = "#3B6FB6", Rapid = "#D9622B", Blitz = "#7A1F5C")
nm <- c(standard = "Standard", rapid = "Rapid", blitz = "Blitz")
colr <- scale_colour_manual(values = pal, aesthetics = c("colour", "fill"), name = NULL)
zero <- geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3)
by <- load_tbl("players")[!is.na(birth_year), .(player_id, birth_year)]
panel <- function(tc) {
  y <- load_tbl(paste0("ratings_yearly", if (tc != "standard") paste0("_", tc)))[year >= 2013]
  y[, first := min(year), by = player_id]
  y <- y[inactive == FALSE, .(player_id, year, r = as.numeric(rating), first)]
  y[year >= 2025 & r < 2000, r := (r - 800) / 0.6][]
}
P <- lapply(setNames(names(nm), names(nm)), panel)

# 1. Pools
act <- rbindlist(lapply(names(P), function(k) P[[k]][, .(active = .N / 1000, mean = mean(r)), by = year][, tc := nm[[k]]]))
fwrite(act, "intermediate/tc_active.csv")
al <- melt(act, id.vars = c("year", "tc")); al[, `:=`(tc = factor(tc, nm), variable = factor(variable, c("active", "mean"), c("Active players (thousands)", "Mean Elo (2024 reform undone)")))]
g <- ggplot(al, aes(year, value, colour = tc)) + geom_line(linewidth = 0.8) + facet_wrap(~variable, scales = "free_y") + colr +
  scale_x_continuous(breaks = seq(2014, 2026, 4)) +
  labs(title = "Rated players active in the three FIDE systems, January lists 2013-2026", x = NULL, y = NULL)
save_plot(g, "tc_active.png", w = 10, h = 4.8)

# 2. Same players
rd <- function(k, t = "") fread(sprintf("data/tc_pairs_%s%s.csv", k, t))
raw <- melt(rd("fit"), id.vars = c("tc", "band"), measure.vars = c("standard", "fast"))
raw[, `:=`(pair = paste("Standard and", tc, "players"), sys = factor(fifelse(variable == "fast", nm[tc], "Standard"), nm))]
pA <- ggplot(raw, aes(band, value, colour = sys, group = sys)) + zero + geom_line(linewidth = 0.8) + geom_point(size = 2.4) +
  facet_wrap(~factor(pair, unique(pair))) + colr + labs(title = "A. Mean annual Elo change by age, the same players in both systems", x = "Age", y = "Elo per year")
e <- rd("effects")[quantity == "k_anchor40" & between(age, 45, 80)]
eB <- e[outcome != "diff"][, `:=`(pair = paste("Standard and", tc, "players"), sys = factor(fifelse(outcome == "fast", nm[tc], "Standard"), nm))]
pB <- ggplot(eB, aes(age, value, colour = sys, fill = sys)) + zero + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.8) + facet_wrap(~factor(pair, unique(pair))) + colr +
  labs(title = "B. Extra annual change per decade of later birth, relative to ages 40-49", x = "Age", y = "Elo/yr per decade of birth")
vs <- c(`Main sample` = "", `Mature pool: from 2016,\n3+ years in system` = "_from2016_ten3", `Both ratings moved` = "_played", `With 2021-22 lists` = "_covid",
        `Pre-pandemic lists only` = "_to2020", `Number of games\nas a control` = "_games", `10+ games a year\nin both systems` = "_regular10")
eC <- rbindlist(lapply(names(vs), function(v) rd("effects", vs[[v]])[outcome == "diff" & quantity == "k_anchor40" & age %in% c(55, 65, 75)][, sample := v]))
eC[, `:=`(sample = factor(sample, rev(names(vs))), sys = factor(nm[tc], nm))]
pC <- ggplot(eC, aes(value, sample, colour = sys)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5), size = 0.35) + facet_wrap(~age, labeller = labeller(age = function(x) paste("Age", x))) + colr +
  labs(title = "C. Fast minus standard, main sample and six checks", x = "Elo/yr per decade of birth", y = NULL) + theme(legend.position = "none")
g <- pA / pB / pC + plot_layout(heights = c(1, 1, 1.15)) + plot_annotation(
  title = "Relative to their 40s, later-born players lose more at old ages, above all in rapid and blitz",
  subtitle = "Players active in both systems in consecutive January lists, 2013-2026 (2021-22 lists dropped; October 2022 rise undone).\nBelow zero in B and C: later cohorts do worse. Bands and bars: 95% player bootstrap.",
  theme = theme(plot.title = element_text(face = "bold", size = 15)))
save_plot(g, "tc_pairs.png", w = 11, h = 13.8)

# 3. Level gap between systems
s <- P$standard; s <- merge(s, s[, .(player_id, year = year + 3, r3 = r)], by = c("player_id", "year"), all.x = TRUE)
gap <- rbindlist(lapply(c("rapid", "blitz"), function(k) {
  m <- merge(merge(s, P[[k]], by = c("player_id", "year"), suffixes = c("_s", "_f")), by, by = "player_id")[year - first_f >= 3]
  m[, `:=`(age = year - birth_year, gap = r_f - r_s, born = 10 * (birth_year %/% 10))]
  rbind(m[, set := "All"], m[!is.na(r3) & abs(r_s - r3) <= 50][, set := "Stable standard rating"])[
    between(age, 20, 84) & between(born, 1930, 2000), .(n = .N, gap = mean(gap), se = sd(gap) / sqrt(uniqueN(player_id))), by = .(set, born, age5 = 5 * (age %/% 5) + 2)][n >= 100][, tc := nm[[k]]]
}))
fwrite(gap[order(tc, set, born, age5)], "intermediate/tc_gap.csv")
gap[, `:=`(tc = factor(tc, nm), born = factor(paste0(born, "s")))]
pd <- setNames(colorRampPalette(c("#7A1F5C", "#C4456B", "#E8A33D", "#5BA36B", "#3B6FB6", "#1F2F5C"))(8), levels(gap$born))
g <- ggplot(gap, aes(age5, gap, colour = born)) + zero + geom_line(linewidth = 0.8) + geom_point(size = 1.4) +
  facet_grid(set ~ tc) + scale_colour_manual(values = pd, name = "Born") + guides(colour = guide_legend(nrow = 1)) +
  labs(title = "Rapid and blitz rating minus standard rating of the same player, by age and birth decade",
       subtitle = "Players active in both systems, 3+ years after their first rapid or blitz list. Stable: standard rating within 50 Elo of three years earlier.\n5-year age groups, cells with 100+ player-years.",
       x = "Age", y = "Elo difference")
save_plot(g, "tc_gap.png", w = 11, h = 8)

# 4. Whole pools
pool <- rbindlist(lapply(names(nm), function(k) {
  f <- function(sfx) fread(sprintf("data/decline40_effects_%s%s.csv", if (k == "standard") "standard13" else k, sfx))[group == "Pooled"]
  rbind(f("")[model == "base" & quantity == "cohort_slope" & variant == "anchor40", .(age, value, lo, hi, m = "Basic model")],
        f("_base")[model == "base" & quantity == "cohort_slope" & variant == "anchor40", .(age, value, lo, hi, m = "Controlling for first rating")])[, sys := nm[[k]]]
}))[between(age, 45, 80)]
pool[, `:=`(sys = factor(sys, nm), m = factor(m, unique(m)))]
g <- ggplot(pool, aes(age, value, colour = sys, fill = sys)) + zero + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) + facet_wrap(~m) + colr +
  labs(title = "Whole rating pools: extra annual Elo change per decade of later birth, relative to ages 40-49",
       subtitle = "R/fit_decline40.R, all federations, lists 2013-2026. Below zero: later cohorts decline faster. Bands: 95% player bootstrap.", x = "Age", y = "Elo/yr per decade of birth")
save_plot(g, "tc_pools.png", w = 12, h = 5.5)
