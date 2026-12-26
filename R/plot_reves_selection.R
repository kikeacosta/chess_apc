# Which rating threshold deals best with changing selection into the lists? Compares sample definitions
# for the REVES decline analysis (docs/S2_decline_after_40.html, section 10.1; the gaps in levels of A also in section 4.1): no threshold, 2000+, 2200+ (rating on the
# earlier list of each change) and "entered at 2000+" (the entry rule of R/fit_decline40.R sel=r2000).
#   A  same-age gap in mean Elo between birth cohorts under several sample definitions (levels). A cohort
#      pattern that shrinks when weaker entrants are kept out is composition, not behaviour.
#   B  how different the players of successive cohorts are at the same age (annual-change sample, ages
#      60-74): change per decade of birth in rating, share first listed after 55, share of newcomers
#   C  regression to the mean: mean annual change by age band when the threshold is applied to the earlier
#      list of the change, one list before that, or to both lists of the change
# Output: plots/reves_selection.png, intermediate/reves_selection_{levels,composition,rtm}.csv
# Usage: Rscript R/plot_reves_selection.R
source("R/plot_common.R")
feds <- c("ESP", "FRA", "GER", "RUS", "CZE")
undo <- function(r, y) fifelse(y >= 2025 & r < 2000, (r - 800) / 0.6, r)

yl <- load_tbl("ratings_yearly")[, .(player_id, year, rating = undo(as.numeric(rating), year))]
setkey(yl, player_id, year)
en <- yl[, .(first_year = year[1], entry_rating = rating[1]), by = player_id]
p <- active_panel()[!is.na(birth_year) & year >= 2005 & federation %in% feds & sex %in% c("M", "F"),
                    .(player_id, federation, birth_year, year, age, rating = undo(as.numeric(rating), year))]
p <- merge(p, en, by = "player_id")
p[, country := factor(fed_label(federation), levels = fed_label(feds))]
setkey(p, player_id, year)

# A. Mean Elo at the same age, by birth decade ---------------------------------------------------
# Ages 58-62: born 1945-49 (lists 2005-2011) against born 15 years later, 1960-64 (lists 2020-2026). Only
# birth year x age cells seen in both windows are used, so the two groups have the same ages.
lv <- p[between(age, 58, 62)]
lv[, coh := fcase(between(birth_year, 1945, 1949), "early", between(birth_year, 1960, 1964), "late")]
lv <- lv[(coh == "early" & between(year, 2005, 2011)) | (coh == "late" & between(year, 2020, 2026))]
top_n <- 10
defs <- list(`All players` = quote(rep(TRUE, .N)), `Listed by 2005` = quote(first_year <= 2005),
             `Entered at 2000+` = quote(entry_rating >= 2000), `Rated 2000+ that year` = quote(rating >= 2000),
             `Rated 2200+ that year` = quote(rating >= 2200))
A <- rbindlist(lapply(names(defs), function(k) lv[eval(defs[[k]], lv), .(player_id, country, coh, rating, def = k)]))
# Top 10 of each country, birth year and age: a fixed number of players, whatever enters below them.
lv[, rk := frank(-rating, ties.method = "first"), by = .(country, birth_year, age)]
A <- rbind(A, lv[rk <= top_n, .(player_id, country, coh, rating, def = sprintf("Top %d per birth year", top_n))])
lev_def <- c(names(defs)[1:3], sprintf("Top %d per birth year", top_n), names(defs)[4:5])
# Cluster (player) standard error of each mean
mse <- function(x, id) { e <- rowsum(x - mean(x), id)[, 1]; sqrt(sum(e^2)) / length(x) }
As <- A[, .(n = .N, players = uniqueN(player_id), mean = mean(rating), se = mse(rating, player_id)), by = .(country, def, coh)]
Aw <- dcast(As, country + def ~ coh, value.var = c("n", "players", "mean", "se"))
Aw[, `:=`(gap = mean_late - mean_early, gap_se = sqrt(se_late^2 + se_early^2), def = factor(def, levels = lev_def))]
fwrite(Aw[order(def, country)], "intermediate/reves_selection_levels.csv")

# Annual changes ------------------------------------------------------------------------------------
p[, `:=`(prev = shift(rating), py = shift(year), prev2 = shift(rating, 2), py2 = shift(year, 2)), by = player_id]
d <- p[!is.na(prev) & py == year - 1][, `:=`(age0 = year - 1 - birth_year, change = rating - prev)]
d <- d[between(age0, 40, 89)]
sdef <- list(`No threshold` = quote(rep(TRUE, .N)), `Entered at 2000+` = quote(entry_rating >= 2000),
             `Rated 2000+` = quote(prev >= 2000), `Rated 2200+` = quote(prev >= 2200))

# B. Composition: slope per decade of birth at the same age (age dummies), ages 60-74 ----------------
d[, `:=`(late_entry = 100 * (first_year - birth_year >= 55), newcomer = 100 * (year - 1 - first_year < 5))]
vars <- c(prev = "Rating (Elo)", late_entry = "First listed at 55+ (% points)", newcomer = "Listed < 5 years (% points)")
B <- rbindlist(lapply(names(sdef), function(k) { x <- d[eval(sdef[[k]], d)][between(age0, 60, 74)]
  rbindlist(lapply(names(vars), function(v) x[, { z <- (birth_year - 1950) / 10; zr <- z - ave(z, age0); yr <- get(v) - ave(get(v), age0)
    b <- sum(zr * yr) / sum(zr^2); e <- rowsum(zr * (yr - b * zr), player_id)[, 1]
    .(n = .N, players = uniqueN(player_id), slope = b, se = sqrt(sum(e^2)) / sum(zr^2)) }, by = country][, `:=`(def = k, var = vars[[v]])])) }))
B[, `:=`(def = factor(def, levels = names(sdef)), var = factor(var, levels = vars))]
fwrite(B, "intermediate/reves_selection_composition.csv")

# C. Regression to the mean ---------------------------------------------------------------------------
d3 <- d[!is.na(prev2) & py2 == year - 2]          # three consecutive lists, so all rules use the same pool
rules <- list(`Earlier list` = function(x, k) x$prev >= k, `One list before that` = function(x, k) x$prev2 >= k,
              `Both lists` = function(x, k) x$prev >= k & x$rating >= k)
Cc <- rbindlist(lapply(c(2000, 2200), function(thr) rbindlist(lapply(names(rules), function(k)
  d3[rules[[k]](d3, thr), .(n = .N, mean = mean(change), se = mse(change, player_id)),
     by = .(country, band = cut(age0, c(39, 49, 59, 69, 89), labels = c("40-49", "50-59", "60-69", "70+")))][, `:=`(rule = k, threshold = paste0("Threshold ", thr))]))))
Cc[, rule := factor(rule, levels = names(rules))]
fwrite(Cc[order(threshold, country, band, rule)], "intermediate/reves_selection_rtm.csv")

# Plot --------------------------------------------------------------------------------------------------
gA <- ggplot(Aw[n_early >= 30 & n_late >= 30], aes(gap, def)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = gap - 1.96 * gap_se, xmax = gap + 1.96 * gap_se), colour = "#3B6FB6", size = 0.35) +
  facet_wrap(~country, nrow = 1) + scale_y_discrete(limits = rev(lev_def)) +
  labs(title = "A. Mean Elo at 58-62: born 1960-64 minus born 1945-49, by who is counted", x = "Elo", y = NULL)
gB <- ggplot(B, aes(slope, country, colour = def)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = slope - 1.96 * se, xmax = slope + 1.96 * se), position = position_dodge(width = 0.65), size = 0.25) +
  facet_wrap(~var, nrow = 1, scales = "free_x") + scale_y_discrete(limits = rev) +
  scale_colour_manual(values = setNames(c("grey35", "#E8A33D", "#3B6FB6", "#C4453C"), names(sdef)), name = NULL) +
  labs(title = "B. How much the players themselves change per decade of birth, at the same age (60-74)", x = "Change per decade of birth", y = NULL) +
  theme(legend.position = "right")
gC <- ggplot(Cc[n >= 50], aes(band, mean, colour = rule)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), position = position_dodge(width = 0.6), size = 0.25) +
  facet_grid(threshold ~ country) + scale_colour_manual(values = c("#3B6FB6", "#2A9D8F", "#C4453C"), name = "Threshold applied to") +
  labs(title = "C. Mean annual change by where the threshold is applied", x = "Age", y = "Elo per year") + theme(legend.position = "right")
g <- gA / gB / gC + plot_layout(heights = c(1, 1, 1.5)) +
  plot_annotation(title = "Which sample keeps changing selection out of the cohort comparison?",
    subtitle = "Active players, January lists 2005-2026, 2024 reform boost undone. Bars: 95% CI, clustered by player. Cells with few observations (A: < 30, C: < 50) dropped.",
    theme = theme(plot.title = element_text(face = "bold", size = 15)))
save_plot(g, "reves_selection.png", w = 16, h = 13)
print(dcast(Aw, def ~ country, value.var = "gap"), digits = 3); print(dcast(Aw, def ~ country, value.var = "n_early"))
print(dcast(B, var + def ~ country, value.var = "slope"), digits = 3)
print(dcast(Cc, threshold + band + rule ~ country, value.var = "mean"), digits = 3)
