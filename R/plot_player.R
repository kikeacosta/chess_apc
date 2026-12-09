# Descriptive profile of one player.
# Usage: Rscript R/plot_player.R <fide_id>      e.g. Rscript R/plot_player.R 32075634
source("R/plot_common.R")
pid <- commandArgs(TRUE)[1]; if (is.na(pid)) pid <- "32075634"

pl <- load_tbl("players")[player_id == pid]
if (!nrow(pl)) stop("player_id not found: ", pid)
allobs <- load_tbl("ratings_all_lists")[player_id == pid]
panel <- active_panel()
me <- panel[player_id == pid]

# Catalan Elo, if this player is linked.
cat_obs <- load_tbl("catalan_ratings_all_lists")[fide_id == pl$fide_id & !is.na(fide_id)]

title <- sprintf("%s  (FIDE %s)", pl$name, pid)
sub <- sprintf("%s | born %s | %s%s | peak %d (%d)", pl$federation,
               ifelse(is.na(pl$birth_date), pl$birth_year, format(pl$birth_date)),
               ifelse(pl$sex == "F", "woman", "man"),
               ifelse(is.na(pl$title), "", paste0(" | title ", pl$title)), pl$peak_rating, pl$peak_year)

# 1. Elo trajectory: FIDE (all lists used) + Catalan.
traj <- rbind(allobs[, .(date = list_date, rating, scale = "FIDE", inactive)],
              cat_obs[, .(date = list_date, rating, scale = "Catalan (FCE)", inactive = FALSE)])
p1 <- ggplot(traj, aes(date, rating, colour = scale)) +
  geom_line(linewidth = 0.7) +
  geom_point(data = traj[scale == "FIDE"], aes(shape = inactive), size = 1.8) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c("active", "inactive"), name = NULL) +
  scale_colour_manual(values = c(FIDE = "#3B6FB6", `Catalan (FCE)` = "#C0392B"), name = NULL) +
  labs(title = "Elo over time", x = NULL, y = "Elo")

# 2. Percentile among active players: world and own federation, same year.
pct <- panel[year %in% me$year, .(world = mean(rating <= me[.BY, on = "year", rating]),
                                 fed = mean(rating[federation == pl$federation] <= me[.BY, on = "year", rating])),
             by = year]
pct <- melt(pct, id.vars = "year", variable.name = "ref", value.name = "pct")
p2 <- ggplot(pct, aes(year, pct, colour = ref)) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  scale_colour_manual(values = c(world = "#3B6FB6", fed = "#E3A33B"),
                      labels = c(world = "World", fed = pl$federation), name = NULL) +
  labs(title = "Percentile among active players", x = NULL, y = "Percentile")

# 3. Elo by age vs. all active players of the same sex (median and 10-90% band).
ref <- panel[sex == pl$sex & between(age, 5, 90),
             .(q10 = as.numeric(quantile(rating, .1)), q50 = as.numeric(median(rating)), q90 = as.numeric(quantile(rating, .9))), by = age]
p3 <- ggplot() +
  geom_ribbon(data = ref, aes(age, ymin = q10, ymax = q90), fill = "grey85") +
  geom_line(data = ref, aes(age, q50), colour = "grey45", linetype = 2) +
  geom_line(data = me, aes(age, rating), colour = "#3B6FB6", linewidth = 0.9) +
  geom_point(data = me, aes(age, rating), colour = "#3B6FB6", size = 1.5) +
  labs(title = "Elo by age vs. all active players", subtitle = "Grey: 10-90% band, dashed: median (same sex, all years)",
       x = "Age", y = "Elo")

# 4. Latest year: where the player sits in the world and federation distribution.
ly <- max(me$year); my <- me[year == ly, rating]
dist <- panel[year == ly][, grp := "World"]
dist <- rbind(dist, panel[year == ly & federation == pl$federation][, grp := pl$federation])
p4 <- ggplot(dist, aes(rating, fill = grp)) +
  geom_density(alpha = 0.45, colour = NA) +
  geom_vline(xintercept = my, colour = "#C0392B", linewidth = 0.9) +
  annotate("label", x = my, y = Inf, vjust = 1.3, label = my, colour = "#C0392B", size = 3) +
  scale_fill_manual(values = setNames(c("#3B6FB6", "#E3A33B"), c("World", pl$federation)), name = NULL) +
  labs(title = sprintf("Position in %d distribution", ly), x = "Elo", y = "Density")

# 5. Year-over-year change in FIDE Elo (first list of each year).
chg <- allobs[order(list_date)][!duplicated(year(list_date)), .(year = year(list_date), rating)]
chg <- chg[, .(year, delta = rating - shift(rating))][!is.na(delta)]
p5 <- ggplot(chg, aes(year, delta, fill = delta > 0)) + geom_col() + geom_hline(yintercept = 0) +
  scale_fill_manual(values = c(`TRUE` = "#2E8B57", `FALSE` = "#C0392B"), guide = "none") +
  labs(title = "Year-over-year Elo change (FIDE)", x = NULL, y = "Elo change")

p <- (p1 | p2) / (p3 | p4) / p5 + plot_layout(heights = c(1, 1, 0.6)) +
  plot_annotation(title = title, subtitle = sub,
                  theme = theme(plot.title = element_text(face = "bold", size = 16)))
save_plot(p, sprintf("player_%s.png", pid), w = 12, h = 12)
