# Distribution of active years per player (all players in the database).
# Active year = player appears active in that year's first FIDE list.
source("R/plot_common.R")

d <- active_panel()
per <- d[, .(active_years = uniqueN(year), first = min(year), last = max(year)), by = .(player_id, sex)]
per[, span := last - first + 1L]
# Players still active in 2026 are right-censored: their careers continue.
per[, status := fifelse(last == max(d$year), "Still active (censored)", "Career ended")]
fwrite(per[, .N, by = .(active_years, status)][order(active_years)], "intermediate/active_years_counts.csv")

lab <- sprintf("%s players | median %d active years | mean %.1f",
               comma(nrow(per)), as.integer(median(per$active_years)), mean(per$active_years))

p1 <- ggplot(per, aes(active_years, fill = status)) +
  geom_bar(width = 0.85) +
  scale_fill_manual(values = c("Career ended" = "#3B6FB6", "Still active (censored)" = "#E3A33B"), name = NULL) +
  scale_y_continuous(labels = comma) +
  coord_cartesian(xlim = c(0.5, 45)) +
  labs(title = "Number of active years per player", subtitle = lab, x = "Active years (count of yearly lists)", y = "Players")

p2 <- ggplot(per, aes(active_years, colour = sex)) +
  stat_ecdf(linewidth = 0.8) +
  scale_colour_manual(values = c(M = "#3B6FB6", F = "#C4456B"), labels = c(F = "Women", M = "Men"), name = NULL) +
  scale_x_log10(breaks = c(1, 2, 3, 5, 10, 20, 40)) +
  scale_y_continuous(labels = percent) +
  labs(title = "Cumulative share by sex", x = "Active years (log scale)", y = "Share of players")

p3 <- ggplot(per[status == "Career ended"], aes(span, active_years)) +
  geom_bin2d(binwidth = 1) +
  scale_fill_viridis_c(trans = "log10", labels = comma, name = "Players") +
  geom_abline(linetype = 2, colour = "grey40") +
  labs(title = "Active years vs career span (ended careers)", x = "Span: last - first year + 1", y = "Active years")

save_plot(p1 / (p2 | p3) + plot_layout(heights = c(1.1, 1)), "active_years.png", w = 11, h = 9)
