# Age distribution (proportions) of active FIDE-rated players, one line per year,
# lighter for early years and darker for recent ones. Panels: All, Women, Men; within
# each panel every year's line sums to 100% (players with known birth year).
# Output: plots/age_lines.png (+ intermediate/age_lines.csv)
# Years with fewer than min_n players in a panel are left out of that panel (too noisy).
# Usage: Rscript R/plot_age_lines.R [from = 1980] [to = 2025] [min_n = 100]
source("R/plot_common.R")
a <- as.integer(commandArgs(TRUE))
from  <- if (length(a) >= 1) a[1] else 1980L
to    <- if (length(a) >= 2) a[2] else 2025L
min_n <- if (length(a) >= 3) a[3] else 100L

d <- active_panel()[between(year, from, to) & !is.na(age) & between(age, 0, 99)]
groups <- c(all = "All", F = "Women", M = "Men")
dist <- rbindlist(lapply(names(groups), function(s) {
  x <- if (s == "all") d else d[sex == s]
  n <- x[, .N, by = .(year, age)]
  n <- n[CJ(year = unique(n$year), age = 0:99), on = .(year, age)][is.na(N), N := 0L]   # empty ages = 0
  n[, tot := sum(N), by = year][tot >= min_n][, `:=`(share = N / tot, group = groups[[s]])][]
}))
dist[, group := factor(group, levels = groups)]
setorder(dist, group, year, age)
fwrite(dist, "intermediate/age_lines.csv")

p <- ggplot(dist, aes(age, share, colour = year, group = year)) +
  geom_line(linewidth = 0.35, alpha = 0.85) +
  facet_wrap(~group, ncol = 3) +
  scale_colour_gradient(low = "#D6E4F0", high = "#08142E", breaks = seq(1970, 2025, 10),
                        name = "Year", guide = guide_colourbar(barwidth = unit(12, "cm"), title.vjust = 0.8)) +
  scale_x_continuous(breaks = seq(0, 90, 10), limits = c(0, 95)) +
  scale_y_continuous(breaks = seq(0, 0.2, 0.02), labels = percent_format(accuracy = 1)) +
  labs(title = sprintf("Age distribution of active FIDE-rated players, %d-%d", from, to),
       x = "Age", y = "Share of active players") +
  theme(strip.text = element_text(face = "bold", size = 12))
save_plot(p, "age_lines.png", w = 14, h = 5.5)
