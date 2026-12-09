# Ridge plot: distribution of FIDE standard Elo among active players in selected years.
# Usage: Rscript R/plot_elo_ridges.R [year1 year2 ...]
source("R/plot_common.R")
suppressPackageStartupMessages(library(ggridges))

args <- as.integer(commandArgs(TRUE))
years <- if (length(args)) args else c(1971, 1980, 1990, 2000, 2005, 2010, 2015, 2020, 2024, 2026)

d <- active_panel()[year %in% years]
n_lab <- d[, .(n = .N, med = median(rating)), by = year]

p <- ggplot(d, aes(x = rating, y = factor(year, levels = rev(sort(years))))) +
  geom_density_ridges_gradient(aes(fill = after_stat(x)),
                      scale = 2.2, rel_min_height = 0.005, linewidth = 0.3,
                      quantile_lines = TRUE, quantiles = 2) +
  scale_fill_viridis_c(option = "mako", direction = -1, guide = "none") +
  geom_text(data = n_lab, aes(x = 2900, y = factor(year), label = sprintf("n = %s", comma(n))),
            inherit.aes = FALSE, hjust = 1, vjust = -0.6, size = 3, colour = "grey30") +
  scale_x_continuous(limits = c(1000, 2900), breaks = seq(1000, 2800, 200)) +
  labs(title = "Distribution of FIDE standard Elo, active players",
       subtitle = "First rating list of each year; line = median.
Left edges reflect FIDE's rating floor of the time (2200 in the 1970s, 1000 since 2012, 1400 since 2024).",
       x = "Elo", y = NULL)
save_plot(p, "elo_ridges.png", w = 9, h = 7)
