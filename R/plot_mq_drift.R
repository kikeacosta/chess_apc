# Strength behind a fixed Elo rating, by year, measured by the engine (docs/S4_move_quality.html).
# Usage: Rscript R/plot_mq_drift.R          after R/mq_panel_drift.R
# Reads intermediate/mq_drift_years.csv, intermediate/mq_drift.csv; writes plots/mq_drift.png
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ink <- "#3B6FB6"; neg <- function(x) sub("-", "\u2212", x)
y <- fread("intermediate/mq_drift_years.csv")
r <- fread("intermediate/mq_drift.csv")[, e := 1.96 * pmax(se, se_years)]
lab <- c("Main" = "Everyone", "Elo 0-1999" = "Elo under 2000", "Elo 2000-2199" = "Elo 2000\u20132199", "Elo 2200-2399" = "Elo 2200\u20132399", "Elo 2400-2999" = "Elo 2400 or more",
         "Both players aged 25 to 39" = "Both players aged 25\u201339", "Moves 31-100 only" = "Moves 31\u2013100 only", "Games at both budgets: 25,000 nodes" = "25,000 nodes, 37,002 games")
r <- r[measure %in% names(lab)][, who := factor(lab[measure], rev(lab))]
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 11.5, face = "bold"), plot.title.position = "plot",
                                            axis.title = element_text(colour = "grey30"), plot.margin = margin(6, 14, 6, 6))
A <- ggplot(y, aes(year, elo)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) + geom_line(colour = ink, linewidth = 1) +
  geom_linerange(aes(ymin = elo - 1.96 * se, ymax = elo + 1.96 * se), colour = ink, linewidth = 0.8) + geom_point(colour = ink, size = 2.4) +
  scale_x_continuous(breaks = seq(2012, 2026, 2)) + labs(title = "A. Strength of play at the same Elo", x = NULL, y = "Elo, relative to 2012") + th
B <- ggplot(r, aes(drift_decade, who)) + geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_linerange(aes(xmin = drift_decade - e, xmax = drift_decade + e), colour = ink, linewidth = 0.9) + geom_point(colour = ink, size = 2.8) +
  geom_text(aes(x = drift_decade + e, label = sprintf("%.0f", drift_decade)), hjust = -0.35, colour = "grey25", size = 3.1) +
  scale_x_continuous(limits = c(0, 250)) + labs(title = "B. Rise per decade, by group and check", x = "Elo per decade", y = NULL) + th + theme(panel.grid.major.y = element_blank())
ggsave("plots/mq_drift.png", A + B + plot_layout(widths = c(1, 1)), width = 9.5, height = 4, dpi = 200, bg = "white", device = ragg::agg_png)
