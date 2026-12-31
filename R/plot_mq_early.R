# Drift of the Elo scale 1995-2026 in each database, and decline with age in three sets of games (docs/S4_move_quality.html, section 11).
# Usage: Rscript R/plot_mq_early.R          after R/mq_lumbra_review_2015.R ROOT save and save2
# Reads intermediate/mq_2015_years.csv, intermediate/mq_2015_decline.csv; writes plots/mq_early.png
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ink <- c(Engine = "#3B6FB6", Rating = "#E8A33D"); neg <- function(x) sub("-", "\u2212", x)
sets <- c("Lumbra, 1995-2014", "Lumbra, 2015-2025", "TWIC, 2012-2026"); lab <- gsub("-", "\u2013", sets)
y <- fread("intermediate/mq_2015_years.csv")
y[, twic := twic - mean(twic[year %in% 2012:2014]) + mean(lumbra[year %in% 2012:2014])]     # each database on its own; TWIC placed on the level of Lumbra in 2012-2014
y <- melt(y[, .(year, Lumbra = lumbra, TWIC = twic)], id.vars = "year", variable.name = "src", value.name = "elo")[!is.na(elo)]
d <- fread("intermediate/mq_2015_decline.csv")[games %in% sets & measure %in% names(ink) & band != "60s minus 40s"]
d[, `:=`(band = factor(band, c("40s", "50s", "60s", "70+")), src = factor(games, sets, lab), what = factor(fifelse(measure == "Engine", "Quality of the moves", "Rating"), c("Quality of the moves", "Rating")))]
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 11.5, face = "bold"), plot.title.position = "plot", legend.position = "bottom",
                                            axis.title = element_text(colour = "grey30"), strip.text = element_text(hjust = 0, colour = "grey25"), plot.margin = margin(6, 14, 6, 6))
A <- ggplot(y, aes(year, elo, group = src)) + annotate("rect", xmin = 2011.5, xmax = 2014.5, ymin = -Inf, ymax = Inf, fill = "grey93") + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  annotate("text", x = 2013, y = 10, label = "set\nequal", size = 2.9, colour = "grey35", lineheight = 0.9, vjust = 0) +
  geom_line(aes(linetype = src), colour = ink[[1]], linewidth = 0.9) + geom_point(aes(shape = src), colour = ink[[1]], fill = "white", size = 2, stroke = 0.9) +
  annotate("text", x = 2020.5, y = 222, label = "Lumbra", size = 3.4, colour = "grey20", hjust = 1) + annotate("text", x = 2023, y = 158, label = "TWIC", size = 3.4, colour = "grey20", hjust = 0) +
  scale_shape_manual(values = c(21, 16), guide = "none") + scale_linetype_manual(values = c("solid", "22"), guide = "none") +
  scale_x_continuous(breaks = seq(1995, 2025, 5)) + scale_y_continuous(labels = neg) + labs(title = "A. Strength of play at the same Elo", x = NULL, y = "Elo, relative to 1995") + th
pos <- position_dodge(width = 0.65)
B <- ggplot(d, aes(band, decline, colour = measure, shape = src, group = src)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_linerange(aes(ymin = low, ymax = high), position = pos, linewidth = 0.8) + geom_point(position = pos, size = 2.4, fill = "white", stroke = 0.9) + facet_wrap(~what) +
  scale_colour_manual(values = ink, guide = "none") + scale_shape_manual(values = c(21, 24, 16), name = NULL) + guides(shape = guide_legend(override.aes = list(colour = "grey30"))) + scale_y_continuous(labels = neg) +
  labs(title = "B. Yearly change with age, three sets of games", x = "Age", y = "Elo a year, relative to ages 25\u201339") + th
ggsave("plots/mq_early.png", A + B + plot_layout(widths = c(1, 1.3)), width = 10, height = 4.3, dpi = 200, bg = "white", device = ragg::agg_png)
