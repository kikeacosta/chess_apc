# Decline with age measured by the engine and by the rating of the same players (docs/S4_move_quality.html).
# Usage: Rscript R/plot_mq_age.R          after R/mq_panel_age.R
# Reads intermediate/mq_age_decline.csv, intermediate/mq_age_curve.csv; writes plots/mq_age.png
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
who <- c("Engine", "Rating"); ink <- c(Engine = "#3B6FB6", Rating = "#E8A33D")
d <- fread("intermediate/mq_age_decline.csv")[measure %in% c("Engine: main", "Rating: main") & band != "60s minus 40s"]
d[, `:=`(who = factor(sub(":.*", "", measure), who), band = factor(band, c("40s", "50s", "60s", "70+")))]
z <- fread("intermediate/mq_age_curve.csv")[, who := factor(measure, who)][age <= 80]
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 11.5, face = "bold"), legend.position = "top",
                                            legend.justification = "left", axis.title = element_text(colour = "grey30"), plot.margin = margin(6, 14, 6, 6))
pos <- position_dodge(width = 0.35); neg <- function(x) sub("-", "\u2212", x)
A <- ggplot(d, aes(band, decline, colour = who, shape = who)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_linerange(aes(ymin = low, ymax = high), position = pos, linewidth = 0.9) + geom_point(position = pos, size = 3) +
  geom_text(aes(label = neg(sprintf("%.1f", decline)), hjust = ifelse(who == "Engine", 1.35, -0.35)), position = pos, colour = "grey25", size = 3.1, show.legend = FALSE) +
  scale_y_continuous(labels = neg) +
  labs(title = "A. Yearly change at each age", x = "Age", y = "Elo a year, relative to ages 25\u201339")
B <- ggplot(z, aes(age, change, colour = who)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_ribbon(aes(ymin = change - 1.96 * se, ymax = change + 1.96 * se, fill = who), alpha = 0.16, colour = NA) + geom_line(aes(linetype = who), linewidth = 1) +
  scale_y_continuous(labels = neg) +
  labs(title = "B. Accumulated change since age 40", x = "Age", y = "Elo, relative to ages 25\u201339")
both <- list(scale_colour_manual(values = ink, name = NULL, aesthetics = c("colour", "fill")), th)
sh <- scale_shape_manual(values = c(Engine = 16, Rating = 17), name = NULL); lt <- scale_linetype_manual(values = c(Engine = "solid", Rating = "22"), name = NULL)
ggsave("plots/mq_age.png", (A + both + sh) + (B + both + lt) + plot_layout(widths = c(1.05, 1)), width = 9.5, height = 4.4, dpi = 200, bg = "white", device = ragg::agg_png)
