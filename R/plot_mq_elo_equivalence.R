# Ratings that stand for the same quality of play, 1995-2026 (docs/S4_move_quality.html, section 11.4).
# Usage: Rscript R/plot_mq_elo_equivalence.R [en|es]          after R/mq_elo_equivalence.R ROOT main
# en: for S4, which has the title and the notes in the page. es: a figure that stands alone, in Spanish.
# Reads intermediate/mq_elo_equivalence.csv; writes plots/mq_elo_equivalence.png (en) or plots/mq_elo_equivalence_es.png (es)
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
es <- identical(commandArgs(TRUE)[1], "es"); blue <- "#3B6FB6"; orange <- "#C9720B"
r <- fread("intermediate/mq_elo_equivalence.csv")[elo_start %in% seq(2000, 2600, 200)]
end <- r[year == max(year)]; start <- unique(r[, .(elo_start)])
pub <- r[year >= 2024 & elo < 2000]; pend <- pub[year == max(year)]
p <- ggplot(r, aes(year, group = elo_start)) +
  geom_segment(data = start, aes(x = 1995, xend = 2026, y = elo_start, yend = elo_start), colour = "grey70", linewidth = 0.4, linetype = "22") +
  geom_ribbon(aes(ymin = low, ymax = high), fill = blue, alpha = 0.16) +
  geom_point(aes(y = elo_year), colour = blue, size = 1.1, alpha = 0.55) +
  geom_line(aes(y = elo), colour = blue, linewidth = 1) +
  geom_line(data = pub, aes(y = elo_published), colour = orange, linewidth = 1) +
  geom_text(data = start, aes(x = 1994.6, y = elo_start, label = elo_start), hjust = 1, size = 3.9, fontface = "bold", colour = "grey20") +
  geom_text(data = end, aes(x = 2026.4, y = elo, label = round(elo)), hjust = 0, size = 3.9, fontface = "bold", colour = "grey20") +
  geom_text(data = pend, aes(x = 2026.4, y = pmax(elo_published, elo + 42), label = sprintf(if (es) "%.0f publicado" else "%.0f published", elo_published)), hjust = 0, size = 3.3, colour = "grey30") +
  scale_x_continuous(breaks = c(1995, 2000, 2005, 2010, 2015, 2020, 2026), limits = c(1993, 2031)) + scale_y_continuous(breaks = seq(1600, 2600, 200), minor_breaks = NULL) +
  (if (es) labs(title = "El mismo nivel de juego recibe cada vez menos Elo",
       subtitle = "Cada línea azul une los Elo cuyos jugadores pierden lo mismo por jugada, según el motor, cuando\njuegan contra un rival de su mismo Elo. Punteado: el Elo de 1995, si la escala no hubiera cambiado.",
       x = NULL, y = "Elo", caption = "2,9 millones de partidas clásicas, jugadores de 25 a 90 años (edad controlada). Puntos: cada año por separado. Banda: intervalo del 95 %.\nStockfish, 1.000 nodos por posición. Azul: escala anterior a la reforma de la FIDE de marzo de 2024, que subió los Elo menores de 2000.\nNaranja: ese mismo nivel en el Elo publicado tras la reforma.") else labs(x = NULL, y = "Elo")) +
  theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), panel.grid.major.y = element_line(colour = "grey93"), plot.title = element_text(face = "bold"),
        plot.title.position = "plot", plot.caption.position = "plot", plot.caption = element_text(hjust = 0, colour = "grey40", size = 8.5), plot.subtitle = element_text(colour = "grey30", size = 10.5), plot.margin = margin(10, 10, 8, 10))
ggsave(if (es) "plots/mq_elo_equivalence_es.png" else "plots/mq_elo_equivalence.png", p, width = 8.6, height = if (es) 6.4 else 5.2, dpi = 200, bg = "white", device = ragg::agg_png)
