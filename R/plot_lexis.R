# Lexis surface: number of active FIDE-rated players by single-year age and period,
# for all players, women and men side by side (shared colour scale).
# Age = list year - birth year (age reached during the year). Diagonals = birth cohorts.
# Output: plots/lexis.png, plus age x year count matrices intermediate/lexis_counts_<all|F|M>.csv
# Usage: Rscript R/plot_lexis.R
source("R/plot_common.R")

panel <- active_panel()[!is.na(age) & between(age, 0, 99) & rating >= floor_elo]
years <- min(panel$year):max(panel$year); ages <- 0:99
groups <- c(all = "All", F = "Women", M = "Men")

lexis_counts <- function(s) {
  d <- if (s == "all") panel else panel[sex == s]
  lex <- d[, .N, by = .(year, age)][CJ(year = years, age = ages), on = .(year, age)]
  lex[is.na(N), N := 0L]   # complete grid (0 = empty cell)
  fwrite(dcast(lex, age ~ year, value.var = "N", fill = 0), sprintf("intermediate/lexis_counts%s_%s.csv", floor_tag, s))
  lex
}

lexis_plot <- function(lex, title, limits) {
  ggplot(lex, aes(year, age, fill = N)) +
    geom_raster(data = function(x) x[N > 0]) +
    scale_fill_viridis_c(option = "inferno", trans = "log10", labels = comma, name = "Active players",
                         limits = limits, breaks = c(1, 3, 10, 30, 100, 300, 1000, 3000, 10000, 30000)) +
    geom_contour(aes(z = log10(pmax(N, 0.5))), breaks = 1:4, colour = "white", linewidth = 0.25, alpha = 0.7) +
    lexis_cohort_layers(years, ages) +
    scale_x_continuous(breaks = seq(1970, 2025, 10)) +
    scale_y_continuous(breaks = seq(0, 100, 10)) +
    labs(title = title, x = "Year", y = "Age") +
    theme(legend.key.width = unit(4, "cm"), plot.margin = margin(10, 40, 10, 10),
          plot.title = element_text(face = "bold", margin = margin(b = 30)),
          panel.grid = element_blank())
}

lex <- lapply(names(groups), lexis_counts); names(lex) <- names(groups)
lim <- c(1, max(sapply(lex, function(x) max(x$N))))
p <- wrap_plots(lapply(names(groups), function(s) lexis_plot(lex[[s]], groups[[s]], lim)), nrow = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(title = paste0("Lexis surface of active FIDE-rated players", floor_label),
                  theme = theme(plot.title = element_text(face = "bold", size = 18), legend.position = "bottom"))
save_plot(p, paste0("lexis", floor_tag, ".png"), w = 21, h = 10.5)
