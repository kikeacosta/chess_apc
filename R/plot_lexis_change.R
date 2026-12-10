# Lexis surface of change in the number of active players, by single-year age and year,
# for all players, women and men side by side.
# Analogue of a mortality-improvement surface, with player counts instead of death rates:
#   r(a, t) = 100 * log( N(a, t) / N(a, t-1) )   ~ annual % growth of players aged a.
# Counts are smoothed over ages (centred moving average, width `k`) to tame noise,
# and cells with fewer than `min_n` smoothed players in either year are blanked.
# Red vertical bands are list artefacts: 2002 (Jan list limited to Elo 2000+),
# 2009 (drop in active flags), 2022 (COVID-19 inactivity).
# Output: plots/lexis_change.png (+ intermediate/lexis_change_<all|F|M>.csv)
# Usage: Rscript R/plot_lexis_change.R [k = 3] [min_n = 20]
source("R/plot_common.R")
a <- positional_args()
k <- if (length(a) >= 1) as.integer(a[1]) else 3L
min_n <- if (length(a) >= 2) as.integer(a[2]) else 20L
cap <- 40   # colour scale limits (+/- %); values beyond are squished

panel <- active_panel()[!is.na(age) & between(age, 0, 99) & rating >= floor_elo]
years <- min(panel$year):max(panel$year); ages <- 0:99
groups <- c(all = "All", F = "Women", M = "Men")

lexis_change <- function(s) {
  d <- if (s == "all") panel else panel[sex == s]
  lex <- d[, .N, by = .(year, age)][CJ(year = years, age = ages), on = .(year, age)]
  lex[is.na(N), N := 0L]
  setorder(lex, year, age)
  lex[, Ns := frollmean(N, k, align = "center"), by = year]
  lex[is.na(Ns), Ns := N]
  setorder(lex, age, year)
  lex[, Ns_prev := shift(Ns), by = age]
  lex[, r := fifelse(Ns >= min_n & Ns_prev >= min_n, 100 * log(Ns / Ns_prev), NA_real_)]
  chg <- lex[!is.na(r)]
  fwrite(dcast(chg, age ~ year, value.var = "r"), sprintf("intermediate/lexis_change%s_%s.csv", floor_tag, s))
  chg
}

change_plot <- function(chg, title) {
  ggplot(chg, aes(year, age, fill = r)) +
    geom_raster() +
    scale_fill_gradientn(colours = c("#67001F", "#D6604D", "#F7F7F7", "#4393C3", "#053061"),
                         limits = c(-cap, cap), oob = squish, breaks = seq(-cap, cap, 5),
                         labels = function(x) paste0(ifelse(x > 0, "+", ""), x, "%"),
                         name = "Annual change in players",
                         guide = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
    lexis_cohort_layers(years, ages) +
    scale_x_continuous(breaks = seq(1970, 2025, 10)) +
    scale_y_continuous(breaks = seq(0, 100, 10)) +
    labs(title = title, x = "Year", y = "Age") +
    theme(legend.key.width = unit(4.5, "cm"), plot.margin = margin(10, 40, 10, 10),
          plot.title = element_text(face = "bold", margin = margin(b = 30)), panel.grid = element_blank(),
          panel.background = element_rect(fill = "grey92", colour = NA))
}

p <- wrap_plots(lapply(names(groups), function(s) change_plot(lexis_change(s), groups[[s]])), nrow = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(title = paste0("Change in active FIDE-rated players by age and year", floor_label),
                  theme = theme(plot.title = element_text(face = "bold", size = 18), legend.position = "bottom"))
save_plot(p, paste0("lexis_change", floor_tag, ".png"), w = 21, h = 10.5)
