# Lexis surfaces of average Elo for all players, women and men (columns):
#   top row    = mean FIDE Elo of active players in each single-year age x year cell
#   bottom row = its annual change at the same age: mean(a, t) - mean(a, t-1), in Elo points
# Cells with fewer than `min_n` players (in either year, for the change) are blank.
# Rating floors shape the means: 2200 in the 1970s, lowered step by step to 1000 (2012),
# raised to 1400 in 2024 together with an upward adjustment of low ratings (blue 2025 column).
# Output: plots/lexis_elo.png (+ intermediate/lexis_elo_<all|F|M>.csv)
# Usage: Rscript R/plot_lexis_elo.R [min_n = 20]
source("R/plot_common.R")
a <- positional_args()
min_n <- if (length(a) >= 1) as.integer(a[1]) else 20L
cap <- if (floor_elo > 0) 40 else 100   # change colour limits (+/- Elo points); beyond is squished

panel <- active_panel()[!is.na(age) & between(age, 0, 99) & rating >= floor_elo]
years <- min(panel$year):max(panel$year); ages <- 0:99
groups <- c(all = "All", F = "Women", M = "Men")

cells <- function(s) {
  d <- if (s == "all") panel else panel[sex == s]
  cell <- d[, .(n = .N, mean_elo = mean(rating)), by = .(year, age)]
  cell <- cell[CJ(year = years, age = ages), on = .(year, age)][is.na(n), n := 0L]
  setorder(cell, age, year)
  cell[, `:=`(prev_mean = shift(mean_elo), prev_n = shift(n)), by = age]
  cell[, change := fifelse(n >= min_n & prev_n >= min_n, mean_elo - prev_mean, NA_real_)]
  cell[n < min_n, mean_elo := NA]
  fwrite(cell[, .(year, age, n, mean_elo, change)], sprintf("intermediate/lexis_elo%s_%s.csv", floor_tag, s))
  cell
}

base <- function(title) list(
  scale_x_continuous(breaks = seq(1970, 2025, 10)), scale_y_continuous(breaks = seq(0, 100, 10)),
  labs(title = title, x = "Year", y = "Age"),
  theme(plot.margin = margin(10, 40, 10, 10), panel.grid = element_blank(),
        plot.title = element_text(face = "bold", margin = margin(b = 30)),
        legend.key.width = unit(4.5, "cm")))
guide_top <- guide_colourbar(title.position = "top", title.hjust = 0.5)

cl <- lapply(names(groups), cells); names(cl) <- names(groups)
lim <- range(unlist(lapply(cl, function(x) x$mean_elo)), na.rm = TRUE)

level_plot <- function(cell, title) ggplot(cell[!is.na(mean_elo)], aes(year, age, fill = mean_elo)) +
  geom_raster() +
  scale_fill_viridis_c(option = "viridis", name = "Mean Elo", limits = lim,
                       breaks = seq(1000, 2600, 100), guide = guide_top) +
  lexis_cohort_layers(years, ages) + base(title)

change_plot <- function(cell, title) ggplot(cell[!is.na(change)], aes(year, age, fill = change)) +
  geom_raster() +
  scale_fill_gradientn(colours = c("#67001F", "#D6604D", "#F7F7F7", "#4393C3", "#053061"),
                       limits = c(-cap, cap), oob = squish, breaks = seq(-cap, cap, if (floor_elo > 0) cap / 4 else 20),
                       labels = function(x) paste0(ifelse(x > 0, "+", ""), x),
                       name = "Change in mean Elo vs. previous year (points)", guide = guide_top) +
  lexis_cohort_layers(years, ages) + base(title) +
  theme(panel.background = element_rect(fill = "grey92", colour = NA))

top <- wrap_plots(lapply(names(groups), function(s) level_plot(cl[[s]], paste(groups[[s]], "- mean Elo"))), nrow = 1) +
  plot_layout(guides = "collect")
bottom <- wrap_plots(lapply(names(groups), function(s) change_plot(cl[[s]], paste(groups[[s]], "- annual change"))), nrow = 1) +
  plot_layout(guides = "collect")
p <- (top / bottom) +
  plot_annotation(title = paste0("Lexis surfaces of mean FIDE Elo, active players", floor_label),
                  theme = theme(plot.title = element_text(face = "bold", size = 18))) &
  theme(legend.position = "bottom")
save_plot(p, paste0("lexis_elo", floor_tag, ".png"), w = 21, h = 21)
