# Whole active population vs the 2200+ analytic sample, by year:
#   active players (log scale), mean Elo, median age, share of women.
# Sample = active, birth year known, age 8-85, rating >= floor (same core filters as the APC models).
# Output: plots/sample_vs_population.png (+ intermediate/sample_vs_population.csv)
# Usage: Rscript R/plot_sample_vs_population.R [floor = 2200]
source("R/plot_common.R")
a <- as.numeric(commandArgs(TRUE))
floor_elo <- if (length(a) >= 1) a[1] else 2200

d <- active_panel()
summ <- function(x) x[, .(players = .N, mean_elo = mean(rating),
                          median_age = as.numeric(median(age, na.rm = TRUE)),
                          pct_women = 100 * mean(sex == "F", na.rm = TRUE)), by = year]
pop <- summ(d)[, group := "Whole active population"]
smp <- summ(d[!is.na(age) & between(age, 8, 85) & rating >= floor_elo])[
  , group := sprintf("Analytic sample (%d+)", as.integer(floor_elo))]
res <- rbind(pop, smp)[order(group, year)]
res[, group := factor(group, c("Whole active population", sprintf("Analytic sample (%d+)", as.integer(floor_elo))))]
fwrite(res, "intermediate/sample_vs_population.csv")

pal <- setNames(c("grey45", "#3B6FB6"), levels(res$group))
mk <- function(v, ttl, ylab, log = FALSE) {
  ggplot(res, aes(year, .data[[v]], colour = group)) +
    geom_line(linewidth = 0.8) +
    scale_colour_manual(values = pal, name = NULL) +
    (if (log) scale_y_log10(labels = comma) else scale_y_continuous(labels = comma)) +
    labs(title = ttl, x = NULL, y = ylab)
}
p <- (mk("players", "Active players", "Players (log scale)", log = TRUE) |
      mk("mean_elo", "Mean Elo", "Elo")) /
     (mk("median_age", "Median age", "Years") |
      mk("pct_women", "Share of women", "%")) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = sprintf("Whole rated population vs the %d+ analytic sample", as.integer(floor_elo)),
    subtitle = paste0("Active players on the first FIDE list of each year. Sample: birth year known, age 8-85, rating >= ",
                      as.integer(floor_elo), ".\nPopulation means follow the falling rating floor; the sample is truncated at the same level every year."),
    theme = theme(plot.title = element_text(face = "bold", size = 15))) &
  theme(legend.position = "bottom")
save_plot(p, "sample_vs_population.png", w = 11, h = 8)
