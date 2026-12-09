# Age structure (population pyramids, in proportions) of active FIDE-rated players,
# every 5 years. Each pyramid sums to 100% across both sexes; single-year ages.
# Only players with a known birth year count (few before 1990: n shown per panel).
# Output: plots/age_structures.png (+ intermediate/age_structures.csv)
# Usage: Rscript R/plot_age_structures.R [from = 1980] [to = 2025] [by = 5]
source("R/plot_common.R")
a <- as.integer(commandArgs(TRUE))
yrs <- seq(if (length(a) >= 1) a[1] else 1980L, if (length(a) >= 2) a[2] else 2025L,
           if (length(a) >= 3) a[3] else 5L)

d <- active_panel()[year %in% yrs & !is.na(age) & between(age, 0, 99)]
pyr <- d[, .N, by = .(year, sex, age)][, share := N / sum(N), by = year]
fwrite(pyr[order(year, sex, age)], "intermediate/age_structures.csv")
pyr[, share_signed := fifelse(sex == "M", -share, share)]

info <- d[, .(n = .N, med = as.numeric(median(age)), women = mean(sex == "F")), by = year]
info[, lab := sprintf("n = %s\nmedian age %d\nwomen %s", comma(n), as.integer(med), percent(women, 1))]
lim <- max(pyr$share) * 1.05

p <- ggplot(pyr, aes(age, share_signed, fill = sex)) +
  geom_col(width = 1) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.2) +
  geom_text(data = info, aes(x = 92, y = lim * 0.97, label = lab), inherit.aes = FALSE,
            hjust = 1, vjust = 1, size = 2.6, colour = "grey25", lineheight = 0.9) +
  coord_flip() +
  facet_wrap(~year, ncol = 5) +
  scale_x_continuous(breaks = seq(0, 90, 10), limits = c(-0.5, 95)) +
  scale_y_continuous(limits = c(-lim, lim), labels = function(x) percent(abs(x), 0.1)) +
  scale_fill_manual(values = c(M = "#3B6FB6", F = "#C4456B"), labels = c(M = "Men", F = "Women"), name = NULL) +
  labs(title = "Age structure of active FIDE-rated players",
       subtitle = "Share of all active players with known birth year, by single-year age (men left, women right). First rating list of each year.",
       x = "Age", y = "Share of active players") +
  theme(strip.text = element_text(face = "bold", size = 11), panel.grid.major.y = element_line(colour = "grey92"),
        panel.spacing = unit(1, "lines"))
save_plot(p, "age_structures.png", w = 15, h = 9)
