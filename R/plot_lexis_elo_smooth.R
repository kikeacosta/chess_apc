# Two-dimensionally smoothed Lexis surfaces of mean Elo, for all players, women and men:
#   top row    = smoothed mean FIDE Elo of active players by single-year age x year
#   bottom row = annual change of the smoothed surface at the same age, in Elo points
# Smoothing: Gaussian kernel over age and year (sd = bw_age, bw_year), weighted by the
# number of players: smoothed mean = K * (sum of ratings) / K * (count). Sparse cells
# therefore borrow strength from neighbours and do not dominate. Cells whose kernel-weighted
# count is below `min_n` are blank. Note that smoothing over years also spreads sharp list
# changes (the 2024 rating floor reform) across neighbouring years.
# Output: plots/lexis_elo_smooth.png (+ intermediate/lexis_elo_smooth_<all|F|M>.csv)
# Usage: Rscript R/plot_lexis_elo_smooth.R [bw_age = 2] [bw_year = 2] [min_n = 20]
source("R/plot_common.R")
a <- as.numeric(positional_args())
bw_age  <- if (length(a) >= 1) a[1] else 2
bw_year <- if (length(a) >= 2) a[2] else 2
min_n   <- if (length(a) >= 3) a[3] else 20
cap <- if (floor_elo > 0) 20 else 60   # change colour limits (+/- Elo points); beyond is squished

panel <- active_panel()[!is.na(age) & between(age, 0, 99) & rating >= floor_elo]
years <- min(panel$year):max(panel$year); ages <- 0:99
groups <- c(all = "All", F = "Women", M = "Men")

# Row-normalised Gaussian kernel matrix (rows sum to 1, truncated at the edges).
kern <- function(x, bw) { k <- outer(x, x, function(i, j) dnorm(i - j, sd = bw)); k / rowSums(k) }
Ka <- kern(ages, bw_age); Ky <- kern(years, bw_year)

smooth_cells <- function(s) {
  d <- if (s == "all") panel else panel[sex == s]
  g <- d[, .(n = .N, sum = sum(rating)), by = .(year, age)][CJ(year = years, age = ages), on = .(year, age)]
  g[is.na(n), `:=`(n = 0L, sum = 0)]
  N <- matrix(0, length(ages), length(years)); S <- N
  N[cbind(g$age - min(ages) + 1, g$year - min(years) + 1)] <- g$n
  S[cbind(g$age - min(ages) + 1, g$year - min(years) + 1)] <- g$sum
  Ns <- Ka %*% N %*% t(Ky); Ss <- Ka %*% S %*% t(Ky)
  M <- ifelse(Ns >= min_n, Ss / Ns, NA_real_)
  out <- data.table(age = rep(ages, length(years)), year = rep(years, each = length(ages)),
                    n_smooth = as.vector(Ns), mean_elo = as.vector(M))
  setorder(out, age, year)
  out[, change := mean_elo - shift(mean_elo), by = age]
  fwrite(out, sprintf("intermediate/lexis_elo_smooth%s_%s.csv", floor_tag, s))
  out
}

base <- function(title) list(
  scale_x_continuous(breaks = seq(1970, 2025, 10)), scale_y_continuous(breaks = seq(0, 100, 10)),
  labs(title = title, x = "Year", y = "Age"),
  theme(plot.margin = margin(10, 40, 10, 10), panel.grid = element_blank(),
        plot.title = element_text(face = "bold", margin = margin(b = 30)),
        legend.key.width = unit(4.5, "cm")))
guide_top <- guide_colourbar(title.position = "top", title.hjust = 0.5)

cl <- lapply(names(groups), smooth_cells); names(cl) <- names(groups)
lim <- range(unlist(lapply(cl, function(x) x$mean_elo)), na.rm = TRUE)

level_plot <- function(cell, title) ggplot(cell[!is.na(mean_elo)], aes(year, age, fill = mean_elo)) +
  geom_raster() +
  geom_contour(aes(z = mean_elo), breaks = seq(1000, 2600, 100), colour = "white", linewidth = 0.25, alpha = 0.6) +
  scale_fill_viridis_c(option = "viridis", name = "Smoothed mean Elo", limits = lim,
                       breaks = seq(1000, 2600, 100), guide = guide_top) +
  lexis_cohort_layers(years, ages) + base(title)

change_plot <- function(cell, title) ggplot(cell[!is.na(change)], aes(year, age, fill = change)) +
  geom_raster() +
  scale_fill_gradientn(colours = c("#67001F", "#D6604D", "#F7F7F7", "#4393C3", "#053061"),
                       limits = c(-cap, cap), oob = squish, breaks = seq(-cap, cap, if (floor_elo > 0) cap / 4 else 10),
                       labels = function(x) paste0(ifelse(x > 0, "+", ""), x),
                       name = "Annual change in smoothed mean Elo (points)", guide = guide_top) +
  lexis_cohort_layers(years, ages) + base(title) +
  theme(panel.background = element_rect(fill = "grey92", colour = NA))

top <- wrap_plots(lapply(names(groups), function(s) level_plot(cl[[s]], paste(groups[[s]], "- smoothed mean Elo"))), nrow = 1) +
  plot_layout(guides = "collect")
bottom <- wrap_plots(lapply(names(groups), function(s) change_plot(cl[[s]], paste(groups[[s]], "- annual change"))), nrow = 1) +
  plot_layout(guides = "collect")
p <- (top / bottom) +
  plot_annotation(title = sprintf("Smoothed Lexis surfaces of mean FIDE Elo, active players%s (Gaussian kernel, sd = %g ages x %g years)", floor_label, bw_age, bw_year),
                  theme = theme(plot.title = element_text(face = "bold", size = 18))) &
  theme(legend.position = "bottom")
save_plot(p, paste0("lexis_elo_smooth", floor_tag, ".png"), w = 21, h = 21)
