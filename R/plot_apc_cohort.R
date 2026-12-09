# Cohort curvatures from the spline APC model of Elo (R/fit_apc_elo_spline.R), relative to the average.
# value = 100 * (f_C(cohort) - player-weighted mean of f_C) / mean Elo of the sample  (in %)
# where f_C is the detrended (identified) cohort spline effect. +1% = the cohort sits 1% of the
# average Elo above what a straight cohort trend predicts. Bands: 95% player bootstrap.
# Run R/fit_apc_elo_spline.R for each floor first.
# Output: plots/apc_cohort_curvature.png (+ data/apc_cohort_curvature.csv)
# Usage: Rscript R/plot_apc_cohort.R [floor ...]   (default: 2200)
source("R/plot_common.R")
floors <- as.numeric(commandArgs(TRUE)); if (!length(floors)) floors <- 2200
groups <- c("All", "Women", "Men")

res <- rbindlist(lapply(floors, function(fl) {
  tag <- if (fl > 0) sprintf("_floor%d", as.integer(fl)) else ""
  e <- fread(sprintf("data/apc_elo_spline_effects%s.csv", tag))[dim == "Cohort"]
  e[, sample := if (fl > 0) sprintf("Players rated %d+", as.integer(fl)) else "All ratings"]
}))
res[, `:=`(group = factor(group, groups), sample = factor(sample, unique(sample)))]
fwrite(res[, .(sample, group, cohort = x, n, mean_elo, rel_pct, rel_lo, rel_hi)], "data/apc_cohort_curvature.csv")

avg_txt <- res[, .(m = mean_elo[1]), by = .(sample, group)][
  , paste0(sample, ": ", paste(sprintf("%s %d", group, round(m)), collapse = ", ")), by = sample]$V1
p <- ggplot(res, aes(x, rel_pct, colour = group, fill = group)) +
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
  geom_ribbon(aes(ymin = rel_lo, ymax = rel_hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~sample, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c(All = "grey15", Women = "#C4456B", Men = "#3B6FB6"), name = NULL,
                      aesthetics = c("colour", "fill")) +
  scale_x_continuous(breaks = seq(1920, 2020, 10)) +
  scale_y_continuous(labels = function(x) paste0(ifelse(x > 0, "+", ""), x, "%")) +
  labs(title = "Cohort curvature of Elo: deviation from the linear cohort trend, relative to the average",
       subtitle = paste0("Detrended spline cohort effects from the APC model; 0 = player-weighted average cohort; % of average Elo; ",
                         "bands = 95% player bootstrap.\nAverage Elo -> ", paste(avg_txt, collapse = " | ")),
       x = "Birth cohort", y = "Relative to average (% of mean Elo)") +
  theme(strip.text = element_text(face = "bold", size = 12, hjust = 0), panel.spacing = unit(1.5, "lines"))
save_plot(p, "apc_cohort_curvature.png", w = 13, h = 9)
