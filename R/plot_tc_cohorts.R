# Elo after 40 by age and birth decade, all federations together, standard | rapid | blitz side by side.
# The all-federation counterpart of plot_decline_cohort_level.R and plot_decline_cohorts.R run with
# TIME_CONTROL (whose country panels are thin in the fast systems). Whole pools, lists 2013-2026,
# 2024 reform undone; the changes also leave out the one-off rise of October 2022 in rapid and blitz.
#   plots/tc_cohort_level.png   top: mean Elo of active players; bottom: each rating minus the mean of the
#                               active 40-49-year-olds of the same federation and year (40+ of them needed)
#   plots/tc_cohort_change.png  top: mean within-player annual change; bottom: chain-linked change since 40,
#                               each decade starting on the all-cohort curve (grey) at its first age
# Changes: year shocks (year effects given age, net of their linear trend) are removed, and the changes into
# the pandemic lists 2021 and 2022 are left out, because that shock differed by age.
# Tables: intermediate/tc_cohort_level.csv, intermediate/tc_cohort_change.csv
# Usage: Rscript R/plot_tc_cohorts.R [min_n=100]
source("R/plot_common.R"); stopifnot(time_control == "")
opt <- list(min_n = 100); for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
sys <- c(standard = "Standard", rapid = "Rapid", blitz = "Blitz")
res <- lapply(names(sys), function(k) {
  s <- if (k == "standard") "" else paste0("_", k)
  p <- merge(load_tbl(paste0("ratings_yearly", s))[year >= 2013 & inactive == FALSE, .(player_id, year, r = as.numeric(rating))],
             load_tbl(paste0("players", s))[!is.na(birth_year) & !is.na(federation), .(player_id, birth_year, federation)], by = "player_id")
  p[year >= 2025 & r < 2000, r := (r - 800) / 0.6]
  p <- undo_rise(copy(p)[, u := r], k, "u")     # u: without the rise of October 2022, for the changes; r: as listed, for the levels
  setkey(p, player_id, year)
  p[, `:=`(decade = paste0(10 * (birth_year %/% 10), "s"), age = year - birth_year, prev = shift(u), py = shift(year)), by = player_id]
  # levels
  l <- p[between(age, 40, 89)]
  l[, age2 := 2 * (age %/% 2) + 0.5]
  ref <- l[age <= 49, .(ref = mean(r), nr = .N), by = .(federation, year)][nr >= 40]
  cell <- function(x) list(n = length(x), mean = mean(x), se = sd(x) / sqrt(length(x)))
  lev <- rbind(l[, cell(r), by = .(decade, age2)][, row := "Mean Elo"],
               merge(l, ref, by = c("federation", "year"))[, cell(r - ref), by = .(decade, age2)][, row := "Elo minus the 40-49s of the same country and year"])
  # changes
  d <- p[py == year - 1 & !year %in% c(2021, 2022)][, a := age - 1][between(a, 40, 89)]
  d[, ch := u - prev]
  cf <- coef(lm(ch ~ factor(a) + factor(year), d)); cf <- cf[grep("year", names(cf))]
  sh <- data.table(year = sort(unique(d$year)), eff = c(0, unname(cf)), w = as.numeric(table(d$year)))
  sh[, shock := residuals(lm(eff ~ year, weights = w))]
  d <- merge(d, sh[, .(year, shock)], by = "year")[, adj := ch - shock]
  rate <- d[, cell(adj), by = .(decade, age2 = 2 * (a %/% 2) + 0.5)][, row := "Annual change (Elo per year)"]
  all <- d[, .(m = mean(adj)), keyby = a][, cum := c(0, head(cumsum(m), -1))]
  cc <- d[, .(m = mean(adj), n = .N), keyby = .(decade, a)][n >= opt$min_n / 2]
  cc <- cc[, .SD[a - min(a) == seq_len(.N) - 1], by = decade][, if (.N >= 6) .SD, by = decade]
  cum <- cc[, .(age2 = c(a, max(a) + 1), step = c(0, cumsum(m)), a0 = min(a)), by = decade]
  cum[, mean := all$cum[match(a0, all$a)] + step]
  grey <- all[, .(age2 = a, mean = cum)]
  lab <- "Cumulative change since age 40"
  list(lev = lev[, tc := sys[[k]]], chg = rbind(rate, cum[, .(decade, age2, mean, row = lab)], grey[, .(decade = "All", age2, mean, row = lab)], fill = TRUE)[, tc := sys[[k]]])
})
lev <- rbindlist(lapply(res, `[[`, "lev"))[n >= opt$min_n]
chg <- rbindlist(lapply(res, `[[`, "chg"))[is.na(n) | n >= opt$min_n]
drop3 <- function(x) x[, if (.N >= 3) .SD, by = .(tc, row, decade)]
lev <- drop3(lev); chg <- drop3(chg)
fwrite(lev[order(row, tc, decade, age2)], "intermediate/tc_cohort_level.csv"); fwrite(chg[order(row, tc, decade, age2)], "intermediate/tc_cohort_change.csv")
decs <- sort(unique(c(lev$decade, setdiff(chg$decade, "All"))))
pd <- setNames(colorRampPalette(c("#7A1F5C", "#C4456B", "#E8A33D", "#5BA36B", "#3B6FB6", "#1F2F5C"))(length(decs)), decs)
fig <- function(x, ttl, sub, zero_rows) {
  x[, `:=`(tc = factor(tc, sys), row = factor(row, unique(row)))]
  ggplot(x[decade != "All"], aes(age2, mean, colour = decade, fill = decade)) +
    geom_hline(data = data.table(row = factor(zero_rows, levels(x$row))), aes(yintercept = 0), colour = "grey60", linewidth = 0.3) +
    geom_line(data = x[decade == "All"], aes(age2, mean), inherit.aes = FALSE, colour = "grey75", linewidth = 2.2) +
    geom_ribbon(data = x[!is.na(se)], aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.8) + geom_point(data = x[!is.na(se)], size = 0.9) +
    facet_grid(row ~ tc, scales = "free_y", switch = "y", labeller = labeller(row = label_wrap_gen(28))) +
    scale_colour_manual(values = pd, aesthetics = c("colour", "fill"), name = "Born") + scale_x_continuous(breaks = seq(40, 90, 10)) +
    guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)) + labs(title = ttl, subtitle = sub, x = "Age", y = NULL) +
    theme(strip.placement = "outside", strip.text = element_text(size = 11, face = "bold"))
}
save_plot(fig(lev, "Elo level after 40, by age and birth decade",
  sprintf("Active players of all federations, January lists 2013-2026, 2024 reform undone. 2-year age bins with %d+ player-years; bands: 95%% CI of the cell mean.", opt$min_n),
  "Elo minus the 40-49s of the same country and year"), "tc_cohort_level.png", w = 13, h = 9)
save_plot(fig(chg, "Annual Elo change after 40, by age and birth decade",
  sprintf("Players active in two consecutive January lists, all federations, 2013-2026 without the pandemic lists (2021-22) or the October 2022 rise; year shocks removed.\n2-year age bins with %d+ changes; bands: 95%% CI. Bottom: each decade starts on the all-cohort curve (grey) at its first age; falling below it means a faster decline than average.", opt$min_n),
  c("Annual change (Elo per year)", "Cumulative change since age 40")), "tc_cohort_change.png", w = 13, h = 9)
