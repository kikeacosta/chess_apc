# Sensitivity of the REVES cohort result to the sample (docs/S2_decline_after_40.html, section 10.4, and docs/main_document.html, section 7): cohort change in the
# annual Elo change at 60 and 70 (per decade of birth, beyond the 40-49 gap: anchor40), without controls and
# with the rating + entry controls, for the main sample, each DECLINE_SENS sample of R/plot_common.R and the practice
# checks of R/fit_decline40.R (play=played, play=games, play=played year_min=2015 skip=2021,2022; docs/S2_decline_after_40.html, section 10.6).
# Estimates resting on fewer than min_n changes within two years of the age are dropped.
# Output: plots/reves_sensitivity.png, intermediate/reves_sensitivity_{cohort,rate}.csv
# Usage: Rscript R/plot_reves_sensitivity.R [min_n=100]   (after the fits, see docs/S2_decline_after_40.html, section 14)
source("R/plot_common.R")
min_n <- { a <- grep("^min_n=", commandArgs(TRUE), value = TRUE); if (length(a)) as.numeric(sub(".*=", "", a)) else 100 }
smp <- c(main = "Main: 40-89, all ratings", allages = "All ages (5-89)", allagesc = "All ages, common year shocks", adults20 = "Ages 20-89",
         elo2000 = "Rated 2000+", elo2000l2 = "Rated 2000+ one list earlier", elo2200 = "Rated 2200+",
         played = "Only years with games", games = "Number of games controlled", "played_from2015_skip2021-2022" = "Years with games, 2015-26, no pandemic")
ctl <- c("No controls" = "", "Rating + entry controls" = "_lag_entry")
grp <- c("ESP", "GER", "FRA", "RUS", "CZE", "Pooled")
eff <- rbindlist(lapply(names(smp), function(s) rbindlist(lapply(names(ctl), function(k)
  fread(sprintf("data/decline40_effects%s%s.csv", ctl[[k]], if (s == "main") "" else paste0("_", s)))[
    model == "base" & group %in% grp][, `:=`(sample = smp[[s]], control = k)]))), fill = TRUE)
eff[, `:=`(country = factor(fed_label(group), levels = fed_label(grp)), sample = factor(sample, levels = smp), control = factor(control, levels = names(ctl)))]
k <- eff[quantity == "cohort_slope" & variant == "anchor40"]
k[, n5 := sapply(seq_len(.N), function(i) sum(n[abs(age - age[i]) <= 2])), by = .(sample, control, country)]
k <- k[age %in% c(60, 70), .(country, age, sample, control, value, lo, hi, n5)]
fwrite(k[order(age, control, sample, country)], "intermediate/reves_sensitivity_cohort.csv")
r <- eff[quantity == "rate" & variant == "drift0" & control == "No controls" & age %in% c(50, 60, 70, 80), .(country, sample, age, value, lo, hi, n)]
fwrite(r[order(country, sample, age)], "intermediate/reves_sensitivity_rate.csv")

g <- ggplot(k[n5 >= min_n], aes(value, sample, colour = control)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.3) +
  facet_grid(paste("At age", age) ~ country) + coord_cartesian(xlim = c(-9, 6)) +
  scale_y_discrete(limits = rev(unname(smp))) + scale_colour_manual(values = c("grey35", "#3B6FB6"), name = NULL) +
  labs(title = "Do later cohorts decline faster? The cohort change under each sample",
       subtitle = paste0("Elo/yr per decade of birth, beyond the gap at 40-49 (anchor40); negative = later cohorts decline faster. Bars: 95% player bootstrap (axis cut at -9 and 6).\n",
                         "Estimates resting on fewer than ", min_n, " changes within two years of the age are not shown. The all-ages samples were not fitted for all federations together."),
       x = "Cohort change (Elo/yr per decade of birth)", y = NULL)
save_plot(g, "reves_sensitivity.png", w = 17, h = 10)
f <- function(v, l, h, n) ifelse(n < min_n, "-", sprintf("%.1f [%.1f, %.1f]", v, l, h))
options(width = 250)
print(dcast(k, age + control + sample ~ country, value.var = "value", fun.aggregate = function(x) x[1]), digits = 2)
print(dcast(k[, .(age, control, sample, country, s = f(value, lo, hi, n5))], age + control + sample ~ country, value.var = "s"))
print(dcast(k[control == "No controls"], age + sample ~ country, value.var = "n5"))
print(dcast(r[, .(country, sample, age, s = sprintf("%.1f", value))], country + sample ~ age, value.var = "s"))
