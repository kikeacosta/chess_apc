# Selection into the lists and the cohort pattern in decline after 40 (R/fit_decline40.R run with
# entry=1, level=lag entry=1, sel=r2000, sel=r2200):
#   plots/decline40_selection.png
#   A: cohort change in the annual rate, k(age), under both identifications: main model, entry controls,
#      entry + current-rating controls, and the constant-selection subsamples (entry rating >= 2000, >= 2200)
#   B: newcomer path f(tenure), relative to 15+ years since first listing (entry-control model)
#   C: entry-gap curve m(entry rating - floor at entry), relative to 300 (entry-control model)
#   intermediate/decline_entry_by_cohort.csv: how each birth decade in the 40+ sample entered the lists
# Usage: Rscript R/plot_decline40_selection.R (after the fits)
source("R/plot_common.R")
vars <- setNames(c("Main model", "Entry controls", "Entry + current rating", "Entry rating >= 2000 only", "Entry rating >= 2200 only"),
                 c("", "_entry", "_lag_entry", "_r2000", "_r2200"))
eff <- rbindlist(lapply(seq_along(vars), function(i) { tg <- names(vars)[i]
  f <- fit_path("effects", tg); if (!file.exists(f)) stop("missing ", f)
  fread(f)[model == "base"][, spec := unname(vars[i])]
}), fill = TRUE)
eff <- keep_feds(eff)
eff[, grp := factor(fed_label(group), levels = unique(fed_label(c(decline_feds, "Pooled"))))]
eff[, spec := factor(spec, levels = unname(vars))]
pal <- setNames(c("grey35", "#3B6FB6", "#7B5EA7", "#E8A33D", "#C4453C"), unname(vars))
lt <- setNames(c("solid", "solid", "solid", "22", "22"), unname(vars))

k <- eff[quantity == "cohort_slope"]
k[, variant := factor(variant, levels = c("drift0", "anchor40"),
                      labels = c("drift0: no drift trend", "anchor40: no cohort change at 40-49"))]
p1 <- ggplot(k, aes(age, value, colour = spec, fill = spec, linetype = spec)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(data = k[spec %in% c("Main model", "Entry controls", "Entry rating >= 2000 only")],
              aes(ymin = lo, ymax = hi), alpha = 0.10, colour = NA) +
  geom_line(linewidth = 0.7) + facet_grid(variant ~ grp) + coord_cartesian(ylim = c(-15, 6)) +
  scale_colour_manual(values = pal, aesthetics = c("colour", "fill"), name = NULL) +
  scale_linetype_manual(values = lt, name = NULL) + scale_x_continuous(breaks = age_breaks(20)) +
  labs(title = "A. Cohort change in the annual Elo change, per decade of birth", x = "Age", y = "Elo/yr per decade of birth")
sm <- eff[spec == "Entry controls"]
p2 <- ggplot(sm[quantity == "tenure"], aes(lev, value)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = pal[2], alpha = 0.15) + geom_line(colour = pal[2], linewidth = 0.7) +
  facet_wrap(~grp, nrow = 1) + scale_x_continuous(breaks = c(0, 5, 10, 15), labels = c("0", "5", "10", "15+")) +
  labs(title = "B. Newcomer path: annual change by years since first listing, relative to 15+ years", x = "Years since first listed", y = "Elo per year")
p3 <- ggplot(sm[quantity == "gap"], aes(lev, value)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = pal[2], alpha = 0.15) + geom_line(colour = pal[2], linewidth = 0.7) +
  facet_wrap(~grp, nrow = 1) + scale_x_continuous(breaks = c(0, 500, 1000)) +
  labs(title = "C. Annual change by how far above the floor the player entered, relative to 300", x = "Entry rating minus floor at entry", y = "Elo per year")
ea <- sm[quantity %in% c("ea40", "ea55", "ea65") & group == "Pooled"]
sub <- paste0("Same model as decline40_model.png. Entry controls: newcomer path (B), entry-age bands, entry gap (C). ",
              "Entry rating >= 2000 / 2200 only: refit on players who entered the lists at that level (the same entry rule for every cohort; dashed).\n",
              "All federations, entry-age bands vs first listed before 40 (Elo/yr): ",
              paste(sprintf("%s %+.1f [%+.1f, %+.1f]", c(ea40 = "40-54", ea55 = "55-64", ea65 = "65+")[ea$quantity], ea$value, ea$lo, ea$hi), collapse = "; "),
              ". Bands: 95% player bootstrap (shown for three variants in A).")
p <- p1 / p2 / p3 + plot_layout(heights = c(2, 1, 1), guides = "collect") +
  plot_annotation(title = "Does the cohort pattern in Elo decline after 40 come from a less selective entry into the lists?",
                  subtitle = sub, theme = theme(plot.title = element_text(face = "bold", size = 15),
                                                plot.subtitle = element_text(size = 8.5))) &
  theme(legend.position = "bottom")
save_plot(p, "decline40_selection.png", w = 24, h = 14)

# How each birth decade in the 40+ annual-change sample entered the lists ----------------------------
yl <- load_tbl("ratings_yearly")[, .(player_id, year, rating = as.numeric(rating))]
yl[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
fl <- yl[, .(floor = as.numeric(quantile(rating, 0.005))), by = .(first_year = year)]
setkey(yl, player_id, year)
en <- yl[, .(first_year = year[1], entry_rating = rating[1]), by = player_id][fl, on = "first_year", nomatch = 0]
p <- active_panel()[!is.na(birth_year) & year >= 2005 & sex %in% c("M", "F"), .(player_id, birth_year, year, rating = as.numeric(rating))]
p[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
setkey(p, player_id, year)
p[, `:=`(prev_year = shift(year), prev = shift(rating)), by = player_id]
s <- unique(p[!is.na(prev_year) & prev_year == year - 1 & between((year - 1) - birth_year, sens$age_min, 89) & prev >= sens$rmin, .(player_id, birth_year)])
s <- merge(s, en, by = "player_id")
s[, `:=`(entry_age = as.numeric(first_year - birth_year), decade = paste0(10 * (birth_year %/% 10), "s"))]
tab <- s[between(birth_year, 1920, if (sens$age_min < 40) 2019 else 1979), .(players = .N, median_first_year = as.numeric(median(first_year)),
         median_entry_age = as.numeric(median(entry_age)), share_entry_before_40 = mean(entry_age < 40),
         share_entry_65plus = mean(entry_age >= 65), median_entry_rating = as.numeric(median(entry_rating)),
         share_entry_2000 = mean(entry_rating >= 2000), share_entry_2200 = mean(entry_rating >= 2200)), by = decade][order(decade)]
fwrite(tab, inter_path("decline_entry_by_cohort.csv"))
print(tab, digits = 2)
