# Descriptive overview of the five federations of the REVES 2027 abstract (docs/main_document.html, section 3, and docs/S2_decline_after_40.html, section 6.1):
#   plots/reves_lexis_players.png   active players by age and year (Lexis surface), one panel per country
#   plots/reves_lexis_elo.png       mean Elo of active players by age and year, one panel per country
#   plots/reves_age_composition.png share of active players in four age groups by year, per country
# Active player-year = present in that year's January list and not flagged inactive; country = current
# federation. The 2024 reform boost (R' = 0.6 R + 800 below 2000) is undone in the 2025-26 lists, as in
# the decline scripts. Tables: intermediate/reves_lexis_cells.csv, intermediate/reves_age_composition.csv
# Usage: Rscript R/plot_reves_descriptive.R [feds=ESP,FRA,GER,RUS,CZE] [year_min=2005] [age_min=5] [age_max=89] [min_n=10]
source("R/plot_common.R")
opt <- list(feds = "ESP,FRA,GER,RUS,CZE", year_min = 2005, age_min = 5, rmin = sens$rmin, age_max = 89, min_n = 10)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in setdiff(names(opt), "feds")) opt[[k]] <- as.numeric(opt[[k]])
feds <- strsplit(opt$feds, ",")[[1]]

p <- active_panel()[federation %in% feds & year >= opt$year_min,
                    .(player_id, federation, year, age, rating = as.numeric(rating))]
p[year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
p <- p[rating >= opt$rmin]
p[, country := factor(fed_label(federation), levels = fed_label(feds))]
years <- opt$year_min:max(p$year); ages <- opt$age_min:opt$age_max

# Lexis cells: count and mean Elo by country, age and year --------------------------------------
cells <- p[between(age, opt$age_min, opt$age_max), .(n = .N, mean_elo = mean(rating)), by = .(country, year, age)]
cells <- cells[CJ(country = levels(p$country), year = years, age = ages), on = .(country, year, age)][is.na(n), n := 0L]
cells[, country := factor(country, levels = levels(p$country))]
fwrite(cells, inter_path("reves_lexis_cells.csv"))

lexis_base <- function(ttl, sub) list(
  lexis_cohort_layers(years, ages, step = 20, grid = 10),
  facet_wrap(~country, nrow = 1),
  scale_x_continuous(breaks = seq(2005, 2025, 5)), scale_y_continuous(breaks = seq(10, 90, 10)),
  labs(title = ttl, subtitle = sub, x = "Year (Jan list)", y = "Age"),
  theme(panel.grid = element_blank(), legend.key.width = unit(2.2, "cm"), panel.spacing.x = unit(1.3, "cm"),
        strip.text = element_text(size = 12, margin = margin(b = 16)))
)
note <- paste0("Active players in the January FIDE lists, ", opt$year_min, "-2026; country = current federation. ",
               "Diagonals: birth cohorts (labelled every 20 years).")

g1 <- ggplot(cells[n > 0], aes(year, age, fill = n)) + geom_raster() +
  scale_fill_viridis_c(option = "magma", trans = "log10", labels = comma, name = "Active players (log scale)") +
  lexis_base("Who plays: active players by age and year", note)
save_plot(g1, "reves_lexis_players.png", w = 14, h = 9)

g2 <- ggplot(cells[n >= opt$min_n], aes(year, age, fill = mean_elo)) + geom_raster() +
  scale_fill_viridis_c(option = "viridis", labels = comma, name = "Mean Elo") +
  lexis_base("How strong: mean Elo of active players by age and year",
             paste0(note, "\n2024 reform boost undone; cells with fewer than ", opt$min_n, " players blank."))
save_plot(g2, "reves_lexis_elo.png", w = 14, h = 9)

# Age composition over time ---------------------------------------------------------------------
ag_lv <- c("Under 20", "20-39", "40-59", "60+")
comp <- p[!is.na(age), .N, by = .(country, year, grp = cut(age, c(-Inf, 19, 39, 59, Inf), labels = ag_lv))]
comp[, share := N / sum(N), by = .(country, year)]
fwrite(comp[order(country, year, grp)], inter_path("reves_age_composition.csv"))
g3 <- ggplot(comp, aes(year, share, fill = grp)) + geom_area(colour = "white", linewidth = 0.2) +
  facet_wrap(~country, nrow = 1) +
  scale_fill_manual(values = c(`Under 20` = "#5BA36B", `20-39` = "#3B6FB6", `40-59` = "#E8A33D", `60+` = "#C4456B"), name = "Age") +
  scale_y_continuous(labels = percent, expand = c(0, 0)) +
  scale_x_continuous(breaks = seq(2005, 2025, 5), expand = c(0, 0)) +
  labs(title = "Age composition of active players over time",
       subtitle = paste0("Active players in the January FIDE lists, ", opt$year_min,
                         "-2026; country = current federation. Players with unknown birth year excluded."),
       x = "Year (Jan list)", y = "Share of active players")
save_plot(g3, "reves_age_composition.png", w = 18, h = 5.2)
