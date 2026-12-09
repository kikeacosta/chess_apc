# World maps of active FIDE-rated players in a given year (default 2026):
#   1. mean Elo   2. number of active players   3. active players per 100,000 inhabitants
# Federations are mapped to countries (IOC -> ISO3, with fixes: ENG/SCO/WLS -> United Kingdom,
# FAI -> Faroe Is., AHO -> Curacao, ...). Players under the neutral FIDE flag (FID) are not mapped.
# Population: World Bank SP.POP.TOTL, latest year (run R/fetch_population.R first).
# Output: plots/world_maps_<year>.png and data/federations_<year>.csv
# Usage: Rscript R/plot_world_maps.R [year] [min_n = 10]
source("R/plot_common.R")
suppressPackageStartupMessages({ library(sf); library(countrycode); library(rnaturalearth) })
a <- commandArgs(TRUE)
yr <- if (length(a) >= 1) as.integer(a[1]) else 2026L
min_n <- if (length(a) >= 2) as.integer(a[2]) else 10L   # mean Elo shown only with >= min_n players

fix <- c(ENG = "GBR", SCO = "GBR", WLS = "GBR", FAI = "FRO", KOS = "XKX", AHO = "CUW", MNC = "MCO",
         IOM = "IMN", JCI = "JEY", GCI = "GGY", NCL = "NCL", MAC = "MAC")
y <- load_tbl("ratings_yearly")[year == yr & inactive == FALSE & !fed %in% c("FID", "NON")]
y[, iso3 := fifelse(fed %in% names(fix), fix[fed], suppressWarnings(countrycode(fed, "ioc", "iso3c")))]
unmapped <- y[is.na(iso3), .N, by = fed]
if (nrow(unmapped)) message("Unmapped federations: ", paste(unmapped$fed, collapse = ", "))

pop <- fread("raw/worldbank/population.csv")
fedtab <- y[!is.na(iso3), .(players = .N, mean_elo = mean(rating), median_elo = as.numeric(median(rating)),
                            federations = paste(sort(unique(fed)), collapse = "/")), by = iso3]
fedtab <- merge(fedtab, pop[, .(iso3 = iso3c, country, population)], by = "iso3", all.x = TRUE)
fedtab[, per_100k := 1e5 * players / population]
fedtab[players < min_n, mean_elo := NA]
setorder(fedtab, -players)
fwrite(fedtab, sprintf("data/federations_%d.csv", yr))

world <- ne_countries(scale = "medium", returnclass = "sf")
world$iso3 <- ifelse(world$iso_a3 != "-99", world$iso_a3, world$adm0_a3)
world$iso3[world$adm0_a3 == "KOS"] <- "XKX"
world <- world[world$iso3 != "ATA", ]                       # drop Antarctica
world <- merge(world, fedtab, by = "iso3", all.x = TRUE)
robin <- "+proj=robin"

map_theme <- theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 13), legend.position = "bottom",
        legend.key.width = unit(3.5, "cm"), legend.title = element_text(vjust = 0.8))
base_map <- function(fill_col, title) {
  ggplot(world) + geom_sf(aes(fill = .data[[fill_col]]), colour = "white", linewidth = 0.08) +
    coord_sf(crs = robin) + labs(title = title) + map_theme
}

p1 <- base_map("mean_elo", sprintf("Mean Elo of active players, %d", yr)) +
  scale_fill_viridis_c(option = "viridis", name = "Mean Elo", na.value = "grey88",
                       breaks = seq(1400, 2200, 50),
                       guide = guide_colourbar(title.position = "top", title.hjust = 0.5))
p2 <- base_map("players", sprintf("Active players, %d", yr)) +
  scale_fill_viridis_c(option = "inferno", direction = -1, trans = "log10", labels = comma,
                       breaks = c(1, 3, 10, 30, 100, 300, 1000, 3000, 10000, 30000), name = "Players (log scale)",
                       na.value = "grey88", guide = guide_colourbar(title.position = "top", title.hjust = 0.5))
p3 <- base_map("per_100k", sprintf("Active players per 100,000 inhabitants, %d", yr)) +
  scale_fill_viridis_c(option = "mako", direction = -1, trans = "log10",
                       breaks = c(0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 300),
                       labels = function(x) format(x, drop0trailing = TRUE, scientific = FALSE),
                       name = "Players per 100,000 (log scale)", na.value = "grey88",
                       guide = guide_colourbar(title.position = "top", title.hjust = 0.5))

p <- p1 / p2 / p3 +
  plot_annotation(title = sprintf("Active FIDE-rated players by country, %d", yr),
                  subtitle = sprintf("First rating list of %d. Grey = no active players (mean Elo: fewer than %d). England, Scotland and Wales shown as the UK; neutral FIDE-flag players not mapped.", yr, min_n),
                  caption = "Sources: FIDE rating lists; World Bank population (SP.POP.TOTL); Natural Earth.",
                  theme = theme(plot.title = element_text(face = "bold", size = 18)))
save_plot(p, sprintf("world_maps_%d.png", yr), w = 12, h = 20)

cat("\nTop 10 by players per 100k (>= 100 players):\n")
print(fedtab[players >= 100][order(-per_100k)][1:10, .(country, players, per_100k = round(per_100k, 1), mean_elo = round(mean_elo))])
cat("\nTop 10 by mean Elo (>= 100 players):\n")
print(fedtab[players >= 100][order(-mean_elo)][1:10, .(country, players, mean_elo = round(mean_elo))])
