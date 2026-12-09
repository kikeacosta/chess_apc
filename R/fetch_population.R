# Download total population by country (World Bank, SP.POP.TOTL) and cache it.
# Output: raw/worldbank/population.csv  (iso3c, country, year, population) - latest year per country
suppressPackageStartupMessages({ library(data.table); library(WDI) })
dir.create("raw/worldbank", recursive = TRUE, showWarnings = FALSE)
x <- as.data.table(WDI(indicator = c(population = "SP.POP.TOTL"), start = 2020, end = 2026, extra = TRUE))
x <- x[region != "Aggregates" & !is.na(population) & iso3c != ""]
x <- x[order(iso3c, -year)][!duplicated(iso3c), .(iso3c, country, year, population)]
fwrite(x, "raw/worldbank/population.csv")
message("population rows: ", nrow(x), " | years: ", paste(range(x$year), collapse = "-"))
