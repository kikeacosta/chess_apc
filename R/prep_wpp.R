# Compact World Population Prospects 2024 (UN) single-age populations by sex, countries only.
# Input:  raw/wpp/WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz  (estimates)
#         raw/wpp/WPP2024_PopulationBySingleAgeSex_Medium_2024-2100.csv.gz  (medium projection)
#         from https://population.un.org/wpp/ (CSV files, Population by single age and sex)
# Output: data/wpp_pop.parquet  (iso3, year, age 0-100 [100 = 100+], pop_m, pop_f in persons), 1967-2026
source("R/plot_common.R")
read_wpp <- function(f) fread(f, select = c("ISO3_code", "LocTypeName", "Time", "AgeGrpStart", "PopMale", "PopFemale"),
                              encoding = "UTF-8")[LocTypeName == "Country/Area" & between(Time, 1967, 2026)]
w <- rbind(read_wpp("raw/wpp/WPP2024_PopulationBySingleAgeSex_Medium_1950-2023.csv.gz"),
           read_wpp("raw/wpp/WPP2024_PopulationBySingleAgeSex_Medium_2024-2100.csv.gz"))
w <- w[, .(iso3 = ISO3_code, year = Time, age = AgeGrpStart, pop_m = 1000 * PopMale, pop_f = 1000 * PopFemale)]
write_parquet(w, "data/wpp_pop.parquet")
message(sprintf("WPP: %d countries, years %d-%d, %s rows; world pop 2026 = %.2f bn", uniqueN(w$iso3),
                min(w$year), max(w$year), comma(nrow(w)), w[year == 2026, sum(pop_m + pop_f)] / 1e9))
