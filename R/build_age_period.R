# Master age-period dataset: Elo summary in every single-year age x year cell.
# Population: active FIDE players on the first list of each year with known birth year.
# Age = year - birth_year. Rows for sex = "all", "M", "F".
# Output: data/age_period_elo.csv / .parquet
source("R/plot_common.R")

d <- active_panel()[!is.na(age) & between(age, 3, 105)]
summ <- function(x) x[, .(n = .N, mean_elo = mean(rating), sd_elo = sd(rating),
                          median_elo = as.numeric(median(rating)),
                          p10 = as.numeric(quantile(rating, .1)), p90 = as.numeric(quantile(rating, .9)),
                          min_elo = min(rating), max_elo = max(rating)),
                      by = .(year, age, cohort = year - age)]
ap <- rbind(summ(d)[, sex := "all"], summ(d[sex == "M"])[, sex := "M"], summ(d[sex == "F"])[, sex := "F"])
setcolorder(ap, c("sex", "year", "age", "cohort"))
setorder(ap, sex, year, age)
ap[, `:=`(mean_elo = round(mean_elo, 1), sd_elo = round(sd_elo, 1))]
# sd is NA for single-player cells. Note: rating floors truncate low ratings (see README).
fwrite(ap, "data/age_period_elo.csv")
write_parquet(ap, "data/age_period_elo.parquet")
message(sprintf("age_period_elo: %d cells (%d years x ages %d-%d)", nrow(ap),
                uniqueN(ap$year), min(ap$age), max(ap$age)))
