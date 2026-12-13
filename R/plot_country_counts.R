# Rated players by federation, top N countries, split by sex.
#   set=all     every player in data/players (ever rated 1967-2026), by current federation
#   set=active  active players (not flagged inactive) in the latest yearly list, by federation then
#   rate=1      players per million inhabitants (World Bank SP.POP.TOTL, latest year; run
#               R/fetch_population.R first). ENG/SCO/WLS are pooled as GBR; countries under
#               min_pop million inhabitants are left out so micro-states don't fill the ranking.
# Output: plots/country_<counts|rates>_<set>_top<N>.png (+ CSV in intermediate/)
# Usage: Rscript R/plot_country_counts.R [top=50] [set=all|active] [rate=0|1] [min_pop=1]
source("R/plot_common.R")

arg <- function(k, d) { a <- grep(sprintf("^%s=", k), commandArgs(TRUE), value = TRUE)
                        if (length(a)) sub(sprintf("^%s=", k), "", a[1]) else d }
top_n <- as.integer(arg("top", 50)); set <- arg("set", "all")
rate <- arg("rate", "0") == "1"; min_pop <- as.numeric(arg("min_pop", 1)) * 1e6

pl <- load_tbl("players")[, .(player_id, sex, federation)]
if (set == "active") {
  y <- load_tbl("ratings_yearly")
  yr <- max(y$year)
  p <- merge(y[year == yr & inactive == FALSE, .(player_id, federation = fed)],
             pl[, .(player_id, sex)], by = "player_id")
  who <- sprintf("Active players in the January %d FIDE standard list, by federation", yr)
} else {
  p <- pl
  who <- "Every player with a FIDE standard rating 1967-2026, by current federation"
}
p <- p[!is.na(federation) & !federation %in% c("", "FID", "NON")]
p[, sex := fcase(sex == "F", "Women", sex == "M", "Men", default = "Unknown")]
n_all <- nrow(p)

if (rate) {
  suppressPackageStartupMessages(library(countrycode))
  fix <- c(ENG = "GBR", SCO = "GBR", WLS = "GBR", FAI = "FRO", KOS = "XKX", AHO = "CUW", MNC = "MCO",
           IOM = "IMN", JCI = "JEY", GCI = "GGY", NCL = "NCL", MAC = "MAC")
  p[, iso3 := fifelse(federation %in% names(fix), fix[federation],
                      suppressWarnings(countrycode(federation, "ioc", "iso3c")))]
  pop <- fread("raw/worldbank/population.csv")[, .(iso3 = iso3c, population, pop_year = year)]
  p <- merge(p, pop, by = "iso3")
  p[iso3 == "GBR", federation := "GBR"]                       # England + Scotland + Wales
  p <- p[population >= min_pop]
  tot <- p[, .(N = .N, population = population[1]), by = federation][, value := 1e6 * N / population]
  cnt <- merge(p[, .N, by = .(federation, sex)], tot[, .(federation, population)], by = "federation")
  cnt[, value := 1e6 * N / population]
  xlab <- "Players per million inhabitants"; lab <- function(v) comma(v, accuracy = 1)
  pop_note <- sprintf(" Population: World Bank %d; countries under %s million left out; GBR = ENG+SCO+WLS.",
                      max(p$pop_year), comma(min_pop / 1e6))
} else {
  tot <- p[, .N, by = federation][, value := N]
  cnt <- p[, .N, by = .(federation, sex)][, value := N]
  xlab <- "Players"; lab <- comma; pop_note <- ""
}

keep <- tot[order(-value)][seq_len(min(top_n, .N))]
cnt <- cnt[federation %in% keep$federation]
lv <- rev(keep$federation)
cnt[, federation := factor(federation, levels = lv)]
cnt[, sex := factor(sex, levels = c("Unknown", "Women", "Men"))]
kind <- if (rate) "rates" else "counts"
fwrite(keep, sprintf("intermediate/country_%s_%s_top%d.csv", kind, set, top_n))

sub_txt <- if (rate) paste0(who, ".", pop_note) else
  sprintf("%s. These %d federations hold %s of %s players.", who, top_n,
          percent(sum(keep$N) / n_all, 1), comma(n_all))
g <- ggplot(cnt, aes(x = value, y = federation, fill = sex)) +
  geom_col(width = 0.8) +
  geom_text(data = keep[, .(federation = factor(federation, levels = lv), value)],
            aes(x = value, y = federation, label = lab(value)), inherit.aes = FALSE,
            hjust = -0.1, size = 2.6, colour = "grey30") +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  scale_fill_manual(values = c(Men = "#4C78A8", Women = "#E45756", Unknown = "grey70"),
                    breaks = c("Men", "Women", "Unknown"), name = NULL) +
  labs(title = sprintf("%s by federation, top %d countries",
                       paste0(if (set == "active") "Active rated players" else "Rated players", if (rate) " per million inhabitants" else ""), top_n),
       subtitle = paste(strwrap(sub_txt, 120), collapse = "\n"), x = xlab, y = NULL) +
  theme(panel.grid.major.y = element_blank())
save_plot(g, sprintf("country_%s_%s_top%d.png", kind, set, top_n), w = 9, h = 11)
print(keep[1:10])
