# Descriptive profile of a region's active FIDE-rated players.
# Usage: Rscript R/plot_region.R <region> [region ...]
#   region = a FIDE federation code (USA, ESP, FRA, ...), RUS (includes URS before 1992),
#            or CAT = Catalonia: FIDE players who appear in that year's Catalan Federation
#            (FCE) list, linked by FIDE ID (2004+; only the ~30% of FCE players linked to FIDE).
#   ALL = every active player worldwide.
#   "compare" draws a cross-region comparison of the regions given after it.
source("R/plot_common.R")
suppressPackageStartupMessages(library(ggridges))

region_label <- function(r) switch(r, ALL = "All players worldwide", CAT = "Catalonia", RUS = "Russia (USSR up to 1992)",
                                   USA = "United States", ESP = "Spain", COL = "Colombia", GER = "Germany", FRA = "France",
                                   CZE = "Czech Republic", IND = "India", BRA = "Brazil", ARG = "Argentina", TUR = "Turkey", r)

region_panel <- function(r, panel) {
  if (r == "ALL") return(panel)
  if (r == "CAT") {
    cy <- unique(load_tbl("catalan_ratings_yearly")[!is.na(fide_id), .(player_id = as.character(fide_id), year)])
    return(merge(panel, cy, by = c("player_id", "year")))
  }
  if (r == "RUS") return(panel[fed == "RUS" | (fed == "URS" & year <= 1992)])
  panel[fed == r]
}

profile <- function(r, panel) {
  d <- region_panel(r, panel)
  lab <- region_label(r)
  ly <- max(d$year)

  # 1. Active players per year by sex.
  n <- d[, .N, by = .(year, sex)]
  p1 <- ggplot(n, aes(year, N, fill = sex)) + geom_area(alpha = 0.9) +
    scale_fill_manual(values = c(M = "#3B6FB6", F = "#C4456B"), labels = c(M = "Men", F = "Women"), name = NULL) +
    scale_y_continuous(labels = comma) + labs(title = "Active players", x = NULL, y = "Players")

  # 2. Share of women.
  w <- d[, .(share = mean(sex == "F"), n = .N), by = year][n >= 30]
  p2 <- ggplot(w, aes(year, share)) + geom_line(colour = "#C4456B", linewidth = 0.9) +
    scale_y_continuous(labels = percent, limits = c(0, NA)) + labs(title = "Share of women", x = NULL, y = NULL)

  # 3. Elo distribution in selected years.
  yrs <- intersect(c(1975, 1985, 1995, 2005, 2010, 2015, 2020, 2026), d[, .N, by = year][N >= 30, year])
  p3 <- ggplot(d[year %in% yrs], aes(rating, factor(year, levels = rev(yrs)), fill = after_stat(x))) +
    geom_density_ridges_gradient(scale = 2, rel_min_height = 0.005, linewidth = 0.3,
                                 quantile_lines = TRUE, quantiles = 2) +
    scale_fill_viridis_c(option = "mako", direction = -1, guide = "none") +
    labs(title = "Elo distribution (line = median)", x = "Elo", y = NULL)

  # 4. Elo by age, latest year vs. ten years earlier.
  cmp <- c(ly - 10, ly)
  ea <- d[year %in% cmp & between(age, 6, 85),
          .(q25 = as.numeric(quantile(rating, .25)), q50 = as.numeric(median(rating)),
            q75 = as.numeric(quantile(rating, .75)), n = .N), by = .(year, age)][n >= 5]
  p4 <- ggplot(ea, aes(age, q50, colour = factor(year), fill = factor(year))) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.9) +
    scale_colour_manual(values = c("#9AA5B1", "#E3A33B"), name = NULL, aesthetics = c("colour", "fill")) +
    labs(title = "Elo by age (median, IQR)", x = "Age", y = "Elo")

  # 5. Age pyramids every ten years back from the latest year, as a share of that year's players
  # (so shapes compare across years of very different size); 2-year age bins, n in each label.
  pyears <- seq(ly, 1966, by = -10)
  pyears <- rev(pyears[pyears %in% d[!is.na(age), .N, by = year][N >= 100, year]])   # years with 100+ players
  pyr <- d[year %in% pyears & between(age, 4, 95), .N, by = .(year, age = 2 * (age %/% 2), sex)]
  pyr[, share := N / sum(N), by = year][, share := fifelse(sex == "M", -share, share)]
  ntot <- d[year %in% pyears & !is.na(age), .(lab = sprintf("%d (n = %s, median age %d)", year[1], comma(.N),
                                                             as.integer(median(age)))), by = year][order(year)]
  pyr[, ylab := factor(ntot$lab[match(year, ntot$year)], levels = ntot$lab)]
  p5 <- ggplot(pyr, aes(age + 1, share, fill = sex)) + geom_col(width = 2) + coord_flip() +
    facet_wrap(~ylab, nrow = 1) +
    scale_y_continuous(labels = function(x) percent(abs(x), accuracy = 1)) +
    scale_x_continuous(breaks = seq(0, 90, 20)) +
    scale_fill_manual(values = c(M = "#3B6FB6", F = "#C4456B"), labels = c(M = "Men", F = "Women"), name = NULL) +
    labs(title = "Age structure every ten years (share of that year's active players, 2-year age bins)", x = "Age", y = "Share of players") +
    theme(strip.text = element_text(size = 9))

  # 6. Top 15 players, latest year.
  top <- merge(d[year == ly], load_tbl("players")[, .(player_id, name)], by = "player_id")[order(-rating)][1:15]
  if (r == "ALL") top[, name := sprintf("%s (%s)", name, fed)]
  top[, name := factor(name, levels = rev(name))]
  p6 <- ggplot(top, aes(rating, name, fill = sex)) + geom_col(width = 0.7) +
    geom_text(aes(label = rating), hjust = 1.1, colour = "white", size = 3) +
    scale_fill_manual(values = c(M = "#3B6FB6", F = "#C4456B"), guide = "none") +
    coord_cartesian(xlim = c(min(top$rating) - 150, max(top$rating) + 10)) +
    labs(title = sprintf("Top 15, %d", ly), x = "Elo", y = NULL)

  sub <- sprintf("Active FIDE-rated players, first list of each year | %s players in %d | median Elo %d | median age %d",
                 comma(nrow(d[year == ly])), ly, as.integer(median(d[year == ly, rating])),
                 as.integer(median(d[year == ly, age], na.rm = TRUE)))
  if (r == "CAT") sub <- paste0(sub, "\nCatalonia = FIDE players on that year's Catalan Federation list, linked by FIDE ID (2004+); ",
                                "young players are under-linked.\n2015-2016 dip: most Catalan players were flagged inactive in those FIDE lists.")
  if (r == "RUS") sub <- paste0(sub, "\nSince 2022 many Russian players are listed under the neutral FIDE flag (FID: 1,201 active in 2026), not RUS.")
  # 7. Age groups over time, every year (share of active players with known age).
  ag <- d[!is.na(age), .N, by = .(year, grp = cut(age, c(-Inf, 19, 39, 59, Inf), labels = c("Under 20", "20-39", "40-59", "60+")))]
  ag <- ag[year %in% ag[, sum(N), by = year][V1 >= 30, year]][, share := N / sum(N), by = year]
  p7 <- ggplot(ag, aes(year, share, fill = grp)) + geom_area(alpha = 0.9) +
    scale_fill_manual(values = c(`Under 20` = "#9DB8D9", `20-39` = "#3B6FB6", `40-59` = "#E8A33D", `60+` = "#C4456B"), name = NULL) +
    scale_y_continuous(labels = percent) + labs(title = "Age groups over time", x = NULL, y = "Share of players")

  p <- (p1 | p2) / (p3 | p4) / p5 / (p7 | p6) + plot_layout(heights = c(0.8, 1.2, 1, 0.9)) +
    plot_annotation(title = lab, subtitle = sub, theme = theme(plot.title = element_text(face = "bold", size = 18)))
  save_plot(p, sprintf("region_%s.png", r), w = 14, h = 18)
}

compare <- function(regions, panel) {
  d <- rbindlist(lapply(regions, function(r) region_panel(r, panel)[, region := region_label(r)]))
  s <- d[, .(`Active players` = .N, `Median Elo` = as.numeric(median(rating)),
             `Share of women` = mean(sex == "F"), `Median age` = as.numeric(median(age, na.rm = TRUE)),
             `Elo of 10th best` = as.numeric(sort(rating, decreasing = TRUE)[10])),
         by = .(region, year)]
  s <- melt(s, id.vars = c("region", "year"))
  # Fixed colour per region so adding a region never recolours the others.
  fixed <- c(USA = "#2E8B57", RUS = "#C0392B", ESP = "#E3A33B", CAT = "#3B6FB6", COL = "#7B4FA0")
  extra <- setdiff(regions, names(fixed))
  pal <- c(fixed, setNames(c("#8C564B", "#17BECF", "#E377C2", "#7F7F7F", "#BCBD22")[seq_along(extra)], extra))
  cols <- scale_colour_manual(values = setNames(pal[regions], sapply(regions, region_label)), name = NULL)
  mk <- function(v, ...) ggplot(s[variable == v], aes(year, value, colour = region)) +
    geom_line(linewidth = 0.9) + cols + labs(title = v, x = NULL, y = NULL) + list(...)
  p <- (mk("Active players", scale_y_log10(labels = comma)) | mk("Median Elo")) /
       (mk("Share of women", scale_y_continuous(labels = percent)) | mk("Median age")) /
       (mk("Elo of 10th best") | plot_spacer()) +
    plot_layout(guides = "collect") +
    plot_annotation(title = "Regions compared: active FIDE-rated players",
                    subtitle = "First list of each year; active players on a log scale. Catalonia = FIDE players linked to the Catalan Federation list (2004+).",
                    theme = theme(plot.title = element_text(face = "bold", size = 16), legend.position = "bottom"))
  save_plot(p, "regions_compare.png", w = 12, h = 11)
}

args <- toupper(commandArgs(TRUE)); if (!length(args)) args <- c("USA", "RUS", "ESP", "CAT", "COL")
panel <- active_panel()
if (args[1] == "COMPARE") compare(args[-1], panel) else for (r in args) profile(r, panel)
