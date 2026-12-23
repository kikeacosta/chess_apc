# Shared loading + theme for plot scripts. Run scripts from the project root.
suppressPackageStartupMessages({
  library(data.table); library(arrow); library(ggplot2); library(scales); library(patchwork)
})
dir.create("plots", showWarnings = FALSE)
dir.create("intermediate", showWarnings = FALSE)

# Time control. By default the scripts use the standard (classical) ratings, 1967-2026. The environment
# variable TIME_CONTROL=rapid|blitz switches players and ratings_yearly to that rating system
# (R/build_rapid_blitz.R, January lists 2013-2026); TIME_CONTROL=standard keeps the standard ratings
# but only from 2013, for comparisons over the same years. The outputs of the scripts that support it
# (fit_decline40, fit_apc_fe_spline, fit_apc_elo_spline and their plots, plot_decline_cohort_level, plot_decline_cohorts)
# get the suffix tc_tag (_rapid, _blitz, _standard13).
time_control <- Sys.getenv("TIME_CONTROL")
stopifnot(time_control %in% c("", "standard", "rapid", "blitz"))
tc_tag <- if (nzchar(time_control)) c(standard = "_standard13", rapid = "_rapid", blitz = "_blitz")[[time_control]] else ""
load_tbl <- function(n) {
  own <- n %in% c("players", "ratings_yearly") && time_control %in% c("rapid", "blitz")
  x <- as.data.table(read_parquet(sprintf("data/%s%s.parquet", n, if (own) paste0("_", time_control) else "")))
  if (n == "ratings_yearly" && nzchar(time_control)) x[year >= 2013] else x
}

# Federations analysed in the decline-after-40 scripts (fit_decline40.R, plot_decline*.R) and their labels.
decline_feds <- c("ESP", "GER", "FRA", "RUS", "CZE", "IND", "BRA", "ARG", "TUR")
fed_names <- c(ESP = "Spain", GER = "Germany", FRA = "France", RUS = "Russia", CZE = "Czech Republic",
               IND = "India", BRA = "Brazil", ARG = "Argentina", TUR = "Turkey",
               Pooled = "All federations", ALL = "All federations")
fed_label <- function(f) ifelse(f %in% names(fed_names), fed_names[f], f)
# Write-ups on fewer countries (docs/reves.html): with the environment variable DECLINE_FEDS=ESP,FRA,...
# the decline scripts use only those federations (keep_feds drops the others and "Pooled", which pools
# every fitted federation), and PLOT_TAG=_reves is added to each saved plot name so the full set stays.
decline_subset <- Sys.getenv("DECLINE_FEDS")
if (nzchar(decline_subset)) decline_feds <- strsplit(decline_subset, ",")[[1]]
keep_feds <- function(dt) if (nzchar(decline_subset) && "group" %in% names(dt)) dt[group %in% decline_feds] else dt
plot_tag <- paste0(tc_tag, Sys.getenv("PLOT_TAG"))
# One fixed colour per federation, so adding a federation never recolours the others.
fed_pal <- c(Spain = "#C4456B", Germany = "#E8A33D", France = "#3B6FB6", Russia = "#5BA36B", `Czech Republic` = "#7A1F5C",
             India = "#D9622B", Brazil = "#2A9D8F", Argentina = "#7FA7D9", Turkey = "#8C564B", `All federations` = "grey15")

# "Active" player-year: present in that year's first list and not flagged inactive.
active_panel <- function() {
  y <- load_tbl("ratings_yearly")[inactive == FALSE]
  p <- load_tbl("players")[, .(player_id, sex, birth_year, federation)]
  merge(y, p, by = "player_id")[, age := year - birth_year][]
}

# Optional rating floor passed as a named argument `floor=2200` to the Lexis scripts.
# Positional arguments exclude named ones. `floor_tag` / `floor_label` mark outputs.
positional_args <- function() grep("=", commandArgs(TRUE), value = TRUE, invert = TRUE)
floor_elo <- local({ f <- grep("^floor=", commandArgs(TRUE), value = TRUE)
                     if (length(f)) as.numeric(sub("^floor=", "", f[1])) else 0 })
floor_tag <- if (floor_elo > 0) sprintf("_floor%d", as.integer(floor_elo)) else ""
floor_label <- if (floor_elo > 0) sprintf(", rated %d+", as.integer(floor_elo)) else ""

theme_set(theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title.position = "plot",
        plot.title = element_text(face = "bold"), legend.position = "bottom"))

# Light Lexis grid every `grid` units: ages (horizontal), periods (vertical) and birth
# cohorts (diagonals, year - age = cohort), drawn over the surface and clipped to it.
# Cohort diagonals are labelled every `step` years where they leave the plot: on the
# right edge, or on the top edge for older cohorts.
lexis_cohort_layers <- function(years, ages, step = 10, colour = "grey50", grid = 5) {
  x0 <- min(years) - 0.5; x1 <- max(years) + 0.5; y0 <- min(ages) - 0.5; y1 <- max(ages) + 0.5
  co <- data.table(cohort = seq(ceiling((x0 - y1) / grid) * grid, floor((x1 - y0) / grid) * grid, grid))
  co[, `:=`(xs = pmax(x0, cohort + y0), xe = pmin(x1, cohort + y1))][, `:=`(ys = xs - cohort, ye = xe - cohort)]
  co <- co[xe > xs]
  lab <- co[cohort %% step == 0]
  right <- lab[xe == x1]; top <- lab[xe < x1]
  hl <- data.table(y = seq(ceiling(y0 / grid) * grid, y1, grid))
  vl <- data.table(x = seq(ceiling(x0 / grid) * grid, x1, grid))
  list(
    geom_segment(data = hl, aes(x = x0, xend = x1, y = y, yend = y), inherit.aes = FALSE,
                 colour = colour, alpha = 0.3, linewidth = 0.25),
    geom_segment(data = vl, aes(x = x, xend = x, y = y0, yend = y1), inherit.aes = FALSE,
                 colour = colour, alpha = 0.3, linewidth = 0.25),
    geom_segment(data = co, aes(x = xs, y = ys, xend = xe, yend = ye), inherit.aes = FALSE,
                 colour = colour, alpha = 0.3, linewidth = 0.25),
    geom_text(data = right, aes(x = xe + 0.6, y = ye + 0.6, label = cohort), inherit.aes = FALSE,
              hjust = 0, vjust = 0, angle = 45, size = 2.7, colour = "grey25"),
    geom_text(data = top, aes(x = xe, y = ye + 0.8, label = cohort), inherit.aes = FALSE,
              vjust = 0, angle = 45, hjust = 0, size = 2.7, colour = "grey25"),
    coord_equal(clip = "off", expand = FALSE)
  )
}

save_plot <- function(p, file, w = 9, h = 6) {
  if (nzchar(time_control)) {   # the shared titles say "Elo": name the rating system
    cap <- sprintf("Rating system: FIDE %s, January lists 2013-2026.", time_control)
    p <- p + if (inherits(p, "patchwork")) plot_annotation(caption = cap) else labs(caption = cap)
  }
  file <- sub("[.]png$", paste0(plot_tag, ".png"), file)
  ggsave(file.path("plots", file), p, width = w, height = h, dpi = 150, bg = "white")
  message("saved plots/", file)
}
