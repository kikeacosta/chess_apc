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

# Rapid and blitz: on the list of 1 October 2022 FIDE moved every rating more than 100 points below the player's
# standard rating up to exactly 100 below. undo_rise() takes those points away from the January lists of 2023 on, so
# the change from January 2022 to January 2023 is measured without them and no other change is touched. For ANNUAL
# CHANGES only: ratings keep moving afterwards, so a level years later is not simply that much too high. Call it after
# undoing the 2024 reform. data/rise_oct2022_<tc>.parquet comes from R/build_fide_monthly.R.
undo_rise <- function(y, tc = time_control, col = "rating") {
  if (!tc %in% c("rapid", "blitz")) return(y)
  z <- as.data.table(read_parquet(sprintf("data/rise_oct2022_%s.parquet", tc)))
  k <- z$rise[match(y$player_id, z$player_id)]; i <- which(!is.na(k) & y$year >= 2023)
  set(y, i, col, y[[col]][i] - k[i])
  y[]
}

# Federations analysed in the decline-after-40 scripts (fit_decline40.R, plot_decline*.R) and their labels.
decline_feds <- c("ESP", "GER", "FRA", "RUS", "CZE", "IND", "BRA", "ARG", "TUR")
fed_names <- c(ESP = "Spain", GER = "Germany", FRA = "France", RUS = "Russia", CZE = "Czech Republic",
               IND = "India", BRA = "Brazil", ARG = "Argentina", TUR = "Turkey",
               Pooled = "All federations", ALL = "All federations")
fed_label <- function(f) ifelse(f %in% names(fed_names), fed_names[f], f)
# Write-ups on fewer countries (docs/main_document.html, docs/S2_decline_after_40.html section 10): with the environment variable DECLINE_FEDS=ESP,FRA,...
# the decline scripts use only those federations (keep_feds drops the others and "Pooled", which pools
# every fitted federation), and PLOT_TAG=_reves is added to each saved plot name so the full set stays.
decline_subset <- Sys.getenv("DECLINE_FEDS")
if (nzchar(decline_subset)) decline_feds <- strsplit(decline_subset, ",")[[1]]
keep_feds <- function(dt) if (nzchar(decline_subset) && "group" %in% names(dt)) dt[group %in% decline_feds] else dt
plot_tag <- paste0(tc_tag, Sys.getenv("PLOT_TAG"))
# Sensitivity analyses of the decline-after-40 scripts (docs/S2_decline_after_40.html, section 10), chosen with the
# environment variable DECLINE_SENS. It sets the default age range (age_min) and rating threshold (rmin),
# and adds a suffix to every output (data/decline40_*, intermediate/, plots/), so the main analysis stays.
#   allages   all ages, 5-89, with separate year shocks and controls under 20 (young = 20): the yearly shocks of
#             juniors are not those of adults, and a common shock would push the difference into the adult ages
#   allagesc  as allages, with shocks and controls common to all ages (to show what that does)
#   adults20  ages 20-89 (all ages without juniors)
#   elo2000   ages 40-89, rated 2000+   elo2200   ages 40-89, rated 2200+
#   elo2000l2 as elo2000, but the threshold is applied one list earlier (regression-to-the-mean check)
# For annual changes the threshold applies to the rating on the EARLIER list of the change (rlag = 1), never
# to the later one: requiring both would drop exactly the players who fell below it.
sens_name <- Sys.getenv("DECLINE_SENS")
sens <- switch(if (nzchar(sens_name)) sens_name else "main",
  main      = list(age_min = 40, rmin = 0,    rlag = 1, when = "after 40"),
  allages   = list(age_min = 5,  rmin = 0,    rlag = 1, when = "at all ages", young = 20),
  allagesc  = list(age_min = 5,  rmin = 0,    rlag = 1, when = "at all ages, common year shocks"),
  adults20  = list(age_min = 20, rmin = 0,    rlag = 1, when = "after 20"),
  elo2000   = list(age_min = 40, rmin = 2000, rlag = 1, when = "after 40, players rated 2000+"),
  elo2200   = list(age_min = 40, rmin = 2200, rlag = 1, when = "after 40, players rated 2200+"),
  elo2000l2 = list(age_min = 40, rmin = 2000, rlag = 2, when = "after 40, players rated 2000+ (one list earlier)"),
  stop("unknown DECLINE_SENS: ", sens_name))
if (is.null(sens$young)) sens$young <- 0   # ages below this get their own year shocks and controls
sens_tag <- if (nzchar(sens_name)) paste0("_", sens_name) else ""
inter_path <- function(f) file.path("intermediate", sub("[.]csv$", paste0(tc_tag, sens_tag, ".csv"), f))
fit_path <- function(kind, tag = "") sprintf("data/decline40_%s%s%s.csv", kind, tag, sens_tag)
age_breaks <- function(by) if (sens$age_min < 40) seq(0, 90, 20) else seq(40, 90, by)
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

# Sensitivity runs: "after 40" in the title becomes the sample actually used.
sens_title <- function(p) {
  if (!nzchar(sens_tag)) return(p)
  f <- function(x) if (grepl("after 40", x)) sub("after 40", sens$when, x) else paste0(x, " (", sub("^after", "ages after", sens$when), ")")
  if (inherits(p, "patchwork")) p + plot_annotation(title = f(p$patches$annotation$title)) else p + labs(title = f(p$labels$title))
}

save_plot <- function(p, file, w = 9, h = 6) {
  if (nzchar(time_control)) {   # the shared titles say "Elo": name the rating system
    cap <- sprintf("Rating system: FIDE %s, January lists 2013-2026.", time_control)
    p <- p + if (inherits(p, "patchwork")) plot_annotation(caption = cap) else labs(caption = cap)
  }
  file <- sub("[.]png$", paste0(plot_tag, sens_tag, ".png"), file)
  p <- sens_title(p)
  ggsave(file.path("plots", file), p, width = w, height = h, dpi = 150, bg = "white")
  message("saved plots/", file)
}
