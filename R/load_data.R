# Open the main data objects for interactive exploration.
#
#   source("R/load_data.R")      # from the project root (RStudio / Positron / R console)
#
# Loaded at once (≈ 10 s):
#   players          one row per player (birth year, sex, federation, peak, ...)
#   ratings_yearly   player x year panel, first list of each year (5.8M rows)
#   active           ratings_yearly, active players only, joined to players + age, cohort
#   age_period_elo   age x year x sex summary table (n, mean, sd, quantiles)
#
# Loaded on first use (just type the name):
#   ratings_all_lists    every list observation, 1967-2026 (6.2M rows)
#   ratings_wide         one column per year, elo_1967 ... elo_2026
#   catalan_players, catalan_ratings_yearly, catalan_ratings_all_lists
#   twic_games           one row per TWIC game, 2012+ (3.7M rows, ~1 GB in memory)
#   twic_player_games    one row per player x game, with surplus (7.3M rows)
#   wpp_pop              UN population by country x age x sex
#
# Helpers:
#   result("decline40_effects_fe")   read a model-output CSV from data/ (results() lists them)
#   find_player("Carlsen")           search players by name (regex, case-insensitive)
#   elo_history(1503014)                a player's yearly ratings, by FIDE ID or player_id
#
# data/ is not in git. In a worktree without it, the main checkout's data/ is used;
# set options(chess_apc.data = "path/to/data") to point elsewhere.
suppressPackageStartupMessages({ library(data.table); library(arrow) })

data_dir <- local({
  d <- getOption("chess_apc.data", "data")
  if (!dir.exists(d)) {
    common <- suppressWarnings(tryCatch(system2("git", c("rev-parse", "--git-common-dir"),
                               stdout = TRUE, stderr = FALSE), error = function(e) character()))
    main <- if (length(common)) file.path(dirname(normalizePath(common[1], mustWork = FALSE)), "data") else ""
    if (dir.exists(main)) d <- main else
      stop("No data/ folder found. Run R/build.R, or set options(chess_apc.data = ...)")
  }
  normalizePath(d, winslash = "/")
})
message("Data folder: ", data_dir)

load_tbl <- function(n) as.data.table(read_parquet(file.path(data_dir, paste0(n, ".parquet"))))

# Eager: the core tables.
players        <- load_tbl("players")
ratings_yearly <- load_tbl("ratings_yearly")
age_period_elo <- load_tbl("age_period_elo")
setkey(players, player_id)
setkey(ratings_yearly, player_id, year)

# Active player-years (same definition as R/plot_common.R): in that year's first list,
# not flagged inactive. Inactive players keep a frozen rating, so use this for Elo by age.
active <- merge(ratings_yearly[inactive == FALSE],
                players[, .(player_id, name, sex, birth_year, federation)], by = "player_id")
active[, `:=`(age = year - birth_year, cohort = birth_year)]
setkey(active, player_id, year)

# Lazy: the larger or more specialised tables load the first time they are touched.
for (n in c("ratings_all_lists", "ratings_wide", "catalan_players", "catalan_ratings_yearly",
            "catalan_ratings_all_lists", "twic_games", "twic_player_games", "wpp_pop")) {
  if (file.exists(file.path(data_dir, paste0(n, ".parquet"))))
    eval(substitute(delayedAssign(N, load_tbl(N), assign.env = globalenv()), list(N = n)))
}
rm(n)

# Model outputs and other CSVs in data/.
results <- function() sub("[.]csv$", "", list.files(data_dir, pattern = "[.]csv$"))
result  <- function(n) fread(file.path(data_dir, paste0(sub("[.]csv$", "", n), ".csv")))

find_player <- function(pattern, n = 20)
  head(players[grepl(pattern, name, ignore.case = TRUE)][order(-peak_rating)], n)

elo_history <- function(id) {
  id <- as.character(id)
  ratings_yearly[player_id == id][players[player_id == id, .(player_id, name, birth_year)],
                                  on = "player_id"][, age := year - birth_year][]
}

message(sprintf("Loaded players (%s), ratings_yearly (%s), active (%s), age_period_elo (%s).",
                format(nrow(players), big.mark = ","), format(nrow(ratings_yearly), big.mark = ","),
                format(nrow(active), big.mark = ","), format(nrow(age_period_elo), big.mark = ",")))
message("On first use: ratings_all_lists, ratings_wide, catalan_*, twic_games, twic_player_games, wpp_pop.")
message("Helpers: results(), result(name), find_player(pattern), elo_history(id).")
