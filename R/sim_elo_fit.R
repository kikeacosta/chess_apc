# Simulated Elo worlds, step 3: give each simulated panel to R/fit_decline40.R exactly as if it were the real lists.
#
# Each run gets its own folder data/sim_elo/fit_<name>/ with a copy of the scripts, so the real results in data/ are never
# touched. Two versions are fitted, all federations together: without controls, and with rating level and entry
# (level=lag entry=1). The spread between seeds is the uncertainty, so the bootstrap is cut to 2 replicates and not used.
# A name ending in _th (A_1_th) fits the true strength instead of the rating: what the model finds without the Elo system.
# name=real rebuilds the panel from the real ratings instead: the results must be those of data/decline40_effects*.csv.
#
# Usage: Rscript R/sim_elo_fit.R name=A_1[,A_2,...] [controls=each|entered]    writes data/sim_elo/fit_<name>/data/decline40_effects{,_lag_entry}.csv
suppressPackageStartupMessages({ library(data.table); library(arrow) }); setDTthreads(2)
names <- strsplit(sub("name=", "", grep("^name=", commandArgs(TRUE), value = TRUE)), ",")[[1]]
real_dir <- sub("data=", "", c(grep("^data=", commandArgs(TRUE), value = TRUE), "data")[1])
S <- readRDS("data/sim_elo/careers.rds"); pl <- S$players
extras <- list(character(0), c("level=lag", "entry=1"))
if ("controls=each" %in% commandArgs(TRUE)) extras <- list("level=lag", "entry=1", "level=base", c("level=base", "entry=1"))   # which control does what
if ("controls=entered" %in% commandArgs(TRUE)) extras <- list("sel=r2000")                                                            # only people who entered at 2,000+
for (nm in names) {
  dir <- file.path("data/sim_elo", paste0("fit_", nm)); dir.create(file.path(dir, "data"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(dir, "R"), showWarnings = FALSE)
  file.copy(c("R/fit_decline40.R", "R/plot_common.R"), file.path(dir, "R"), overwrite = TRUE)
  if (nm == "real") {
    y <- as.data.table(read_parquet(file.path(real_dir, "ratings_yearly.parquet"), col_select = c("player_id", "year", "rating", "inactive")))[player_id %in% pl$player_id]
  } else {
    M <- readRDS(sprintf("data/sim_elo/sim_%s.rds", sub("_th$", "", nm)))[[if (grepl("_th$", nm)) "strength" else "rating"]]; k <- which(!is.na(M), arr.ind = TRUE)
    y <- data.table(player_id = pl$player_id[k[, 1]], year = 2004L + k[, 2], rating = as.numeric(M[k]), inactive = FALSE)
    y[year >= 2025 & rating < 2000, rating := 800 + 0.6 * rating]               # the fit undoes the 2024 reform, so it is put in here
    y <- rbind(cbind(S$before, inactive = TRUE)[, .(player_id, year, rating, inactive)], y)
  }
  write_parquet(y, file.path(dir, "data/ratings_yearly.parquet")); rm(y); invisible(gc())
  write_parquet(pl[, .(player_id, sex, birth_year, federation)], file.path(dir, "data/players.parquet"))
  old <- setwd(dir)
  for (extra in extras) {
    log <- system2(file.path(R.home("bin"), "Rscript"), c("R/fit_decline40.R", "feds=", "B=2", extra), stdout = TRUE, stderr = TRUE)
    cat(nm, grep("^Pooled|rror", log, value = TRUE), sep = "\n")
  }
  setwd(old); if (nm != "real") unlink(file.path(dir, "data", c("ratings_yearly.parquet", "players.parquet")))
}
