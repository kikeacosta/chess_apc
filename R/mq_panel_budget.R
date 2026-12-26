# Move-quality panel: does the small engine budget rank players like a larger one, at every age?
#
# Usage: Rscript R/mq_panel_budget.R [root=.] [low=1000_back] [high=25000]
# Reads  data/move_quality_panel/loss_<run>.csv.gz for both runs (R/mq_panel_loss.R); compares the games
#        evaluated in both
# Writes intermediate/mq_budget_check_<high>.csv         one row per measure
#        intermediate/mq_budget_check_<high>_ages.csv    the gap in each age band against 25-39
# Losses are put on the Elo scale with each run's own slope. The age check is the gap between the two
# runs by age at equal Elo, in Elo per year of age: the error that the small budget would add to a yearly
# decline. Loss by age itself is not printed. information = share of the information of one game that the
# small budget keeps, for age effects.
suppressPackageStartupMessages(library(data.table))
source("R/mq_panel_precision.R")
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
low <- if (length(a) >= 2) a[2] else "1000_back"
high <- if (length(a) >= 3) a[3] else "25000"
rd <- function(x) fread(file.path(root, "data/move_quality_panel", paste0("loss_", x, ".csv.gz")))[moves >= 10 & !is.na(opp_loss)]
d <- merge(rd(low), rd(high)[, .(game_id, white, loss, loss_raw, opp_loss, best)], by = c("game_id", "white"), suffixes = c("_lo", "_hi"))

fit <- function(y, opp = NULL) lm(reformulate(c("elo", "opp_elo", opp), y), d)
clustered <- function(m, id) { X <- model.matrix(m); B <- solve(crossprod(X)); B %*% crossprod(rowsum(X * residuals(m), id)) %*% B }
ages <- list()
row <- function(measure, y, opp = NULL) {
  o <- function(s) if (is.null(opp)) NULL else paste0(opp, s)
  lo <- fit(paste0(y, "_lo"), o("_lo")); hi <- fit(paste0(y, "_hi"), o("_hi"))
  g <- d[, .(id, age, elo, opp_elo)]
  g[, gap := residuals(lo) / -coef(lo)[["elo"]] - residuals(hi) / -coef(hi)[["elo"]]]
  g <- g[age %between% c(25, 90)]; m <- lm(gap ~ age + elo + opp_elo, g)
  g[, band := cut(age, c(24, 39, 49, 59, 69, 99), c("25-39", "40-49", "50-59", "60-69", "70+"))]
  b <- lm(gap ~ band + elo + opp_elo, g); i <- grep("^band", names(coef(b)))
  ages[[measure]] <<- data.table(measure, band = sub("band", "", names(coef(b))[i]), gap_elo = round(coef(b)[i], 1), se = round(sqrt(diag(clustered(b, g$id))[i]), 1))
  nl <- game_noise(d, paste0(y, "_lo"), o("_lo")); nh <- game_noise(d, paste0(y, "_hi"), o("_hi"))
  data.table(measure, player_games = nrow(d), correlation = cor(d[[paste0(y, "_lo")]], d[[paste0(y, "_hi")]]),
             noise_low = nl, noise_high = nh, information = (nh / nl)^2,
             age_gap_per_year = coef(m)[["age"]], se = sqrt(clustered(m, g$id)["age", "age"]))   # allows for several games of one player
}
r <- rbind(row("loss, no limit per move", "loss_raw"), row("loss", "loss"), row("loss, adjusted for the opponent's", "loss", "opp_loss"))
num <- names(r)[-(1:2)]; r[, (num) := lapply(.SD, round, 2), .SDcols = num]
print(r); fwrite(r, file.path("intermediate", paste0("mq_budget_check_", high, ".csv")))
ages <- rbindlist(ages); print(ages); fwrite(ages, file.path("intermediate", paste0("mq_budget_check_", high, "_ages.csv")))
