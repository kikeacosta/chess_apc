# Move-quality panel: how much do the results depend on the engine's budget (nodes per position)?
#
# Usage: Rscript R/mq_panel_nodes.R [root=.] [reference=25000] [runs=300_back,1000_back,3000_back,10000_back]
#        after py/mq_panel_eval.py ROOT NODES --first 2400 and R/mq_panel_loss.R ROOT RUN for each budget
# Reads  data/move_quality_panel/loss_<run>.csv.gz, and compares the games evaluated with every budget
# Writes intermediate/mq_nodes.csv   one row per budget:
#   correlation  with the reference, of the loss of one player in one game
#   elo_effect   loss per 100 Elo between players, in points per 100 moves
#   noise        of one player-game, in Elo, for age effects; information = precision per game, reference = 1
#   age_gap      Elo per year of age that this budget adds to decline, at equal Elo, against the reference
# Decline with age by budget, on the larger set evaluated at 1,000 and 25,000 nodes, is in R/mq_panel_age.R.
suppressPackageStartupMessages(library(data.table)); setDTthreads(2)
source("R/mq_panel_precision.R")
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
ref <- if (length(a) >= 2) a[2] else "25000"
runs <- c(if (length(a) >= 3) strsplit(a[3], ",")[[1]] else c("300_back", "1000_back", "3000_back", "10000_back"), ref)
L <- lapply(setNames(runs, runs), function(x) fread(file.path(root, "data/move_quality_panel", paste0("loss_", x, ".csv.gz")))[moves >= 10 & !is.na(opp_loss)])
k <- Reduce(function(x, y) merge(x, y, by = c("game_id", "white")), lapply(L, function(d) d[, .(game_id, white)]))
L <- lapply(L, function(d) d[k, on = c("game_id", "white")])
model <- function(d) lm(loss ~ elo + opp_elo + opp_loss, d)
z <- function(d) { m <- model(d); residuals(m) / -coef(m)[["elo"]] }
noise <- function(d) game_noise(d, "loss", "opp_loss")
r <- rbindlist(lapply(runs, function(x) {
  d <- L[[x]]; g <- d[, .(id, age, elo, opp_elo)][, gap := z(d) - z(L[[ref]])][age %between% c(25, 90)]
  m <- lm(gap ~ age + elo + opp_elo, g); X <- model.matrix(m); B <- solve(crossprod(X)); V <- B %*% crossprod(rowsum(X * residuals(m), g$id)) %*% B
  data.table(run = x, games = uniqueN(d$game_id), correlation = cor(d$loss, L[[ref]]$loss), elo_effect = -100 * coef(model(d))[["elo"]],
             noise = noise(d), information = (noise(L[[ref]]) / noise(d))^2, age_gap = coef(m)[["age"]], se = sqrt(V["age", "age"]))
}))
r[run == ref, `:=`(age_gap = NA, se = NA)]
r[, `:=`(correlation = round(correlation, 2), elo_effect = round(elo_effect, 3), noise = round(noise), information = round(information, 2), age_gap = round(age_gap, 2), se = round(se, 2))]
fwrite(r, "intermediate/mq_nodes.csv"); print(r)
