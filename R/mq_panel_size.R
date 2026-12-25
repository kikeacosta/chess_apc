# Move-quality panel: what does each number of games buy with the fast evaluation?
#
# Usage: Rscript R/mq_panel_size.R [root=.] [workers=3]
# Reads  data/move_quality_panel/{sample,extension}.csv.gz, in the order they are evaluated
# Writes intermediate/mq_design_size.csv: smallest detectable effects (80% power, 5% level) in Elo per
#        year; the model is in R/mq_panel_precision.R
suppressPackageStartupMessages({ library(data.table); library(arrow); library(parallel) })
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
workers <- if (length(a) >= 2) as.integer(a[2]) else 3L
setDTthreads(2)
source("R/mq_panel_precision.R")
source("R/mq_panel_frame.R")
dir <- file.path(root, "data/move_quality_panel")
ids <- c(fread(file.path(dir, "sample.csv.gz"), select = "game_id")$game_id, fread(file.path(dir, "extension.csv.gz"), select = "game_id")$game_id)

# Noise of one player-game in Elo, for age effects and for drift, as printed by R/mq_panel_loss.R on the same
# games at both budgets. The first design used the plain loss at 25,000 nodes.
first <- c(551, 753); now <- c(466, 952)
runs <- data.table(design = c("First design", rep("Fast evaluation", 4), "Fast evaluation, 15% noisier"), games = c(2e5, 2e5, 4e5, 8e5, length(ids), length(ids)))
runs[, `:=`(noise_age = c(first[1], rep(now[1], 4), 1.15 * now[1]), noise_drift = c(first[2], rep(now[2], 4), 1.15 * now[2]))]
sets <- lapply(runs$games, function(n) as.data.frame(p[age >= 25 & game_id %in% ids[seq_len(n)], .(n = .N, age = age[1], by = by[1], elo = mean(elo)), by = .(id, year)]))
cl <- makeCluster(min(workers, 2 * nrow(runs)))
res <- clusterMap(cl, function(d, k, P, precision) { P$sd_game <- k * P$per_elo; precision(d, P) }, c(sets, sets), c(runs$noise_age, runs$noise_drift),
                  MoreArgs = list(P = P, precision = precision), .scheduling = "dynamic")
stopCluster(cl)
res <- rbindlist(lapply(res, function(x) as.data.table(as.list(x)))); n <- nrow(runs); drift <- grep("^drift", names(res), value = TRUE)
out <- cbind(runs, players_25plus = sapply(sets, function(d) uniqueN(d$id)), res[seq_len(n), !..drift], res[n + seq_len(n), ..drift])
print(out); fwrite(out, "intermediate/mq_design_size.csv")
