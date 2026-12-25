# Move-quality panel: every other eligible game, to be evaluated after the frozen sample.
#
# Usage: Rscript R/mq_panel_extend.R [root=.]
# Writes data/move_quality_panel/extension.csv.gz: the eligible games with a player aged 25 or more
# that are not in sample.csv.gz and are not probable rapid games, in random order, numbered on from
# the sample. The sample favours players who reach 50; the extension is everything left, so any
# stopping point has known inclusion probabilities:
#   within the sample     as in players.csv
#   within the extension  evaluated share of the extension, the same for every game
# The extension is frozen too: the script stops if extension.csv.gz already exists.
suppressPackageStartupMessages({ library(data.table); library(arrow) })
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
setDTthreads(4)
out <- file.path(root, "data/move_quality_panel")
if (file.exists(file.path(out, "extension.csv.gz"))) stop("extension.csv.gz exists; delete it by hand to draw again")

source("R/mq_panel_frame.R")
source("R/mq_panel_twic.R")
s <- fread(file.path(out, "sample.csv.gz"), select = c("order", "game_id"))
ids <- setdiff(p[age >= 25, unique(game_id)], c(s$game_id, rapid))
x <- tw[game_id %in% ids]; setorder(x, game_id)
set.seed(20261226)
x <- x[sample(.N)][, `:=`(order = max(s$order) + .I, check = FALSE)]
setcolorder(x, c("order", "check", "game_id"))
stopifnot(!anyDuplicated(x$game_id), !any(x$game_id %in% s$game_id))
fwrite(x, file.path(out, "extension.csv.gz"))
cat(sprintf("%d games in the sample, %d in the extension\n", nrow(s), nrow(x)))
long <- rbind(x[, .(game_id, age = year - white_birth_year)], x[, .(game_id, age = year - black_birth_year)])
print(long[age >= 25 & age <= 90, .(player_games = .N), keyby = .(band = bands(age))])
