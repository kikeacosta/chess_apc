# Move-quality panel: how fast does playing strength decline with age, measured by an engine?
#
# Usage: Rscript R/mq_panel_age.R [root=.] [low=1000_back] [high=25000]
# Reads  data/move_quality_panel/loss_<run>.csv.gz for both runs (R/mq_panel_loss.R)
# Writes intermediate/mq_age_decline.csv   yearly decline by age band, for every measure and check
#        intermediate/mq_age_curve.csv     cumulative change since age 40, engine and rating
#        intermediate/mq_age_total.csv     yearly change of the same player with no reference group: no year effects,
#                                          so it mixes ageing with whatever changes for everyone over time. The
#                                          opponent's Elo is first put on the scale of 2012 with the drift of
#                                          intermediate/mq_drift.csv, so run R/mq_panel_drift.R before this script
#
# Model (docs/S4_move_quality.html, section 6), one row per player and game, ages 25 and over:
#   loss = player + year + age bands + opponent's Elo + opponent's loss
# The bands count the years lived in the 40s, 50s, 60s and from 70, so each coefficient is the yearly change on
# top of that of ages 25-39. The player's own Elo is not used. Losses are turned into Elo with the difference
# in loss between players of different Elo, in the same year and at the same age. Negative = decline.
# The same equation with the Elo rating as outcome gives the decline seen by the rating lists. FIDE raised the
# ratings below 2000 in March 2024; that is undone here, as in R/fit_decline40.R.
# Standard errors allow for repeated games of a player and for the two players of a game being alike.
suppressPackageStartupMessages(library(data.table)); setDTthreads(2)
a <- commandArgs(trailingOnly = TRUE)
root <- if (length(a) >= 1) a[1] else "."
low <- if (length(a) >= 2) a[2] else "1000_back"
high <- if (length(a) >= 3) a[3] else "25000"
dir <- file.path(root, "data/move_quality_panel")
rd <- function(x) fread(file.path(dir, paste0("loss_", x, ".csv.gz")))[moves >= 10 & !is.na(opp_loss) & age >= 25 & age <= 90]
bands <- c("40s", "50s", "60s", "70+")

hinge <- function(age, k) { x <- sapply(k, function(z) pmax(age - z, 0)); colnames(x) <- paste0("k", k); x }
banded <- function(age) { x <- cbind(pmin(pmax(age - 40, 0), 10), pmin(pmax(age - 50, 0), 10), pmin(pmax(age - 60, 0), 10), pmax(age - 70, 0)); colnames(x) <- bands; x }
within <- function(x, id) { x <- as.matrix(x); m <- rowsum(x, id) / as.vector(table(id)); x - m[match(id, rownames(m)), , drop = FALSE] }

# Loss points per Elo point, between players, at the same age and year.
scale_of <- function(d, y, adj, extra = NULL) {
  X <- cbind(1, d$elo, d$opp_elo, if (adj) d$opp_loss, if (!is.null(extra)) scale(as.matrix(d[, ..extra])), banded(d$age), outer(d$year, sort(unique(d$year))[-1], "==") * 1)
  -solve(crossprod(X), crossprod(X, d[[y]]))[2]
}

# One fit: estimates in Elo per year, and each row's contribution to them (for standard errors).
fit <- function(d, y = "loss", basis = banded(d$age), adj = TRUE, extra = NULL, years = TRUE, scale = scale_of(d, y, adj, extra)) {
  A <- cbind(basis, opp_elo = d$opp_elo / 100, if (adj) cbind(opp_loss = d$opp_loss), if (!is.null(extra)) scale(as.matrix(d[, ..extra])))
  Y <- outer(d$year, sort(unique(d$year))[-1], "==") * 1; colnames(Y) <- paste0("y", sort(unique(d$year))[-1])
  X <- within(if (years) cbind(A, Y) else A, d$id); z <- within(d[[y]], d$id)
  B <- solve(crossprod(X)); b <- B %*% crossprod(X, z); j <- seq_len(ncol(basis))
  list(b = -b[j] / scale, psi = -(X * as.vector(z - X %*% b)) %*% B[, j, drop = FALSE] / scale, n = nrow(d), players = uniqueN(d$id), scale = scale)
}
two_way <- function(psi, id, game) crossprod(rowsum(psi, id)) + crossprod(rowsum(psi, game)) - crossprod(psi)
tab <- function(measure, f, d, L = diag(length(f$b))) {
  V <- two_way(f$psi, d$id, d$game_id)
  est <- c(f$b, f$b[3] - f$b[1]); l <- rbind(diag(4), c(-1, 0, 1, 0)); se <- sqrt(diag(l %*% V %*% t(l)))
  data.table(measure, band = c(bands, "60s minus 40s"), decline = est, se = se, player_games = f$n, players = f$players)
}

s <- rbindlist(lapply(c("sample.csv.gz", "extension.csv.gz"), function(x) fread(file.path(dir, x), select = c("game_id", "date", "year", "white_fide_id", "black_fide_id"))))
last <- rbind(s[, .(id = white_fide_id, year)], s[, .(id = black_fide_id, year)])[, .(last = max(year)), by = id]
new <- s[date >= as.IDate("2024-03-01"), game_id]
undo <- function(d) { for (v in c("elo", "opp_elo")) set(d, j = v, value = as.numeric(d[[v]])); for (v in c("elo", "opp_elo")) d[game_id %in% new & get(v) < 2000, (v) := (get(v) - 800) / 0.6]; d }
d <- undo(merge(rd(low), last, by = "id")); setorder(d, order, -white); h <- undo(rd(high)); rm(s)

out <- list(); add <- function(m, x, ...) out[[m]] <<- tab(m, fit(x, ...), x)
add("Engine: main", d)
# The rating of the same players in the same games, with the same equation, except that the opponent does not
# belong in it: whom a player meets depends on the rating itself.
rating <- function(x, basis = banded(x$age), years = TRUE) {
  Y <- outer(x$year, sort(unique(x$year))[-1], "==") * 1; X <- within(if (years) cbind(basis, Y) else basis, x$id); z <- within(x$elo, x$id)
  B <- solve(crossprod(X)); b <- B %*% crossprod(X, z); j <- seq_len(ncol(basis))
  list(b = b[j], psi = (X * as.vector(z - X %*% b)) %*% B[, j, drop = FALSE], n = nrow(x), players = uniqueN(x$id))
}
addr <- function(m, x) out[[m]] <<- tab(m, rating(x), x)
fr <- rating(d); addr("Rating: main", d)
fm <- fit(d); df <- list(b = fm$b - fr$b, psi = fm$psi - fr$psi, n = fm$n, players = fm$players)
out$diff <- tab("Engine minus rating", df, d)

add("Without the opponent's loss", d, adj = FALSE)
add("Without the limit per move", d, y = "loss_raw")
add("Opening moves included", d, y = "loss_all")
if ("run" %in% names(d)) add("Without probable transcription errors", d[run < 6])
add("Adjusted for the type of position", d, extra = c("balance", "ply", "moves"))   # how level, how late in the game, how many moves
# The drift differs by level of Elo (R/mq_panel_drift.R), and older players and their opponents are lower rated.
# Here each level has its own straight trend, for the player (mean Elo) and for the opponent.
x <- copy(d)[, me := mean(elo), by = id]; y0 <- x$year - 2019; lv <- function(v, a, b) (v >= a & v < b) * y0
x[, `:=`(p1 = lv(me, 0, 2000), p2 = lv(me, 2000, 2200), p3 = lv(me, 2200, 2400), o1 = lv(opp_elo, 0, 2000), o2 = lv(opp_elo, 2000, 2200), o3 = lv(opp_elo, 2200, 2400))]
f0 <- fit(x, extra = c("p1", "p2", "p3", "o1", "o2", "o3"), scale = scale_of(d, "loss", TRUE)); out$levels <- tab("Each level of Elo with its own trend", f0, x); rm(x, f0); invisible(gc())
x <- copy(d)[, miss := -100 * best]; add("Share of best moves", x, y = "miss")
x <- copy(d)[, err := 100 * serious]; add("Share of serious errors", x, y = "err")
for (g in list(list("reference ages 30-39", d[age >= 30]), list("years 2012-2023", d[year <= 2023]), list("playing in 2024 or later", d[last >= 2024]),
               list("stopped before 2024", d[last < 2024]), list("panel players only", d[id %in% d[, uniqueN(year), by = id][V1 >= 3, id]]))) {
  add(paste("Engine:", g[[1]]), g[[2]]); addr(paste("Rating:", g[[1]]), g[[2]])
}

# What the small budget adds: the same model on the games evaluated at both budgets.
k <- merge(d[, .(game_id, white)], h[, .(game_id, white)], by = c("game_id", "white"))
lo <- d[k, on = c("game_id", "white")]; hi <- h[k, on = c("game_id", "white")]
stopifnot(identical(lo$id, hi$id), identical(lo$game_id, hi$game_id))
fl <- fit(lo); fh <- fit(hi); gap <- fh$psi - fl$psi
out$lo <- tab("Games at both budgets: 1,000 nodes", fl, lo); out$hi <- tab("Games at both budgets: 25,000 nodes", fh, hi)
out$gap <- tab("Games at both budgets: 25,000 minus 1,000", list(b = fh$b - fl$b, psi = gap, n = fl$n, players = fl$players), lo)

# The same difference between players of equal Elo instead of within players: more precise, but it assumes that
# what the small budget misses depends on age and not on the generation.
across <- function(x) {
  X <- cbind(banded(x$age), 1, x$age, x$elo, x$opp_elo, x$opp_loss, outer(x$year, sort(unique(x$year))[-1], "==") * 1)
  B <- solve(crossprod(X)); b <- B %*% crossprod(X, x$loss); s <- -b[7]
  list(b = -b[1:4] / s, psi = -(X * as.vector(x$loss - X %*% b)) %*% B[, 1:4] / s)
}
al <- across(lo); ah <- across(hi)
out$gap2 <- tab("Games at both budgets: 25,000 minus 1,000, between players", list(b = ah$b - al$b, psi = ah$psi - al$psi, n = fl$n, players = fl$players), lo)

# The main result plus each difference. Both come partly from the same games, so they are added row by row.
both <- fm$psi; i <- d[k, on = c("game_id", "white"), which = TRUE]; both[i, ] <- both[i, ] + gap
fc <- list(b = fm$b + fh$b - fl$b, psi = both, n = fm$n, players = fm$players)
out$corrected <- tab("Engine: corrected to 25,000 nodes", fc, d)
two <- fm$psi; two[i, ] <- two[i, ] + ah$psi - al$psi
out$corrected2 <- tab("Engine: corrected to 25,000 nodes, between players", list(b = fm$b + ah$b - al$b, psi = two, n = fm$n, players = fm$players), d)
out$diffc <- tab("Engine corrected minus rating", list(b = fc$b - fr$b, psi = fc$psi - fr$psi, n = fm$n, players = fm$players), d)

r <- rbindlist(out); r[, `:=`(low = decline - 1.96 * se, high = decline + 1.96 * se)]
num <- c("decline", "se", "low", "high"); fwrite(copy(r)[, (num) := lapply(.SD, round, 3), .SDcols = num], "intermediate/mq_age_decline.csv")
print(dcast(r[, .(measure = factor(measure, unique(measure)), band = factor(band, unique(band)), v = sprintf("%.1f (%.1f)", decline, se))], measure ~ band, value.var = "v"))
print(unique(r[, .(measure, player_games, players)]))
cat(sprintf("Loss per 100 Elo between players: %.3f points\n", 100 * fm$scale))

# Curve: straight lines between knots every five years, flat before 40.
kn <- seq(40, 75, 5); ages <- 40:85; G <- hinge(ages, kn)
cv <- function(name, f) { V <- two_way(f$psi, d$id, d$game_id); data.table(measure = name, age = ages, change = as.vector(G %*% f$b), se = sqrt(rowSums((G %*% V) * G))) }
z <- rbind(cv("Engine", fit(d, basis = hinge(d$age, kn))), cv("Rating", rating(d, hinge(d$age, kn))))
fwrite(z[, `:=`(change = round(change, 1), se = round(se, 1))], "intermediate/mq_age_curve.csv")
print(dcast(z[age %% 5 == 0], age ~ measure, value.var = c("change", "se")))

# The same player from one year to the next, with nobody as reference.
# A stronger opponent makes a player lose more per move, so the opponent's Elo is in the equation. But a given Elo
# stands for better play every year (R/mq_panel_drift.R). Without year effects, that rise in the opponents' play would
# be read as the player getting worse. So the opponent's Elo is raised by the drift since 2012 before fitting.
# Rows: Engine = corrected with the main drift; "low drift" = with the smaller conversion into Elo (own Elo only,
# 62 per decade instead of 105); "uncorrected" = opponents' Elo as listed, published until 26 December 2026;
# "Rating plus drift" = the change in rating plus the drift, a second route to the same quantity.
full <- function(age) { x <- cbind(pmin(age, 40) - 40, banded(age)); colnames(x) <- c("25-39", bands); x }
g <- fread("intermediate/mq_drift.csv")[measure == "Main"]; drift <- g$drift_decade / 10; sd_drift <- max(g$se, g$se_years) / 10
low_drift <- drift * g$elo100 / 100 / fm$scale                       # the loss change divided by the slope of the own Elo alone
same <- function(k) fit(copy(d)[, opp_elo := opp_elo + k * (year - 2012)], basis = full(d$age), adj = FALSE, years = FALSE)
b0 <- same(0); b1 <- same(drift); b2 <- same(low_drift); rr <- rating(d, full(d$age), years = FALSE)
one <- function(f, extra = 0) data.table(band = c("25-39", bands), change = as.vector(f$b), se = sqrt(diag(two_way(f$psi, d$id, d$game_id)) + extra^2))
by_drift <- as.vector(b1$b - b0$b) / drift                            # Elo a year per Elo a year of drift
tot <- rbindlist(list(Engine = one(b1, by_drift * sd_drift), "Engine, low drift" = one(b2, by_drift * sd_drift), "Engine, uncorrected" = one(b0), Rating = one(rr),
                      "Rating plus drift" = one(rr, sd_drift)[, change := change + drift]), idcol = "measure")
fwrite(tot[, `:=`(change = round(change, 2), se = round(se, 2))], "intermediate/mq_age_total.csv"); print(dcast(tot[, .(measure = factor(measure, unique(measure)), band, v = sprintf("%.1f (%.1f)", change, se))], measure ~ band, value.var = "v"))
cat(sprintf("Drift used: %.1f and %.1f Elo a year (SE %.2f)\n", drift, low_drift, sd_drift))
