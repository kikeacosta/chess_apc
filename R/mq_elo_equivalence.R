# Elo ratings that stand for the same quality of play in different years, 1995-2026.
#
# Usage: Rscript R/mq_elo_equivalence.R ROOT PART     PART = main | checks1 | checks2 | checks3 (two at a time in 16 GB), then join
# Reads  data/move_quality_lumbra_2015/review.parquet   one row per player and game, 1995-2026, two databases, without
#        correspondence and online games (made by R/mq_lumbra_review_2015.R ROOT prep; ratings under 2000 since March 2024 are on the scale before FIDE's reform)
# Writes intermediate/mq_elo_equivalence.csv        for each rating of 1995 and each year, the rating with the same loss per move
#        intermediate/mq_elo_equivalence_checks.csv the same for 2020 and the last year, with other samples and models
#        intermediate/mq_elo_equivalence_raw.csv    mean loss by Elo and period, no model, games between similar ratings
#
# Loss per move = curve in own Elo + curve in opponent's Elo + year + (both curves may change smoothly with time)
#                 + database (a gap free in every year 2012-2025, also depending on both Elos) + age bands + colour.
# 2026, only in TWIC, takes the gap of 2025, as in the main model of docs/S4_move_quality.html, section 11.5.
# Two players rated E in 1995 are matched with two players rated E' in year t when the model gives the same loss. Unlike
# R/mq_panel_drift.R, the drift may differ by level, and no single "loss per Elo point" is needed.
# `elo` uses a smooth curve over the years, `elo_year` the effect of each single year. Intervals: 1000 draws from the
# estimates, with errors clustered by player and by game, plus the scatter of the single years around the curve.
suppressPackageStartupMessages({ library(data.table); library(arrow); library(splines) }); setDTthreads(4)
a <- commandArgs(trailingOnly = TRUE); root <- if (length(a) >= 1) a[1] else "."; todo <- if (length(a) >= 2) a[2] else "main"
if (todo != "join") d <- as.data.table(read_parquet(file.path(root, "data/move_quality_lumbra_2015/review.parquet"),
                                col_select = c("year", "white", "elo", "age", "opp_elo", "opp_age", "loss", "run", "tw", "g", "p")))
if (todo != "join") for (v in c("white", "loss")) set(d, j = v, value = as.numeric(d[[v]]))
if (todo != "join") cat(nrow(d), "player-games,", uniqueN(d$g), "games,", uniqueN(d$p), "players\n")

# ---- least squares with one effect per year, in pieces of whole games; covariance clustered by player and by game.
# The year columns are never built: their products are sums by year. The result is that of ordinary least squares.
# Coefficients: the years, then the columns of Xf.
pieces <- function(g, m = 200000) {
  n <- length(g); e <- integer(); s <- 0
  while (s < n) { t <- min(s + m, n); while (t < n && g[t + 1] == g[t]) t <- t + 1; e <- c(e, t); s <- t }
  Map(seq.int, c(0, head(e, -1)) + 1, e)
}
ols <- function(d, Xf, yr, cov = TRUE) {
  z <- pieces(d$g); ny <- length(yr); yi <- match(d$year, yr); K <- 0; M <- 0
  add <- function(A, x, i, n) { r <- rowsum(x, i, reorder = FALSE); if (is.null(A)) A <- matrix(0, n, ncol(x)); k <- as.integer(rownames(r)); A[k, ] <- A[k, ] + r; A }
  M <- NULL; for (i in z) { X <- cbind(Xf(d[i]), d$loss[i]); K <- K + crossprod(X); M <- add(M, X, yi[i], ny) }
  q <- ncol(K) - 1; j <- 1:q; n <- tabulate(yi, ny)
  B <- solve(rbind(cbind(diag(n), M[, j]), cbind(t(M[, j]), K[j, j])), tol = 1e-20); b <- drop(B %*% c(M[, q + 1], K[j, q + 1]))
  if (!cov) return(list(b = b))
  u <- unique(d$p); pi <- match(d$p, u); np <- length(u); S <- NULL; Y <- matrix(0, np, ny); yy <- numeric(ny); yx <- NULL; xx <- 0
  for (i in z) {
    X <- Xf(d[i]); r <- d$loss[i] - drop(X %*% b[-(1:ny)]) - b[yi[i]]; w <- X * r
    S <- add(S, w, pi[i], np); h <- rowsum(r, (yi[i] - 1) * np + pi[i], reorder = FALSE); k <- as.integer(rownames(h)); Y[k] <- Y[k] + h
    k <- which(diff(d$g[i]) == 0); y <- yi[i][k]                                  # the two players of a game
    yy <- yy + 2 * tabulate2(r[k] * r[k + 1], y, ny); yx <- add(yx, w[k, ] * r[k + 1] + w[k + 1, ] * r[k], y, ny); c2 <- crossprod(w[k, ], w[k + 1, ]); xx <- xx + c2 + t(c2)
  }
  list(b = b, V = B %*% (crossprod(cbind(Y, S)) + rbind(cbind(diag(yy), yx), cbind(t(yx), xx))) %*% B)
}
tabulate2 <- function(x, i, n) { o <- numeric(n); s <- rowsum(x, i); o[as.integer(rownames(s))] <- s; o }

# ---- curves. L: level of play. L2: the simpler curve that may change with time or database. Zero at 2200.
at0 <- function(f) { z <- f(2200); function(x) sweep(f(x), 2, z) }
L  <- at0(function(x) unclass(ns(x, knots = c(2000, 2200, 2400), Boundary.knots = c(1700, 2650)))[, , drop = FALSE])
L2 <- at0(function(x) unclass(ns(x, knots = 2200, Boundary.knots = c(1800, 2600)))[, , drop = FALSE])
ages <- function(g) cbind(pmin(g, 40), pmin(pmax(g - 40, 0), 10), pmin(pmax(g - 50, 0), 10), pmin(pmax(g - 60, 0), 10), pmax(g - 70, 0))
cross <- function(A, B) do.call(cbind, lapply(seq_len(ncol(A)), function(j) A[, j] * B))

at <- function(f, x) { u <- unique(x); f(u)[match(x, u), , drop = FALSE] }              # curves evaluated once per different rating

equivalence <- function(d, levels, draws = 1000, free = TRUE) {      # free: the gap between databases may change every year
  yr <- sort(unique(d$year)); y0 <- yr[1]; two <- uniqueN(d$tw) > 1
  kn <- c(2005, 2015); kn <- kn[kn > y0 + 3 & kn < max(yr) - 3]; if (!length(kn)) kn <- median(yr)
  Tm <- { f <- function(t) unclass(ns(t, knots = kn, Boundary.knots = range(yr)))[, , drop = FALSE]; function(t) sweep(f(t), 2, f(y0)) }
  shared <- if (two) intersect(unique(d$year[d$tw == 1]), unique(d$year[d$tw == 0])); shared <- if (free) sort(shared)   # years with both databases
  gap <- function(x) if (is.null(shared)) x$tw else x$tw * outer(pmin(x$year, max(shared)), shared, `==`)
  tab <- Tm(yr); band <- c(TRUE, max(d$age) > c(40, 50, 60, 70))                       # age bands with players in them
  # columns that depend on the two ratings and the year: evaluated on the data, and on two equal ratings
  part <- function(e, o, year) { a <- at(L2, e); b <- at(L2, o); cbind(at(L, e), at(L, o), cross(tab[match(year, yr), , drop = FALSE], cbind(a, b))) }
  X <- function(x) cbind(part(x$elo, x$opp_elo, x$year), x$white - 0.5, sweep(ages(x$age), 2, ages(35))[, band, drop = FALSE],
                         if (two) cbind(gap(x), x$tw * cbind(at(L2, x$elo), at(L2, x$opp_elo))))
  f <- ols(d, X, yr, draws > 0); ny <- length(yr); iy <- 1:ny; ip <- ny + seq_len(ncol(part(2200, 2200, y0)))
  # year effects -> smooth curve, and scatter around it
  S <- cbind(1, tab); H <- S %*% solve(crossprod(S), t(S))
  v <- f$b[iy]; sig2 <- sum((v - H %*% v)^2) / (ny - ncol(S))
  grid <- seq(1400, 2800, 5); P <- lapply(yr, function(t) part(grid, grid, rep(t, length(grid))))
  solve_for <- function(b, shock = 0) {
    v <- b[iy] + shock; s <- drop(H %*% v); q <- b[ip]
    target <- approx(grid, s[1] + P[[1]] %*% q, levels)$y
    inv <- function(z) { z <- drop(z); m <- which.min(z); if (m < 5) return(rep(NA_real_, length(levels))); k <- cummax(rev(z[1:m])); approx(k, rev(grid[1:m]), target, ties = "ordered")$y }
    list(sapply(seq_along(yr), function(i) inv(s[i] + P[[i]] %*% q)), sapply(seq_along(yr), function(i) inv(v[i] + P[[i]] %*% q)))
  }
  m <- solve_for(f$b); out <- data.table(elo_start = rep(levels, each = ny), start = y0, year = rep(yr, length(levels)), elo = as.vector(t(m[[1]])), elo_year = as.vector(t(m[[2]])))
  if (!draws) return(out)
  R <- chol(f$V + diag(1e-14, length(f$b))); set.seed(1)
  D <- replicate(draws, solve_for(f$b + drop(rnorm(length(f$b)) %*% R), rnorm(ny, 0, sqrt(sig2)))[[1]])
  D <- array(D, c(length(levels), ny, draws)); q <- function(p) as.vector(t(apply(D, 1:2, quantile, p, na.rm = TRUE)))
  out[, `:=`(low = q(0.025), high = q(0.975))][]
}
published <- function(e, year) fifelse(year >= 2024 & e < 2000, 0.6 * e + 800, e)      # FIDE's reform of March 2024

if (todo == "main") {
# ---- no model: mean loss by level and period, ratings at most 100 apart
w <- d[abs(elo - opp_elo) <= 100, .(loss = round(mean(loss), 3), player_games = .N),
       keyby = .(period = cut(year, c(1994, 1999, 2004, 2009, 2014, 2019, 2026), labels = c("1995-1999", "2000-2004", "2005-2009", "2010-2014", "2015-2019", "2020-2026")),
                 source = fifelse(tw == 1, "TWIC", "Lumbra"), elo = floor((elo + opp_elo) / 200) * 100)][elo %between% c(1600, 2700)]
fwrite(w, "intermediate/mq_elo_equivalence_raw.csv"); print(dcast(w, elo ~ period + source, value.var = "loss"))
# ---- the model
lev <- seq(2000, 2600, 100)
r <- equivalence(d, lev)
for (v in c("elo", "low", "high")) set(r, j = paste0(v, "_published"), value = published(r[[v]], r$year))
num <- setdiff(names(r), c("elo_start", "start", "year")); fwrite(copy(r)[, (num) := lapply(.SD, round, 1), .SDcols = num], "intermediate/mq_elo_equivalence.csv")
print(dcast(r[year %in% c(1995, 2000, 2005, 2010, 2015, 2020, 2026)], year ~ elo_start, value.var = "elo", fun.aggregate = function(x) round(x)[1]))
print(r[year %in% c(2020, 2026), .(elo_start, year, elo = round(elo), low = round(low), high = round(high), published = round(elo_published))])

}

# ---- checks: estimates only
ck <- function(m, x, ...) { z <- equivalence(x, seq(2000, 2600, 200), 0, ...); z <- z[year %in% c(2020, max(year))]; cat(m, "|", z[, paste(elo_start, year, round(elo))], sep = "  ", "\n"); z[, .(check = m, elo_start, start, year, elo)] }
part_file <- function(i) file.path(root, "data/move_quality_lumbra_2015/results", paste0("elo_equivalence_", i, ".csv"))
if (todo == "checks1") fwrite(rbind(ck("Main", d),
                                    ck("One gap between the databases for all the years", d, free = FALSE),
                                    ck("Ratings at most 200 apart", d[abs(elo - opp_elo) <= 200])), part_file(1))
if (todo == "checks2") fwrite(rbind(ck("Both players rated 2000 or more", d[elo >= 2000 & opp_elo >= 2000]),
                                    ck("Both players aged 25 to 39", d[age < 40 & opp_age >= 25 & opp_age < 40]),
                                    ck("Without probable transcription errors", d[run < 6])), part_file(2))
if (todo == "checks3") fwrite(rbind(ck("Without 2020 and 2021", d[!year %in% 2020:2021]),
                                    ck("Only Lumbra, 1995-2025", d[tw == 0]),
                                    ck("Only TWIC, 2012-2026", d[tw == 1])), part_file(3))
if (todo == "join") fwrite(rbindlist(lapply(1:3, function(i) fread(part_file(i))))[, elo := round(elo, 1)], "intermediate/mq_elo_equivalence_checks.csv")
