# Simulated Elo worlds, step 2: the simulator.
#
# Every player has a true strength (on the Elo scale) and a rating. Strength follows age, by rules we set; results are
# drawn from the two strengths; the rating moves only with results, by the FIDE rules. The careers are real
# (R/sim_elo_prep.R): who plays, birth years, entry year and rating, active years, games a year.
#
# Strength. Yearly change after 35 by age, the same for every birth year: about -3.5 Elo at 45, -4.1 at 55, -6 at 65,
#   -11.5 at 75 (measured by the engine, docs/S4_move_quality.html), plus a random yearly step (SD 15; in C and D tuned). In C and D it also depends on
#   the level: weaker adults lose less, and have better and worse years that do not last (both tuned to the real ones, the same
#   for every birth year). World D adds
#   a cohort difference of known size: (birth year - 1950)/10 * k(age), k = 0 up to 50 and -3.6 from 70 on, also before 2005.
# Games. In every month the players are ordered by rating plus noise (SD `spread`) and neighbours meet. In C and D 60%
#   of games are inside the federation and 20% inside the age group (under 18 or not), as in TWIC (intermediate/sim_elo_mixing.csv). Draws are up to 35%.
# Rating. Updated every month with the ratings at its start; differences are cut at 400, as FIDE does.
#
# Worlds
#   A  constant rules: K = 20, everyone active plays 10 games a year; no player improves or enters underrated
#   B  A + real games a year + real K rules (15, and 20 from July 2014; 10 after reaching 2400; 25/30/40 for the
#      first 30 games; 40 up to the year of the 18th birthday and below 2300, from July 2014)
#   C  B + juniors who improve and enter underrated (values from step=calibrate) + rating floor (whoever falls below
#      that year's floor leaves) + players who quit lose 5 Elo a year more in their last three years (40 and over)
#   D  C + the cohort difference
# The rating reform of 2024 is not simulated; like the real ratings, those of 2025-26 are on the old scale.
#
# Usage: Rscript R/sim_elo.R step=calibrate [iter=6]   (goes on from the file)   writes intermediate/sim_elo_calibration.csv
#        Rscript R/sim_elo.R world=A,B,C,D seeds=1,2,3 [local=0]        writes data/sim_elo/sim_<world>_<seed>.rds
#   local = share of games played inside the player's own federation (0 = one single pool; default 0.6 in C and D)
#   burn = years played before 2005, so that ratings start with their usual delay; tag = suffix for variants;
#   without = juniors|floor|quit leaves one mechanism of C and D out
#   Sensitivity to the assumptions (each with its own tag):
#   level = 0.5: players of 1600 decline 50% faster than those of 2000, and those of 2400 50% slower; -0.5 the reverse
#   juniors = 0.7: improvement and underrating of the young times 0.7;  quit = extra yearly loss before quitting
#   ageing = 1.5: decline after 35 times 1.5;  step_sd = SD of the yearly random step of strength
#   agemix = share of games of the under-18s and of adults played inside their own age group
suppressPackageStartupMessages(library(data.table)); setDTthreads(2)
opt <- list(step = "run", world = "C", seeds = "1", iter = "6", local = "auto", spread = "150", burn = "15", without = "", level = "0", juniors = "1", quit = "5", ageing = "1", step_sd = "auto", agemix = "auto", tag = "")
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- sub(".*=", "", x)
S <- readRDS("data/sim_elo/careers.rds"); pl <- S$players; N <- nrow(pl)
by <- fifelse(is.na(pl$birth_year), 1980L, as.integer(pl$birth_year)); fed <- as.integer(factor(pl$federation, exclude = NULL))
coh <- (by - 1950) / 10; ent <- pl$entry - 2004L                                  # column of the first list
act_real <- S$active; games_real <- S$games
last <- max.col(act_real, "last"); quits <- last + 2004L <= 2023L                 # last active list

ages <- 0:120
decline <- approx(c(0, 35, 45, 55, 65, 75, 85, 120), c(0, 0, -3.5, -4.1, -6, -11.5, -17, -17), ages)$y
k_true <- approx(c(0, 50, 70, 120), c(0, 0, -3.6, -3.6), ages)$y
u_ages <- c(6, 9, 12, 15, 18, 22, 30, 45, 60, 75)                                # underrating at entry, by age (linear between)
faster <- pmax(1 + as.numeric(opt$level) * (2000 - pmin(pmax(pl$r0, 1200), 2600)) / 400, 0) * as.numeric(opt$ageing)
jun <- as.numeric(opt$juniors); quit_loss <- as.numeric(opt$quit); 
lv <- c(0, 1400, 1600, 1800, 2000, 2200, 3000); lv_at <- c(1250, 1500, 1700, 1900, 2100, 2350)        # bands of rating, and where their values are placed
cal_file <- "intermediate/sim_elo_calibration.csv"

simulate <- function(world, seed, cal, local = opt$local, spread = 150) {
  own <- function(x, real) if (x == "auto") real * (world %in% c("C", "D")) else as.numeric(x)          # shares measured in TWIC (sim_elo_mixing.csv)
  local <- own(local, 0.6); agemix <- own(opt$agemix, 0.2)
  set.seed(seed); real <- world != "A"; full <- world %in% c("C", "D"); has <- function(x) full && opt$without != x
  growth <- if (has("juniors")) approx(cal[what == "growth", age], cal[what == "growth", value], ages, yleft = cal[what == "growth", value][1], yright = 0)$y else 0 * ages
  under <- if (has("juniors")) approx(u_ages, cal[what == "under", value], ages, rule = 2)$y else 0 * ages
  step_sd <- if (opt$step_sd != "auto") as.numeric(opt$step_sd) else if (full && !is.null(cal) && any(cal$what == "step")) cal[what == "step", value] else 15
  at_level <- function(what_, x) if (full && !is.null(cal) && any(cal$what == what_)) approx(lv_at, cal[what == what_, value], x, rule = 2)$y else 0 * x
  # strength: change in the year that ends at list t, at the age at its start
  dstr <- function(t, level = if (t > 1) th else pl$r0) {
    a <- pmin(pmax(t + 2003L - by, 0L), 120L) + 1L
    x <- decline[a] * faster + jun * growth[a] * talent
    if (world == "D") x <- x + coh * k_true[a]
    if (has("quit") && t > 1) x <- x - quit_loss * (quits & t > last - 3L & a > 40L)
    old <- a > 25L & !is.na(level); x[old] <- x[old] + at_level("level", level[old]); x
  }
  talent <- if (full) pmax(rnorm(N, 1, 0.4), 0) else rep(1, N)
  act <- act_real; R <- th <- rep(NA_real_, N); top <- logical(N); played <- fifelse(pl$new, 0, 100)
  out <- matrix(NA_real_, N, 22); strength <- matrix(NA_real_, N, 22); gone <- logical(N)
  play_year <- function(t, g) {
    form <- rnorm(N) * at_level("form", fifelse(is.na(R), 1800, R))                  # good or bad year, gone the next
    ch <- dstr(t) + rnorm(N, 0, step_sd); yr <- t + 2004L; a <- yr - 1L - by          # list year t, games played in yr - 1
    id <- rep.int(seq_len(N), g); mo <- sample.int(12L, length(id), TRUE); ix <- split(id, mo)
    for (m in 1:12) {
      th <<- th + ch / 12
      i <- ix[[as.character(m)]]; if (length(i) < 2) next
      key <- R[i] + rnorm(length(i), 0, spread)
      o <- order(if (local > 0) ifelse(runif(length(i)) < local, fed[i], 0L) else rep(0L, length(i)), if (agemix > 0) ifelse(runif(length(i)) < agemix, 1L + (a[i] < 18L), 0L) else rep(0L, length(i)), key)
      i <- i[o]; n2 <- length(i) %/% 2; x <- i[2 * seq_len(n2) - 1]; z <- i[2 * seq_len(n2)]
      ok <- x != z; x <- x[ok]; z <- z[ok]
      p <- 1 / (1 + 10^((th[z] + form[z] - th[x] - form[x]) / 400)); dr <- 1.4 * p * (1 - p); r <- runif(length(p))
      s <- fifelse(r < p - dr / 2, 1, fifelse(r < p + dr / 2, 0.5, 0))
      e <- s - 1 / (1 + 10^(pmin(pmax(R[z] - R[x], -400), 400) / 400))
      q <- data.table(i = c(x, z), e = c(e, -e))[, .(e = sum(e), n = .N), by = i]
      if (real) {
        late <- yr - 1L > 2014L || (yr - 1L == 2014L && m > 6); fresh <- played[q$i] < 30
        K <- if (late) fifelse(top[q$i], 10, fifelse(fresh | (a[q$i] <= 18 & R[q$i] < 2300), 40, 20)) else
          fifelse(top[q$i], 10, fifelse(fresh, if (yr - 1L < 2011L || (yr - 1L == 2011L && m <= 6)) 25 else 30, 15))
        if (late) K <- pmin(K, 700 / q$n)
      } else K <- 20
      R[q$i] <<- R[q$i] + K * q$e; played[q$i] <<- played[q$i] + q$n
      top[q$i] <<- top[q$i] | R[q$i] >= 2400
    }
  }
  # Burn-in with the players of the 2005 list, so that ratings start with the usual delay behind strength. It takes `burn`
  # years, but each player plays only from the year they were first listed: a long delay needs a long time on the lists.
  i0 <- which(ent == 1L); burn <- as.integer(opt$burn); steps <- (2L - burn):1L
  th[i0] <- pl$r0[i0]; for (t in steps) th[i0] <- th[i0] - dstr(t)[i0]
  g06 <- if (real) games_real[, 2] else 10L; g06 <- fifelse(ent == 1L & act[, 1], as.integer(g06), 0L)
  since <- pmax(pl$first_ever - 2004L, steps[1])
  for (t in steps) {
    j <- i0[since[i0] == t]; R[j] <- th[j] + rnorm(length(j), 0, 50); top[j] <- R[j] >= 2400
    play_year(t, fifelse(is.na(R), 0L, g06))
  }
  for (t in 1:22) {
    if (t > 1) {
      play_year(t, fifelse(gone | is.na(R), 0L, if (real) games_real[, t] else 10L * (act[, t] & act[, t - 1])))
    }
    adult <- which(act[, t] & !gone & !is.na(R) & t + 2004L - by >= 25L)
    now <- which(ent == t & t > 1L)
    if (length(now)) {                                                           # entry ratings are measured against today's pool
      a <- pmin(pmax(t + 2004L - by[now], 0L), 120L) + 1L
      R[now] <- pl$r0[now]; top[now] <- R[now] >= 2400
      th[now] <- R[now] + mean(th[adult] - R[adult]) + jun * under[a] + rnorm(length(now), 0, 80)
    }
    if (has("floor") && t > 1) gone <- gone | (!is.na(R) & R < S$floor[t] & ent < t)
    show <- act[, t] & !gone & !is.na(R); out[show, t] <- R[show]; strength[show, t] <- th[show]
  }
  out <- round(out); strength <- round(strength); storage.mode(out) <- storage.mode(strength) <- "integer"
  list(rating = out, strength = strength)
}

# Mean yearly change of the simulated ratings by age, first year on the lists and later: as in sim_elo_prep.R
by_age <- function(M) {
  d <- rbindlist(lapply(2:22, function(t) { j <- which(!is.na(M[, t]) & !is.na(M[, t - 1]) & !is.na(pl$birth_year))
    data.table(year = t + 2004L, age = t + 2003L - by[j], change = M[j, t] - M[j, t - 1], prev = M[j, t - 1], tenure = fifelse(pl$new[j] & ent[j] == t - 1L, "first", "later")) }))
  d
}

if (opt$step == "calibrate") {
  # Matched: the changes of the under-25s, those of the first year on the lists, and at 40 and over how the mean change differs between bands of
  # rating, its spread, and how far a change
  # is followed by another in the same direction (which tells lasting changes of strength from good and bad years). Not matched: the general level of adult losses, how they grow with age, the drift, and everything by birth year.
  tg <- fread("intermediate/sim_elo_targets_age.csv"); ga <- c(6, 8, 10, 12, 14, 16, 18, 20, 22, 24); near <- function(x, at) at[max.col(-abs(outer(x, at, "-")), "first")]
  tl <- tg[tenure == "later" & age < 26, .(real = weighted.mean(change, n)), keyby = .(at = near(age, ga))]
  tf <- tg[tenure == "first", .(real = weighted.mean(change, n)), keyby = .(at = near(age, u_ages))]
  cal <- if (file.exists(cal_file)) fread(cal_file) else rbind(data.table(what = "growth", age = ga, value = pmax(tl$real, 0) + 15), data.table(what = "under", age = u_ages, value = 2 * pmax(tf$real, 0)))
  band <- function(d) d[age >= 40 & age <= 90, .(m = mean(change), s = sd(change), n = .N), keyby = .(b = pmin(findInterval(prev, lv), 6L))]
  if (!file.exists("data/sim_elo/real.rds")) stop("run R/sim_elo_validate.R name=none first")
  rb <- band(by_age(readRDS("data/sim_elo/real.rds")$rating))
  lag1 <- function(M) { z <- rbindlist(lapply(2:21, function(t) { a <- t + 2003L - pl$birth_year; j <- which(!is.na(M[, t - 1] + M[, t] + M[, t + 1]) & !is.na(a) & a >= 40 & a <= 90); list(x = M[j, t] - M[j, t - 1], y = M[j, t + 1] - M[j, t]) })); cor(z$x, z$y) }
  rl <- lag1(readRDS("data/sim_elo/real.rds")$rating); if (!any(cal$what == "step")) cal <- rbind(cal, data.table(what = "step", age = NA, value = 24))
  if (!any(cal$what == "level")) cal <- rbind(cal, data.table(what = "level", age = lv_at, value = 0), data.table(what = "form", age = lv_at, value = 40))
  for (it in seq_len(as.integer(opt$iter))) {
    M <- simulate("C", 100 + it, cal)$rating; d <- by_age(M); el1 <- rl - lag1(M)
    sl <- d[tenure == "later" & age < 26, .(sim = mean(change)), keyby = .(at = near(age, ga))]; sf <- d[tenure == "first", .(sim = mean(change)), keyby = .(at = near(age, u_ages))]
    sb <- band(d); eb <- rb$m - sb$m; eb_c <- eb - weighted.mean(eb, rb$n); el <- tl$real - sl$sim; ef <- tf$real - sf$sim
    cat(sprintf("iteration %d: later, real - simulated: %s | first year: %s | later 25-39 %.1f, 40-59 %.1f, 60+ %.1f\n", it, paste(round(el, 1), collapse = " "), paste(round(ef, 1), collapse = " "),
                d[tenure == "later" & between(age, 25, 39), mean(change)], d[tenure == "later" & between(age, 40, 59), mean(change)], d[tenure == "later" & age >= 60, mean(change)]))
    cat("   by rating, real - simulated: mean", paste(round(eb, 1), collapse = " "), "| SD", paste(round(rb$s - sb$s, 1), collapse = " "), sprintf("| lag-1 correlation %.3f, step %.1f", el1, cal[what == "step", value]), "\n")
    fwrite(copy(cal)[, value := round(value, 2)], cal_file)
    if (it < as.integer(opt$iter)) { cal[what == "growth", value := pmax(value + 0.8 * el, 0)]; cal[what == "under", value := value + 1.5 * ef]
      cal[what == "step", value := sqrt(pmin(pmax(value^2 + 8000 * el1, 0), 45^2))]
      cal[what == "level", value := value + 0.8 * eb_c]; cal[what == "form", value := sqrt(pmin(pmax(value^2 + (rb$s^2 - sb$s^2) / 0.12, 0), 200^2))] }
  }
} else {
  cal <- if (file.exists(cal_file)) fread(cal_file) else NULL
  for (w in strsplit(opt$world, ",")[[1]]) for (s in as.integer(strsplit(opt$seeds, ",")[[1]])) {
    t0 <- Sys.time(); r <- simulate(w, s, cal, spread = as.numeric(opt$spread))
    saveRDS(r, sprintf("data/sim_elo/sim_%s%s_%d.rds", w, opt$tag, s), compress = FALSE)
    d <- by_age(r$rating); cat(sprintf("%s%s seed %d: %.0f s; yearly change 25-39 %.1f, 40-49 %.1f, 60-69 %.1f, 70+ %.1f; strength minus rating of adults 2005 %.0f, 2026 %.0f\n", w, opt$tag, s, as.numeric(Sys.time() - t0, units = "secs"),
      d[between(age, 25, 39), mean(change)], d[between(age, 40, 49), mean(change)], d[between(age, 60, 69), mean(change)], d[age >= 70, mean(change)],
      { j <- by <= 1980; mean((r$strength - r$rating)[j, 1], na.rm = TRUE) }, { j <- by <= 2001; mean((r$strength - r$rating)[j, 22], na.rm = TRUE) }))
  }
}
