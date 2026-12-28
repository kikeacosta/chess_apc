# Simulated Elo worlds, step 2: the simulator, FIRST VERSION, kept because the figures of docs/S6_simulated_worlds.html come from it.
# World C was later rebuilt in R/sim_elo.R (weaker players, good and bad years, who meets whom). Neither version meets all the
# criteria of R/sim_elo_validate.R.
#
# Every player has a true strength (on the Elo scale) and a rating. Strength follows age, by rules we set; results are
# drawn from the two strengths; the rating moves only with results, by the FIDE rules. The careers are real
# (R/sim_elo_prep.R): who plays, birth years, entry year and rating, active years, games a year.
#
# Strength. Yearly change after 35 by age, the same for every birth year: about -3.5 Elo at 45, -4.1 at 55, -6 at 65,
#   -11.5 at 75 (measured by the engine, docs/S4_move_quality.html), plus a random yearly step (SD 15). World D adds
#   a cohort difference of known size: (birth year - 1950)/10 * k(age), k = 0 up to 50 and -3.6 from 70 on.
# Games. In every month the players are ordered by rating plus noise (SD `spread`) and neighbours meet. Draws are up to 35%.
# Rating. Updated every month with the ratings at its start; differences are cut at 400, as FIDE does.
#
# Worlds
#   A  constant rules: K = 20, everyone active plays 10 games a year; no player improves or enters underrated
#   B  A + real games a year + real K rules (15, and 20 from July 2014; 10 after reaching 2400; 25/30/40 for the
#      first 30 games; 40 under 18 and below 2300 from July 2014)
#   C  B + juniors who improve and enter underrated (values from step=calibrate) + rating floor (whoever falls below
#      that year's floor leaves) + players who quit lose 5 Elo a year more in their last three years (40 and over)
#   D  C + the cohort difference
# The rating reform of 2024 is not simulated; like the real ratings, those of 2025-26 are on the old scale.
#
# Usage: Rscript R/sim_elo_v1.R step=calibrate [iter=6]   (goes on from the file)   writes intermediate/sim_elo_calibration_v1.csv
#        Rscript R/sim_elo_v1.R world=A,B,C,D seeds=1,2,3 [local=0]        writes data/sim_elo/sim_<world>_<seed>.rds
#   local = share of games played inside the player's own federation (0 = one single pool)
#   burn = years played before 2005, so that ratings start with their usual delay; early = 1: in world D the cohort difference exists before 2005 too; tag = suffix for variants;
#   without = juniors|floor|quit leaves one mechanism of C and D out
#   Sensitivity to the assumptions (each with its own tag):
#   level = 0.5: players of 1600 decline 50% faster than those of 2000, and those of 2400 50% slower; -0.5 the reverse
#   juniors = 0.7: improvement and underrating of the young times 0.7;  quit = extra yearly loss before quitting
#   ageing = 1.5: decline after 35 times 1.5;  step_sd = SD of the yearly random step of strength
#   agemix = share of games of the under-18s and of adults played inside their own age group
suppressPackageStartupMessages(library(data.table)); setDTthreads(2)
opt <- list(step = "run", world = "C", seeds = "1", iter = "6", local = "0", spread = "150", burn = "15", without = "", level = "0", juniors = "1", quit = "5", ageing = "1", step_sd = "15", agemix = "0", early = "0", tag = "")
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
jun <- as.numeric(opt$juniors); quit_loss <- as.numeric(opt$quit); step_sd <- as.numeric(opt$step_sd); agemix <- as.numeric(opt$agemix)
cal_file <- "intermediate/sim_elo_calibration_v1.csv"

simulate <- function(world, seed, cal, local = 0, spread = 150) {
  set.seed(seed); real <- world != "A"; full <- world %in% c("C", "D"); has <- function(x) full && opt$without != x
  growth <- if (has("juniors")) approx(cal[what == "growth", age], cal[what == "growth", value], ages, yleft = cal[what == "growth", value][1], yright = 0)$y else 0 * ages
  under <- if (has("juniors")) approx(u_ages, cal[what == "under", value], ages, rule = 2)$y else 0 * ages
  # strength: change in the year that ends at list t, at the age at its start
  dstr <- function(t) {
    a <- pmin(pmax(t + 2003L - by, 0L), 120L) + 1L
    x <- decline[a] * faster + jun * growth[a] * talent
    if (world == "D" && (t > 1 || opt$early == "1")) x <- x + coh * k_true[a]
    if (has("quit") && t > 1) x <- x - quit_loss * (quits & t > last - 3L & a > 40L)
    x
  }
  talent <- if (full) pmax(rnorm(N, 1, 0.4), 0) else rep(1, N)
  act <- act_real; R <- th <- rep(NA_real_, N); top <- logical(N); played <- fifelse(pl$new, 0, 100)
  out <- matrix(NA_real_, N, 22); strength <- matrix(NA_real_, N, 22); gone <- logical(N)
  play_year <- function(t, g) {
    ch <- dstr(t) + rnorm(N, 0, step_sd); yr <- t + 2004L; a <- yr - 1L - by          # list year t, games played in yr - 1
    id <- rep.int(seq_len(N), g); mo <- sample.int(12L, length(id), TRUE); ix <- split(id, mo)
    for (m in 1:12) {
      th <<- th + ch / 12
      i <- ix[[as.character(m)]]; if (length(i) < 2) next
      key <- R[i] + rnorm(length(i), 0, spread)
      o <- if (local > 0) order(ifelse(runif(length(i)) < local, fed[i], 0L), key) else if (agemix > 0) order(ifelse(runif(length(i)) < agemix, 1L + (a[i] < 18L), 0L), key) else order(key)
      i <- i[o]; n2 <- length(i) %/% 2; x <- i[2 * seq_len(n2) - 1]; z <- i[2 * seq_len(n2)]
      ok <- x != z; x <- x[ok]; z <- z[ok]
      p <- 1 / (1 + 10^((th[z] - th[x]) / 400)); dr <- 1.4 * p * (1 - p); r <- runif(length(p))
      s <- fifelse(r < p - dr / 2, 1, fifelse(r < p + dr / 2, 0.5, 0))
      e <- s - 1 / (1 + 10^(pmin(pmax(R[z] - R[x], -400), 400) / 400))
      q <- data.table(i = c(x, z), e = c(e, -e))[, .(e = sum(e), n = .N), by = i]
      if (real) {
        late <- yr - 1L > 2014L || (yr - 1L == 2014L && m > 6); fresh <- played[q$i] < 30
        K <- if (late) fifelse(top[q$i], 10, fifelse(fresh | (a[q$i] < 18 & R[q$i] < 2300), 40, 20)) else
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
    data.table(year = t + 2004L, age = t + 2003L - by[j], change = M[j, t] - M[j, t - 1], tenure = fifelse(pl$new[j] & ent[j] == t - 1L, "first", "later")) }))
  d
}

if (opt$step == "calibrate") {
  # Only the changes of the young (under 25) and those of the first year on the lists are matched. What happens to adults later on is left free.
  tg <- fread("intermediate/sim_elo_targets_age.csv"); ga <- c(6, 8, 10, 12, 14, 16, 18, 20, 22, 24); near <- function(x, at) at[max.col(-abs(outer(x, at, "-")), "first")]
  tl <- tg[tenure == "later" & age < 26, .(real = weighted.mean(change, n)), keyby = .(at = near(age, ga))]
  tf <- tg[tenure == "first", .(real = weighted.mean(change, n)), keyby = .(at = near(age, u_ages))]
  cal <- if (file.exists(cal_file)) fread(cal_file) else rbind(data.table(what = "growth", age = ga, value = pmax(tl$real, 0) + 15), data.table(what = "under", age = u_ages, value = 2 * pmax(tf$real, 0)))
  for (it in seq_len(as.integer(opt$iter))) {
    d <- by_age(simulate("C", 100 + it, cal)$rating)
    sl <- d[tenure == "later" & age < 26, .(sim = mean(change)), keyby = .(at = near(age, ga))]; sf <- d[tenure == "first", .(sim = mean(change)), keyby = .(at = near(age, u_ages))]
    el <- tl$real - sl$sim; ef <- tf$real - sf$sim
    cat(sprintf("iteration %d: later, real - simulated: %s | first year: %s | later 25-39 %.1f, 40-59 %.1f, 60+ %.1f\n", it, paste(round(el, 1), collapse = " "), paste(round(ef, 1), collapse = " "),
                d[tenure == "later" & between(age, 25, 39), mean(change)], d[tenure == "later" & between(age, 40, 59), mean(change)], d[tenure == "later" & age >= 60, mean(change)]))
    fwrite(copy(cal)[, value := round(value, 2)], cal_file)
    if (it < as.integer(opt$iter)) { cal[what == "growth", value := pmax(value + 0.8 * el, 0)]; cal[what == "under", value := value + 1.5 * ef] }
  }
} else {
  cal <- if (file.exists(cal_file)) fread(cal_file) else NULL
  for (w in strsplit(opt$world, ",")[[1]]) for (s in as.integer(strsplit(opt$seeds, ",")[[1]])) {
    t0 <- Sys.time(); r <- simulate(w, s, cal, as.numeric(opt$local), as.numeric(opt$spread))
    saveRDS(r, sprintf("data/sim_elo/sim_%s%s_%d.rds", w, opt$tag, s), compress = FALSE)
    d <- by_age(r$rating); cat(sprintf("%s%s seed %d: %.0f s; yearly change 25-39 %.1f, 40-49 %.1f, 60-69 %.1f, 70+ %.1f; strength minus rating of adults 2005 %.0f, 2026 %.0f\n", w, opt$tag, s, as.numeric(Sys.time() - t0, units = "secs"),
      d[between(age, 25, 39), mean(change)], d[between(age, 40, 49), mean(change)], d[between(age, 60, 69), mean(change)], d[age >= 70, mean(change)],
      { j <- by <= 1980; mean((r$strength - r$rating)[j, 1], na.rm = TRUE) }, { j <- by <= 2001; mean((r$strength - r$rating)[j, 22], na.rm = TRUE) }))
  }
}
