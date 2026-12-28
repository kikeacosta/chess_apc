# Simulated Elo worlds: does a world behave like the real lists? Criteria fixed on 28 December 2026, before looking at the
# cohort difference of any world built with them. A world is used for the cohort difference only if it meets them; this script
# never prints that difference.
#
# Tuned (R/sim_elo.R step=calibrate): 1, 2 and, since the first rebuilt world failed it, 4. Left free: 3, 5, 6 and 7. The limits have not been changed.
#   1 young     yearly change under 25, and in the first year on the lists by age: mean distance to the real one <= 4 Elo
#   2 level     yearly change at 40 and over by rating (under 1400, 1400-, 1600-, 1800-, 2000-, 2200+): mean distance <= 2
#   3 age       yearly change in the 40s, 50s, 60s, 70+: mean distance <= 2
#   4 spread    SD of the yearly change at 40+ within 10% of the real one; correlation with the change a year later within 0.03
#   5 controls  curves of the fit with rating and entry controlled: mean distance over the level curve (1200-2200), the gap curve (0-1000)
#               and the tenure curve (0-10 years) <= 3 each
#   6 drift     rise of strength at the same Elo, 2012-2026, weighted by rating as the games of the engine: 62 to 113 per decade (S4, section 8)
#   7 pattern   that rise is larger under 2000 than at 2400 or more, and not smaller at 60+ than at 25-39
# Usage: Rscript R/sim_elo_validate.R name=C_1[,...] [data=data]    writes intermediate/sim_elo_validation.csv
#        5 needs R/sim_elo_fit.R; without it, it is left blank. data = folder with the real ratings and fits
suppressPackageStartupMessages({ library(data.table); library(arrow) }); setDTthreads(2)
arg <- function(k, d) sub(paste0(k, "="), "", c(grep(paste0("^", k, "="), commandArgs(TRUE), value = TRUE), d)[1])
data <- arg("data", "data"); names <- strsplit(arg("name", "C_1"), ",")[[1]]
S <- readRDS("data/sim_elo/careers.rds"); pl <- S$players; by <- pl$birth_year; ent <- pl$entry - 2004L
if (!file.exists("data/sim_elo/real.rds")) {                                      # real ratings in the shape of the simulated ones
  y <- as.data.table(read_parquet(file.path(data, "ratings_yearly.parquet"), col_select = c("player_id", "year", "rating", "inactive")))[year %in% 2005:2026 & inactive == FALSE]
  y[, rating := as.numeric(rating)][year >= 2025 & rating < 2000, rating := (rating - 800) / 0.6]
  M <- matrix(NA_real_, nrow(pl), 22); i <- match(y$player_id, pl$player_id); M[cbind(i[!is.na(i)], y$year[!is.na(i)] - 2004L)] <- y$rating[!is.na(i)]
  saveRDS(list(rating = M), "data/sim_elo/real.rds", compress = FALSE)
}
lv <- c(0, 1400, 1600, 1800, 2000, 2200, 3000); ln <- c("under 1400", "1400-1599", "1600-1799", "1800-1999", "2000-2199", "2200+"); eb <- c(0, 2000, 2200, 2400, 3000)
moments <- function(f) {
  r <- readRDS(f); M <- r$rating
  d <- rbindlist(lapply(2:22, function(t) { j <- which(!is.na(M[, t]) & !is.na(M[, t - 1]) & !is.na(by)); a <- t + 2003L - by[j]; j <- j[a >= 5 & a <= 90]
    data.table(year = t + 2004L, age = t + 2003L - by[j], prev = M[j, t - 1], now = M[j, t], after = if (t < 22) M[j, t + 1] else NA_real_, ten = pmin(t + 2003L - pl$first_ever[j], 15L), ea = pl$first_ever[j] - by[j],
               new = pl$new[j] & ent[j] == t - 1L, gap = if (is.null(r$strength)) NA_real_ else r$strength[j, t] - M[j, t]) }))
  d[, ch := now - prev]; o <- d[age >= 40]
  out <- rbind(d[age < 25 & !new, .(what = "young", v = mean(ch), s = NA_real_), by = .(k = as.character(cut(age, c(4, 9, 13, 17, 24))))],
    d[new == TRUE, .(what = "first year", v = mean(ch), s = NA_real_), by = .(k = as.character(cut(age, c(4, 9, 13, 17, 24, 39, 59, 90))))],
    o[, .(what = "level", v = mean(ch), s = sd(ch)), by = .(k = ln[pmin(findInterval(prev, lv), 6L)])],
    o[, .(what = "age", v = mean(ch), s = NA_real_), by = .(k = as.character(cut(age, c(39, 49, 59, 69, 90))))],
    o[ea >= 25, .(what = "tenure, entered at 25+", v = mean(ch), s = NA_real_), by = .(k = as.character(cut(ten, c(-1, 0, 1, 3, 6, 10, 14, 15))))],
    o[, .(what = "spread", k = "SD", v = sd(ch), s = NA_real_)], o[!is.na(after), .(what = "spread", k = "lag 1", v = cor(ch, after - now), s = NA_real_)], use.names = TRUE)
  if (!is.null(r$strength)) {
    e <- d[year >= 2012 & age >= 25]; sl <- function(x) 10 * coef(lm(g ~ year, x))[[2]]
    out <- rbind(out, e[, .(g = mean(gap)), by = .(year, b = findInterval(now, eb))][b <= 4, .(what = "drift by level", v = sl(.SD), s = NA_real_), by = .(k = c("0-1999", "2000-2199", "2200-2399", "2400-2999")[b])],
                 e[, .(g = mean(gap)), by = .(year, k = as.character(cut(age, c(24, 39, 49, 59, 69, 90))))][, .(what = "drift by age", v = sl(.SD), s = NA_real_), by = k], use.names = TRUE)
  }
  out
}
engine <- fread("intermediate/mq_drift.csv"); w <- engine[match(c("Elo 0-1999", "Elo 2000-2199", "Elo 2200-2399", "Elo 2400-2999"), measure)]
real <- rbind(moments("data/sim_elo/real.rds"), w[, .(k = sub("Elo ", "", measure), what = "drift by level", v = drift_decade, s = NA_real_)],
              engine[match(c("Aged 25-39", "Aged 40-49", "Aged 50-59", "Aged 60-69", "Aged 70-90"), measure), .(k = c("(24,39]", "(39,49]", "(49,59]", "(59,69]", "(69,90]"), what = "drift by age", v = drift_decade, s = NA_real_)], use.names = TRUE)
curves <- function(dir) { f <- file.path(dir, "decline40_effects_lag_entry.csv"); if (!file.exists(f)) return(NULL)
  fread(f)[group == "Pooled" & model == "base" & ((quantity == "level" & lev %in% seq(1200, 2200, 200)) | (quantity == "gap" & lev %in% seq(0, 1000, 200)) | (quantity == "tenure" & lev <= 10)), .(k = as.character(lev), what = paste("control:", quantity), v = value, s = NA_real_)] }
real <- rbind(real, curves(data)); setnames(real, c("v", "s"), c("real", "real_sd")); res <- real
if (!identical(names, "none")) for (n in names) {
  x <- rbind(moments(sprintf("data/sim_elo/sim_%s.rds", n)), curves(sprintf("data/sim_elo/fit_%s/data", n)))
  z <- merge(real, x, by = c("what", "k"), sort = FALSE); md <- function(q) z[what == q, mean(abs(v - real))]; val <- function(q, kk) z[what == q & k == kk, v]
  wd <- sum(z[what == "drift by level"][match(sub("Elo ", "", w$measure), k), v] * w$player_games) / sum(w$player_games)
  cr <- data.table(world = n, criterion = c("1 young", "1 first year", "2 level", "3 age", "4 SD ratio", "4 lag 1", "5 level curve", "5 gap curve", "5 tenure curve", "6 drift", "7 under 2000 minus 2400+", "7 60+ minus 25-39"),
    value = c(md("young"), md("first year"), md("level"), md("age"), val("spread", "SD") / z[k == "SD", real], val("spread", "lag 1") - z[k == "lag 1", real], md("control: level"), md("control: gap"), md("control: tenure"), wd,
              val("drift by level", "0-1999") - val("drift by level", "2400-2999"), mean(c(val("drift by age", "(59,69]"), val("drift by age", "(69,90]"))) - val("drift by age", "(24,39]")))
  cr[, meets := c(value[1] <= 4, value[2] <= 4, value[3] <= 2, value[4] <= 2, abs(value[5] - 1) <= 0.1, abs(value[6]) <= 0.03, value[7] <= 3, value[8] <= 3, value[9] <= 3, value[10] >= 62 & value[10] <= 113, value[11] > 0, value[12] >= 0)]
  print(cr[, .(world, criterion, value = round(value, 3), meets)])
  f <- "intermediate/sim_elo_validation.csv"; old <- if (file.exists(f)) fread(f)[world != n] else NULL; fwrite(rbind(old, cr[, value := round(value, 3)]), f)
  setnames(x, c("v", "s"), c(n, paste0(n, "_sd"))); res <- merge(res, x, by = c("what", "k"), all.x = TRUE, sort = FALSE)
}
num <- setdiff(names(res), c("what", "k")); res[, (num) := lapply(.SD, round, 2), .SDcols = num]; print(res, nrows = 200)
