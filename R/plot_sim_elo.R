# Simulated Elo worlds, step 4: what the decline model finds in each world, next to what it finds in the real ratings.
# Usage: Rscript R/plot_sim_elo.R [data=data]     after R/sim_elo_fit.R (data = folder with the real results of R/fit_decline40.R)
# Reads  data/sim_elo/fit_<name>/data/decline40_effects{,_lag_entry}.csv, data/sim_elo/sim_<name>.rds
# Writes intermediate/sim_elo_cohort.csv   cohort difference by age (relative to the 40-49s): every world, mean and spread between seeds
#        intermediate/sim_elo_checks.csv   things not used to calibrate: yearly change of adults, and drift of the scale by Elo
#        plots/sim_elo.png; with every variant of world C done, intermediate/sim_elo_sensitivity.csv, intermediate/sim_elo_reference.csv and plots/sim_elo_sensitivity.png
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) }); setDTthreads(2)
real_dir <- sub("data=", "", c(grep("^data=", commandArgs(TRUE), value = TRUE), "data")[1])
versions <- c("No controls" = "", "Rating and entry controlled" = "_lag_entry")
get <- function(dir) rbindlist(lapply(versions, function(v) fread(file.path(dir, sprintf("decline40_effects%s.csv", v)))[group == "Pooled" & model == "base" & quantity == "cohort_slope" & variant == "anchor40", .(age, value, lo, hi)]), idcol = "version")
dirs <- list.files("data/sim_elo", "^fit_[A-D]", full.names = TRUE); dirs <- dirs[file.exists(file.path(dirs, "data/decline40_effects_lag_entry.csv"))]
sim <- rbindlist(lapply(dirs, function(d) { n <- sub("^fit_", "", basename(d)); cbind(run = n, get(file.path(d, "data"))) }))
# The rebuilt world C (tag=new) is left out on purpose: it fails some of the criteria of R/sim_elo_validate.R, so its cohort difference is not used.
sim <- sim[!grepl("^Cnew", run)]
sim[, `:=`(world = sub("_.*", "", run), true = grepl("_th$", run))][true == TRUE, world := paste0(world, ", true strength")]
real <- get(real_dir)
s <- sim[world != "Along", .(value = mean(value), sd = sd(value), low = min(value), high = max(value), seeds = .N), by = .(world, version, age)]
fwrite(rbind(s[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], real[, .(world = "Real ratings", version, age, value = round(value, 3), low = round(lo, 3), high = round(hi, 3))], fill = TRUE), "intermediate/sim_elo_cohort.csv")
at <- s[age %in% c(60, 70, 80)]; print(dcast(at, world + seeds ~ version + age, value.var = "value", fun.aggregate = function(x) round(x[1], 2))); print(dcast(at[age == 70], world ~ version, value.var = "sd", fun.aggregate = function(x) round(x[1], 2)))
print(dcast(real[age %in% c(60, 70, 80)], . ~ version + age, value.var = "value"))

# Checks. Drift: rise of the strength behind the same rating, 2012 to 2026, players of 25 and over; the engine's values are in mq_drift.csv
pl <- readRDS("data/sim_elo/careers.rds")$players; by <- pl$birth_year
bands <- c("Elo 0-1999" = 0, "Elo 2000-2199" = 2000, "Elo 2200-2399" = 2200, "Elo 2400-2999" = 2400, "end" = 3000)
one <- function(f) {                                                              # kept in data/sim_elo/check_<run>.csv
  k <- file.path(dirname(f), sub("^sim_(.*)[.]rds$", "check_\\1.csv", basename(f))); if (file.exists(k) && file.mtime(k) > file.mtime(f)) return(fread(k))
  r <- readRDS(f); M <- r$rating; T <- r$strength
  d <- rbindlist(lapply(2:22, function(t) { j <- which(!is.na(M[, t]) & !is.na(M[, t - 1]) & !is.na(by) & t + 2003L - by >= 25 & t + 2003L - by <= 100)
    data.table(year = t + 2004L, age = t + 2003L - by[j], change = M[j, t] - M[j, t - 1], rating = M[j, t], gap = T[j, t] - M[j, t]) }))
  a <- d[, .(what = "Yearly change", value = mean(change)), by = .(group = as.character(cut(age, c(24, 39, 49, 59, 69, 120), c("25-39", "40-49", "50-59", "60-69", "70+"))))]
  b <- d[year >= 2012, .(gap = mean(gap)), by = .(year, group = as.character(cut(rating, bands, names(bands)[1:4], right = FALSE)))][!is.na(group), .(what = "Drift per decade", value = 10 * coef(lm(gap ~ year))[[2]]), by = group]
  b0 <- d[year >= 2012, .(gap = mean(gap)), by = year][, .(group = "Main", what = "Drift per decade", value = 10 * coef(lm(gap ~ year))[[2]])]
  z <- rbind(a, b, b0, use.names = TRUE); fwrite(z, k); z
}
fs <- list.files("data/sim_elo", "^sim_[A-D][a-z]*_[0-9]+[.]rds$", full.names = TRUE); fs <- fs[!grepl("Along|Cnew|early", fs)]
ck <- rbindlist(lapply(fs, function(f) cbind(run = sub("sim_(.*)[.]rds", "\\1", basename(f)), one(f))))[, world := sub("_.*", "", run)]
ck <- ck[, .(value = mean(value)), by = .(what, group, world)]
tg <- fread("intermediate/sim_elo_targets_age.csv")[age >= 25][, group := as.character(cut(age, c(24, 39, 49, 59, 69, 120), c("25-39", "40-49", "50-59", "60-69", "70+")))]
rl <- rbind(tg[, .(what = "Yearly change", value = weighted.mean(change, n)), by = group], fread("intermediate/mq_drift.csv")[measure %in% c("Main", names(bands)), .(group = measure, what = "Drift per decade", value = drift_decade)], use.names = TRUE)
ck <- rbind(ck, rl[, world := "Real"], use.names = TRUE)[, value := round(value, 1)]; out <- dcast(ck, what + group ~ world); fwrite(out, "intermediate/sim_elo_checks.csv"); print(out)

# Figure -------------------------------------------------------------------------------------------
nm <- c(A = "A. Constant rules", B = "B. Real games and K", C = "C. Plus juniors, floor and quitters", D = "D. C with a true cohort difference")
pal <- setNames(c("#2A9D8F", "#3B6FB6", "#E8A33D", "#C4456B"), nm)
z <- s[world %in% names(nm) & age <= 85][, w := factor(nm[world], nm)]; real <- real[age <= 85]
truth <- data.table(age = 40:85, value = approx(c(0, 50, 70, 120), c(0, 0, -3.6, -3.6), 40:85)$y)
g <- ggplot(z[version == "No controls"], aes(age, value)) + geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_ribbon(aes(ymin = low, ymax = high, fill = w), alpha = 0.2) + geom_line(aes(colour = w), linewidth = 0.9) +
  geom_line(data = real[version == "No controls"], aes(linetype = "Real ratings"), colour = "grey15", linewidth = 0.9) +
  geom_line(data = truth, aes(linetype = "True difference put into D"), colour = "#C4456B", linewidth = 0.6) +
  scale_colour_manual(values = pal) + scale_fill_manual(values = pal) + scale_linetype_manual(values = c("Real ratings" = "solid", "True difference put into D" = "22")) +
  scale_x_continuous(breaks = seq(40, 80, 10)) + scale_y_continuous(labels = function(x) sub("-", "\u2212", x)) +
  labs(x = "Age", y = "Elo a year per decade of later birth,\nrelative to ages 40\u201349", colour = NULL, fill = NULL, linetype = NULL) +
  guides(colour = guide_legend(nrow = 2, order = 1), fill = guide_legend(nrow = 2, order = 1), linetype = guide_legend(nrow = 2, order = 2)) +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom", strip.text = element_text(face = "bold", hjust = 0), axis.title = element_text(colour = "grey30"))
ggsave("plots/sim_elo.png", g, width = 8, height = 5.2, dpi = 200, bg = "white", device = ragg::agg_png)

# Sensitivity: the false cohort difference at 70 in variants of world C, one assumption changed at a time -------------
sens <- c(C = "World C", Cweakfast = "Weaker players decline faster", Cstrongfast = "Stronger players decline faster", Cjunlow = "Juniors: 30% less improvement", Cjunhigh = "Juniors: 30% more improvement",
          Cnojun = "No juniors", Cquitzero = "Quitters lose nothing extra", Cquithigh = "Quitters lose 15 a year more", Cageslow = "Ageing half as fast", Cagefast = "Ageing 50% faster",
          Cmixwide = "Opponents of more unequal rating", Cagegroups = "60% of games within age group", Clocal = "80% of games within country", Cnoisy = "Strength varies twice as much", Cnofloor = "No rating floor", Ccombo = "Three unfavourable changes at once")
v <- s[world %in% names(sens) & age == 70]
if (uniqueN(v$world) == length(sens)) {
  fit_err <- dcast(ck[what == "Yearly change" & group != "25-39"], group ~ world)     # distance to the real yearly change of adults of 40 and over
  miss <- sapply(names(sens), function(w) mean(abs(fit_err[[w]] - fit_err$Real))); drift <- sapply(names(sens), function(w) ck[group == "Main" & world == w, value])
  tab <- dcast(v, world ~ version, value.var = "value")[, `:=`(what = sens[world], misfit_40plus = round(miss[world], 1), drift_decade = drift[world])]
  fwrite(tab[order(match(world, names(sens)))], "intermediate/sim_elo_sensitivity.csv"); print(tab[order(match(world, names(sens)))])
  v <- v[version == "No controls"][, who := factor(sens[world], rev(sens))]; r70 <- real[age == 70 & version == "No controls"]
  g <- ggplot(v, aes(value, who)) + geom_rect(data = r70, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey85") + geom_vline(data = r70, aes(xintercept = value), colour = "grey15", linewidth = 0.8) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) + geom_linerange(aes(xmin = low, xmax = high), colour = "#3B6FB6", linewidth = 0.9) + geom_point(colour = "#3B6FB6", size = 2.6) +
    scale_x_continuous(labels = function(x) sub("-", "\u2212", x)) +
    labs(x = "Cohort difference at 70 found by the model when there is none, Elo a year per decade.\nBlack line and band: real ratings and their 95% interval", y = NULL) +
    theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", hjust = 0), axis.title = element_text(colour = "grey30"))
  ggsave("plots/sim_elo_sensitivity.png", g, width = 8, height = 5, dpi = 200, bg = "white", device = ragg::agg_png)
}

# Which control does what: each one alone and both, in three variants of world C and in the real ratings (R/sim_elo_fit.R controls=each) ----
vs <- c("None" = "", "Rating" = "_lag", "First rating" = "_base", "Entry" = "_entry", "Rating and entry" = "_lag_entry", "First rating and entry" = "_base_entry")
k70 <- function(dir) rbindlist(lapply(vs, function(v) { f <- file.path(dir, sprintf("decline40_effects%s.csv", v)); if (file.exists(f)) fread(f)[group == "Pooled" & model == "base" & quantity == "cohort_slope" & variant == "anchor40" & age == 70, .(value, lo, hi)] }), idcol = "controls")
w3 <- c(C = "World C", Cagegroups = "60% of games within age group", Clocal = "80% of games within country")
each <- rbindlist(lapply(names(w3), function(w) rbindlist(lapply(1:2, function(i) k70(sprintf("data/sim_elo/fit_%s_%d/data", w, i))[, .(world = w3[[w]], seed = i, controls, value)]))))
if (uniqueN(each$controls) == length(vs)) {
  each <- rbind(each[, .(value = mean(value), low = min(value), high = max(value), seeds = .N), by = .(world, controls)], k70(real_dir)[, .(world = "Real ratings", controls, value, low = lo, high = hi)], fill = TRUE)
  num <- c("value", "low", "high"); each[, (num) := lapply(.SD, round, 2), .SDcols = num]; fwrite(each, "intermediate/sim_elo_controls.csv"); print(each)
}

# The two comparisons, at 60 and 70, without controls: with the 40-49s (anchor40) and assuming no trend in the scale (drift0) ----
if (uniqueN(v$world) == length(sens)) {
  both <- function(dir) fread(file.path(dir, "decline40_effects.csv"))[group == "Pooled" & model == "base" & quantity == "cohort_slope" & variant %in% c("anchor40", "drift0") & age %in% c(45, 60, 70), .(variant, age, value)]
  b <- rbindlist(lapply(dirs[!grepl("_th$|Along|Cnew|early", dirs)], function(d) cbind(world = sub("fit_(.*)_[0-9]+$", "\\1", basename(d)), both(file.path(d, "data")))))
  b <- rbind(b[, .(value = mean(value), seeds = .N), by = .(world, variant, age)], both(real_dir)[, .(world = "Real ratings", variant, age, value)], fill = TRUE)
  b <- dcast(b, world + seeds ~ variant + age, value.var = "value"); num <- grep("_[0-9]+$", names(b), value = TRUE); b[, (num) := lapply(.SD, round, 2), .SDcols = num]
  fwrite(b, "intermediate/sim_elo_reference.csv"); print(b)
}
