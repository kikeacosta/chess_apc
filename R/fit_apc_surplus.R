# Age and cohort effects on game results beyond rating: does a player score more
# or less than their Elo predicts, depending on age and birth cohort?
#
# Data: data/twic_games (R/build_twic.R), classical over-the-board games
# (tc == "standard", not online) where both players have an Elo, a birth year
# and an age in [age_min, age_max].
#
# Outcome (one row per game, from White's side):
#   surplus_W = score_W - E_W,   E_W = 1 / (1 + 10^((Elo_B - Elo_W) / 400))
# A positive age effect means players of that age beat their rating: they are
# underrated, typically because they improve faster than their rating catches up.
#
# Model (least squares on games):
#   surplus_W = g(Elo_W - Elo_B)                         Elo-formula calibration +
#                                                        White's advantage (natural spline)
#             + a * (age_W - age_B)                      age - cohort slope
#             + [f_A(age_W) - f_A(age_B)]                age curvature
#             + [f_C(coh_W) - f_C(coh_B)]                cohort curvature
#             + s * (F_W - F_B)                          women vs men
#             [+ [h(Elo_W) - h(Elo_B)]]                  optional: rating level (control_elo=1)
# Each player's effect enters as White minus Black, so the model is zero-sum like
# the game. Period effects cancel (both players play in the same year), and
# because age_W - age_B = -(coh_W - coh_B) within a game, only the age slope
# minus the cohort slope is identified, as in R/fit_apc_elo_spline.R. f_A and
# f_C are natural splines with their constant and linear parts removed.
# The sex model ("by sex") lets the age curve differ for women and men.
#
# Reported Carstensen-style: age effect = a * (age - ref_age) + f_A(age) - f_A(ref_age)
# (zero at ref_age; includes minus any linear cohort trend); cohort effect detrended.
# Units: score points per game; Elo-equivalent = surplus / (ln(10)/1600), the
# slope of the expected score at an equal rating (1 point = ~695 Elo).
#
# Uncertainty: Poisson bootstrap over events (tournaments), B draws, 95%
# percentile bands. Games within an event share players and conditions.
#
# Also writes a Lexis surface of the calibration-adjusted surplus by age x year
# (each player's view of the game), which shows age x period patterns that the
# model leaves out, e.g. after COVID-19 when juniors returned underrated.
#
# Output: plots/apc_surplus[_eloctl].png, data/apc_surplus_effects[_eloctl].csv,
#         data/apc_surplus_fit[_eloctl].csv, intermediate/lexis_surplus.csv
# Usage: Rscript R/fit_apc_surplus.R [age_min=8] [age_max=85] [min_cohort_n=2000]
#        [df_age=8] [df_cohort=8] [df_gap=8] [ref_age=25] [control_elo=0] [B=100] [seed=1]
source("R/plot_common.R")
suppressPackageStartupMessages(library(splines))
opt <- list(age_min = 8, age_max = 85, min_cohort_n = 2000, df_age = 8, df_cohort = 8,
            df_gap = 8, ref_age = 25, control_elo = 0, B = 100, seed = 1)
for (x in commandArgs(TRUE)) opt[[sub("=.*", "", x)]] <- as.numeric(sub(".*=", "", x))
tag <- if (opt$control_elo == 1) "_eloctl" else ""
set.seed(opt$seed)
elo_per_point <- 1600 / log(10)   # Elo points per 1.0 of expected score at an equal rating

# ---------------------------------------------------------------- data
g <- load_tbl("twic_games")[
  tc == "standard" & !online & !is.na(score_white) & !is.na(white_elo) & !is.na(black_elo) &
    !is.na(white_birth_year) & !is.na(black_birth_year) & !is.na(year) & year >= 2012]
g[, `:=`(age_W = year - white_birth_year, age_B = year - black_birth_year,
         coh_W = white_birth_year, coh_B = black_birth_year,
         gap = white_elo - black_elo,
         E_W = 1 / (1 + 10^((black_elo - white_elo) / 400)))]
g <- g[between(age_W, opt$age_min, opt$age_max) & between(age_B, opt$age_min, opt$age_max)]
coh_n <- table(c(g$coh_W, g$coh_B))
keep_coh <- as.integer(names(coh_n)[coh_n >= opt$min_cohort_n])
g <- g[coh_W %in% keep_coh & coh_B %in% keep_coh]
g[, y := score_white - E_W]
g[, event_key := as.integer(factor(paste(event, site, event_date)))]
message(sprintf("%s classical OTB games, %s events, %d-%d", comma(nrow(g)), comma(max(g$event_key)),
                min(g$year), max(g$year)))

# ---------------------------------------------------------------- design
nl_basis <- function(grid, df) {   # natural spline, constant + linear part removed, orthonormal
  B <- unclass(ns(grid, df = df)); attributes(B) <- list(dim = dim(B))
  X <- cbind(1, grid)
  R <- B - X %*% solve(crossprod(X), crossprod(X, B))
  s <- svd(R); s$u[, s$d > 1e-8 * max(s$d), drop = FALSE]
}
ages <- opt$age_min:opt$age_max
cos  <- sort(keep_coh)
Ua <- nl_basis(ages, opt$df_age); Uc <- nl_basis(cos, opt$df_cohort)
# Centre the age curvature at ref_age, so in the by-sex model the sex term is
# the women-vs-men gap at ref_age (in the pooled model centring cancels out).
Ua <- sweep(Ua, 2, Ua[match(opt$ref_age, ages), ])
A  <- function(a) Ua[match(a, ages), , drop = FALSE]
C  <- function(c) Uc[match(c, cos), , drop = FALSE]
Fw <- as.numeric(g$white_sex %in% "F"); Fb <- as.numeric(g$black_sex %in% "F")

# Elo-gap calibration: natural spline on the gap (with intercept = White's edge
# at an equal rating). Boundary knots at the 0.5% / 99.5% quantiles.
# One basis object, evaluated with predict(), so knots stay fixed for new values.
clamp <- function(x, k) pmin(pmax(x, k[1]), k[2])
gap_knots <- quantile(g$gap, c(0.005, 0.995))
gap_ns <- ns(clamp(g$gap, gap_knots), df = opt$df_gap, Boundary.knots = gap_knots)
gap_basis <- function(x) unclass(predict(gap_ns, clamp(x, gap_knots)))
G <- gap_basis(g$gap)

# Optional rating-level term h(Elo_W) - h(Elo_B), one basis for both players.
L <- NULL
if (opt$control_elo == 1) {
  lk <- quantile(c(g$white_elo, g$black_elo), c(0.005, 0.995))
  lev_ns <- ns(clamp(c(g$white_elo, g$black_elo), lk), df = 6, Boundary.knots = lk)
  hb <- function(x) unclass(predict(lev_ns, clamp(x, lk)))
  L <- hb(g$white_elo) - hb(g$black_elo)
}

build_X <- function(by_sex) {
  dA <- g$age_W - g$age_B
  if (!by_sex) {
    age_part <- cbind(dA, A(g$age_W) - A(g$age_B))
  } else {   # separate slope + curvature for women and men
    Mw <- 1 - Fw; Mb <- 1 - Fb
    aW <- g$age_W - opt$ref_age; aB <- g$age_B - opt$ref_age
    age_part <- cbind(Fw * aW - Fb * aB, Fw * A(g$age_W) - Fb * A(g$age_B),
                      Mw * aW - Mb * aB, Mw * A(g$age_W) - Mb * A(g$age_B))
  }
  cbind(1, G, age_part, C(g$coh_W) - C(g$coh_B), Fw - Fb, L)
}

# ---------------------------------------------------------------- fit + bootstrap
# Weighted LS via normal equations (fast on ~2M rows); events get Poisson(1) weights.
wls <- function(X, y, w) {
  XtX <- crossprod(X, X * w); Xty <- crossprod(X, y * w)
  as.vector(solve(XtX, Xty))
}

ka <- ncol(Ua); kc <- ncol(Uc); kg <- ncol(G)
idx <- function(by_sex) {
  i <- 1 + kg   # intercept + gap spline
  if (!by_sex) {
    list(slope = list(All = i + 1), curv = list(All = i + 1 + seq_len(ka)),
         coh = i + 1 + ka + seq_len(kc), sex = i + 1 + ka + kc + 1)
  } else {
    list(slope = list(Women = i + 1, Men = i + 2 + ka),
         curv = list(Women = i + 1 + seq_len(ka), Men = i + 2 + ka + seq_len(ka)),
         coh = i + 2 * (1 + ka) + seq_len(kc), sex = i + 2 * (1 + ka) + kc + 1)
  }
}
ref_i <- match(opt$ref_age, ages)
n_age <- tabulate(match(c(g$age_W, g$age_B), ages), length(ages))
n_coh <- tabulate(match(c(g$coh_W, g$coh_B), cos), length(cos))

# Effects from a coefficient vector: age curves (zero at ref_age; women shifted by
# the sex offset in the by-sex model), detrended cohort curve, slopes, sex offset.
effects <- function(b, ix, by_sex) {
  out <- c()
  for (grp in names(ix$slope)) {
    f <- b[ix$slope[[grp]]] * (ages - opt$ref_age) + as.vector(Ua %*% b[ix$curv[[grp]]])
    if (by_sex && grp == "Women") f <- f + b[ix$sex]
    out <- c(out, f)
  }
  fc <- as.vector(Uc %*% b[ix$coh]); fc <- fc - weighted.mean(fc, n_coh)
  c(out, fc, unlist(lapply(ix$slope, function(j) b[j])), b[ix$sex])
}

fit_model <- function(by_sex) {
  X <- build_X(by_sex); ix <- idx(by_sex)
  b0 <- wls(X, g$y, rep(1, nrow(g)))
  ne <- max(g$event_key)
  boot <- vapply(seq_len(opt$B), function(r) {
    w <- rpois(ne, 1)[g$event_key]
    tryCatch(effects(wls(X, g$y, w), ix, by_sex), error = function(e) rep(NA_real_, length(effects(b0, ix, by_sex))))
  }, numeric(length(effects(b0, ix, by_sex))))
  boot <- boot[, colSums(is.na(boot)) == 0, drop = FALSE]
  est <- effects(b0, ix, by_sex)
  lo <- apply(boot, 1, quantile, 0.025); hi <- apply(boot, 1, quantile, 0.975)
  grps <- names(ix$slope); na <- length(ages); nc <- length(cos)
  key <- rbind(data.table(dim = "Age", group = rep(grps, each = na), x = rep(ages, length(grps))),
               data.table(dim = "Cohort", group = if (by_sex) "Both sexes" else "All", x = cos),
               data.table(dim = "slope", group = grps, x = NA_integer_),
               data.table(dim = "sex_F", group = if (by_sex) "Women" else "All", x = NA_integer_))
  res <- cbind(key, value = est, lo = lo, hi = hi)
  res[dim == "Age", n := n_age[match(x, ages)]]
  res[dim == "Cohort", n := n_coh[match(x, cos)]]
  # Model fit and calibration curve.
  r2 <- 1 - sum((g$y - X %*% b0)^2) / sum((g$y - mean(g$y))^2)
  list(res = res, b0 = b0, r2 = r2, ix = ix, X = X)
}

message("Fitting pooled model ...");  m_all <- fit_model(FALSE)
message("Fitting by-sex model ...");  m_sex <- fit_model(TRUE)

eff <- rbind(m_all$res[, model := "pooled"], m_sex$res[, model := "by_sex"])
eff[, `:=`(value_elo = value * elo_per_point, lo_elo = lo * elo_per_point, hi_elo = hi * elo_per_point)]
fwrite(eff, sprintf("data/apc_surplus_effects%s.csv", tag))

fit <- data.table(model = c("pooled", "by_sex"), games = nrow(g), events = max(g$event_key),
                  r2 = c(m_all$r2, m_sex$r2), ref_age = opt$ref_age, control_elo = opt$control_elo,
                  white_edge_equal_elo = c(sum(c(1, gap_basis(0)) * m_all$b0[seq_len(1 + kg)]),
                                           sum(c(1, gap_basis(0)) * m_sex$b0[seq_len(1 + kg)])))
sl <- eff[dim %in% c("slope", "sex_F"), .(model, term = paste(dim, group), value, lo, hi,
                                          value_elo, lo_elo, hi_elo)]
fit <- merge(fit, sl, by = "model", sort = FALSE)
fwrite(fit, sprintf("data/apc_surplus_fit%s.csv", tag))

# ---------------------------------------------------------------- Lexis (descriptive)
# Calibration-adjusted surplus from each player's side: y - g(gap) for White,
# the negative for Black; averaged by age x year.
Xc <- cbind(1, G); bc <- wls(Xc, g$y, rep(1, nrow(g)))
r <- g$y - as.vector(Xc %*% bc)
lx <- rbind(data.table(age = g$age_W, year = g$year, r = r), data.table(age = g$age_B, year = g$year, r = -r))
lx <- lx[, .(n = .N, surplus = mean(r)), by = .(age, year)][order(year, age)]
lx[, surplus_elo := surplus * elo_per_point]
fwrite(lx, "intermediate/lexis_surplus.csv")

# Calibration curve: observed score vs. Elo expectation by gap.
cal <- g[, .(n = .N, score = mean(score_white), expected = mean(E_W)), by = .(gap = round(gap / 25) * 25)][n >= 500][order(gap)]

# ---------------------------------------------------------------- plots
pal <- c(All = "grey15", Women = "#C4456B", Men = "#3B6FB6", `Both sexes` = "grey15")
sec <- sec_axis(~ . * elo_per_point, name = "Elo equivalent")
band <- function(d, ttl, xlab) ggplot(d, aes(x, value, colour = group, fill = group)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = pal, name = NULL, aesthetics = c("colour", "fill")) +
  scale_y_continuous(sec.axis = sec) +
  labs(title = ttl, x = xlab, y = "Score above expectation (per game)")

p_cal <- ggplot(cal, aes(gap)) +
  geom_line(aes(y = expected, linetype = "Elo expectation"), colour = "grey50") +
  geom_point(aes(y = score, size = n), colour = "grey15", alpha = 0.6) +
  scale_size_area(max_size = 2, guide = "none") +
  scale_linetype_manual(values = "dashed", name = NULL) +
  coord_cartesian(xlim = c(-600, 600)) +
  labs(title = "Calibration: White's score by Elo gap", x = "Elo White - Elo Black", y = "White's mean score")

p_age <- band(rbind(eff[model == "pooled" & dim == "Age"], eff[model == "by_sex" & dim == "Age"]),
              sprintf("Age (0 at age %d)", opt$ref_age), "Age")
p_coh <- band(eff[model == "pooled" & dim == "Cohort"], "Cohort (detrended)", "Birth year") +
  theme(legend.position = "none")

lxp <- lx[n >= 200 & between(age, opt$age_min, 80)]
lim <- max(abs(quantile(lxp$surplus_elo, c(0.01, 0.99))))
p_lex <- ggplot(lxp, aes(year, age, fill = pmax(pmin(surplus_elo, lim), -lim))) +
  geom_tile() +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C0392B", limits = c(-lim, lim),
                       name = "Elo-equivalent\nsurplus") +
  scale_x_continuous(breaks = seq(2012, 2026, 2)) +
  labs(title = "Surplus by age and year (adjusted for Elo gap)", x = NULL, y = "Age") +
  theme(legend.position = "right")

fa <- fit[model == "pooled" & term == "slope All"]
fF <- fit[model == "pooled" & term == "sex_F All"]
p <- (p_cal | p_lex) / (p_age | p_coh) +
  plot_annotation(
    title = "Do players beat their rating? Age and cohort effects in classical games (TWIC 2012-2026)",
    subtitle = paste0(sprintf("%s over-the-board games, both players with FIDE birth year, ages %d-%d. ",
                              comma(nrow(g)), opt$age_min, opt$age_max),
                      "Game-level model: Elo-gap calibration + White-minus-Black age and cohort splines",
                      if (opt$control_elo == 1) " + rating level" else "", ". ",
                      sprintf("Bands: 95%% event bootstrap (B = %d).\n", opt$B),
                      sprintf("Age - cohort slope: %+.4f per year of age (%+.1f Elo) [%+.4f, %+.4f].  ",
                              fa$value, fa$value_elo, fa$lo, fa$hi),
                      sprintf("Women vs men at the same age and rating: %+.4f (%+.1f Elo) [%+.4f, %+.4f].",
                              fF$value, fF$value_elo, fF$lo, fF$hi)),
    theme = theme(plot.title = element_text(face = "bold", size = 16)))
save_plot(p, sprintf("apc_surplus%s.png", tag), w = 15, h = 11)
print(fit[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)])
