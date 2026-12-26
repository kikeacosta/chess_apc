# Models of dropout and of entry into the lists, and what they do to the cohort change in the annual Elo change
# after 40 (docs/S2_decline_after_40.html, section 11). The outcome model is that of R/fit_decline40.R (same basis, shocks and
# controls, taken from that file); only the weights change.
#
# Dropout. At risk: active in the January list of t-1, aged 40-89. Observed (obs = 1): active also in the list of
#   t, so the annual change exists. Logit per federation (federations with < pool_min rows share one model):
#     full       age, cohort, cohort x age, sex, year + rating, last annual change (and its products with age and
#                cohort), returned after a gap, games in the last list, years since entry, entry age, entry gap
#     numerator  age, cohort, cohort x age, sex, year only
#   stabilised weights sw = P(obs | numerator) / P(obs | full), cut at the 1st and 99th percentiles:
#     drop_step    sw of the current year: represents everyone active the year before
#     drop_career  product of sw since the player's first year at risk (restarts after a gap): represents those
#                  who would be seen if dropping out did not depend on rating, recent changes, etc.
#   Both assume that, given those variables, dropping out is unrelated to the change that goes unseen.
# Hidden losses. If those who drop out would have changed delta Elo/yr more than comparable players who stay, then
#   k(delta) = k(drop_step) + delta * kD, with kD the cohort slope of the share missing (same design, on all rows
#   at risk). Reported: kD ("miss_slope") and the delta that takes k to 0 ("tipping"). Also "misscoh": the same
#   when the hidden loss grows by one Elo/yr per decade of birth. Players who come back give a scale for delta:
#   their change over the gap minus the change of stayers in the return year, per missed year ("returners").
# Entry. Entropy balancing: the smallest departure from equal weights such that, within each of four age bands,
#   entry characteristics (entry age 40-54/55-64/65+, entry rating, entered at 2000+, entered below 1600, listed
#   < 5 years) have no linear relation with birth cohort at the same age, keeping their means and the mean and
#   variance of cohort. "entry" alone; "entry_drop" on top of drop_career.
#   "entry_cap": as entry, weights capped at 10; "entry_age", "entry_rating": balancing only those variables.
# Uncertainty: Poisson bootstrap over players; dropout logits updated in each replicate by one Newton step, entropy
#   balancing solved again. part=1,2,... runs B replicates each with its own seed, to run them side by side;
#   the parts are joined by set=<group> combine=<number of parts>. skip=entry_age,... leaves variants out.
#   docs/S2_decline_after_40.html uses the five countries only. set=Pooled also works but takes 6 GB: run it alone, e.g. with skip=entry_age,entry_rating,entry_drop B=60.
#
# Output: data/selection_{effects,weights,balance,dropout}_<group>.csv, data/selection_returners.csv (set=returners)
# Usage: Rscript R/fit_selection_models.R set=knots (first, once) | set=ESP,GER | set=returners [B=100] [seed=1] [cut=0.01]
args <- commandArgs(TRUE)
a <- list(set = "ESP", B = 100, seed = 1, cut = 0.01, part = "", combine = "", skip = "")
for (x in args) a[[sub("=.*", "", x)]] <- sub(".*=", "", x)
for (k in c("B", "seed", "cut")) a[[k]] <- as.numeric(a[[k]])
source("R/plot_common.R"); suppressPackageStartupMessages(library(splines))
set.seed(a$seed + if (nzchar(a$part)) 1000 * as.numeric(a$part) else 0)
opt <- list(age_min = 40, age_max = 89, df_age = 6, df_k = 3, min_n = 200, min_n_small = 50, df_level = 5, lev_ref = 1800, pool_min = 500)
# Basis, design and age range exactly as in the main fit
for (e in parse("R/fit_decline40.R")) if (is.call(e) && identical(e[[1]], as.name("<-")) &&
    as.character(e[[2]])[1] %in% c("ages", "age_basis", "Ba", "Bk", "nb", "band_of", "design", "age_range")) eval(e)

# Effects table from the replicates (column 1 = estimate) ---------------------------------------------------
write_effects <- function(g, R, nms, a_in) {
  na <- length(a_in)
  spec <- c(rep(nms, each = 4 * na), rep(c("miss_slope", "misscoh"), each = 4 * na))
  eff <- data.table(group = g, spec = spec, controls = rep(rep(c("none", "lag_entry"), each = 2 * na), length(nms) + 2),
                    variant = rep(rep(c("drift0", "anchor40"), each = na), 2 * length(nms) + 4), age = rep(a_in, 4 * length(nms) + 8), value = R[, 1],
                    lo = apply(R[, -1], 1, quantile, 0.025, na.rm = TRUE), hi = apply(R[, -1], 1, quantile, 0.975, na.rm = TRUE))
  # Paired differences from the unweighted fit
  i0 <- which(spec == "none"); D <- rbindlist(lapply(nms[-1], function(s) { i <- which(spec == s); z <- R[i, ] - R[i0, ]
    cbind(eff[i, .(group, spec = paste0("diff_", s), controls, variant, age)], data.table(value = z[, 1], lo = apply(z[, -1], 1, quantile, 0.025), hi = apply(z[, -1], 1, quantile, 0.975))) }))
  # Tipping point: delta = -k / kD
  is <- which(spec == "drop_step"); tip <- rbindlist(lapply(c("miss_slope", "misscoh"), function(s) { z <- -R[is, ] / R[which(spec == s), ]
    cbind(eff[is, .(group, spec = paste0("tipping_", s), controls, variant, age)], data.table(value = z[, 1], lo = NA, hi = NA)) }))
  fwrite(rbind(eff, D, tip), sprintf("data/selection_effects_%s.csv", g))
}
if (nzchar(a$combine)) {
  P <- lapply(seq_len(as.numeric(a$combine)), function(i) readRDS(sprintf("data/selection_part_%s_%d.rds", a$set, i)))
  stopifnot(all(sapply(P, function(x) max(abs(x$R[, 1] - P[[1]]$R[, 1]))) < 1e-8))
  R <- do.call(cbind, c(list(P[[1]]$R[, 1]), lapply(P, function(x) x$R[, -1])))
  write_effects(a$set, R, P[[1]]$nms, P[[1]]$a_in); message(a$set, ": ", ncol(R) - 1, " replicates"); quit(save = "no")
}

# Data: one row per player and year at risk --------------------------------------------------------------
undo <- function(r, y) fifelse(y >= 2025 & r < 2000, (r - 800) / 0.6, r)
yl <- load_tbl("ratings_yearly")[, .(player_id, year, rating = undo(as.numeric(rating), year))]
fl <- yl[, .(floor = as.numeric(quantile(rating, 0.005))), by = .(first_year = year)]
setkey(yl, player_id, year)
en <- yl[, .(first_year = year[1], entry_rating = rating[1]), by = player_id][fl, on = "first_year", nomatch = 0]
rm(yl)
p <- active_panel()[!is.na(birth_year) & year >= 2005 & sex %in% c("M", "F") & !is.na(federation),
                    .(player_id, federation, sex, birth_year, y0 = year, prev = undo(as.numeric(rating), year), games)]
setkey(p, player_id, y0)
p[, `:=`(ny = shift(y0, -1), nr = shift(prev, -1), py = shift(y0), pr = shift(prev)), by = player_id]
d <- p[y0 <= 2025][, `:=`(year = y0 + 1, age = y0 - birth_year)][between(age, 40, 89)]
d[, `:=`(obs = as.numeric(!is.na(ny) & ny == year))]
d[, change := fifelse(obs == 1, nr - prev, NA_real_)]
d <- merge(d, en, by = "player_id")

if (a$set == "returners") {   # hidden change per missed year among those who come back within 5 years
  st <- d[obs == 1, .(mu = mean(change), n = .N), by = .(federation, year, ab = findInterval(age, c(40, 60, 70)), rb = findInterval(prev, c(1600, 1800, 2000, 2200)))][n >= 10]
  r <- d[obs == 0 & !is.na(ny) & ny - year <= 5]
  r[, `:=`(missed = ny - year, tot = nr - prev, ab = findInterval(age, c(40, 60, 70)), rb = findInterval(prev, c(1600, 1800, 2000, 2200)))]
  r <- merge(r, st[, .(federation, ny = year, ab, rb, mu)], by = c("federation", "ny", "ab", "rb"))
  r[, `:=`(hidden = (tot - mu) / missed, coh = (birth_year - 1950) / 10)]
  one <- function(x) { m <- mean(x$hidden); e <- rowsum(x$hidden - m, x$player_id)[, 1]
    z <- x$coh - ave(x$coh, x$age); b <- sum(z * x$hidden) / sum(z^2); u <- rowsum(z * (x$hidden - ave(x$hidden, x$age) - b * z), x$player_id)[, 1]
    data.table(n = nrow(x), hidden = m, se = sqrt(sum(e^2)) / nrow(x), coh_slope = b, coh_se = sqrt(sum(u^2)) / sum(z^2)) }
  g5 <- c("ESP", "GER", "FRA", "RUS", "CZE")
  out <- rbindlist(lapply(c(g5, "Pooled"), function(g) { x <- if (g == "Pooled") r else r[federation == g]
    rbind(one(x)[, ages := "40-89"], one(x[age >= 60])[, ages := "60-89"])[, group := g] }))
  # how many of those missing never come back (at risk until 2020, so five years of follow-up)
  out <- merge(out, rbind(d[obs == 0 & year <= 2020 & federation %in% g5, .(never = mean(is.na(ny))), by = .(group = federation)],
                          d[obs == 0 & year <= 2020, .(group = "Pooled", never = mean(is.na(ny)))]), by = "group")
  fwrite(out, "data/selection_returners.csv"); print(out); quit(save = "no")
}
sets <- strsplit(a$set, ",")[[1]]
if (!any(c("Pooled", "knots") %in% sets)) d <- d[federation %in% c(sets, "ESP", "GER", "FRA", "RUS", "CZE")]

d[, `:=`(coh = (birth_year - 1950) / 10, female = as.numeric(sex == "F"), to_exit = NA_real_,
         back = as.numeric(!is.na(py) & py < y0 - 1), hasprev = as.numeric(!is.na(py) & py == y0 - 1))]
d[, pchg := fifelse(hasprev == 1, pmin(pmax(prev - pr, -150), 150), 0)]
d[, `:=`(lev = pmin(pmax(prev, 1000), 2700), tenure = pmin(pmax(y0 - first_year, 0), 15), entry_age = first_year - birth_year,
         gap = pmin(pmax(entry_rating - floor, 0), 1000), lgames = log1p(games))]
d[, `:=`(ea40 = as.numeric(entry_age >= 40 & entry_age < 55), ea55 = as.numeric(entry_age >= 55 & entry_age < 65), ea65 = as.numeric(entry_age >= 65),
         levxage = (lev - 1800) / 100 * (age - 60) / 10)]
# Same control curves as level=lag entry=1. The level knots of the main fit are quantiles over all federations.
kf <- "data/selection_level_knots.csv"
if (any(c("Pooled", "knots") %in% sets)) { kd <- rbindlist(lapply(c(level = "lev", gap = "gap"), function(v) { x <- d[obs == 1][[v]]; B <- ns(x, df = if (v == "lev") 5 else 3)
  data.table(knot = as.numeric(attr(B, "knots")), lo = min(x), hi = max(x)) }), idcol = "curve")
  fwrite(kd, kf) }
if ("knots" %in% sets) quit(save = "no")
if (!file.exists(kf)) stop("run set=knots first")
kn <- fread(kf); ns_kn <- function(v) kn[curve == v, ns(c(lo[1], hi[1]), knots = knot, Boundary.knots = c(lo[1], hi[1]))]
add <- function(nm, x, B) { r <- sweep(unclass(predict(B, x)), 2, predict(B, c(level = 1800, tenure = 15, gap = 300)[[nm]]))
  cols <- paste0(nm, "_b", seq_len(ncol(r))); d[, (cols) := as.data.table(r)]; cols }
ctrl_all <- c(add("level", d$lev, ns_kn("level")),
              add("tenure", d$tenure, ns(0:15, knots = c(1, 3, 7), Boundary.knots = c(0, 15))),
              add("gap", d$gap, ns_kn("gap")), "levxage", "ea40", "ea55", "ea65")
ctrl <- ctrl_all                                                   # read by design()

wq <- function(x, w, q) { o <- order(x); x[o][match(TRUE, cumsum(w[o]) >= q * sum(w))] }
bands <- c(40, 50, 60, 70)

# Logit by Newton, with a negligible ridge (0.01) because almost nobody is flagged inactive in the 2021 list; returns coefficients, inverse Hessian and per-player score sums ------------------------
logit <- function(X, y) {
  b <- numeric(ncol(X)); b[1] <- qlogis(mean(y))
  for (it in 1:30) { q <- plogis(as.vector(X %*% b)); H <- crossprod(X * (q * (1 - q)), X); s <- solve(H + diag(0.01, ncol(X)), crossprod(X, y - q) - 0.01 * b); b <- b + s[, 1]; if (max(abs(s)) < 1e-7) break }
  list(b = b, Hi = solve(H + diag(0.01, ncol(X))), res = y - q, it = it)
}
hazard_X <- function(x) {
  yr <- factor(x$year); Y <- model.matrix(~yr)[, -1, drop = FALSE]; Y <- Y[, colSums(Y) > 0, drop = FALSE]
  num <- cbind(1, ns(x$age, df = 5), x$coh * cbind(1, ns(x$age, df = 2)), x$female, Y)
  pc <- x$pchg / 50
  ful <- cbind(as.matrix(x[, ctrl_all, with = FALSE]), (x$lev - 1800) / 200 * x$coh, x$hasprev, x$back, pc, pc^2, pmin(pc, 0),
               pc * (x$age - 60) / 10, pc * x$coh, x$lgames, as.numeric(x$games > 0))
  X <- cbind(num, ful); sdv <- apply(X, 2, sd); keep <- sdv > 1e-8; keep[1] <- TRUE
  # drop exact dependencies
  q <- qr(X[, keep, drop = FALSE], tol = 1e-8); idx <- which(keep)[sort(q$pivot[seq_len(q$rank)])]
  list(X = X[, idx, drop = FALSE], num = idx <= ncol(num))
}

fit_one <- function(g) {
  t0 <- Sys.time()
  dd <- if (g == "Pooled") copy(d) else d[federation == g]
  big <- dd[obs == 1, .N, by = federation][N >= 500, federation]
  dd[, cty := fifelse(federation %in% big, federation, "other")]
  # age range of the main fit
  ok <- age_range(dd[obs == 1], g); dd <- dd[between(age, ok[1], ok[2])]
  setkey(dd, player_id, year); dd[, pid2 := as.integer(factor(player_id))]
  np <- max(dd$pid2); n <- nrow(dd); B <- a$B
  W <- cbind(1, matrix(rpois(np * B, 1), ncol = B))
  # career spells: consecutive years at risk
  dd[, spell := cumsum(c(TRUE, diff(year) != 1)), by = pid2]
  spell_id <- rleid(dd$pid2, dd$spell); sp_first <- !duplicated(spell_id)

  # Dropout models -------------------------------------------------------------------------------------
  hg <- dd[, .N, by = federation][N >= 5000, federation]; dd[, hgrp := fifelse(federation %in% hg, federation, "rest")]
  hz <- lapply(split(seq_len(n), dd$hgrp), function(r) {
    x <- dd[r]; H <- hazard_X(x); f <- logit(H$X, x$obs); f0 <- logit(H$X[, H$num, drop = FALSE], x$obs)
    if (max(f$it, f0$it) >= 30) warning("logit did not converge: ", x$hgrp[1])
    pp <- x$pid2
    boot <- function(f, X) { S <- rowsum(X * f$res, pp); cbind(f$b, f$b + f$Hi %*% crossprod(S, W[as.integer(rownames(S)), -1, drop = FALSE])) }
    q <- plogis(as.vector(H$X %*% f$b))
    list(r = r, X = H$X, num = H$num, bf = boot(f, H$X), bn = boot(f0, H$X[, H$num, drop = FALSE]),
         auc = { rk <- frank(q); n1 <- sum(x$obs); (sum(rk[x$obs == 1]) - n1 * (n1 + 1) / 2) / (n1 * (nrow(x) - n1)) })
  })
  sw_of <- function(b) { v <- numeric(n)
    for (h in hz) v[h$r] <- plogis(as.vector(h$X[, h$num, drop = FALSE] %*% h$bn[, b]), log.p = TRUE) - plogis(as.vector(h$X %*% h$bf[, b]), log.p = TRUE)
    cs <- cumsum(v); car <- cs - (cs[sp_first] - v[sp_first])[cumsum(sp_first)]
    list(step = exp(v), career = exp(car)) }
  o <- which(dd$obs == 1)
  trim <- function(w) { q <- quantile(w, c(a$cut, 1 - a$cut)); w <- pmin(pmax(w, q[1]), q[2]); w / mean(w) }

  # Outcome model ---------------------------------------------------------------------------------------
  Xa <- design(dd); Xa <- Xa[, !grepl("^exit", colnames(Xa)), drop = FALSE]
  if (sum(dd$female[o]) < 500) Xa <- Xa[, colnames(Xa) != "female", drop = FALSE]
  cn <- colnames(Xa); base_cols <- grepl("^(g|k)\\d+$|^female$", cn); ig <- grep("^g\\d+$", cn); ik <- grep("^k\\d+$", cn)
  a_in <- ok[1]:ok[2]; ia <- match(a_in, ages); n_age <- dd[o, .N, by = age][match(a_in, age), N]; b40 <- a_in <= 49
  cellf <- factor(paste(dd$cty, dd$year)); cell <- as.integer(cellf); first <- match(seq_len(nlevels(cellf)), cell)
  ccty <- as.integer(factor(dd$cty))[first]; ct <- as.numeric(dd$year)[first]
  # weighted cross-products net of country x year shocks (mean and linear trend kept), as shock_gram() in the main fit
  wgram <- function(M, w, cl) {
    Mw <- M * w; fill <- function(z) { v <- matrix(0, length(first), ncol(z)); v[as.integer(rownames(z)), ] <- z; v }
    cs <- fill(rowsum(Mw, cl)); cw <- fill(rowsum(w, cl))[, 1]
    sc <- pmax(rowsum(cw, ccty)[, 1], 1e-12); tc <- ct - (rowsum(cw * ct, ccty)[, 1] / sc)[ccty]; stt <- pmax(rowsum(cw * tc^2, ccty)[, 1], 1e-12)
    crossprod(Mw, M) - crossprod(cs / sqrt(pmax(cw, 1e-12))) + crossprod(rowsum(cs, ccty) / sqrt(sc)) + crossprod(rowsum(cs * tc, ccty) / sqrt(stt))
  }
  slv <- function(A, i, ny = 1) { Z <- A[i, i]; r <- A[i, seq_len(ny), drop = FALSE]
    tryCatch(solve(Z, r), error = function(e) { z <- qr.coef(qr(Z, tol = 1e-9), r); z[is.na(z)] <- 0; z }) }
  k_of <- function(b, cols) { bb <- setNames(numeric(length(cn)), cn); bb[cols] <- b; k <- as.vector(Bk[ia, ] %*% bb[ik]); c(k, k - weighted.mean(k[b40], n_age[b40])) }
  Mo <- cbind(dd$change[o], Xa[o, , drop = FALSE]); po <- dd$pid2[o]; clo <- cell[o]
  kfit <- function(w) { A <- wgram(Mo, w, clo)
    c(k_of(slv(A, 1 + which(base_cols))[, 1], cn[base_cols]), k_of(slv(A, 1 + seq_along(cn))[, 1], cn)) }

  # Entry: entropy balancing ------------------------------------------------------------------------------
  x <- dd[o]; Z <- as.matrix(x[, .(ea40, ea55, ea65, entry = (entry_rating - 1800) / 200, e2000 = as.numeric(entry_rating >= 2000),
                                    e1600 = as.numeric(entry_rating < 1600), new5 = as.numeric(tenure < 5))])
  V <- cbind(coh = x$coh, Z)                     # net of age and (pooled) country, by alternating projections
  fa <- factor(x$age); fc <- factor(x$cty)
  dm <- function(M, f) M - (rowsum(M, f) / as.vector(table(f)))[as.integer(f), , drop = FALSE]
  for (i in 1:(if (g == "Pooled") 15 else 1)) { V <- dm(V, fa); if (g == "Pooled") V <- dm(V, fc) }
  ab <- findInterval(x$age, bands); c0 <- V[, 1]; Zt <- V[, -1]
  C <- do.call(cbind, lapply(1:4, function(j) { i <- as.numeric(ab == j); zz <- cbind(Zt, Zt * c0); colnames(zz) <- c(colnames(Zt), paste0(colnames(Zt), "_x"))
    m <- cbind(one = 1, c0, c2 = c0^2 - mean(c0^2), zz) * i; colnames(m) <- paste0(colnames(m), "@", j); m }))
  C <- C[, apply(C, 2, function(v) sum(v != 0) >= 50 && sd(v) > 1e-6), drop = FALSE]
  sc <- apply(C, 2, sd); C <- sweep(C, 2, sc, "/"); q <- qr(C, tol = 1e-7); C <- C[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  isx <- grepl("_x@", colnames(C))
  # Dual Newton for weights q0 * exp(C l), mean target Tg (base means; 0 for the products with cohort), with step halving.
  # With a start (l0, Hi: the estimate's solution) the Hessian is kept fixed and refreshed only if progress stalls.
  ebal <- function(q0, cols, l0 = NULL, Hi = NULL, tol = 1e-7) {
    K <- if (all(cols)) C else C[, cols, drop = FALSE]; ix <- isx[cols]
    Tg <- colSums(K * q0) / sum(q0); Tg[ix] <- 0
    wt <- function(l) q0 * exp(pmin(as.vector(K %*% l) - sum(Tg * l), 50)); hes <- function(w) { m <- colSums(K * w); A <- crossprod(K * w, K) - outer(Tg, m) - outer(m, Tg) + sum(w) * outer(Tg, Tg); solve(A + diag(1e-8 * mean(diag(A)), ncol(A))) }
    l <- if (is.null(l0)) numeric(ncol(K)) else l0; w <- wt(l); f <- sum(w); fixed <- !is.null(Hi); err <- Inf
    for (it in 1:200) {
      gr <- colSums(K * w) - Tg * sum(w); e <- max(abs(gr)) / sum(w); if (e < tol) { err <- e; break }
      if (!fixed || e > 0.5 * err) Hi <- hes(w) * sum(w); err <- e
      s <- -as.vector(Hi %*% gr) / sum(w); st <- 1
      repeat { w2 <- wt(l + st * s); if (sum(w2) <= f * (1 + 1e-10) || st < 1e-6) break; st <- st / 2 }
      l <- l + st * s; w <- w2; f <- sum(w) }
    list(w = w / mean(w), l = l, err = err, Hi = if (is.null(l0)) hes(w) * sum(w) else Hi) }
  zn <- sub("(_x)?@.*", "", colnames(C)); own <- zn %in% c("one", "c0", "c2")
  sets_c <- list(entry = rep(TRUE, ncol(C)), entry_age = own | zn %in% c("ea40", "ea55", "ea65", "new5"), entry_rating = own | zn %in% c("entry", "e2000", "e1600"), entry_drop = rep(TRUE, ncol(C)))
  sets_c <- sets_c[setdiff(names(sets_c), strsplit(a$skip, ",")[[1]])]
  s1 <- sw_of(1); cap <- function(w, m = 10) { w <- pmin(w, m); w / mean(w) }
  E <- lapply(names(sets_c), function(k) ebal(if (k == "entry_drop") trim(s1$career[o]) else rep(1, length(o)), sets_c[[k]])); names(E) <- names(sets_c)
  err <- sapply(E, `[[`, "err"); if (max(err) > 1e-5) warning(g, ": entropy balancing not converged: ", paste(names(err), signif(err, 2), collapse = " "))
  weights_b <- function(b) { s <- if (b == 1) s1 else sw_of(b); car <- trim(s$career[o]); pw <- W[po, b]
    e <- lapply(names(E), function(k) { q0 <- if (k == "entry_drop") car else rep(1, length(o)); if (b == 1) return(E[[k]]$w)
      z <- ebal(q0 * pw, sets_c[[k]], E[[k]]$l, E[[k]]$Hi, tol = 1e-4); if (z$err > 1e-3) bad <<- bad + 1; w <- z$w / pw; w[pw == 0] <- 0; w }); names(e) <- names(E)
    list(none = rep(1, length(o)), drop_step = trim(s$step[o]), drop_career = car, entry = e$entry, entry_cap = cap(e$entry), entry_age = e$entry_age, entry_rating = e$entry_rating, entry_drop = e$entry_drop) |> Filter(f = Negate(is.null)) }
  bad <- 0

  # Missing share: projection of D and D * cohort on the design over all rows at risk ----------------------
  miss <- 1 - dd$obs; Ma <- cbind(miss, miss * dd$coh, Xa)
  mfit <- function(wp) { A <- wgram(Ma, wp, cell); i1 <- 2 + which(base_cols); i2 <- 2 + seq_along(cn); s1 <- slv(A, i1, 2); s2 <- slv(A, i2, 2)
    c(k_of(s1[, 1], cn[base_cols]), k_of(s2[, 1], cn), k_of(s1[, 2], cn[base_cols]), k_of(s2[, 2], cn)) }

  res <- vector("list", B + 1)
  for (b in seq_len(B + 1)) { wb <- weights_b(b); if (b == 1) w1 <- wb; pw <- W[po, b]
    res[[b]] <- c(unlist(lapply(wb, function(w) kfit(w * pw)), use.names = FALSE), mfit(W[dd$pid2, b])) }
  R <- do.call(cbind, res); na <- length(a_in)
  if (bad) warning(g, ": ", bad, " balancing solutions above tolerance in the bootstrap")
  if (nzchar(a$part)) { saveRDS(list(R = R, nms = names(w1), a_in = a_in), sprintf("data/selection_part_%s_%s.rds", g, a$part)); if (a$part != "1") return(message(g, " part ", a$part, " done")) }
  if (!nzchar(a$part)) write_effects(g, R, names(w1), a_in)

  ess <- function(w) sum(w)^2 / sum(w^2)
  s70 <- between(dd$age[o], 65, 74)
  fwrite(rbindlist(lapply(names(w1), function(s) data.table(group = g, spec = s, n = length(o), ess = ess(w1[[s]]), n70 = sum(s70), ess70 = ess(w1[[s]][s70]),
         max = max(w1[[s]]), p99 = quantile(w1[[s]], .99), top1 = sum(sort(w1[[s]], decreasing = TRUE)[seq_len(ceiling(length(o) / 100))]) / length(o)))), sprintf("data/selection_weights_%s.csv", g))
  # Balance: slope of entry characteristics per decade of birth at the same age, 60-74, before and after
  sel <- between(x$age, 60, 74); vars <- cbind(`Entry rating` = x$entry_rating, `Entered at 55+` = 100 * (x$entry_age >= 55), `Entered below 1600` = 100 * (x$entry_rating < 1600),
                                               `Listed < 5 years` = 100 * (x$tenure < 5), `Current rating` = x$prev)
  bal <- rbindlist(lapply(names(w1), function(s) { w <- w1[[s]][sel]; cc <- x$coh[sel]; f <- paste(x$age, if (g == "Pooled") x$cty else "")[sel]
    wm <- function(v) v - (rowsum(v * w, f)[, 1] / rowsum(w, f)[, 1])[f]; z <- wm(cc)
    data.table(group = g, spec = s, var = colnames(vars), slope = apply(vars[sel, ], 2, function(v) sum(w * z * wm(v)) / sum(w * z^2))) }))
  fwrite(bal, sprintf("data/selection_balance_%s.csv", g))
  # What predicts dropping out: average change in P(missing), percentage points
  dp <- data.table(group = g, at_risk = n, missing = 100 * mean(miss), auc = weighted.mean(sapply(hz, `[[`, "auc"), lengths(lapply(hz, `[[`, "r"))))
  # adjusted differences by linear probability with the same regressors: loss of 50+ last year vs gain, rating < 1600 vs 2000+
  lp <- cbind(big_loss = as.numeric(dd$hasprev == 1 & dd$pchg <= -50), big_gain = as.numeric(dd$hasprev == 1 & dd$pchg >= 50), low = as.numeric(dd$prev < 1600),
              high = as.numeric(dd$prev >= 2000), newcomer = as.numeric(dd$tenure < 5), back = dd$back, noprev = 1 - dd$hasprev)
  nn <- cbind(100 * miss, lp, Xa[, base_cols]); A <- crossprod(nn - (rowsum(nn, cell) / as.vector(table(cell)))[cell, ])
  i <- 1 + seq_len(ncol(nn) - 1); i <- i[colnames(nn)[i] != "g1"]; cf <- solve(A[i, i], A[i, 1]); dp <- cbind(dp, as.data.table(as.list(cf[seq_len(ncol(lp))])))
  fwrite(dp, sprintf("data/selection_dropout_%s.csv", g))
  message(sprintf("%s: %s at risk, %.1f%% missing, AUC %.3f, balance error %.1e/%.1e, %.1f min", g, comma(n), 100 * mean(miss), dp$auc, max(err[names(err) != "entry_drop"]), max(0, err["entry_drop"], na.rm = TRUE), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
for (g in sets) fit_one(g)
