# Same-age gap in mean Elo between birth cohorts (Figure 1 of docs/S2_decline_after_40.html, section 11.3) when both cohorts are given the
# same entry into the lists. Ages 58-62, born 1945-49 (lists 2005-11) against born 1960-64 (lists 2020-26), as
# in R/plot_reves_selection.R. Entropy balancing gives weights to the later cohort so that its means match those
# of the earlier one in:
#   age     current age (all variants)
#   entry_age     + age at first listing (value, square, 40+, 55+) and listed < 5 years
#   entry_rating  + entry rating (value, square, below 1600, 2000+)
#   both          both sets
# What is left in "both" is the difference between players of the same age who entered the lists at the same age
# and level: how their rating moved since entry, plus any drift of the scale. For people listed only recently the
# entry rating is almost the current one, so matching on it closes part of the gap by construction. Bootstrap over players (B = 200).
# Output: intermediate/reves_selmodel_levels.csv    Usage: Rscript R/fit_selection_levels.R
source("R/plot_common.R"); set.seed(1); B <- 200
feds <- c("ESP", "GER", "FRA", "RUS", "CZE")
undo <- function(r, y) fifelse(y >= 2025 & r < 2000, (r - 800) / 0.6, r)
yl <- load_tbl("ratings_yearly")[, .(player_id, year, rating = undo(as.numeric(rating), year))]; setkey(yl, player_id, year)
en <- yl[, .(first_year = year[1], entry_rating = rating[1]), by = player_id]; rm(yl)
p <- active_panel()[!is.na(birth_year) & federation %in% feds & sex %in% c("M", "F") & between(age, 58, 62),
                    .(player_id, federation, birth_year, year, age, rating = undo(as.numeric(rating), year))]
p <- merge(p, en, by = "player_id")
p[, late := fcase(between(birth_year, 1945, 1949) & between(year, 2005, 2011), 0, between(birth_year, 1960, 1964) & between(year, 2020, 2026), 1, default = NA_real_)]
p <- p[!is.na(late)][, `:=`(ea = first_year - birth_year, er = (entry_rating - 1800) / 200)]
A <- outer(p$age, 59:62, "==") * 1
Xa <- p[, cbind(ea / 10, (ea / 10)^2, ea >= 40, ea >= 55, year - first_year < 5)]; Xr <- p[, cbind(er, er^2, er < -1, er >= 1)]
X <- list(age = A, entry_age = cbind(A, Xa), entry_rating = cbind(A, Xr), both = cbind(A, Xa, Xr))
ebal <- function(C, q, tg) { C <- sweep(C, 2, tg); l <- numeric(ncol(C)); obj <- function(l) sum(q * exp(pmin(as.vector(C %*% l), 50))); f <- obj(l)
  for (it in 1:200) { w <- q * exp(as.vector(C %*% l)); g <- colSums(C * w); if (!all(is.finite(g)) || it == 200) return(list(w = q, err = Inf)); if (max(abs(g)) / sum(w) < 1e-7) break
    H <- crossprod(C * w, C); s <- tryCatch(-solve(H + diag(1e-9 * mean(diag(H)), ncol(C)), g), error = function(e) rep(NA_real_, ncol(C))); if (anyNA(s)) return(list(w = q, err = Inf)); st <- 1
    repeat { fn <- obj(l + st * s); if (is.finite(fn) && fn <= f * (1 + 1e-12) || st < 1e-6) break; st <- st / 2 }; l <- l + st * s; f <- fn }
  w <- q * exp(as.vector(C %*% l)); list(w = w, err = max(abs(colSums(C * w))) / sum(w)) }
out <- rbindlist(lapply(feds, function(f) { r <- which(p$federation == f); x <- p[r]; id <- as.integer(factor(x$player_id)); e <- x$late == 0
  rbindlist(lapply(names(X), function(k) { M <- X[[k]][r, , drop = FALSE]
    one <- function(q) { b <- ebal(M[!e, , drop = FALSE], q[!e], colSums(M[e, , drop = FALSE] * q[e]) / sum(q[e]))
      c(sum(b$w * x$rating[!e]) / sum(b$w) - sum(q[e] * x$rating[e]) / sum(q[e]), b$err, sum(b$w)^2 / sum(b$w^2), max(b$w) / mean(b$w)) }
    est <- one(rep(1, nrow(x))); bt <- replicate(B, one(rpois(max(id), 1)[id])[1:2])
    data.table(country = fed_label(f), match = k, n_early = sum(e), n_late = sum(!e), gap = est[1], lo = quantile(bt[1, bt[2, ] < 1e-3], .025), hi = quantile(bt[1, bt[2, ] < 1e-3], .975),
               err = est[2], failed = sum(bt[2, ] >= 1e-3), ess_late = est[3], maxw = est[4]) })) }))
fwrite(out, "intermediate/reves_selmodel_levels.csv"); print(out, digits = 3)
