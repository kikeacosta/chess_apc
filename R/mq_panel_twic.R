# Move-quality panel: every TWIC game with the columns the sample files keep, and the games
# that are probably rapid. Sourced by R/mq_panel_sample.R and R/mq_panel_extend.R. Needs `root`.
tw <- setDT(read_parquet(file.path(root, "data/twic_games.parquet"),
  col_select = c("game_id", "issue", "date", "event", "site", "round", "white", "black", "result", "n_moves", "eco", "tc", "online",
                 "white_fide_id", "black_fide_id", "white_elo", "black_elo", "white_birth_year", "black_birth_year",
                 "white_sex", "black_sex", "white_fed", "black_fed")))
tw[, year := year(date)]

# Probable rapid play: a player has 3 or more games on one date in one event and TWIC issue.
# Leagues are kept: TWIC often gives all their rounds the date of the first one.
league <- "TCh|4NCL|liga|league|bundes|nat(ional)? ?[0-9ab]|division|div[ .]?[0-9]|season|20[0-9]{2}-[0-9]{2}\\b"
o <- tw[tc == "standard" & !online & !is.na(date)]
d <- rbind(o[, .(event, issue, date, id = white_fide_id)], o[, .(event, issue, date, id = black_fide_id)])[!is.na(id), .N, by = .(event, issue, date, id)]
d <- d[N >= 3 & !grepl(league, event, ignore.case = TRUE)]
rapid <- unique(c(o[d, on = c("event", "issue", "date", white_fide_id = "id"), game_id], o[d, on = c("event", "issue", "date", black_fide_id = "id"), game_id]))
