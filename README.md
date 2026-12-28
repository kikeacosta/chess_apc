# chess_apc — centralized FIDE player database (1967–2026)

An age–period–cohort (APC) study of chess ratings. The project:

1. **Builds a player-level database** of every FIDE standard rating from 1967 to 2026 by merging the digitized OlimpBase lists (1967–2001) with the official FIDE lists (2002–2026) and the current FIDE register (sex, birth year, federation, title). A separate database covers the Catalan Federation (FCE) Elo lists.
2. **Describes the population of rated players**: how many are active, how long they stay, their age structure, sex and federation, and how these change over time (Lexis surfaces, age pyramids, world maps, regional comparisons).
3. **Models Elo by age, period and cohort**: classic APC models with single-year dummies, spline APC models with bootstrap confidence bands, and a hierarchical APC model (lme4) with random period, cohort and player effects. Most models are fitted on ratings ≥ 2200, a floor that was in place throughout 1967–2026, so the sample is consistently truncated.

## Project layout
| Folder | Content | In git? |
|---|---|---|
| `index.html`, `404.html` | `index.html` sends the project site to `docs/index.html`; `404.html` sends the old addresses of the documents to the current ones. When a document is renamed, add its old name there | yes |
| `R/` | all scripts (run from the project root) | yes |
| `py/` | Python scripts of the move-quality study: read the games and run Stockfish | yes |
| `raw/` | downloaded source files: `olimpbase/`, `fide/` (January lists used by the build), `fide_monthly/` (every other FIDE list, zipped, 2.6 GB), `twic/`, `fce/`, `worldbank/`, `wpp/` (≈5 GB in all) | no — re-download, see Sources |
| `data/` | the built database and model results (`.csv.gz` / `.parquet` / `.csv`, ≈220 MB) | no — rebuild with the scripts |
| `intermediate/` | small CSV tables behind the descriptive plots (counts, Lexis matrices, age distributions) | yes |
| `plots/` | figures (`.png`) | yes |
| `docs/` | write-up as HTML pages, published at kikeacosta.github.io/chess_apc. The files have the names and the order of the site: `index.html` is the start page and `main_document.html` the main document, which develops the REVES 2027 abstract and only quotes results. Six numbered supplements explain them: `S1_data_and_players.html` (who is rated, countries, sources, samples, data problems), `S2_decline_after_40.html` (every method, result and check on standard ratings), `S3_rapid_and_blitz.html` (the same questions for the faster games), `S4_move_quality.html` (moves scored by an engine, with the sampling design as an appendix), `S5_whole_career.html` (APC models of strong players, by country, and results of games against the rating) and `S6_simulated_worlds.html` (what the Elo system and the model produce when the truth is known). A changed result goes into its supplement first and then into the main document. `abstracts/` has the REVES abstracts | yes |
| `_docs_backup/` | the reports as they were before the reorganisation of 26 December 2026 (commit `5232b3a`), unchanged. For reference only: some numbers are out of date. Not published, because GitHub Pages leaves out folders that start with `_` | yes |

## Pipeline
```
Rscript R/download_fide.R      # every FIDE list (standard, rapid, blitz) -> raw/fide_monthly/ + inventory
Rscript R/check_fide_gaps.R    # federations missing from FIDE lists, and the list to fill them from -> intermediate/fide_federation_gaps.csv, fide_fill_lists.csv
Rscript R/check_fide_fill.R    # optional: how close the fill comes, on federations whose January rating is known
Rscript R/build.R              # raw/ -> data/players, ratings_*   (≈7 min)
Rscript R/validate.R           # spot checks and coverage summary
Rscript R/check_fide.R         # optional: field coverage of every FIDE list
Rscript R/build_age_period.R   # data/age_period_elo
Rscript R/build_catalan.R      # data/catalan_*
Rscript R/fetch_population.R   # raw/worldbank/population.csv (for world maps)
Rscript R/build_rapid_blitz.R tc=rapid download=TRUE   # and tc=blitz: data/{ratings_yearly,players}_{rapid,blitz}
Rscript R/build_twic.R         # raw/twic/ -> data/twic_games, twic_player_games (game level, 2012+)
Rscript R/build_fide_monthly.R  # raw/fide_monthly/ -> data/fide_monthly_games, player_year_activity (games and K, 2005+)
Rscript R/check_fide_monthly.R  # checks on those two tables; activity after 40 by age and year
Rscript R/build_fide_monthly.R tc=rapid   # and tc=blitz: data/player_year_activity_*, rise_oct2022_*; needs the standard run first
```
To explore the data interactively, `source("R/load_data.R")` in an R session at the project root: it loads `players`, `ratings_yearly`, `active` (active player-years with age and cohort) and `age_period_elo`, makes the larger tables load on first use, and adds the helpers `find_player()`, `elo_history()`, `results()` and `result()`.

Then any plot or model script from the table below. `R/parse_fide.R` (FIDE fixed-width list parser) and `R/plot_common.R` (shared loading, "active player" definition, ggplot theme) are helpers sourced by the others.

Packages: `data.table`, `arrow`, `stringi`, `readxl`, `WDI`, `ggplot2`, `scales`, `patchwork`, `ggridges`, `splines`, `lme4`, `sf`, `countrycode`, `rnaturalearth`.

## Sources (in `raw/`)
| Source | Years | Content |
|---|---|---|
| OlimpBase `Elo/data/elo1967-2001.zip` (`all.csv`) | 1967–2001, every list (1–4 per year) | digitized FIDE lists; full birth dates for many; FIDE IDs from Jul 1990 |
| FIDE `download/janYYfrl.zip`, `standard_janYYfrl.zip` | Jan 2002 – Jan 2026 | official standard lists (one per year) |
| FIDE `download/rapid_janYYfrl.zip`, `blitz_janYYfrl.zip` (in `raw/fide_rapid`, `raw/fide_blitz`) | Jan 2013 – Jan 2026 | official rapid and blitz lists (first ones: Jul 2012) |
| FIDE `download/monYYfrl.zip`, `standard_`, `rapid_`, `blitz_monYYfrl.zip` (in `raw/fide_monthly/`) | standard: every list 2001–2026; rapid and blitz: Jul 2012 – Dec 2026 | all published lists, see below; used by `R/build_fide_monthly.R`; the standard ones also by `R/build.R` to fill missing federations |
| FIDE `download/players_list.zip` | Dec 2026 | full register: sex, birth year, federation, title |

### All FIDE lists (`R/download_fide.R`)
574 lists: 226 standard, 174 rapid and 174 blitz. `intermediate/fide_lists.csv` is the inventory: file, folder, date, size, rows and the list's own column names. Run the script again each month to add new lists; it skips those on disk.
- **Frequency.** Standard: quarterly (Jan, Apr, Jul, Oct) to Jul 2009, every two months (Jan, Mar, … Nov) from Sep 2009 to Jul 2012, monthly from Aug 2012. Rapid and blitz: monthly from their start in Jul 2012. FIDE serves no list for the other months.
- **Zips are never extracted** (about 16 GB unzipped). Read one with `unz()`. The January standard lists 2002–2026 are in `raw/fide/`.
- **What the extra lists add:** games per rating period (not only the one before January), the K-factor (standard lists print it from Sep 2012), and rating changes within the year.
- **Birth dates.** The lists of Apr, Jul and Oct 2001 and Apr and Jul 2002 print full birth dates as `dd.mm.yyyy`. `R/parse_fide.R` expects `dd.mm.yy` in lists up to 2005 and would read the wrong year, so it needs a fix before those five lists are used.
- The Jan 2002 list leaves out nearly all inactive players: it has 29,283 players, 298 of them flagged inactive, against 41,408 and 12,659 in Apr 2002 (39,741 and 10,120 in Oct 2001). Active player-years are not affected.
- **Missing federations** (`R/check_fide_gaps.R` -> `intermediate/fide_federation_gaps.csv`). Some published lists leave out whole federations, whose players come back in a later list: 194 gaps between 2002 and 2017 among federations with 5 or more players, the largest in Nov 2009 (29 federations, 9,517 players) and Jan 2013 (24 federations, 4,325 players). They touch the January lists of 2003–2006 and 2008–2014; Argentina, for example, is missing in 2010 and 2013.
- **How `R/build.R` fills them.** The missing players are added to that January as they stand in the nearest list that has their federation, 1 to 7 months away (`intermediate/fide_fill_lists.csv`): 14,048 player-years, 6,484 of them active. The column `filled_from` in `ratings_yearly` and `ratings_all_lists` gives the date of that list and is empty in all other rows; `games` is left empty because it refers to another period. Drop the filled rows with `ratings_yearly[is.na(filled_from)]`. Gaps longer than two years are not filled (Mali, Kuwait, Laos and players without federation, 6–8 players each).
- **How close the fill comes** (`R/check_fide_fill.R` -> `intermediate/fide_fill_check.csv`). The same step on federations whose January rating is known gives, weighted by the players filled, the exact January rating in 79% of cases, a mean error of 0.01 points, a mean absolute error of 3.3 points (5.1 for active players) and the same active flag in 96%. The error grows with the distance: up to 10 points (16 for active players) at 6–7 months. A list from after January also brings in players who were not rated yet (1.5% to 7%).
- The Mar 2026 list has 16,538 players who are in neither the Feb nor the Apr 2026 list.
- `jul11frl.zip` prints its header one character out of line with the data ("July11"), so column positions read from that header cut the first digit of the ratings.

## Outputs (`data/`, each as `.csv.gz` and `.parquet`)
- **players** — one row per player: `player_id`, `fide_id`, `name`, `sex`, `birth_date` (when known), `birth_year`, `federation`, `title`, `first_year`, `last_year`, `n_years`, `peak_rating`, `peak_year`, `in_current_fide_list`.
- **ratings_yearly** — long panel `player_id × year`: standard Elo from the **first list of that year** (January from 1975; Jul/May before), with `list_date`, `games`, `inactive`, federation and title at that time, and `filled_from` (see "How `R/build.R` fills them" above).
- **ratings_wide** — same, one column per year (`elo_1967` … `elo_2026`).
- **ratings_all_lists** — every list observation used (all OlimpBase lists 1967–2001 + FIDE Januaries).

- **age_period_elo** — master age × year table (`sex` = all/M/F): `n`, `mean_elo`, `sd_elo`, `median_elo`, `p10`, `p90`, `min_elo`, `max_elo`, `cohort`. Active players with known birth year; age = year − birth year. Built by `R/build_age_period.R`.

### Games — The Week in Chess (`R/build_twic.R [from=920] [to=latest] [download=TRUE]`)
Source: TWIC weekly PGN zips (theweekinchess.com/zips/twicNNNNg.zip), issue 920 (Jun 2012) onward; earlier issues are ChessBase-only. Nearly every game carries both players' FIDE IDs, so games join to `players` (birth year, sex, federation). Downloads are cached in `raw/twic/`, parsed headers in `raw/twic/hdr/`.
- **twic_games** — one row per game: event, site, date, round, players, FIDE IDs, titles, Elo, result, number of moves, ECO, `tc` (standard / rapid / blitz / bullet / chess960 / unknown, guessed from the event name), `online` (Site "… INT"), and each player's birth year, sex and federation.
- **twic_player_games** — one row per player × game: `elo`, `opp_elo`, `score`, `expected` (Elo formula), `surplus` = score − expected, `age`, `cohort`. For classical OTB games use `tc == "standard" & !online`; online blitz (Titled Tuesday etc.) is about half of TWIC since 2020.

### Games played and K-factor — every FIDE list (`R/build_fide_monthly.R`)
Source: all 210 FIDE standard lists from January 2005 to December 2026 (quarterly to July 2009, every two months to July 2012, monthly from August 2012), kept zipped in `raw/fide_monthly/` (Januaries in `raw/fide/`), fetched by `R/download_fide.R`.
- **fide_monthly_games** (`.parquet`) — one row per rated player × list: `fide_id`, `list_date`, `rating`, `games` (rated in the period that ends at that list), `k` (published from late 2012, otherwise missing), `inactive`. 62.2 million rows (406 MB): filter by `list_date` when reading.
- **player_year_activity** (`.parquet`) — one row per `player_id` × `year` with a January rating in both `year - 1` and `year`, i.e. one row per annual change of the decline analysis: `rating_prev`, `rating`, `games` and `lists_with_games` over the 12 months, `k_mean` (weighted by games), `k_last`, `games_no_k`, `lists` / `lists_expected`. For `year == 2025` also the March 2024 reform: `games_pre_reform`, `games_post_reform`, `rating_feb24`, `rating_mar24` (new scale).
- Known irregularities: the July 2011 file has its header one character off (handled in `R/parse_fide.R`); some lists up to 2017 leave out whole federations that return later (largest in November 2009), so `lists` is below `lists_expected` and `games` can be too low (9.7% of the 2010 rows, 3.4% in 2013, 2.2% in 2011, at most 1.4% in any other year); when a January list is affected, the row uses the filled rating (`filled_from` in `ratings_yearly`, 22,075 rows), whose date is up to 6 months before or 7 months after January, so `games` does not match the rating change exactly; from May 2024 on, up to 12% of ratings move, mostly by 1–3 points, in lists where the player has no games (net effect on the year about zero).
- **player_year_activity_rapid**, **player_year_activity_blitz** (`.parquet`) — the same from the 348 rapid and blitz lists (`tc=rapid`, `tc=blitz`), one row per player with a January rating in both years, 2014 on. The list-level table is written only with `step=combine`.
- **rise_oct2022_rapid**, **rise_oct2022_blitz** (`.parquet`) — `player_id`, `before`, `standard`, `rise`. On the list of 1 October 2022 FIDE moved every rapid or blitz rating more than 100 points below the standard one up to exactly 100 below. `undo_rise()` in `R/plot_common.R` takes these points out of the annual changes.
- `check_fide_monthly.R` writes `intermediate/fide_monthly_coverage.csv` (coverage of games and K by list) and `intermediate/activity_age_year.csv` (mean games and K by age band and year, 40+); with `tc=rapid` or `tc=blitz`, the same names with that suffix.

### Catalan Federation (FCE) Elo — separate files (`R/build_catalan.R`)
Source: escacs.cat archive (`raw/fce/`): 2–3 lists/year 2004–2014, monthly from Sep 2015. Catalan Elo is a different scale: it correlates 0.95 with FIDE but runs higher at lower levels (≈ +250 around FIDE 1400, ≈ +100 around 2000, ≈ 0 above 2500).
- **catalan_players** — `fce_code` (federation code), `fide_id` (+ `fide_link`: `fce_file` = FIDE ID given in the 2012–14 FCE files, `name_match` = unique exact name match), name, sex, club, title, category, first/last year, peak.
- **catalan_ratings_yearly** — first list of each year. **catalan_ratings_all_lists** — every list.
- 2009–2014 list months are approximate (Jan / May / Sep).

## Plots (`plots/`, scripts in `R/`, run from the project root)
"(+ CSVs)" below means the table behind the figure is written to `intermediate/`.
| Script | Output |
|---|---|
| `Rscript R/plot_elo_ridges.R [years...]` | `elo_ridges.png` — Elo distribution by year |
| `Rscript R/plot_sample_vs_population.R [floor=2200]` | `sample_vs_population.png` (+ CSV) — whole active population vs the 2200+ analytic sample by year: active players, mean Elo, median age, share of women |
| `Rscript R/plot_active_years.R` | `active_years.png` (+ counts CSV) — active years per player |
| `Rscript R/plot_player.R <fide_id>` | `player_<id>.png` — Elo over time (FIDE + Catalan), percentiles, Elo by age vs. peers, position in latest distribution, yearly change |
| `Rscript R/plot_lexis_elo.R [min_n=20]` | `lexis_elo.png` (+ CSVs) — 2×3 grid: mean Elo per age × year cell (top) and its annual change at the same age (bottom), for All / Women / Men |
| `Rscript R/plot_lexis_elo_smooth.R [bw_age=2] [bw_year=2] [min_n=20]` | `lexis_elo_smooth.png` (+ CSVs) — same 2×3 grid after 2-D Gaussian kernel smoothing over age and year, weighted by player counts (smoothed mean Elo on top, annual change of the smoothed surface below) |
| `Rscript R/fit_apc_elo_spline.R [floor=2200] [year_min=0] [df_age=10] [df_period=12] [df_cohort=12] [df_women=6] [B=200] ...` | APC model with natural splines for age, period and cohort (linear parts removed; identified slope combinations kept), 95% bands from a Poisson bootstrap over players; net drift and age − cohort slope also reported as % of mean Elo per year. `apc_elo_spline[_floorXXXX].png`, `data/apc_elo_spline_effects*.csv`, `data/apc_elo_spline_fit*.csv` |
| `Rscript R/plot_apc_cohort.R [floor ...]` (after `fit_apc_elo_spline.R`; default floor 2200) | `apc_cohort_curvature.png` — detrended spline cohort effects with 95% bands, re-centred on the player-weighted average cohort and expressed as % of the sample's mean Elo; `data/apc_cohort_curvature.csv` |
| `Rscript R/plot_apc_models.R [floor=2200]` | Redraws the spline APC figures from the saved CSVs: `apc_elo_spline_total_floor2200.png` (all players) and `apc_elo_spline_sex_floor2200.png` (women and men rows); age in Elo values, detrended period and cohort effects, the group's drift in a large coloured label. Called automatically at the end of `fit_apc_elo_spline.R` |
| `Rscript R/plot_apc_sensitivity.R` (after fitting `floor=2200`, `floor=2200 year_min=1993` and `floor=2000 year_min=1993`) | `apc_sensitivity.png` — threshold sensitivity check: the three spline fits overlaid (rows All / Women / Men; age relative to age 30, detrended period and cohort), each fit's drift labelled; `data/apc_sensitivity_drift.csv` |
| `Rscript R/prep_wpp.R` (needs the two WPP 2024 single-age CSVs in `raw/wpp/`) | `data/wpp_pop.parquet` — UN population by country, single age and sex, 1967-2026 |
| `Rscript R/fit_apc_rate_spline.R [floor=2200] [min_n=100] [df_women=6] [B=200]` | Poisson spline APC of the rate of 2200+ players per player-weighted population (WPP exposures, countries weighted by player-years); `data/apc_rate_{effects,fit,weights}_floor2200.csv`, then `plot_apc_rate.R` |
| `Rscript R/plot_apc_rate.R [floor=2200]` | `apc_rate_total_floor2200.png`, `apc_rate_sex_floor2200.png` — age rates per million, detrended period/cohort rate ratios, drift labels |
| `Rscript R/fit_apc_toprank_spline.R [q_all=0.2] [q_men=0.2] [q_women=0.1] [B=200] [smooth=1] [inactive=1] [wyear=1] [tag=name]` | (robustness options write files with `_<tag>`, no plots) Spline APC of the Elo of the k-th best active player per million people (player-weighted WPP exposure), censored below 2200; `data/apc_toprank_{effects,fit,cells}.csv`, then `plot_apc_models.R model=toprank` → `apc_toprank_total.png`, `apc_toprank_sex.png` |
| `Rscript R/fit_apc_fe_spline.R [year_min=2005] [B=200] [min_mean=0]` | (`min_mean=2000`: players averaging 2000+, files `_mean2000`) Within-player model (player fixed effects + spline age + spline period), all active players 2005-2026, 2024 reform undone; `data/apc_fe_{effects,fit}.csv`, then `plot_apc_fe.R` → `apc_fe_total.png`, `apc_fe_sex.png` |
| `Rscript R/plot_apc_toprank_robust.R` (after the variants `tag=qhalf` [q x0.5], `q2x`, `q5x`, `smooth`, `inactive`, `wyear`) | `apc_toprank_robust.png` — top-rank APC main fit vs. its six variants, with a drift forest plot; `data/apc_toprank_robust_drift.csv` |
| `Rscript R/fit_apc_country.R [feds=RUS,GER,IND,ESP,FRA] [floor=2200] [year_min=1971] [B=200]` | Mean-Elo and rate spline APCs fitted separately by country (current federation, sexes pooled; rate exposure = the country's own WPP population); `data/apc_country_{effects,fit}_floor2200.csv`, then `plot_apc_country.R` → `apc_country_floor2200.png` |
| `Rscript R/plot_age_curves_compare.R` | `apc_age_curves_compare.png` — age curves (Elo relative to age 30) from the top-rank APC, within-player all, within-player 2000+ |
| `Rscript R/fit_apc_surplus.R [age_min=8] [age_max=85] [df_age=8] [df_cohort=8] [df_gap=8] [ref_age=25] [control_elo=0] [B=100]` (after `build_twic.R`) | Do players beat their rating? Game-level model on classical over-the-board TWIC games (2012+): White's score minus Elo expectation ~ Elo-gap calibration spline (absorbs White's edge and the formula's under-prediction of underdogs) + White-minus-Black age and cohort splines + women-vs-men term (optionally + rating level, `control_elo=1`). Period effects cancel within a game; as in the Elo models only age − cohort slope and the curvatures are identified. 95% bands from a Poisson bootstrap over events. `apc_surplus[_eloctl].png` (calibration curve, age × year Lexis surface of the gap-adjusted surplus, age effect for All/Women/Men, detrended cohort effect; right axes in Elo equivalents, 1 point ≈ 695 Elo), `data/apc_surplus_effects*.csv`, `data/apc_surplus_fit*.csv`, `intermediate/lexis_surplus.csv`. Caveat: the March 2024 FIDE rating reform (low ratings raised) shows as a drop in the youngest players' surplus from 2024 and is partly absorbed by the youngest cohorts (born ≥ ~2008) |
| `Rscript R/plot_decline_cohorts.R [feds=ESP,GER,FRA,RUS,CZE] [age_min=40] [age_max=89] [min_n=40]` | Descriptive decline after 40 by birth cohort, from within-player annual changes (Jan list to next Jan list, players active in both, 2005-2026, 2024 reform boost undone): `decline_cohort_rate.png` (mean annual change by age, one line per birth decade), `decline_cohort_cumulative.png` (chain-linked trajectories of 5-year cohorts against the all-cohort curve), `decline_cohort_fixed_age.png` (change at fixed ages by calendar year, raw and relative to ages 40-49). The first two have country-specific year shocks removed (year effects net of their linear trend, which is kept because it cannot be told apart from a cohort trend). `intermediate/decline_cohort_cells.csv`, `intermediate/decline_year_shocks.csv` |
| `Rscript R/decline_level_checks.R` | Checks behind section 4.1 of `docs/S2_decline_after_40.html`: within-player annual change at all ages, and why the mean of a young cohort can fall while its players improve. `intermediate/decline_level_checks_{change,young}.csv` |
| `Rscript R/fit_decline40.R [feds=ESP,GER,FRA,RUS,CZE] [pooled=1] [df_age=6] [df_k=3] [exit_max=2023] [B=100]` | Model of within-player annual Elo change after 40: g(age) + cohort × k(age) (how the decline rate at each age shifts per decade of birth) + women term + country × year shocks (mean and linear trend removed), by federation and pooled over all federations (each federation keeps its own mean and trend of the shocks; only what is common to all is assumed zero). Two identifications of the cohort change: `drift0` (no trend in pool-wide rating drift) and `anchor40` (decline at 40-49 equal across cohorts); both assume no mean inflation. A second fit adds terms for the changes into a player's last three active lists (players who stop by 2023) as a dropout diagnostic. 95% player bootstrap. `data/decline40_{effects,fit}.csv`, then `plot_decline40.R` → `decline40_model.png`, `decline40_cohorts.png` |
| `Rscript R/fit_decline40.R level=lag` and `level=base`, then `Rscript R/plot_decline40_level.R` | Rating-level check: the same model plus a spline in rating level, centred at 1800, and a level × age term. `lag` = the rating on the earlier list of each change; `base` = the player's rating before their first change in the window. `data/decline40_{effects,fit}_{lag,base}.csv`, `decline40_level.png` (cohort change, age profile and level curve with no / current / entry-rating control) |
| `Rscript R/fit_decline40.R entry=1`, `level=lag entry=1`, `sel=r2000`, `sel=r2200`, then `Rscript R/plot_decline40_selection.R` | Selection check: does the cohort pattern come from a less selective entry into the lists? `entry=1` adds a newcomer path (years since first listing, capped at 15), entry-age bands and the entry gap (entry rating minus the floor at entry); `sel=r2000` / `r2200` refit on players whose entry rating was at least 2000 / 2200 (the same entry rule for every cohort). `data/decline40_{effects,fit}_{entry,lag_entry,r2000,r2200}.csv`, `decline40_selection.png`, `intermediate/decline_entry_by_cohort.csv` |
| `Rscript R/fit_decline40.R fe=1 pool_min=5000`, `fe=1 entry=1 pool_min=5000`, `fe=1 entry=1 sel=r2000 pool_min=5000`, then `Rscript R/plot_decline40_fe.R` | Each player's own rate: the same model with a player fixed effect on the annual change (second differences), so only changes in each player's rate identify age and cohort terms. Reports local quantities, for the main model and the fixed effect on the same sample (players with 2+ changes): the acceleration of the cohorts observed at each age and its difference per decade of birth. Pooled, each federation's drift trend relative to the common one is absorbed; `pool_min=5000` lumps smaller federations. Exact sparse projection (player x country-year). `data/decline40_{effects,fit}_{fe,fe_entry,fe_entry_r2000}.csv`, `decline40_fe.png`, `intermediate/decline40_fe_summary.csv` |
| `Rscript R/plot_decline_lexis.R [feds=ESP,GER,FRA,RUS,CZE] [k=3] [kd=5] [min_n=30] [B=100]` | Lexis surfaces of the within-player annual change by age and year per federation, and its period differences at the same age (adjacent cohorts) with each year's mean over ages removed: diagonal streaks = nonlinear cohort effects. Cohort curve: year + cohort fixed effects on the period differences, cumulated and linearly detrended, player bootstrap. `decline_lexis.png`, `decline_lexis_cohort.png`, `intermediate/decline_lexis_{cells,cohort}.csv` |
| `Rscript R/fit_decline40.R play=played`, `play=games`, `play=played year_min=2015 skip=2021,2022`, each also with `level=lag entry=1` | Practice, K-factor and pandemic checks (`docs/S2_decline_after_40.html`, section 10.6): only years with rated games; number of games as a control (from `player_year_activity`); only lists from 2015, without the changes into 2021 and 2022. `data/decline40_{effects,fit}[_lag_entry]_{played,games,played_from2015_skip2021-2022}.csv`; drawn by `plot_reves_sensitivity.R` |
| `DECLINE_SENS=allages\|adults20\|elo2000\|elo2000l2\|elo2200` before `fit_decline40.R` and the `plot_decline*` scripts | Sensitivity samples of the decline analysis (all ages, ages 20+, rating thresholds; defined in `R/plot_common.R`). Every output gets the sample name as suffix |
| `Rscript R/plot_reves_selection.R`, `Rscript R/plot_reves_sensitivity.R` | `docs/S2_decline_after_40.html`, section 10: `reves_selection.png` (which rating threshold deals best with changing selection, and the gap in mean Elo between cohorts by who is counted), `reves_sensitivity.png` (cohort change at 60 and 70 under every sample), plus `intermediate/reves_{selection,sensitivity}_*.csv` |
| `Rscript R/fit_decline40.R feds=ESP,GER,FRA,RUS,CZE pooled=0 write=0 dump=data/anchor_none` and variants (see the script), then `Rscript R/plot_reves_anchor.R` | Cohort gap at 70 with reference ages 45-54 and 50-59 instead of 40-49 (`docs/S2_decline_after_40.html`, section 10.5): `reves_anchor.png`, `intermediate/reves_anchor.csv`. `write=0` leaves the fit tables untouched; `dump=` saves the bootstrap replicates |
| `Rscript R/fit_selection_models.R set=knots`, then `set=ESP,GER,FRA,RUS,CZE` and `set=returners`; `Rscript R/fit_selection_levels.R`; `Rscript R/plot_reves_selection_models.R` | Dropout and entry models for `docs/S2_decline_after_40.html`, section 11: the decline model reweighted for dropout (inverse probability) and for entry into the lists (entropy balancing), with a check for hidden losses. `reves_selection_models.png`, `intermediate/reves_selmodel_*.csv` |
| `Rscript R/plot_region.R USA RUS ESP CAT` | `region_<code>.png` — active players by sex, share of women, Elo ridges, Elo by age, age pyramid, top 15. Any FIDE federation code works; `RUS` includes USSR before 1992; `CAT` = FIDE players on that year's Catalan Federation list (linked by FIDE ID, 2004+, young players under-linked; most were flagged inactive in FIDE's 2015–16 lists) |
| `Rscript R/plot_age_structures.R [from=1980] [to=2025] [by=5]` | `age_structures.png` — age pyramids in proportions (men left, women right; each pyramid sums to 100%), plus `intermediate/age_structures.csv` |
| `Rscript R/plot_age_lines.R [from=1980] [to=2025] [min_n=100]` | `age_lines.png` — age distribution (share by single-year age), one line per year, darker = more recent; panels All / Women / Men; years with < `min_n` players in a panel omitted |
| `Rscript R/fetch_population.R` then `Rscript R/plot_world_maps.R [year=2026] [min_n=10]` | `world_maps_<year>.png` — world maps of mean Elo, active players and active players per 100,000 inhabitants (World Bank population), plus `data/federations_<year>.csv`. ENG/SCO/WLS shown as the UK; neutral FIDE-flag players not mapped; mean Elo only for countries with ≥ `min_n` players |
| `Rscript R/plot_country_counts.R [top=50] [set=all\|active] [rate=0\|1] [min_pop=1]` | `country_{counts,rates}_{all,active}_top<N>.png` (+ CSV) — top-N federations by players, split by sex: `set=all` every player ever rated (current federation), `set=active` active players on the latest list; `rate=1` per million inhabitants (World Bank population, ENG/SCO/WLS pooled as GBR, countries under `min_pop` million left out) |
| `Rscript R/plot_region.R compare USA RUS ESP CAT` | `regions_compare.png` — active players, median Elo, share of women, median age, 10th-best Elo over time |
| Lexis scripts with `floor=2200` (e.g. `Rscript R/plot_lexis_elo.R 5 floor=2200`) | `lexis*_floor2200.png` (+ CSVs) — the same four Lexis surfaces restricted to ratings >= floor; use a lower `min_n` (5) so women's cells are not blanked |
| `Rscript R/plot_lexis.R` | `lexis.png` (+ age × year count CSVs) — Lexis surfaces of active players, All / Women / Men side by side, shared colour scale, cohort labels on the edges |
| `Rscript R/plot_lexis_change.R [k=3] [min_n=20]` | `lexis_change.png` (+ CSVs) — annual change in players, 100·log(N[a,t]/N[a,t−1]), All / Women / Men side by side; counts smoothed over `k` ages, cells < `min_n` blank. Red vertical bands are list artefacts: 2002 (Jan list limited to Elo 2000+), 2009 (drop in active flags), 2022 (COVID-19 inactivity) |

### Move quality (in progress)
| Script | Output |
|---|---|
| `Rscript R/mq_panel_design.R`, `Rscript R/mq_panel_size.R` | Precision of each way of choosing games and of each number of games (`intermediate/mq_design_*.csv`). Both use the model in `R/mq_panel_precision.R` and the draw in `R/mq_panel_frame.R` |
| `Rscript R/mq_panel_sample.R`, then `Rscript R/mq_panel_extend.R` | Games to evaluate, in a frozen order: first the panel sample (200,000), then every other eligible game (1,058,332). `R/mq_panel_twic.R` leaves out probable rapid games |
| `python py/mq_panel_games.py ROOT`, then `python py/mq_panel_eval.py ROOT 1000` | Moves of those games, and the Stockfish evaluation of every position at 1,000 nodes (about 15 hours in all; it can be stopped and resumed) |
| `Rscript R/mq_panel_loss.R ROOT RUN`, then `Rscript R/mq_panel_budget.R` | Expected score lost per player and game (`data/move_quality_panel/loss_<run>.csv.gz`), and whether the small engine budget agrees with 25,000 nodes at every age (`intermediate/mq_budget_check_25000.csv`) |
| `Rscript R/mq_panel_age.R ROOT` (after `mq_panel_drift.R`, whose drift it uses), then `Rscript R/plot_mq_age.R` | Yearly decline by age band measured by the engine and by the rating of the same players, against ages 25-39 and for the same player with no reference group, with every check (`intermediate/mq_age_decline.csv`, `mq_age_curve.csv`, `mq_age_total.csv`, `plots/mq_age.png`) |
| `Rscript R/mq_panel_drift.R ROOT`, then `Rscript R/plot_mq_drift.R` | Whether a fixed Elo stands for the same strength from 2012 to 2026 (`intermediate/mq_drift.csv`, `mq_drift_years.csv`, `plots/mq_drift.png`) |
| `python py/mq_panel_outliers.py ROOT` | The 100 largest single-game losses, to look for errors in the source (`intermediate/mq_outliers.csv`) |
| `Rscript R/mq_panel_nodes.R ROOT` | The same 2,400 games scored with 300 to 25,000 nodes per position (`intermediate/mq_nodes.csv`) |
| `py/mq_lichess_index.py`, `R/mq_pilot_sample.R`, `py/mq_eval.py`, `R/mq_pilot_compare.R` | Pilot of 200 games: how much the engine budget changes the result |

### Simulated Elo worlds
Real careers (age, birth year, entry, games a year) with invented strength and results, to see what the Elo system and the decline model produce when the truth is known. The worlds are described at the top of `R/sim_elo_v1.R`. In a git worktree, whose `data/` may be out of date, add `data=<main checkout>/data` to `sim_elo_prep.R`, `sim_elo_validate.R` and `plot_sim_elo.R`.

| Command | What it does |
|---|---|
| `Rscript R/sim_elo_prep.R` | Real careers and calibration targets (`data/sim_elo/careers.rds`, `intermediate/sim_elo_targets_age.csv`) |
| `Rscript R/sim_elo_v1.R world=A,B,C,D seeds=1,2,3,4` (variants: `world=C without=juniors tag=nojun`, `world=C level=0.5 ageing=1.5 local=0.8 tag=combo`) | The worlds whose cohort difference is reported: ratings and strengths, about 95 MB per run (`data/sim_elo/sim_<world>_<seed>.rds`) |
| `Rscript R/sim_elo.R step=calibrate`, then `world=C seeds=1,2 tag=new` | World C rebuilt to be closer to the real lists. It still fails some criteria, so its cohort difference is not used |
| `Rscript R/sim_elo_fit.R name=A_1,A_1_th,...` | `R/fit_decline40.R` on each simulated panel, in its own folder; `_th` fits the true strength, `controls=each` separates the controls |
| `Rscript R/sim_elo_validate.R name=C_1` | Whether a world behaves like the real lists, against criteria fixed beforehand (`intermediate/sim_elo_validation.csv`). `name=none` only prepares the real ratings, which the calibration needs |
| `Rscript R/plot_sim_elo.R` | `sim_elo.png`, `intermediate/sim_elo_cohort.csv` (cohort difference by world), `sim_elo_controls.csv`, `sim_elo_sensitivity.csv`, `sim_elo_checks.csv` (yearly change and drift against the real ones), `sim_elo_sensitivity.png` (write-up in `docs/S6_simulated_worlds.html`) |

### Rapid and blitz
Set the environment variable `TIME_CONTROL=rapid`, `blitz` or `standard` (standard ratings from 2013 only, for comparison) before `fit_decline40.R`, `plot_decline40.R`, `fit_apc_fe_spline.R`, `plot_apc_fe.R`, `fit_apc_elo_spline.R`, `plot_apc_models.R` `plot_decline_cohorts.R` or `plot_decline_cohort_level.R`; use `year_min=2013`. Outputs get the suffix `_rapid`, `_blitz` or `_standard13`. Unset, the scripts behave as before. Do not use it with the other scripts: their output names carry no suffix for tables.

| Script | Output |
|---|---|
| `Rscript R/fit_tc_pairs.R [B=100] [from=2013] [to=2026] [tenure=0] [played=0] [covid=0] [games=none\|count\|regular] [rise=undo\|keep]` | `data/tc_pairs_{effects,fit}*.csv` — decline after 40 in rapid / blitz vs standard for the same players. `games=count` controls for the games of the year in both systems, `games=regular` keeps players with 10+ games in both; `rise=keep` leaves the October 2022 rise in |
| `Rscript R/fit_tc_level.R` | `intermediate/tc_level.csv` — cohort differences in level at the same age, whole pools and same players |
| `Rscript R/plot_tc_cohorts.R [min_n=100]` | `tc_cohort_level.png`, `tc_cohort_change.png` (+ CSVs) — mean Elo and annual change after 40 by birth decade, all federations, the three systems side by side |
| `Rscript R/plot_tc_compare.R` | `tc_active.png`, `tc_pairs.png`, `tc_gap.png`, `tc_pools.png` (+ CSVs) |

## Notes / caveats
- `player_id` = FIDE ID. Pre-1990 players are linked to their later FIDE ID through OlimpBase's canonical name; ~2.7k players who never got an ID have `player_id = "OB:<name>"`.
- The Jan 1990 list used an older ID numbering, so those IDs are ignored.
- FIDE has reused some IDs. When the OlimpBase (1967–2001) name or birth year for an ID conflicts with FIDE's later record, the OlimpBase history is kept as a separate `OB:<name>` player. A second check splits any OlimpBase rating that would make the player younger than 8 under FIDE's birth year.
- Known limitation: a player who received a new FIDE ID (e.g. Gelfand, after leaving the USSR federation) appears as two players.
- **Inactive players keep a frozen rating in FIDE lists** (e.g. Kasparov 2812 to this day). Filter `inactive == FALSE` for "active" Elo.
- Rating floors changed over time (2200 → 2000 in 2002 → 1000 → 1400 in 2024), so early years only contain strong players.
- Sex before 2013 comes from FIDE's "w" flag; the current FIDE register overrides it when available.
- The main tables hold only standard (classical) ratings; rapid and blitz are separate tables (`_rapid`, `_blitz`). Peak is from the lists used here, not FIDE's true monthly peak.
