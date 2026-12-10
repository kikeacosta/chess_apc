# chess_apc — centralized FIDE player database (1967–2026)

An age–period–cohort (APC) study of chess ratings. The project:

1. **Builds a player-level database** of every FIDE standard rating from 1967 to 2026 by merging the digitized OlimpBase lists (1967–2001) with the official FIDE lists (2002–2026) and the current FIDE register (sex, birth year, federation, title). A separate database covers the Catalan Federation (FCE) Elo lists.
2. **Describes the population of rated players**: how many are active, how long they stay, their age structure, sex and federation, and how these change over time (Lexis surfaces, age pyramids, world maps, regional comparisons).
3. **Models Elo by age, period and cohort**: classic APC models with single-year dummies, spline APC models with bootstrap confidence bands, and a hierarchical APC model (lme4) with random period, cohort and player effects. Most models are fitted on ratings ≥ 2200, a floor that was in place throughout 1967–2026, so the sample is consistently truncated.

## Project layout
| Folder | Content | In git? |
|---|---|---|
| `R/` | all scripts (run from the project root) | yes |
| `raw/` | downloaded source files: `olimpbase/`, `fide/`, `fce/`, `worldbank/` (≈1.3 GB) | no — re-download, see Sources |
| `data/` | the built database and model results (`.csv.gz` / `.parquet` / `.csv`, ≈220 MB) | no — rebuild with the scripts |
| `intermediate/` | small CSV tables behind the descriptive plots (counts, Lexis matrices, age distributions) | yes |
| `plots/` | figures (`.png`) | yes |

## Pipeline
```
Rscript R/build.R              # raw/ -> data/players, ratings_*   (≈7 min)
Rscript R/validate.R           # spot checks and coverage summary
Rscript R/check_fide.R         # optional: field coverage of every FIDE list
Rscript R/build_age_period.R   # data/age_period_elo
Rscript R/build_catalan.R      # data/catalan_*
Rscript R/fetch_population.R   # raw/worldbank/population.csv (for world maps)
Rscript R/build_twic.R         # raw/twic/ -> data/twic_games, twic_player_games (game level, 2012+)
```
Then any plot or model script from the table below. `R/parse_fide.R` (FIDE fixed-width list parser) and `R/plot_common.R` (shared loading, "active player" definition, ggplot theme) are helpers sourced by the others.

Packages: `data.table`, `arrow`, `stringi`, `readxl`, `WDI`, `ggplot2`, `scales`, `patchwork`, `ggridges`, `splines`, `lme4`, `sf`, `countrycode`, `rnaturalearth`.

## Sources (in `raw/`)
| Source | Years | Content |
|---|---|---|
| OlimpBase `Elo/data/elo1967-2001.zip` (`all.csv`) | 1967–2001, every list (1–4 per year) | digitized FIDE lists; full birth dates for many; FIDE IDs from Jul 1990 |
| FIDE `download/janYYfrl.zip`, `standard_janYYfrl.zip` | Jan 2002 – Jan 2026 | official standard lists (one per year) |
| FIDE `download/players_list.zip` | Dec 2026 | full register: sex, birth year, federation, title |

## Outputs (`data/`, each as `.csv.gz` and `.parquet`)
- **players** — one row per player: `player_id`, `fide_id`, `name`, `sex`, `birth_date` (when known), `birth_year`, `federation`, `title`, `first_year`, `last_year`, `n_years`, `peak_rating`, `peak_year`, `in_current_fide_list`.
- **ratings_yearly** — long panel `player_id × year`: standard Elo from the **first list of that year** (January from 1975; Jul/May before), with `list_date`, `games`, `inactive`, federation and title at that time.
- **ratings_wide** — same, one column per year (`elo_1967` … `elo_2026`).
- **ratings_all_lists** — every list observation used (all OlimpBase lists 1967–2001 + FIDE Januaries).

- **age_period_elo** — master age × year table (`sex` = all/M/F): `n`, `mean_elo`, `sd_elo`, `median_elo`, `p10`, `p90`, `min_elo`, `max_elo`, `cohort`. Active players with known birth year; age = year − birth year. Built by `R/build_age_period.R`.

### Games — The Week in Chess (`R/build_twic.R [from=920] [to=latest] [download=TRUE]`)
Source: TWIC weekly PGN zips (theweekinchess.com/zips/twicNNNNg.zip), issue 920 (Jun 2012) onward; earlier issues are ChessBase-only. Nearly every game carries both players' FIDE IDs, so games join to `players` (birth year, sex, federation). Downloads are cached in `raw/twic/`, parsed headers in `raw/twic/hdr/`.
- **twic_games** — one row per game: event, site, date, round, players, FIDE IDs, titles, Elo, result, number of moves, ECO, `tc` (standard / rapid / blitz / bullet / chess960 / unknown, guessed from the event name), `online` (Site "… INT"), and each player's birth year, sex and federation.
- **twic_player_games** — one row per player × game: `elo`, `opp_elo`, `score`, `expected` (Elo formula), `surplus` = score − expected, `age`, `cohort`. For classical OTB games use `tc == "standard" & !online`; online blitz (Titled Tuesday etc.) is about half of TWIC since 2020.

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
| `Rscript R/plot_active_years.R` | `active_years.png` (+ counts CSV) — active years per player |
| `Rscript R/plot_player.R <fide_id>` | `player_<id>.png` — Elo over time (FIDE + Catalan), percentiles, Elo by age vs. peers, position in latest distribution, yearly change |
| `Rscript R/plot_lexis_elo.R [min_n=20]` | `lexis_elo.png` (+ CSVs) — 2×3 grid: mean Elo per age × year cell (top) and its annual change at the same age (bottom), for All / Women / Men |
| `Rscript R/plot_lexis_elo_smooth.R [bw_age=2] [bw_year=2] [min_n=20]` | `lexis_elo_smooth.png` (+ CSVs) — same 2×3 grid after 2-D Gaussian kernel smoothing over age and year, weighted by player counts (smoothed mean Elo on top, annual change of the smoothed surface below) |
| `Rscript R/fit_apc_elo.R [floor=0] [age_min=8] [age_max=85] [min_cohort_n=200]` | Age-period-cohort model of Elo (single-year A/P/C dummies, weighted cell means, All / Women / Men). `apc_elo[_floorXXXX].png`: identified detrended effects + an illustrative decomposition assuming zero linear period drift; `data/apc_elo_effects*.csv`, `data/apc_elo_fit*.csv` (model comparison, identified slope combinations). `floor` keeps only ratings ≥ floor (e.g. 2200) for a consistently truncated sample |
| `Rscript R/fit_apc_elo_spline.R [floor=2200] [df_age=10] [df_period=12] [df_cohort=12] [B=200] ...` | APC model with natural splines for age, period and cohort (linear parts removed; identified slope combinations kept), 95% bands from a Poisson bootstrap over players; net drift and age − cohort slope also reported as % of mean Elo per year. `apc_elo_spline[_floorXXXX].png`, `data/apc_elo_spline_effects*.csv`, `data/apc_elo_spline_fit*.csv` |
| `Rscript R/plot_apc_cohort.R [floor ...]` (after `fit_apc_elo_spline.R`; default floor 2200) | `apc_cohort_curvature.png` — detrended spline cohort effects with 95% bands, re-centred on the player-weighted average cohort and expressed as % of the sample's mean Elo; `data/apc_cohort_curvature.csv` |
| `Rscript R/fit_hapc_elo.R [floor=2200] [df_age=6] [min_cohort_n=50]` | Hierarchical APC model (lme4): Elo ~ ns(age) + (1|year) + (1|cohort) + (1|player), for All (with sex effect) / Women / Men. `hapc_elo_floor2200.png`: age curve with 95% CI, detrended period and cohort random effects ± 1.96 conditional SD; removed linear drift reported as % of mean Elo per year. `data/hapc_elo_effects*.csv`, `data/hapc_elo_variance*.csv`, `data/hapc_elo_drift*.csv` |
| `Rscript R/plot_apc_models.R [floor=2200] [which=both\|spline\|hapc]` | Redraws `apc_elo_spline_floorXXXX.png` and `hapc_elo_floorXXXX.png` from the saved model results without refitting (Carstensen-style layout: age effect in Elo, detrended period and cohort effects, drift per group as % of mean Elo per year) |
| `Rscript R/fit_apc_surplus.R [age_min=8] [age_max=85] [df_age=8] [df_cohort=8] [df_gap=8] [ref_age=25] [control_elo=0] [B=100]` (after `build_twic.R`) | Do players beat their rating? Game-level model on classical over-the-board TWIC games (2012+): White's score minus Elo expectation ~ Elo-gap calibration spline (absorbs White's edge and the formula's under-prediction of underdogs) + White-minus-Black age and cohort splines + women-vs-men term (optionally + rating level, `control_elo=1`). Period effects cancel within a game; as in the Elo models only age − cohort slope and the curvatures are identified. 95% bands from a Poisson bootstrap over events. `apc_surplus[_eloctl].png` (calibration curve, age × year Lexis surface of the gap-adjusted surplus, age effect for All/Women/Men, detrended cohort effect; right axes in Elo equivalents, 1 point ≈ 695 Elo), `data/apc_surplus_effects*.csv`, `data/apc_surplus_fit*.csv`, `intermediate/lexis_surplus.csv`. Caveat: the March 2024 FIDE rating reform (low ratings raised) shows as a drop in the youngest players' surplus from 2024 and is partly absorbed by the youngest cohorts (born ≥ ~2008) |
| `Rscript R/plot_region.R USA RUS ESP CAT` | `region_<code>.png` — active players by sex, share of women, Elo ridges, Elo by age, age pyramid, top 15. Any FIDE federation code works; `RUS` includes USSR before 1992; `CAT` = FIDE players on that year's Catalan Federation list (linked by FIDE ID, 2004+, young players under-linked; most were flagged inactive in FIDE's 2015–16 lists) |
| `Rscript R/plot_age_structures.R [from=1980] [to=2025] [by=5]` | `age_structures.png` — age pyramids in proportions (men left, women right; each pyramid sums to 100%), plus `intermediate/age_structures.csv` |
| `Rscript R/plot_age_lines.R [from=1980] [to=2025] [min_n=100]` | `age_lines.png` — age distribution (share by single-year age), one line per year, darker = more recent; panels All / Women / Men; years with < `min_n` players in a panel omitted |
| `Rscript R/fetch_population.R` then `Rscript R/plot_world_maps.R [year=2026] [min_n=10]` | `world_maps_<year>.png` — world maps of mean Elo, active players and active players per 100,000 inhabitants (World Bank population), plus `data/federations_<year>.csv`. ENG/SCO/WLS shown as the UK; neutral FIDE-flag players not mapped; mean Elo only for countries with ≥ `min_n` players |
| `Rscript R/plot_region.R compare USA RUS ESP CAT` | `regions_compare.png` — active players, median Elo, share of women, median age, 10th-best Elo over time |
| `Rscript R/plot_lexis.R` | `lexis.png` (+ age × year count CSVs) — Lexis surfaces of active players, All / Women / Men side by side, shared colour scale, cohort labels on the edges |
| `Rscript R/plot_lexis_change.R [k=3] [min_n=20]` | `lexis_change.png` (+ CSVs) — annual change in players, 100·log(N[a,t]/N[a,t−1]), All / Women / Men side by side; counts smoothed over `k` ages, cells < `min_n` blank. Red vertical bands are list artefacts: 2002 (Jan list limited to Elo 2000+), 2009 (drop in active flags), 2022 (COVID-19 inactivity) |

## Notes / caveats
- `player_id` = FIDE ID. Pre-1990 players are linked to their later FIDE ID through OlimpBase's canonical name; ~2.7k players who never got an ID have `player_id = "OB:<name>"`.
- The Jan 1990 list used an older ID numbering, so those IDs are ignored.
- FIDE has reused some IDs. When the OlimpBase (1967–2001) name or birth year for an ID conflicts with FIDE's later record, the OlimpBase history is kept as a separate `OB:<name>` player. A second check splits any OlimpBase rating that would make the player younger than 8 under FIDE's birth year.
- Known limitation: a player who received a new FIDE ID (e.g. Gelfand, after leaving the USSR federation) appears as two players.
- **Inactive players keep a frozen rating in FIDE lists** (e.g. Kasparov 2812 to this day). Filter `inactive == FALSE` for "active" Elo.
- Rating floors changed over time (2200 → 2000 in 2002 → 1000 → 1400 in 2024), so early years only contain strong players.
- Sex before 2013 comes from FIDE's "w" flag; the current FIDE register overrides it when available.
- Only standard (classical) ratings. Peak is from the lists used here, not FIDE's true monthly peak.
