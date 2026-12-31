# Games of 2015-2025 from Lumbra's Gigabase: rules fixed before seeing any result

Written on 30 December 2026, before the engine scored any of these games. Known at that time: how many games there
are, who plays them, their ages, ratings and dates. Not known: anything about the quality of the moves.
The rules are not changed afterwards. Anything added later is reported as added later.

## Why
S4, section 11.5 and S2, section 3.4 assume that the gap between Lumbra and TWIC (the same Elo standing for slightly
different play in each) does not change over time. It could only be seen in 2012-2014. The new games extend the
comparison to 2012-2025.

## Sample
All the games of 2015-2025 that meet the requirements of the earlier sample (`R/mq_lumbra_sample.R`), without a maximum
per year. Also left out: games tagged Rapid, Blitz or Bullet; online or hybrid events; games of the same two players,
colours, year and result with a length within 4 half-moves (one is kept); games of two players who meet with the same
colours in TWIC within 3 days, whatever the result. Random order within each year, years interleaved.
Engine: Stockfish 19, 1,000 nodes, last position first, as before.

## While the engine runs
Only speed, missing games and errors are looked at. The results are analysed once, when the run ends. If it has to
stop early, the finished batches are used, up to the first unfinished one.

## Analyses
1. **Gap between the sources**, TWIC minus Lumbra at equal Elo, opponent, age and colour, for each year 2012-2025, and
   its linear change over those years.
2. **Trend of the drift, 2005-2026**, in two versions:
   - A: one gap by Elo for all years (the published model), now with the new games.
   - B: the gap free in every year in which both sources have games.
   A stays the main version if the linear change of the gap is not significant (p >= 0.05) and A and B differ by less
   than 0.8 Elo/yr per decade (the present standard error). Otherwise B becomes the main version.
3. **Lumbra alone**, 2005-2025: one collection, no joining needed.
4. **Cohort difference at 70** (S2, section 3.4): k(70) under drift0 minus the trend of the main version, without and
   with rating and entry controlled.
5. **Trend at 70+ minus trend at 40-49**, main version.
6. **Checks**, all reported: the eleven of S4, section 11.5; without 2020 and 2021; with a label for each origin within
   Lumbra (origins change over time, above all from 2020); only games under 2000 Elo; without games from March 2024 on
   (rating reform).

## How the result will be read
- **The support stands** if the interval of the cohort difference excludes zero, on the negative side, in the main
  version and with Lumbra alone, with rating and entry controlled.
- **It is weakened** if only one of the two excludes zero, or if fewer than three quarters of the checks do. Then S2 and
  the main document go back to "the moves cannot settle it" and give the reasons.
- **It is lost** if neither excludes zero, and **contradicted** if either interval is wholly above zero.
- **Same trend at every age:** a difference between 70+ and 40-49 is stated only if its interval excludes zero. If it
  does not, the assumption is called supported only if the whole interval lies within +/-3.6 Elo/yr per decade (the size of
  the cohort difference without controls); otherwise it stays "uncertain". Projected half-width: about 3.3.
- These limits are the same whichever way the result goes. It remains support, not proof, in every case: the players are
  tournament players, and Elo itself can create false differences (S6).

## Added on 31 December 2026, after the first results
**An error in the sample, found after seeing the results.** The first results showed players of one origin ("Independent
Collection") playing in 2020-2021 as if they had 243 Elo more. The cause: correspondence games (sites ICCF, LSS, FICGS), where
engines are allowed, and online league games (sites such as play.chessbase.com). The filter for online events looked only at
the name of the event, not at the site. They break the requirement of over-the-board games, in the earlier sample too.
- They are taken out by the text of the event and the site only (function `remote` in `R/mq_lumbra_review_2015.R`), never by
  the quality of the moves: about 14,700 games of 2015-2025, 4,700 of 1995-2014 and 11 of TWIC.
- Analyses, versions and reading rules above are not changed. Both sets of results are reported: with these games (first) and
  without them (corrected). The corrected ones are the ones to use.
- They stay in the engine files and in the reference set for opening theory, where they are too few to matter (about 1%).

**A weak point of the model, found after the corrected results.** Analysis 1 gives a gap that falls by 26 Elo per decade
(TWIC minus Lumbra), but if each year is fitted on its own it rises by 15. The model of the rules keeps the effect of Elo on the
moves the same in all years; the data do not, and the mean Elo falls much more in Lumbra than in TWIC. Added for this reason:
- the gap with each year fitted on its own (part `gapsep`, `mq_2015_gap_alone.csv`);
- the trend read at 2200, 2000 and 1800 Elo, when the effect of both Elos may change over the years (parts `slope1` to `slope3`,
  `mq_2015_slope.csv`).
They do not replace the main version or the verdict (lost). They say how much the result depends on the model: the cohort
difference at 70 would be -4.2 at 2200, -2.1 at 2000 and 0.0 at 1800.
