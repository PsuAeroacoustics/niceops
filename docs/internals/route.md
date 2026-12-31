# Routes under constraints (`niceops_route`)

`src/route.{hpp,cpp}` and `tools/route.cpp`. The user's view is in
[MANUAL, `niceops_route`](../MANUAL.md#niceops_route); the margins, the metrics and the search's
ranking are in [THEORY §12.2](../THEORY.md#122-margins-for-a-route-search).

## Things to preserve

- **A candidate's score is a niceops run's.** The tool runs the niceops program in process
  (`niceops::run_main` with a `RunHooks::drive`, [build.md](build.md#one-static-library)): the
  command line after `--` is parsed and checked once, the database, observers and atmosphere load
  once, and each candidate's track goes through `process_trajectory` exactly as the run's `-t` would.
  Nothing in the search approximates the acoustics. `route_end_to_end` holds it: the first
  finalist's procedure, re-flown by `niceops_procedure` and scored by a plain `niceops` run at the
  points, gives the tool's track and levels byte for byte. Keep any "faster" scoring out of the
  search, or keep it as a screen whose winners are rescored this way.
- **What a driven run keeps between candidates changes no bit** (`RunCache`, `src/niceops.cpp`,
  which a run over several trajectories uses too, trimmed between them; here it is never trimmed):
  the ground tables (reused for the same ground, admittance, sound speed and bands where they reach as
  far: `GroundTable::reach`, whose nodes are the same at any reach), each blend's packed spectra, and
  the peak search's direction bounds for the same band gains (`DirectionBoundsCache`). Tracks go to
  the evaluator as text (`evaluate_text`), with no `-o` file written, and procedures fly from their
  JSON in memory; a procedure flown before is scored once (the tool's score cache, keyed by its JSON).
  `a run driven in process keeps what its trajectories share, to the bit` holds a trajectory scored
  after others to a fresh run's levels with `==`, windowed and marched; a table kept short
  (`--lamax_file` reaches every state) or a reused bound row 30 dB low fails it. A table clamped at
  a shorter reach misses by less than the plain run's file rounding, so the comparison must be
  against a fresh driven run, not the file.
- **The flight checks' margins agree with the checks at their boundaries.** `margins()`
  (`flight_checks`) is positive exactly where `refusals()` gives nothing and `describe()` gives no
  overspeed warning; the overspeed margin's sign is taken from the same comparison, not from the
  rounded energy ratio. `the margins are positive exactly where the checks pass` sweeps it.
- **Overspeed is a hard constraint here** (the user's choice), though `niceops_procedure` only warns
  of it. The power estimate reads low in descents, so this errs toward refusing flyable routes, never
  toward accepting unflyable ones. The Volpe-style S-76 approach of the KJPX brief, as flown in 2018,
  trips it. The user decided to keep it so after seeing the flown runs' margins
  ([FIDELITY](../FIDELITY.md#operational-checks), `flight/overspeed_margins.py` in the harness):
  the test flights that went past the model's limit had little real margin, and the model's
  conservatism is wanted. `limits.overspeed_margin` therefore only adds a reserve (0 to under 1);
  a negative value, which would relax the limit, is refused.
- **A vehicle file that cannot give the overspeed margin is refused** (`missing_overspeed_keys`), not run
  without it: the margin drops out of `flown_margins` when it is NaN, and the search is then drawn to the
  routes it would have refused (0.6 dB quieter on one problem, at 122 % rotor speed).
- **Power over the takeoff rating is reported and warned of, not limited** (`route_peak_power`;
  overspeed stays the only power limit). It is a climb the optimizer chose, not one it needed: with a start at
  800 ft, routes for the Be206L3 and RO-44 reached 1.24 to 1.33 of takeoff power, and with a trial margin the
  same search found routes within the rating that were no louder.
- **Speed changes are flown on guided fix legs** (`direct_to`/`track_to` with `to_speed`). A speed
  segment between legs flies straight on the old course: on the first brief 1 runs it cost the
  distance the next leg needed to descend, and "misses a fix's altitude" and "misses the final
  course" were a third of the failures.
- **The final approach is guided to the braking point** (a `track_to` whose altitude guidance
  aims at it, which holds the path angle), and only the braking is flown unguided. With an unguided
  descent after the final approach fix, a candidate still turning there flew off on its heading and
  stopped 0.3 to 7.6 km from the site; "stops over the landing site" then rejected most candidates.
- **The prescreen approximates fly()'s refusals; fly() decides.** The turn onto a fix (outside the
  turn circle by 30 % of a radius), the intercept of the final course (a radius per right angle
  turned, plus a radius) and the speed changes only spare flights; a candidate fly() refuses is ranked
  as unflyable, or by its miss where that is a speed.
- **A leg that cannot make its speed by its fix is unflyable** (fly() refuses it beyond 1 kt), or
  the route's procedure would name a speed nobody flies. Of uniformly sampled candidates that pass
  every other limit, it refuses 11 % on `tests/data/route_problem.json` and 19 % on brief 1, but 57 %
  (44 of 77) with brief 1's curved final and late descent. On brief 1's calm day (3 seeds of 480
  evaluations, two sets), refusing them took the best route from 62.96 and 62.49 to 63.03 and 62.57 dB
  with a straight final, and from 62.54 and 62.49 to 62.54 and 63.00 dB with a curved one; the last had
  come out 23 kt short of its first fix's speed, and one of its three seeds then found no feasible route.
- **Such candidates are ranked by how far they miss**, twice over. The prescreen's "leg N speed change"
  margin is 1 less the distance the change needs at `Procedure`'s acceleration over the longest path
  fly() could take on that leg (`longest_leg`), so as to refuse nothing fly() accepts: none of 82,531
  accepted among 288,000 sampled designs of 16 problems, some starting away from the landing, some with
  three or four fixes. Its allowances are measured, not proved, and the circle is needed: a leg begun too fast to turn inside its fix flies round it once, and makes its speed on
  the way (2.5 % of a sample of the accepted routes of `route_problem_unflyable_middle.json`). A leg
  short for its turn ends still turning, up to the turn circle's width as seen from its fix off its chord
  (any course, if the fix is inside): the next leg's turn is the largest from there (`off_course`). Taken
  from the chord, 34 of 13,770 accepted designs were refused, up to 2.5 % for a start away from
  the landing. Being generous, it leaves 18 to 58 % of the misses to fly(), and up to 98 % after a
  start away from the landing; fly()'s `SpeedMissed` carries the same margin over the
  distance flown, so they are ranked as well, for the price of a flight.
- **The speed margin's scale is 0.03, not 1** (`route_speed_change_scale`), so a short leg weighs like
  an unflyable one. At 1, MADS settled at violations near zero without a feasible route:
  on brief 1's curved final (calm day, 360 evaluations) 1 seed of 6 found a feasible route,
  against 5 with the flat rank; at 0.1, 6 of 14, against 10. At 0.03, 9 of 14, with the same best route
  in each, and the straight final's four seeds unchanged. The gradient has not made a search better in
  these runs. Because of the scale the margin is not among a report's `binding` until it is under 0.0015.
- **Without a baseline, niceops is set up with a level stretch from the start**, not with a design:
  the setup reads no trajectory, and the middle of the ranges may be unflyable where other routes are
  not (`route_without_a_flyable_middle`).
- **The search ranks infeasible candidates by how far they miss**, after every feasible one, so it
  is drawn toward the feasible region rather than lost in it. That needs a feasible key under 10^6
  always, so `above` is ranked by its percent of the weight (`route_key`), not by the weight: over a large
  city the weight passed 10^6, and slightly infeasible routes led. The unflyable (but for a missed speed,
  above) share one rank, 10 on the violation's scale.
- **Results do not depend on `workers`.** Each worker has its own niceops setup (nested
  `RunHooks::drive` calls, one per weather day and worker, so every setup is alive at once), its own
  track and procedure files, and scores whatever candidate it is handed; a run's levels do not depend
  on `-j`, so a candidate's score is the same whichever worker and thread count scored it. The speed
  benchmark's routes are bit-identical from 1 to 8 workers. Candidates are handed out in order and
  told back in order.
- **By default at most 8 workers** (`route_default_workers`), however many threads there are. The setups
  start one after another, each loading the database (0.2-0.5 s and 60 MB for the B407's), and a round
  asks for some twenty candidates a seed, about half of them scored. Half of a 192-thread machine's
  threads took 49 s and 6 GB before the first candidate.
- **No worker writes to `std::cout`.** `process_trajectory`'s "Physics:" line is printed only when
  the evaluator is asked to announce (the baseline's evaluation). Writing it from worker threads raced
  on the stream's state (ThreadSanitizer found it; it crashed one run in a few without a report), and
  redirecting `rdbuf` did not help, because each write resets the stream's width field.
- **Clusters only screen.** `cluster_points` scores the search at weighted centroids; every
  finalist, the baseline and the published routes are rescored at the points, and the report's
  scores are those. The cluster check (30 candidates, both ways) is in the report.
- **The time bound is a bound.** `route_time_bound` uses the fastest speed targeted so far, not each
  leg's target: a guided leg's speed may not reach its target by its fix, so a leg's own target can
  be slower than it flies. `route_time_bound` is checked against the flown time on a sweep of routes.
- **Sensitivity is measured against a control.** The control polish (the same budget, nothing eased)
  runs first and replaces finalist 1 if it gains, so a relaxation's gain is not the polish's.
- **A held fix sequence travels with its candidate** (`Candidate::fix_sequence`): decoding a
  sequence stage's x without its sequence gives another route.
- **One weather day is the plain run, bit for bit**: the combined levels of a single day are its
  levels (no energy round trip).
- **The front and finalist 1 are judged at the points, after every polish.** The clusters' order, and a
  polish by it, can leave a quieter route behind, and a polish under a front limit can end quieter than
  the best: the front is filtered on the points' scores (a limit keeps its row, marked `beaten`), and a route
  on it within the study's limits that beats finalist 1 becomes finalist 1, with a control polish of its
  own. A route found under a looser limit but within the study's own counts, once `evaluate` has given it
  the study's margins.
- **A range end is the planner's only where nothing in the decoding holds it short** (`route_range_holder`).
  Every way `route_coordinate_range` narrows a range needs its line there, or the report calls the final
  approach fix's altitude the end of the planner's range, and the relaxations spend their budget widening
  a range that cannot move it.
- **Finalists differ**, by `route_distance` (the mean of the tracks' horizontal and vertical
  separation at 50 equal fractions of their path lengths), so the report offers alternatives, not
  copies of one.

- **Protected and reported places are points of weight 0** (`place_points`), after the scored points and
  after the clusters, so their levels are the run's at their own positions and every metric is unchanged
  to the bit (`score_route` counts no weight-0 point, in the maximum either). Their margins are known only
  after scoring, and a candidate that breaks a flight limit is never scored. So `assess` ranks a route
  that breaks only a protected place between the feasible and the rest (`route_too_loud_key`): ranked by
  violation together with them, a route a second over its time hides its noise, and the search settles on
  it (at East Hampton two seeds then found no route at all where one well under the limit exists). Such a
  candidate must never reach the archive, whose every member is a possible finalist. With an empty archive
  the nearest of them is polished, and is the report's `closest` where that finds none.
- **Under `robust: worst` a protected place's limit is each day's** (`held_levels`): on the average, a
  place could get louder on every day of one wind and pass.
- **Places are told apart by name**, in the margins, the relaxations and `rejected_by`: names must differ,
  and a relaxation matches the whole name.
- **What is reported as published is what is drawn**: the published route has its own track and levels
  (`route_<n>_published.csv`, `_published_points.csv`). The finalist's track is another route.

## Design

- **Coordinates.** Each free fix lies in its own share of the line from the start to the intercept
  fix (15 to 85 % of the share), so the fixes stay in order without a constraint; its cross-track
  offset spans the corridor. An allowed-fix set snaps each to the nearest (from the free fix's
  own place, so the set's order does not matter), and a repeated fix is flown once.
- **The final approach fix's altitude is set by the path angle and the final length**, not searched:
  the hover height plus the final length times tan γ. The intercept fix's altitude is searched from
  there up.
- **CMA-ES is written here** (and the other optimizers, `route_search`), with Jacobi's method for the covariance's eigenvectors (a route has
  fewer than 30 coordinates), so the tool adds no dependency. It is seeded, so a search repeats.
- **Restarts start from each side of the line**, the free fixes' cross-track coordinates at
  (r + ½)/R, so the restarts explore distinct lateral options.
- **Seeds are whole searches, pooled** (`search.seeds`): search k seeds its optimizer with
  seed + 104729 k (restart r's seed is seed + r, so the offset keeps them apart) and starts its
  restarts k slots on, so the seeds also start on different sides. Each round asks every seed,
  scores the pooled batch, and tells each its own outcomes; a seed sees nothing of the others', so
  the first is the one-seed search candidate for candidate (`route_seeds`). The history gains a
  seed column only with several.
- **Families are picked at the points** where the search ran on clusters: the distinct candidates
  of a field three times the families wanted, and each fix sequence's best, are rescored at all the
  points and the families taken from those (`families_rescored` in the report). Ranked at the clusters
  (0.4-0.9 dB off), a sequence's better route was often left out.
- **Independent polishes run side by side** (`polish_all`): the fix sequences, the families and the
  relaxations each pool their MADS polls into one batch a round, each polish told only its own
  outcomes, so each finds what it would alone (the allowed-fix brief's finalists, front and
  sequences are unchanged, and its history holds the same rows in another order). The front's
  polishes stay one at a time: each starts from what the ones before it found.
- **The archive holds only routes within the study's own limits** (`PolishJob::kept`): the stages
  after the search choose from it. A relaxation's candidates are feasible under its limit, not the
  study's, and are kept nowhere; a front limit past `max_added_time` keeps its own list, which starts only
  the other front limits it is within. `route_front` finds a relaxed route on the front.
- **`history.csv` is written a row at a time** and flushed, by the study's thread alone (the workers
  only evaluate): the MCP server counts its rows for progress, and a killed run leaves whole rows
  (`route_history`).
- **niceops's stdout** (its per-trajectory physics line) and its log are quieted after the
  baseline's evaluation, which is made at the run's own log level so its warnings are seen once. The
  warnings about source conditions are each route's own, and an optimizer is drawn past the database's
  edge, where the source stops getting louder: every evaluation returns its counts
  (`TrajectoryLevels::coverage`), and the finalists' and published routes' are warned of at the end.

## Optimizers

`src/route_search.{hpp,cpp}`: every method behind `RouteOptimizer` (ask, tell, converged), driven by
the tool to `evaluations`, restarting where it converges. MADS is the default, on the benchmark below
(the user's choice); CMA-ES's path is byte for byte the one before the interface (each restart runs
`generations` or until its step falls under 1e-3). `history.csv` gives each run's anytime curve.

Benchmark on KJPX brief 1 (S-76D, 1,060 Census blocks, 11 coordinates), five seeds per method, one run
at a time at 8 threads. "Gap" is the final best's energy mean above the quietest feasible route any
run found (61.70 dB, -3.14 dB from the Volpe-style baseline):

| Method | Budget | Median gap | Range of gaps | Runs within 0.25 dB | Wall time | Feasible share |
| --- | --- | --- | --- | --- | --- | --- |
| CMA-ES (the default before MADS) | 1,920 | 0.57 dB | 0.39-0.60 | 0 of 5 | 256 s | 0.56 |
| CMA-ES, clipped point told, no penalty | 1,920 | 0.46 dB | 0.30-0.60 | 0 of 5 | 262 s | 0.56 |
| CMA-ES on 80 %, then MADS (`cmaes_mads`) | 1,920 | 0.39 dB | 0.00-0.52 | 1 of 5 | 250 s | 0.52 |
| MADS (default) | 1,920 | 0.24 dB | 0.01-0.59 | 3 of 5 (median 112 s) | 251 s | 0.51 |
| Differential evolution | 1,920 | 0.57 dB | 0.55-0.94 | 0 of 5 | 206 s | 0.42 |
| Bayesian optimization | 800 | 0.78 dB | 0.39-2.20 | 0 of 5 | 60 s | 0.08 |
| Random | 1,920 | 1.76 dB | 1.48-1.91 | 0 of 5 | 65 s | 0.07 |

- **Every method but random finds the same family of routes** (the fix north of the line near
  1,700-2,900 ft, about 3,500 ft to the intercept, an 11-12 deg final at 74-80 kt). The differences
  are in how closely they settle against the bounds and the limits.
- **The best routes lie on three bounds**: the approach speed's top (80 kt), the intercept altitude's
  (3,500 ft) and the deceleration's (1.5 kt/s), and on the time limit. MADS evaluates points on a
  bound exactly; CMA-ES's clipped candidates pay a penalty that keeps them off it, and differential
  evolution's repair only halves the way to it. Telling CMA-ES the clipped point with no penalty
  closes about a fifth of its gap to MADS: the bounds are part of the difference, not all of it.
- **Five seeds do not separate MADS from repaired CMA-ES**: their gaps interleave (rank-sum p 0.42;
  0.15 against the default CMA-ES).
- **The MADS polish always pays, but not for the CMA-ES it displaces.** In `cmaes_mads` the polish
  lowered every seed's best, by 0.22 to 0.55 dB; but CMA-ES cut to 32 generations a restart ended
  0.1-0.3 dB worse than at 40, so the net is 0.18 dB of median gain over CMA-ES, and MADS from the
  start is as good or better (rank-sum p 1.0 between them; 0.10 against CMA-ES). The polish is what
  reaches the bounds and the limits; MADS alone polishes from its first steps. MADS is the better median and best, and the wider spread.
- **Bayesian optimization spends few seconds and few feasible points**: 92 % of its candidates
  failed a check (prescreened or flown, so cheap), its model never learned the narrow feasible
  region well, and its seeds ranged over 1.8 dB. Its own cost (two Gaussian processes of up to 300
  points, refitted every tenth) stayed under the evaluations'.
- **Seconds per evaluation follow the feasible share**: an infeasible candidate costs milliseconds, a
  scored one about 0.25 s.

The studies on this page flew a scenario kept on the branch `mcp-prototype`, under
`mcp/scenarios/east-hampton`: `route/` in a path below is that scenario's. This one is its
`route/benchmark`.

## Stages after the search

`tools/route.cpp`'s `study()` runs, in order: the search (with allowed fixes by default one per
sequence, above); without `by_sequence`, one MADS search per allowed-fix sequence (lateral
coordinates frozen, `make_route_polish` with a mask); the cluster check; the best candidate
of each distinct family (finalists + 2) polished; the rescore at the points; the finalists; the
control polish of finalist 1; the Pareto front's epsilon polishes, and the finalists again where one of its routes beats
finalist 1; the relaxations of finalist 1 (`relaxations()`: a range end widened by a tenth of
its span, kept positive, or a tight limit eased by one step; each problem re-encodes the route with
`route_reencode`, final-approach coordinates first because the intercept altitude's range depends on
them); the published routes (a coordinate search on the
publishing grid, `publish_route` with offsets in `route_published_values` order: in the brief 1 study every
finalist 1 failed at the nearest values, on the time limit or the overspeed margin it sat on;
once feasible, two rounds more; at most 200 candidates). `publish_route` holds each value to its range
rather than the margins refusing it, because a range may hold no grid value at all (61-63 kt, or one
angle): the range's end is then what is published. Only the planner's own ranges are held; those the
decoding tightens for the search's sake (the final's cap, the deceleration's floor) are the prescreen's
margins, and an end of theirs is no value to publish. `monotone` is walked down the published fixes as
`monotone_ranges` walks the decoded ones, and a free fix that rounding takes out of the corridor of the
published line goes to its edge. Each stage's evaluations are
in `history.csv` under its `phase`, and `best_objective` follows the search stage only.

## Curved finals and late descents

- **The curved final is an RF leg** (`arc_to`, `procedure.cpp`), preceded by a lead-in `track_to` along
  the arc's tangent so the arc starts on its tangent (the leg refuses a start more than 10° off it).
  A `direct_to` straight into the arc's start did not control the arrival course. The lead-in is
  five turn radii (at least 1 km), room for the track leg's 45° intercept after a large turn onto
  it: three radii passed the prescreen and missed the arc's start by 70 m.
- **The arc's radius is one extra coordinate**, appended last, only when `curved_final` is given,
  so straight problems keep their coordinates and their results. The intercept distance becomes the
  arc's length.
- **The arc's prescreen keeps its nominal bank within 85 % of the limit**, the rest for the
  correction toward the arc; the leg refuses a nominal over the full limit.
- **An allowed fix can be the intercept** (`fixes.intercept` `"allowed"`; `intercept_at_last_fix`,
  `place_intercept`): the decoded route's last fix becomes the intercept, joined by the one arc
  through it tangent at the final approach fix, so no coordinate is added. The other way, a fix
  near the final course is passed and flown back to (the 90 s brief below).
- **Allowed fixes are searched one sequence at a time** (`by_sequence`, on by default up to
  `route_by_sequence_most` sequences; `route_searches_by_sequence`). The snapped search spent its
  budget on whichever sequence it fell into first, so its seeds disagreed by up to 1.3 dB, and the
  sequence stage's polishes, ranked at the clusters, rarely displaced it. Each sequence's search
  (`make_route_search_from`, an unstarted MADS at poll 0.25 with the dead coordinates frozen) starts
  from `route_sequence_start`: the fixes and the intercept on one steady descent and deceleration
  from the start to the final approach fix, in proportion to the distance flown, so it begins where
  it can fly (the middle of the cube is often unflyable on a held sequence). Successive halving:
  ceil(log2 m) + 1 rounds over m = sequences x seeds searches, each round an equal share of the
  budget x seeds, kept by best key; a search that converges restarts from its best. A round's last
  partial poll is not told to its MADS, which asks it again next round. Seeds are searches per
  sequence, so `seeds` keeps its meaning (the report's per-seed best is over sequences).
- **The deceleration searched is one that fits the final** (`route_deceleration_range`): below
  v^2 cos(gamma) / 2L the braking cannot fit, so the range's low end is raised there (unless it
  passes the high end, when the prescreen rejects the route as before). Its range depends on the
  approach speed, path angle and final length, which `route_reencode` encodes before it.
- **A held sequence searches only what moves its route** (`route_dead_coordinates`, frozen in every
  polish of it): the fixes' positions, a slot repeating the last fix, and with the intercept at the
  last fix that fix's own altitude and speed and the intercept distance. Before, a one-fix sequence's
  polls spent 10 of 30 points a round on routes they already had. With the intercept at the last fix,
  the final lengths are those that keep it `route_intercept_behind` behind the final approach fix
  (`route_final_range`); a sequence no final allows is skipped and reported (`route_sequence_possible`).
  The range is the sequence's, so a candidate's coordinates are read on its own problem (its
  `fix_sequence` held) wherever they are re-encoded or reported: read on the study's, a capped final
  decoded as another route.
- **Flyability guards** (`monotone`, `min_time_to_ground`; the SME's rules: climbs are fine, any path
  angle is flyable without guidance, two phases are fine, a sink must leave the pilot time to react,
  and the overspeed limit is the only power limit). A sink band below a fixed height and a torque floor
  (share of hover power) were built and removed: the band is a special case of time to the ground, and
  the floor stands in for the overspeed already modeled (at 15 % of hover power it cost more than the
  whole gain). Unguarded, brief 1's quiet
  routes descend at 2,000 fpm to a fix and climb back 1,000 ft or more, and fly the final at about
  zero power, which the overspeed limit allows. `monotone` is in the decoding
  (`monotone_ranges`, walked by `route_coordinate_range` and `decode_route` alike), not a penalty, so
  no budget goes on routes that break it: each fix's altitude and speed range runs from the final
  approach fix's (and the approach speed) to the last flown fix's. A repeated slot, and the
  intercept slot when the intercept is the last allowed fix, do not cap what follows, so the dead
  coordinates stay dead. The final approach fix above the start (a long steep final) is a prescreen
  margin, since the final's coordinates come first. The time to the ground is measured over the higher
  of `ground_altitude` and the landing site's surface, at every descending state (prescreened on the
  final at the foot of its steady part and the top of its lower part). It is on by default at 15 s
  (`route_default_time_to_ground`; 0 turns it off), the SME's choice from the published timelines:
  a pilot's reaction assumed at 5 s for a TCAS advisory and 1-3 s by the TAWS standard; time safety
  margins over 8 s are routine for flight-test crews, with more expected of line operations
  (FAA Auto GCAS certification roadmap, DOT/FAA/TC-23/24, 5.10); and the TAWS "must not alert"
  criterion, a 20 s projected trajectory clear of 250 ft in the terminal area (same report, 6.2.3).
  The limit is height over sink with no recovery taken off, so it has to hold the reaction, the
  arrest of the sink and the margin. 15 s cost nothing on brief 1; 20 s cost 0.8 dB with two angles
  (measurement table below).
- **A two-angle final is one coordinate, appended last** (`lower_approach_angle`,
  `route_lower_angle_index`), so other problems keep their coordinates. The searches start it at 0.7
  of its range (`route_lower_angle_start`), not at the one-angle final (1.0): the quiet family is a
  steep approach with a shallower braking, two coordinates moving together, which a start at the cap
  reached only where a seed's random poll directions happened to point that way (brief 1's straight
  final: three seeds settled at 9.5° with one angle, three others at 12.3° with two). Its range is capped at the
  approach angle (`route_lower_angle_range`), it is decoded after the approach angle and before the
  deceleration, whose range depends on it (`final_values`; `route_reencode` keeps that order), and
  the angle changes where braking starts, so no leg or point is added, or with `min_time_to_ground`
  where the steep part's time to the ground reaches it, T V sin(gamma) above the site, where braking
  starts lower (`route_lower_run`; one `track_to` more). Tied to the braking alone, the steep part dipped
  under a sink limit near the ground unless braking started above it, which the time limit did not
  allow (no feasible route at 1,000 fpm below 500 ft). At the cap the route is the
  one-angle route to the bit (`route_final_fix_altitude` takes the one-angle formula). The braking
  point aims higher by the flare's loss, half of V^2 dgamma / (g n) times the change in slope at
  fly()'s 0.1 g, or the route ends 4 m low at a 9° to 4° change.
- **Late descent is a procedure key** (`descend_within`), not a coordinate: the angle comes from the
  limits, so the search spends nothing on it.

## Rejected

- **Batched niceops subprocesses** (one process per generation, one `-t` per candidate). Physically
  identical, but each generation paid the database load (0.6 s for the S-76D) and parsed files back.
  Running the program in process removed both.
- **Successive halving for free fixes** (several starts: each side of the corridor, at the middle of
  the ranges and on a steady descent, each seed a search per start). On brief 1's curved final, calm
  day, seeds 1-3, the best route was 62.42, 62.61, 62.51 dB against 62.29, 62.26, 62.54 for independent
  seeds, published 0.1-0.3 dB worse: free fixes do not split into basins the way allowed-fix sequences
  do, so halving only starved starts that would have improved. The patch is kept with the scenario
  (`route/study/runs/halving/`).
- **The last halving round scored at the points** (its search polishing from its best rescored there).
  Neutral on both briefs (brief 1 calm: 62.38, 62.59, 62.51 dB; the LOA brief by sequence: means 62.48 /
  62.52 against 62.49 / 62.53 at 90 / 180 s) for 10-25 s more a run: the cluster bias is nearly a
  constant offset among the routes one search compares, and the rescoring before the finalists
  already removes it.
- **A polish of the best finalist at the points** (`search.point_polish`, every candidate scored at
  all the points, one at a time with all the threads). On the brief 1 study, 200 evaluations moved
  A by -0.03 dB and C by -0.02 dB for 10-12 minutes a run. A's finalist was 0.5 dB louder at the
  points than its published route, but that route (approach 63 -> 75 kt, several values moved
  together on the grid) is another basin, which a local polish does not reach: the gap is the
  search's, not the clusters'. The patch is kept with the scenario (`route/study/runs/point-polish/`).
- **A different MADS start for each seed and restart** (restart r > 0 at Halton point r in
  [0.1, 0.9], the cross-track coordinates kept on their sides). Without free fixes every seed starts
  in the middle, so seeds differ only in their polls' directions, and brief 1's straight final spread
  1.3 dB over six seeds. Spread starts did worse: on the straight final the four seeds that moved
  ended at 63.08, 62.87, 63.66 and 62.95 dB at the clusters against 62.82, 62.95, 61.84 and 62.54
  from the middle; on the curved final both found no feasible route in 960 evaluations, the
  feasible region being small and away from the middle's neighborhood only through infeasible
  ground. The middle is a good start; the spread is the basins near it. The patch is kept with the
  scenario (`route/study/runs/spread-starts/`).
- **A proxy model for the search** (straight-line spreading, no ground). A score that is not a run's
  would have to be rescored, and finalists chosen on the proxy are not the run's best.

## Measured

| | |
| --- | --- |
| A scored candidate (KJPX brief 1: 1,060 Census blocks, a 5-7 minute arrival, spectral with ground, 8 threads) | about 0.25 s |
| A rejected candidate (prescreen or flown checks) | milliseconds |
| The default search (3 restarts x 40 generations x 16; about half scored) | about 4 minutes |
| The same search, CMA-ES seed 1, 1 / 2 / 4 / 8 workers dividing 8 threads (no polish or sensitivity) | 247 / 160 / 128 / 125 s, identical routes |
| KJPX brief 1, MADS, 480 evaluations, 200 clusters, no polish or sensitivity, 4 / 8 / 16 / 32 / 64 workers dividing 64 threads of a 192-thread machine in use by others, whole run (histories identical) | one seed: 18.5 / 17.7 / 20.6 / 30.7 / 49.5 s; three seeds: 32.4 / 26.2 / 26.9 / 35.2 / 57.3 s. One seed of 1,920 evaluations, 8 / 16 workers: 36.0 / 37.5 s |
| One evaluation at -j1 / 2 / 4 / 8 | 0.91 / 0.46 / 0.37 / 0.31 s |
| KJPX brief 1, MADS, 480 evaluations, 4 workers, 200 clusters, no polish or sensitivity, before / with the kept ground tables and spectra / and bounds / and tracks as text (outputs byte-identical) | 35.3 / 19.1 / 15.3 / 14.1 s; the acoustics are then about 70 % of the busy time. The ground table, rebuilt for every candidate, had been a third |
| The allowed-fix brief with `fixes.intercept` `"allowed"`, seeds 1-3, before / after freezing the dead coordinates and capping the final (no published routes compared) | 90 s added: best route 62.67, 62.86, 63.06 / 62.63, 62.98, 62.80 dB; 180 s: 62.98, 62.58, 62.47 / 63.21, 62.49, 62.53 dB; run times alike. Repeated routes fell from 135 to 13 a run, but the answer moved by less than the seeds' spread: E1's sequences are not impossible once the final is short (they fail the deceleration by 1e-4), and the families are ranked at the clusters (0.4-0.9 dB off the points) |
| The same brief, seeds 1-3, with the deceleration range raised to what fits the final (`route_deceleration_range`) and the families picked at the points from a field three times as wide plus each sequence's best / and searched by sequence (`by_sequence`) | 90 s added: best route 63.07, 62.40, 63.68 / 62.48, 62.44, 62.56 dB (published 63.05, 62.86, 63.76 / 62.72, 62.79, 62.90); 180 s: 63.32, 62.44, 62.49 / 62.49, 62.58, 62.50 dB. The first two alone move the answer by less than the seeds' spread (the deceleration's new range reshuffles the search's path); by sequence the mean is 0.2-0.6 dB quieter, the seeds agree within 0.12 dB rather than 1.3, in 1,230-1,510 evaluations rather than 2,070-2,590, in 27-29 s against 16-29 s. E1's sequences now fail on the time limit, not the deceleration. One finalist 1 (180 s, seed 2) failed to publish (intercept of the final course, -0.013); its finalist 2 published at 62.63 |
| Flyability guards on brief 1's curved final, calm day, MADS, three seeds of 960, 200 clusters (scenario `route/study/runs/guards/`, `flyability.py`), finalist 1 against 62.29 dB unguarded (-2.98 dB, which climbs back 1,250 ft) | `overspeed_margin` 0.1 / 0.25 / 0.5: 62.59 / 62.76 / 63.76 dB. `max_descent` 1,500 fpm: 62.71; 1,000 fpm: none feasible (the descent outlasts the time limit). Altitude held at 3,500 ft with no free fix: 62.74 (it still climbed 560 ft to a high final approach fix, which `monotone` now refuses). `monotone`: 62.86 (hold 3,490 ft, slow to 99 kt, a 13.3° final at 74 kt); with 1,000 fpm below 500 ft: 63.83 (a 7.6° final); with 800 fpm: none feasible (the final's own sink). A power floor at 0.15 of hover power: 66.54, above the baseline; 0.3: none feasible. All three: 65.06. (The sink band and the power floor have since been removed.) |
| The two-angle final on the same problem (`lower_approach_angle` 3-14°, `monotone`; one run each, so about ±0.3 dB of search noise) | Alone: 62.86 dB, the one-angle route's (a first run, started mid-range, gave 62.53). With 1,000 fpm below 500 ft: 63.24 against 63.83 with one angle (a 12.5° final at 79 kt to 660 ft, then 8.4° while braking at 1.25 kt/s). With 800 fpm: 64.88 in one run and none feasible in another: the time limit and the low sink together leave a thin feasible set. Started mid-range, the lower angle's slower braking broke the time limit on every candidate at 1,000 fpm; the search then started from the one-angle final (now at 0.7 of the range, below) |
| `min_time_to_ground` on the same problem (no `monotone`; one run each), one angle / two angles (3-14°) | The unlimited best route leaves 14 s, at 100 ft late in the braking. 15 s: 62.35 / 62.35 dB (free). 20 s: 63.95 / 63.12 dB; with two angles, 12° to 475 ft, then 5.6° while braking. 30 s: none feasible with 90 s added (braking gently enough takes too long) |
| KJPX brief 1 over three weather days, MADS, three seeds of 960, 200 clusters: straight / straight with `late_descent` / curved final right with `late_descent` (scenario `route/study/summary.md`) | 62.39 / 62.41 / 61.70 dB against the baseline's 65.15, +90 / +68 / +82 s; the seeds' best at the clusters spread 0.74 / 0.82 / 1.21 dB; 31 / 27 / 18 min |
| Brief 1's two-angle finals (15 s to the ground) started at the one-angle final / at 0.7 of the lower angle's range: straight final seeds 1-3 and 4-6, curved final seeds 1-3 (`route/study/braking-start/`) | Straight: seeds' best at the clusters 62.58, 62.82, 62.95, 61.65, 61.84, 62.54 / 61.59, 62.88, 62.78, 61.83, 61.50, 62.37 (spread 1.30 / 1.38 dB; mean 0.24 dB lower); published 62.84 and 62.02 / 62.05 and 61.91, both runs now in the steep family (12.3-12.8°, braking at 10.6-11.0°, 80 kt). Curved: 61.43, 61.70, 61.91 / 61.52, 61.20, 62.54; published 61.89 / 61.48 (13.1° then 6.9°). The seeds still spread as widely; each run's answer, the best of its seeds, is steadier and quieter |
| The allowed-fix brief at 90 s added time (sequences, polishes, sensitivity, front), whole run: before / with the kept tables, spectra, bounds and text tracks / and pooled polishes | 60.6 / 20.7 / 17.8 s, results unchanged |
| The same search, 4 workers, `cluster_points` 100 / 200 / 400 (1,060 points) | 66 / 74 / 85 s; best route 62.17 / 62.21 / 62.39 dB against 62.27 unclustered; cluster check rank correlation 0.981 / 0.997 / 1.000, bias +0.77 / +0.47 / +0.14 dB |

| KJPX brief 1 over three weather days (calm; 6 kt and 9 kt with `--refraction stratified`), MADS, 4 workers, 200 clusters: 240 search candidates / the whole run with 40-evaluation polishes and one Pareto polish | 92 s / 5.5 min |
| The allowed-fix brief (N2, N3, E1; two free fixes), 180 s added time: sequences N2 / N2, N3 feasible (63.01 / 65.78 dB), the rest not; best finalist via N2, 62.70 dB (-2.1 dB, +112 s). At 90 s added time no sequence is feasible: N2 and N3 lie where the intercept fix falls, and routes fly past them and back | 4 min |
| The same brief at 90 s added time with `fixes.intercept` `"allowed"`, MADS, 960 evaluations, 200 clusters: sequences N2 / N2, N3 / N3 feasible (63.15 / 62.51 / 63.30 dB), those through E1 not; best finalist 62.67 dB (-2.2 dB, +83 s) | 62 s |

| KJPX brief 1, MADS seed 1, 960 evaluations, 200 clusters, 100-evaluation polishes: straight final / curved final right / curved final left / straight with `late_descent` | 63.43 / 63.24 / none feasible (joining from the south needs a loop the 90 s limit refuses) / 62.42 dB; 409 / 420 / - / 408 s |

- **Late descent was the largest gain of the route options** on brief 1 (-1.0 dB at the same time):
  holding the intercept altitude longer keeps the loud descent nearer the site's own approach.
  Without the pushover in its start (V² γ / (g n)), 863 of 960 candidates missed a fix's altitude.

Clusters stay off by default: the search's answer moved by no more than a seed's spread, but the
saving (1.5-1.9x) is worth having only on large point sets, and unclustered scoring is the run's.

## Tests

- `[route]` in `tests/test_route.cpp`: the reader and its refusals; decoding (corridor side, final
  fix on the final course at its altitude); a decoded route flying to a hover over the site and
  holding its path angle; the vortex-ring margin before flying (a steep final in a tailwind) and
  after (a flown descent the flight check refuses); a no-overflight area; allowed fixes; the scores;
  CMA-ES on a quadratic in the cube; `route_distance`.
- `[route]` for the optimizers: each on an 11-coordinate quadratic with one minimum on a bound; each
  but random on the feasible side of a linear constraint, at its constrained minimum; the Gaussian
  process interpolating its data and widening away from it; the reader's `method` and `evaluations`.
- `[run_library]`: the evaluator against a plain run.
- `[route]` for the published routes: every value in its range, the corridor and `monotone` over random
  routes and grid steps, with ranges off the grid and ranges of one value, on each kind of final.
- `route_end_to_end` (`tests/check_route.cmake`): a short search, then the finalist re-flown and
  rescored, byte for byte; and the published approach angles within their range.
- `route_protect`: a search holds a protected place to the limit the same search breaks by several decibels
  without it, and its too-loud candidates rank under 10^6. `route_protect_none`: the closest route where
  none holds, day by day under the worst one. Which place's limit binds is a unit test: whether one does
  in a search depends on its path, which differs between compilers.
- `route_front`: no searched point of the front quieter than the best route, where a relaxation is; no row
  beating a searched one, or within the limits the best route; `route_front_clustered` the same from
  clusters.
- `route_names_what_holds_a_range`: altitudes the start holds under `monotone` are not called the planner's.
- `route_above_any_scale`: metric `above` with its weights times 100,000 finds the same route.
- `route_warns_outside_the_aircraft`: states past the database's top speed (counted as a plain run
  counts them) and power past the rating; `route_needs_the_overspeed_keys`: the refusal.
- `route_history`: a killed run's history.
