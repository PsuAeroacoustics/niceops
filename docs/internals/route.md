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
- **The flight checks' margins agree with the checks at their boundaries.** `margins()`
  (`flight_checks`) is positive exactly where `refusals()` gives nothing and `describe()` gives no
  overspeed warning; the overspeed margin's sign is taken from the same comparison, not from the
  rounded energy ratio. `the margins are positive exactly where the checks pass` sweeps it.
- **Overspeed is a hard constraint here** (the user's choice), though `niceops_procedure` only warns
  of it. The power estimate reads low in descents, so this errs toward refusing flyable routes, never
  toward accepting unflyable ones. The Volpe-style S-76 approach of the KJPX brief, as flown in 2018,
  trips it.
- **Speed changes are flown on guided fix legs** (`direct_to`/`track_to` with `to_speed`). A speed
  segment between legs flies straight on the old course: on the first brief 1 runs it cost the
  distance the next leg needed to descend, and "misses a fix's altitude" and "misses the final
  course" were a third of the failures.
- **The final approach is guided to the braking point** (a `track_to` whose altitude guidance
  aims at it, which holds the path angle), and only the braking is flown unguided. With an unguided
  descent after the final approach fix, a candidate still turning there flew off on its heading and
  stopped 0.3 to 7.6 km from the site; "stops over the landing site" then rejected most candidates.
- **The prescreen approximates fly()'s refusals; fly() decides.** The turn onto a fix (outside the
  turn circle by 30 % of a radius) and the intercept of the final course (a radius per right angle
  turned, plus a radius) only spare flights; a candidate fly() refuses is ranked as unflyable.
- **The search ranks infeasible candidates by how far they miss**, after every feasible one, so it
  is drawn toward the feasible region rather than lost in it. The unflyable rank below all of them.
- **Finalists differ**, by `route_distance` (the mean of the tracks' horizontal and vertical
  separation at 50 equal fractions of their path lengths), so the report offers alternatives, not
  copies of one.

## Design

- **Coordinates.** Each free fix lies in its own share of the line from the start to the intercept
  fix (15 to 85 % of the share), so the fixes stay in order without a constraint; its cross-track
  offset spans the corridor. An allowed-fix set snaps each to the nearest, and a repeated fix is
  flown once.
- **The final approach fix's altitude is set by the path angle and the final length**, not searched:
  the hover height plus the final length times tan γ. The intercept fix's altitude is searched from
  there up.
- **CMA-ES is written here**, with Jacobi's method for the covariance's eigenvectors (a route has
  fewer than 30 coordinates), so the tool adds no dependency. It is seeded, so a search repeats.
- **Restarts start from each side of the line**, the free fixes' cross-track coordinates at
  (r + ½)/R, so the restarts explore distinct lateral options.
- **niceops's stdout** (its per-trajectory physics line) and its log are quieted after the
  baseline's evaluation, which is made at the run's own log level so its warnings are seen once.

## Rejected

- **Batched niceops subprocesses** (one process per generation, one `-t` per candidate). Physically
  identical, but each generation paid the database load (0.6 s for the S-76D) and parsed files back.
  Running the program in process removed both.
- **A proxy model for the search** (straight-line spreading, no ground). A score that is not a run's
  would have to be rescored, and finalists chosen on the proxy are not the run's best.

## Measured

| | |
| --- | --- |
| A scored candidate (KJPX brief 1: 1,060 Census blocks, a 5-7 minute arrival, spectral with ground, 8 threads) | about 0.25 s |
| A rejected candidate (prescreen or flown checks) | milliseconds |
| The default search (3 restarts x 40 generations x 16; about half scored) | about 4 minutes |

## Tests

- `[route]` in `tests/test_route.cpp`: the reader and its refusals; decoding (corridor side, final
  fix on the final course at its altitude); a decoded route flying to a hover over the site and
  holding its path angle; the vortex-ring margin before flying (a steep final in a tailwind) and
  after (a flown descent the flight check refuses); a no-overflight area; allowed fixes; the scores;
  CMA-ES on a quadratic in the cube; `route_distance`.
- `[run_library]`: the evaluator against a plain run.
- `route_end_to_end` (`tests/check_route.cmake`): a short search, then the finalist re-flown and
  rescored, byte for byte.
