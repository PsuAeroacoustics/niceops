# Route solver (`niceops_route`): design note

Draft for review. Decisions marked **[decided]** are the user's (2026-12-05); everything else is a
proposal.

## Decisions

- **[decided]** A NICEOPS C++ tool, `niceops_route`, not MCP-side Python.
- **[decided]** It searches lateral and vertical freedom together.
- **[decided]** The planner (or agent) picks the metric per study, and the solver reports the others.
- **[decided]** These are hard constraints: the flight-check refusals (vortex ring state), the
  planner's operating limits, and the rotor-overspeed warning.
- **[decided]** The constraints are written as cheap, continuous margins the optimizer can work on,
  not as pass/fail outcomes found only after flying.

## What it does

The input is a route problem (JSON): aircraft and database, an entry gate and a landing site (or
an exit gate), the planner's limits, the wind cases, the observers and the metric, and the niceops
options for the noise runs.

It returns the 3-5 best feasible routes that differ meaningfully. Each comes with:
- a procedure file and track that `niceops_procedure` re-flies exactly;
- its score under every metric;
- flight time and distance;
- every constraint's margin, with the binding ones named;
- the share of its exposure from extended or extrapolated spheres.

## Parameters: a route as fixes plus a profile

Every candidate is a `Procedure` flown by the existing `fly()`, so the solver adds no flight
mechanics of its own.

- **Lateral.** There are K intermediate fixes (K = 1-4, chosen by the planner or stepped up). Each
  is placed by an offset from the straight entry-to-landing line, in along-track and cross-track
  meters, so the variables are similarly scaled and bounded by a corridor. Legs are `direct_to`,
  or `track_to` where a leg's course is fixed (a published final course). Bank is the planner's
  limit or 20 degrees.
- **Vertical and speed.** Each fix has an altitude, and each leg has a speed (a speed segment at
  the planner's deceleration). The final approach has a path angle, where the descent starts, and
  where the deceleration starts.
- **Fixed by the planner.** The entry gate (position, altitude, speed, course), the landing site
  and final course, and any published fixes.

This gives about 3K + 4 continuous variables (7-16).

## Constraints as margins, g(x) >= 0

These are all computed in process, in milliseconds. Each wind-dependent one is evaluated in calm
air, in the 10 kt tailwind on the final course, and in each planner wind; the smallest margin
counts.

| Constraint | Margin | Cost |
| --- | --- | --- |
| Turn geometry (a fix inside the turn circle, which `fly()` refuses) | leg length less the turn's lead distance, R tan(Δψ/2) with R = V²/(g tan φ) | analytic, before flying |
| Steady vortex ring state | per leg, distance outside Johnson's ellipse at the leg's speed and sink rate | analytic, before flying |
| Vortex ring state, flown | min over states of `vortex_ring_metric` - 1 (or the margin 1.3, if the planner wants the report's margin) | flown states |
| Rotor overspeed | (available rotor energy, ½IΩ²((Ω_max/Ω₀)² - 1)) less the largest run of integrated negative power, as a fraction | flown states plus the power model |
| Ground clearance, minimum altitude over polygons | min over states of height above the floor in force there | flown states |
| Maximum descent rate, path angle, bank, speed range | the slack at the worst state | flown states |
| No-overflight polygons, airspace floor and ceiling | signed distance to the boundary | flown states |
| Route length or time limit | the slack | flown states |

**Pre-screening.** Once per vehicle and wind, the solver computes the steady-flight feasible
region in (airspeed, path angle): outside the vortex ring ellipse, and with steady power above the
overspeed threshold. Per-leg bounds come from that table, so most infeasible candidates are
rejected before they are flown. The flown checks then catch the transitions.

**Caveat on overspeed.** The power model reads low, so overspeed is flagged more often than
reality; 72 of 1,658 flown 2017 runs would trip it. Making it hard therefore errs toward excluding
routes, never toward accepting unflyable ones. The report will say so.

## Objective: niceops itself, batched

The noise of a candidate comes from niceops with the study's options (spectral, ground, wind,
terrain), never from a proxy, so a solver score is a run score.

- **Batching.** One niceops process takes a whole generation of candidates (`-t` once per track,
  one `_LAE` file each) at the observer points. The database loads once per generation, about
  0.6 s for the S-76D. The acoustic work is about 1,000 points times a few thousand states per
  candidate, far below a default grid run. Expect about 1-3 s per generation of 16-32 candidates.
- **Observers.**
  - Population metrics: the Census blocks' sample points, weighted by people. These are the same
    samples `population_exposure` uses, so the scores match the MCP's.
  - Place metrics: the named places.
- **Metrics.**
  - People-weighted energy-mean SEL.
  - People above a threshold: smoothed for the search, reported exactly.
  - At the places: the loudest SEL, or the energy sum.
  - LAmax variants of each.
  - DNL with the operation's count, for a set of operations.
- **Two fidelities (optional).** Search on a thinned point set, then rescore the finalists on all
  points.

## Optimizer

- **Method.** A derivative-free, constrained, population-based method that works in whole
  generations, to match the batching: CMA-ES with the margins handled by ranking (feasible beats
  infeasible; among infeasible, the smaller total violation wins). Alternatively, differential
  evolution. A fixed seed keeps it reproducible.
- **Distinct answers.** Several restarts from distinct lateral seeds (north and south of the line,
  and so on). A finalist must differ from the others by more than a set route distance, so the
  planner sees real alternatives, not five copies of one.
- **Budget.** A few hundred to a few thousand candidates, which is minutes at the costs above.
  The tool reports progress per generation.

## Where it lives and what changes

- **New files:**
  - `tools/route.cpp`: the command line.
  - `src/route.{hpp,cpp}`: the problem reader, the parameterization, the margins and the optimizer.
  - Tests, plus MANUAL, THEORY and internals (`trajectory.md`, or a new `route.md`).
- **Small additions:**
  - Margin functions exposed from `flight_checks` (vortex ring distance, the overspeed energy
    margin); the existing report and refusals become their users.
  - `fly()` keeps its refusals; the solver pre-screens with the same geometry so they don't throw.
- **Noise.** niceops runs as a subprocess. `run()` lives in `src/niceops.cpp` beside `main` and
  writes its own files. Making it callable in process would touch the default path, and the
  goldens guard that path. Batching already removes the per-candidate database load, which is
  most of the saving.
- **Unchanged:** the default path, the goldens and niceops's options.

## Phases

1. Problem reader, parameterization, margins and pre-screen, with tests (the margins against the
   current refusals and warnings, one-to-one).
2. Batched noise evaluation and the metrics, with the scores tested against `population_exposure`
   and `get_results` at places.
3. The optimizer, distinct finalists and the report. Test case: brief 1's arrival (S-76D from the
   west into KJPX), which has a known answer to beat (the 12-14 degree descent from N3).
4. A `plan_route` MCP tool and the UI (route problem form, corridor and polygons drawn on the map,
   finalists overlaid).

## Open questions

See the questions put to the user alongside this note.
