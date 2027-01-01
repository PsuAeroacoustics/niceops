# KJPX brief 1: combined study

> **Read "Against the corrected baseline" first.** The sections after it used a baseline that ended 715 m short of
> the landing site and broke two limits, and the S-76D database before its December 2026 rebuild. Their changes
> from the baseline, and the routes they found, do not hold with the current ones.

S-76D arrival to KJPX runway 29 area (landing course 111°), from the west at 3,500 ft and 140 kt, one
free fix, limits as brief 1 (bank 20°, 500 ft minimum height, 14° maximum path angle, 90 s added time,
overspeed held strict). Scored as people-weighted SEL at the 1,060 Census blocks, the energy mean over
three weather days (calm 0.15; 6 kt from 207° 0.5; afternoon sea breeze 9 kt from 215° 0.35; both
windy days with stratified refraction). MADS, three seeds of 960 evaluations each, the search on 200
clusters, polish and sensitivity 100, the noise-time front at 30/60/90/120 s. Files: `*.json`
(problems), `run.sh`, `runs/<variant>/report.json`, `analyze.py` -> `summary_tables.md`, `front.png`.
Since December 2026 every brief 1 problem also has a two-angle final (`lower_approach_angle_deg`
3-14°) and runs under the default 15 s time to the ground; the runs before that are in
`runs/one-angle-unlimited/`, and their summary follows below. `run.sh` now runs at 6 threads.

## Against the corrected baseline

The same problems, seeds and settings (`corrected-baseline/`, runs in `runs/corrected-baseline/`), against
`../baseline-volpe.json` as it is now (383 s, ending at the site within every limit) and with the current database.
"Published" routes are rounded to publishable values, flown and checked again.

| Route (published) | Mean | Change | Loudest block | Time added | Steepest | Fastest descent |
| --- | --- | --- | --- | --- | --- | --- |
| Baseline | 65.09 dB | | 81.06 dB | | 12.9° | 1,640 ft/min at 69 KIAS |
| A: straight final (finalist 3) | 63.58 | -1.51 | 80.9 | +69 s | 12.2° | 1,630 ft/min at 72 KIAS |
| B: straight, late descent | **63.11** | **-1.98** | 80.4 | +76 s | 13.5° | 1,610 ft/min at 81 KIAS |
| C: curved final right, late descent | 63.19 | -1.90 | 81.9 | +89 s | 11.3° | 1,610 ft/min at 82 KIAS |
| C, finalist 2 | 63.19 | -1.91 | 81.5 | +75 s | 11.0° | 1,600 ft/min at 81 KIAS |
| C, finalist 3 | 63.45 | -1.64 | 81.3 | +40 s | 12.3° | 1,450 ft/min at 83 KIAS |

- **B and C are level**: 0.1 dB apart, inside the seeds' spread (0.94, 0.70 and 0.11 dB at the clusters for A, B
  and C). A's best route (62.70 dB unrounded) has no publishable version: every rounding broke a limit.
- **C's first two routes stay under 12°**, so they need no agreement to steeper descents. All the routes fly the
  final at 65 kt; the earlier studies' flew it at 80.
- **Who gains and who loses** (people where either flight is at or above 55 dB SEL): C makes 13,122 quieter by
  1 dB or more and 828 louder (73 by 5 dB or more); B makes 8,398 quieter and 2,116 louder. At the nearest block,
  C gives Noyack -3.8 dB, Wainscott -2.5, Sag Harbor Village -1.1 and Sagg Rd at the power line +1.1; B gives
  Noyack +1.5 and Sag Harbor Village +0.5.
- **Ground**: with soft and hard ground (flow resistance 75 and 650) B's change is -2.00 and -1.95 dB, and C
  finalist 2's -1.92 and -1.87.

**The gain depends on the source data.** The published routes, scored again with the database as it is and as it
was before December 2026 (`runs/corrected-baseline/rescored/`; energy means, and changes from the baseline scored
with the same database):

| Route | Current database | Before |
| --- | --- | --- |
| Baseline | 65.09 dB | 64.32 dB |
| B, this study | 63.11 (-1.98) | 63.53 (-0.79) |
| C, this study | 63.19 (-1.90) | 63.89 (-0.43) |
| C finalist 2, this study | 63.19 (-1.91) | 64.06 (-0.26) |
| A, `braking-start` seeds 1-3 | 64.78 (-0.31) | 62.05 (-2.27) |
| C, `braking-start` seeds 1-3 | 64.07 (-1.02) | 61.49 (-2.82) |

A search fits its route to the database it is given. The rebuild files each sphere at its effective path angle
and replaces part of the data, and a 13° final at 80 kt lost most of its advantage by it. The current database
is the one to use, but a route's gain of 2 dB is no surer than these columns' difference, before asking how far an
S-76D stands for the S-76B and C that fly here. 13-17 % of each route's source is extended or synthesized, not
measured.

## Two-angle final, 15 s to the ground

| Variant | Best route | Change | Max | Time added | Seeds' best at the clusters (spread) | Published | Before (best / published) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Baseline (Volpe-style) | 65.15 dB | | 84.88 dB | 330 s | | | |
| A: straight final | 63.38 | -1.77 | 82.19 | +89 s | 62.58, 62.82, 62.95 (0.37) | 62.84 | 62.39 / none |
| B: straight, late descent | 62.07 | -3.08 | 79.72 | +65 s | 62.84, 61.86, 62.55 (0.98) | 62.18 | 62.41 / none |
| C: curved final right, late descent | **61.86** | **-3.29** | 79.91 | +90 s | 61.43, 61.70, 61.91 (0.47) | **61.89** | 61.70 / 62.06 |

- **The time to the ground is close on A and C**: the best routes' least height over sink is
  15.6 s (A), 16.5 s (C) and 19.3 s (B), against the 15 s limit. It is not listed as binding, and C
  and B came out about where they were, so its cost here is small; for A it may be part of the loss.
- **The two-angle final is used, gently.** B brakes on 7.0° below 473 ft after a 10.4° final, C on
  8.4° below 565 ft after 10.6°; A's lower angle stayed at its approach angle (9.4° vs 9.5°).
- **Publishable procedures improved**: every variant's rounded route now holds (before, A and B had
  none), and C's published route is 61.89 dB, 0.17 dB quieter than before and 3.26 dB below the
  baseline. B gained 0.34 dB over the old straight late-descent route.
- **C's best is 0.17 dB louder than before**, inside its seed spread (0.47 dB); the binding limit is
  still the rotor overspeed in calm air, with the time limit close.
- **A's search ended on a poorer family** (1.0 dB worse than before). Its clusters ranked candidates
  worst of the three (rank correlation 0.94, against 0.99-1.00 for B and C), and its polish stalled;
  the publishing grid (which also steps on the clusters, chasing feasibility first) then landed on a
  route 0.54 dB quieter at the points than the finalist (approach speed 63 -> 75 kt): the finalist
  was not at an optimum of the points. A polish of the finalist at the points (200 evaluations,
  `runs/point-polish/`) gained only 0.03 dB on A and 0.02 dB on C: the published route is another
  basin the local polish does not reach, so A's gap is the search's. Search variance (the extra coordinate) and the limit, near
  A's route, both may contribute; a rerun with more seeds would separate them.
- Cost: 49, 49 and 52 minutes at 6 threads.

### Seeds 4-6 (`seeds-4-6/`, `runs/seeds-4-6/`)

The same problems with seeds 4-6 in place of 1-3:

| Variant | Seeds 1-3: best / published | Seeds 4-6: best / published | Seeds 4-6 design |
| --- | --- | --- | --- |
| A: straight final | 63.38 / 62.84 | **62.03 / 62.02** | 12.3° at 78 kt, then 10.3° from 762 ft; +86 s |
| C: curved final right | **61.86 / 61.89** | 61.99 / 62.05 | 12.4° at 78 kt, then 8.8° from 573 ft; +80 s |

- **A run of three seeds is not converged.** A's best moved 1.35 dB between the two sets of seeds,
  more than any option this study compares; C's moved 0.13 dB. The best of six seeds is A 62.02 dB
  and C 61.89 dB published (3.13 and 3.26 dB below the baseline), so the curved final's advantage
  over the straight one is about 0.1 dB, not the 0.7 dB of the first study.
- **The steep two-angle family is the quiet one.** Every seed-4-6 finalist flies about 12.3° at 78 kt
  and brakes on a lower angle (8.8-10.3°) from 570-760 ft; seeds 1-3 of A settled on 9.5° at 63 kt
  instead. The time to the ground holds every best route within 0.6-1.5 s of 15 s.
- C's seed-4-6 route is bound by the overspeed in the checked 10 kt tailwind, not in calm air.

### A different start per seed (rejected)

Without free fixes every seed's MADS starts in the middle of the cube, so the seeds differ only in
their polls' directions. A trial started seeds 2, 3, 5, 6 (and any restart) at their own Halton
points in [0.1, 0.9]; seeds 1 and 4 kept the middle and repeated their searches exactly
(`spread-starts/`, runs in `runs/spread-starts/`, patch `spread_starts.patch`). Search bests at the
clusters:

| Variant | Seeds | From the middle | Spread starts |
| --- | --- | --- | --- |
| A | 2, 3 | 62.82, 62.95 | 63.08, 62.87 |
| A | 5, 6 | 61.84, 62.54 | 63.66, 62.95 |
| C | 2, 3 | 61.70, 61.91 | none feasible in 960 |

Spread starts were worse on A and lost C's feasible region entirely; the middle is a good start, and
the seeds' spread is among basins near it. The A seeds 4-6 run published 61.66 dB (12.6° at 80 kt,
then 11.0°), 0.36 dB below the earlier run from the same seed-4 search: the stages after the search
(families picked from a different field, polished) also move the answer by a few tenths.

### The lower angle started partway down (adopted)

The quiet family needs the approach angle up and the braking angle down together, and every search
started the braking coordinate at its cap (the one-angle final). Started at 0.7 of its range instead
(`braking-start/`, runs in `runs/braking-start/`, every seed affected):

| Variant | Seeds | One-angle start: search best | 0.7 start: search best | Published (before / now) | Now: design |
| --- | --- | --- | --- | --- | --- |
| A | 1-3 | 62.58, 62.82, 62.95 | 61.59, 62.88, 62.78 | 62.84 / 62.05 | 12.8° at 80 kt, then 10.6° |
| A | 4-6 | 61.65, 61.84, 62.54 | 61.83, 61.50, 62.37 | 62.02 / 61.91 | 12.3° at 80 kt, then 11.0° |
| C | 1-3 | 61.43, 61.70, 61.91 | 61.52, 61.20, 62.54 | 61.89 / 61.48 | 13.1° at 80 kt, then 6.9° |

- **Each run's answer is steadier and quieter; the seeds are not.** Both A runs now publish in the
  steep family, 0.14 dB apart (they were 0.82 dB apart), and C publishes 0.41 dB quieter. The six A
  seeds still spread 1.38 dB (1.30 before), so a run still needs its three seeds.
- The best routes are bound by the flown time to the ground and the time limit, no longer by the
  overspeed in calm air.
- The A runs took 98-103 min at 3 threads each, beside another job; C took 54 min at 6.

Tables by route: `summary_tables.md`.

## Before: one-angle final, no time to the ground

| Variant | Best route | Change | Max | Time added | Seeds' best at the clusters (spread) | Binding |
| --- | --- | --- | --- | --- | --- | --- |
| Baseline (Volpe-style) | 65.15 dB | | 84.88 dB | 330 s | | trips overspeed |
| A: straight final | 62.39 | -2.76 | 80.35 | +90 s | 62.94, 62.47, 62.20 (0.74) | time limit |
| B: straight, late descent | 62.41 | -2.74 | 80.47 | +68 s | 62.81, 63.01, 62.19 (0.82) | overspeed |
| C: curved final right, late descent | **61.70** | **-3.46** | 80.92 | +82 s | 62.79, 61.59, 62.15 (1.21) | overspeed |
| C published (rounded, re-checked) | 62.06 | -3.09 | | +83 s | | |

![noise against time](front.png)

## Findings

- **How quiet it gets: 3.5 dB below the baseline** in the three-day people-weighted SEL (3.1 dB
  as a publishable procedure), and 4 dB off the loudest block, for 82 s more flying. The route turns
  onto final on a right-hand arc, holds altitude late and flies a 12° final at 78 kt.
- **The windy days gain most**: route C is 3.5-3.6 dB quieter on the two windy days and 2.8 dB on
  the calm one, against the baseline flown in the same weather.
- **Late descent buys time, not noise, here.** On the calm day alone it gained 1.0 dB; over the
  three days the straight routes with and without it end within 0.02 dB, but the late-descent route
  needs 68 s added instead of 90. Without it the time limit binds; with it the rotor overspeed does.
- **The curved final adds 0.7 dB** on top of late descent (alone, on the calm day, it gave 0.2).
- **Overspeed is the limit that holds the quiet routes**: every relaxation the sensitivity tried
  gained 0.02 dB or less, and the best routes keep 0.6-1.5 % of the overspeed margin. A steeper or
  slower final would be quieter but takes the rotor past the model's limit, which stays strict.
- **The front** (figure): route C's quiet family needs about 58 s added; below that the straight
  late-descent routes are the quietest, 0.9 dB below the baseline with only 13 s added and 2.2 dB
  with 59 s.
- **Seeds matter.** The three seeds' best routes differ by 0.7-1.2 dB at the search stage, more than
  the gains of most options. With one seed, the search stage could have handed the polishes a route C family at 62.8 dB instead of 61.6.
- **Publishing needed a search.** Every finalist 1 failed at the nearest publishable values (the time
  limit for A, overspeed for B and C), since each sat on its limit. With the grid search (now in the
  tool) all three of C's published routes hold, the best at 62.06 dB; A and B were run before it.

## Cost

A, B and the first C run took 31, 27 and 18 minutes (about 4,000 candidates each, three days per
candidate, 8 threads); the C rerun with the grid search 19 minutes. The clusters ranked candidates as
the points did (rank correlation 0.94-0.99, a bias of +0.36 to +0.49 dB, which the rescoring removes).
