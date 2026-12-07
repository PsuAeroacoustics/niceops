# Procedure-shape variations for `niceops_route`: an assessment

Read-and-design only: nothing was built or changed. The numbers marked "checked here" come from the
study's own outputs (`runs/*/report.json`, `route_1.json`), from flying the study's best route once
through `niceops_procedure --flight_check` and once through `niceops` with `--provenance_file`, from
a grid of steady descents through the same flight check, and from the conditions stored in
`databases/S-76D_fixed_load_factor.nod`. No search was run, so **every benefit below is an estimate,
not a measurement**. Literature is cited from memory and is unverified.

## 1. Summary

1. **The study's best routes are not briefable as they stand, and that matters more than any new
   shape.** Route C's best (61.70 dB) descends at 2,170 fpm to 1,970 ft, climbs back to 3,180 ft,
   then turns, descends at 10° and decelerates all at once, flies the final at 1,670 fpm with the
   engine at about zero power, and starts braking at 900 ft while still sinking 1,650 fpm (section
   2). The optimizer has no rule against any of it.
2. **The overspeed limit is, in practice, a sink-rate rule a pilot can read.** Between 60 and
   100 kt the model's engine power reaches zero at about 1,700 fpm, and each 1 kt/s of deceleration
   counts as 5.3 fpm per knot of speed (425 fpm at 80 kt). The rotor's whole margin is spent by
   8-13 s below zero power. Steep and decelerating together is what trips it (section 3).
3. **The quiet answer leans on thin data.** 37 % of route C's people-weighted exposure is led by one
   measured sphere (79.9 kt, -10.7°), which is 1-4 dB quieter than its measured neighbors; 23 % comes
   from extended and synthesized spheres, and over half at the loudest blocks. Shape differences
   in the last 900 ft are mostly outside what the database measured.
4. **Expected gains from shape changes are tenths of a decibel**, below the seeds' spread
   (0.7-1.2 dB). Their case is mostly flyability at little or no acoustic cost. The exception is the
   two-angle final: under any sink-rate rule near the ground it is what keeps the steep final's gain.

Ranked (details in sections 4 and 5):

| Rank | Variation | Expected effect on the 3-day SEL | Effort | Risk |
| --- | --- | --- | --- | --- |
| 1 | G: flyability guards and the flight-card family (section 5) | costs 0.2-0.8 dB of the 3.5 (guess); makes the rest real | medium | low |
| 2 | V1: two-angle final, shallower through the braking | about 0 alone; keeps 0.7-2 dB if sink is limited near the ground | small | low |
| 3 | V2: decelerate level, then descend (one change per leg) | -0.2 to +0.3 dB; removes one of the two overspeed-binding stretches | small | low |
| 4 | V3: late deceleration (cross the fix at its speed) | 0 to -0.4 dB, only where time binds | small | medium |
| 5 | V4: intermediate descents given as a rate at a speed, coarse | about 0; a briefing and limits item | small | low |
| 6 | V5: decelerating final with speed gates | 0 to -0.4 dB, in unmeasured conditions | small | high |
| 7 | V6: slower, steeper steady final (60-65 kt, 13-14°) | unknown: the database has nothing steeper than -8° there | none (ranges) | high |
| no | V7: constant shallow descent from the start | louder (BVI angles) | | |
| no | V8: shallow high, steep low | louder, and lower over the community | | |

## 2. What the current best route flies (checked here)

`runs/C-curved-late/route_1.json`, flown as written:

| Time, s | What happens | Note |
| --- | --- | --- |
| 0-55 | 137 kt, descends 3,500 to 1,970 ft at 9°, **2,170 fpm** | no descent-rate limit in the brief |
| 60-185 | **climbs** back to 3,180 ft at 3.6°, slowing to 99 kt | descend, then climb |
| 190-255 | level at 3,170 ft, 99 kt | the level cruise spheres (101 and 106 kt) lead 36 % of the exposure |
| 256-278 | on the arc: descends at 10°, slows 99 to 78 kt at 0.97 kt/s, turning | engine power below zero 260.6-273.6 s; rotor 114.9 % of 115 % |
| 280-343 | final, 12.3° at 77.5 kt, **1,670 fpm**, engine power about 0 | the model's power-off angle at this speed |
| 344-401 | brakes at 1.34 kt/s along the 12.2° path from 900 ft | power below zero 343.6-351.8 s; 1,190 fpm at 500 ft; 620 fpm at 200 ft |

Other finalists show the same habits: A's best goes down to 1,780 ft and back up to 3,330 ft; B's has
a 20 ft altitude change between two fixes; C's speed list is 140, 137, 99, 78 kt (a 3 kt change).
Every finalist reports 3 or 4 speed changes.

Two side findings in `route_procedure` (from reading, plus the JSON above; not flown as tests):

- With a curved final, the brake leg's `descend_within` is computed from the intercept fix's altitude
  and speed, not the final approach fix's: the arc segment is pushed without `fix_to`, so `altitude`
  and `flown_speed` are stale. Route C's brake leg says 3,664 m where the final approach fix's values
  give about 2,400 m. Both exceed the leg, so the descent starts at once and nothing changed here.
- With `late_descent`, the leg from the final approach fix to the braking point also gets
  `descend_within`. MANUAL and `route.md` say "each leg before the final approach". For a shallow
  approach angle (about 6° with a final over 1 nm) the final would hold the fix's altitude and then
  descend at 0.9 of `max_path_angle`, not at the approach angle searched. None of the study's
  finalists is shallow enough to show it.

## 3. The physics the variations trade on

**Overspeed as an energy-rate rule.** `check_flight` puts negative engine power into the rotor, and
the S-76D's margin to 115 % is 0.32 of the rotor's kinetic energy (about 390 kJ with the vehicle
file's inertia). Steady descents through the check (S-76D.json, calm; lowest engine power over hover
power):

| Speed | 8° | 10° | 12° | 14° | 16° | Zero power at | As a sink rate |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 50 kt | 0.32 | 0.27 | 0.23 | 0.18 | 0.14 | beyond 16° | |
| 60 kt | 0.24 | 0.19 | 0.13 | 0.08 | 0.02 | about 16.7° | 1,750 fpm |
| 70 kt | 0.19 | 0.12 | 0.06 | -0.01 | -0.07 | about 13.7° | 1,680 fpm |
| 80 kt | 0.15 | 0.08 | 0.00 | -0.07 | -0.14 | 12.0° | 1,690 fpm |
| 90 kt | 0.12 | 0.04 | -0.04 | -0.12 | -0.20 | about 11.0° | 1,740 fpm |
| 100 kt | 0.11 | 0.01 | -0.08 | -0.17 | -0.25 | about 10.2° | 1,790 fpm |
| 120 kt | 0.10 | -0.01 | -0.12 | -0.22 | -0.32 | about 9.8° | 2,070 fpm |

- A steady descent that stays above zero power spends none of the margin, however long. A stretch
  below zero spends it in seconds. So the limit is: **sink rate plus 5.3 fpm x knots x (kt/s of
  deceleration) stays under about 1,700 fpm** from 60 to 100 kt.
- A slower final has *more* room in angle (16.7° at 60 kt against 12° at 80 kt), not less. The
  summary's "a steeper or slower final ... takes the rotor past the model's limit" holds for steeper;
  for slower, the search's preference for 78-80 kt is acoustic and the time limit's.
- The vehicle file's drag area (1.2 m²) is, I understand, a placeholder; the table moves with it.
  FIDELITY's "Operational checks" has the model reading power low by up to a quarter of hover power
  at 63-95 kt in descents, so the real aircraft has more room. The limit stays strict regardless.

**Q-SAM.** The path angle that picks the spheres is the velocity's angle to the thrust direction
(THEORY 2.1), so decelerating at 1 kt/s reads as 3° more descent. Level deceleration at fly()'s
default 0.5 m/s² (0.97 kt/s) is a -2.9° condition; braking at 1.34 kt/s on a 12.2° path is a -16°
condition.

**What the database holds** (`condition_origin` per sphere, checked here). Measured descents reach
-10.7° near 80 kt, -7.5° near 88 kt, -6° near 100 kt, -8° near 57-67 kt, -3° at 123 kt and -2° at
140 kt; nothing is measured below 45 kt. Beyond the steepest measured angle each speed's
*level-flight* sphere is copied to -24°, so a steeper state blends toward level-flight noise.
Sphere-mean dBA by condition:

| Speed | Level | Loud descents (BVI) | Steepest measured |
| --- | --- | --- | --- |
| 65-75 kt | 90.3-92.1 | 93.0-93.4 at -4° and -8° | 91.1 at -7.6° |
| 75-85 kt | 89.6-90.3 | 92.4-94.4 at -3.4° to -8.4° | **90.1 at -10.7°** (91.2 at -9.2°) |
| 97-104 kt | 90.0-90.9 | 92.5-95.4 at -2.7° to -6° | 95.0 at -6° |
| 117-123 kt | 92.1-92.5 | 94.8 at -3° | 94.8 at -3° |
| 130-140 kt | 92.9-96.2 | 98.4 at -2.1° | 98.4 at -2.1° |

- Per unit of ground covered (level less 10 lg V), level flight is quietest near 100 kt, within
  0.5 dB from 80 to 105 kt, and 2.5-4 dB worse at 137-154 kt. The search's 92-102 kt intercept
  speeds agree. One intermediate speed, "100 kt", is enough.
- Shallow descents at 80-140 kt are 2-5 dB louder than level flight. This is the measured basis for
  holding altitude and then descending steeply.
- "12° at 78 kt" sits beside the one quiet steep sphere. For route C on the calm day, people-weighted:
  that sphere leads 37 % of the exposure, extended spheres carry 13 % and the synthesized hover 9 %.
  The warning's states are the braking, 352-401 s. Of the eight loudest blocks, four take more
  than half their exposure from the synthesized hover and about another 20 % from extended spheres.

## 4. Variations

Shared fit to the code, for all of them:

- They change the track only. Scoring is still a plain run of the track (`route_end_to_end` must still
  reproduce byte for byte), and no gain is added, so the windowed peak search's bound is untouched.
- A new coordinate is appended last and only when its option is given, as the arc radius is, so
  existing problems keep their coordinates and results. Its neutral value must reproduce today's
  route bit for bit, with a test pinning that.
- That also gives a paired measurement: add the option as a relaxation of finalist 1
  (`relaxations()`, against the control polish). A cold search cannot resolve tenths of a decibel
  with seeds 0.7-1.2 dB apart.
- Coarse choices should snap in `decode_route` (as allowed fixes do) or be searched one shape at a
  time under successive halving (as `by_sequence` does), with dead coordinates frozen.
- `rounded()`, `rounded_values`, `route_reencode`'s order, the report's design, and MANUAL need each
  new value.

### V1. Two-angle final: steep, then shallower through the braking

1. **Pilot.** "From the final approach fix, 12° at 75 kt, about 1,600 fpm. At 450 ft above the pad
   (0.6 nm), shallow to 6° and decelerate to arrive in a 50 ft hover." Cues: airspeed, vertical
   speed, altimeter or radar altimeter for the break, GPS distance as a cross-check. This is close to
   a normal visual approach's last part. Nothing beyond standard instruments, though a 12° upper
   segment has no visual glidepath aid (see the questions).
2. **Acoustic case.**
   - Energy: braking at 1.34 kt/s from 77 kt on a 12.2° path is 2,200 fpm-equivalent, over the
     1,700 fpm line, which is the second place route C spends its margin. On 6° it is 1,370: power
     stays positive.
   - Q-SAM: 6° plus 4° of deceleration is a -10° condition at 77 kt, beside the quiet sphere.
   - Geometry: this costs. With the same fix and final length, the upper segment runs up to 420 ft
     lower (77 m lower even at 14°). So alone it is about neutral in the model, perhaps slightly
     louder under the upper segment.
   - Its value appears with a sink-rate rule near the ground. A single-angle final under "1,000 fpm
     below 500 ft" is held to about 7° at 77 kt, in the loud angles; the study's 8.4-8.6° finalists
     are 0.7-2 dB louder than its 11-12° ones (different laterals, so a bracket only).
   - Weak point: the braking is where the database is extended, so the model cannot say much about
     the lower segment either way.
3. **Code.** One coordinate, the braking angle (or a problem constant, no coordinate). The break is
   tied to the braking point, which already exists as the `brake` fix, so there is no new geometry.
   - `route_procedure`: the brake fix's altitude and the last `speed` segment take the braking angle.
   - The final approach fix's altitude becomes hover + braking x tan(braking angle) + (final -
     braking) x tan(approach angle), in `decode_route` and in `route_coordinate_range` case 1. It
     now depends on the deceleration, so the re-encoding order needs care.
   - Prescreen: "deceleration fits" with the braking angle's cosine; the steady vortex-ring check at
     the braking angle. No new leg type.
4. **Guards.** Braking angle on whole degrees from {approach angle, 9, 6}, never steeper than the
   approach angle and at least 3° shallower when it differs. One break only. The break height is
   published to 50 ft with its distance.
5. **Rank 2.** About 0 dB alone (-0.2 to +0.3); 0.7-2 dB kept under a low-height sink rule. Small
   effort, low risk.

### V2. Decelerate level, then descend (a level segment before the final approach fix)

1. **Pilot.** "Cross the intercept fix at 3,200 ft and 100 kt. Slow to 75 kt in level flight. At the
   final approach fix, lower the collective and descend at 1,600 fpm, holding 75 kt." One thing
   changes at a time, and the aircraft is on speed and on altitude at the fix. Standard instruments.
2. **Acoustic case.**
   - Energy: level deceleration spends no margin. It removes route C's first binding stretch
     (rotor 114.9 % on the arc).
   - Cost: level deceleration at 0.97 kt/s is a -2.9° condition, 2-5 dB louder than level flight at
     100 kt, for 20-40 s at altitude. Halving the rate halves the angle and doubles the time.
   - The model currently rewards decelerating inside the steep descent (a -13° condition at
     99-78 kt), but nothing is measured there: it is a blend toward level-flight noise.
   - Net: -0.2 to +0.3 dB. The honest claim is flyability and a freed margin, not noise.
3. **Code.** Fewer coordinates, not more: the intercept fix's altitude is the final approach fix's
   (drop coordinate k+1), and the intercept speed stays. On a curved final, either the lead-in leg
   decelerates and the arc holds speed and altitude, or the arc only descends. Optionally a coarse
   deceleration choice on that leg (the fix legs already take `rate`). Prescreen: the deceleration
   distance fits the leg.
4. **Guards.** A leg changes speed or altitude, not both. A turning leg changes neither (or
   altitude only: a question below). Deceleration from {0.5, 1.0 kt/s}. At least 20 s level and
   steady before the final approach fix.
5. **Rank 3.** Small effort, low risk.

### V3. Late deceleration: cross the fix at its speed

1. **Pilot.** "Maintain 120 kt; cross WHISKEY at 100 kt." This is how published speed restrictions
   read. Today a leg's speed change starts as soon as the previous fix is passed. Cue: GPS distance
   to the fix (begin slowing 1 nm out).
2. **Acoustic case.** Only time: seconds saved are spent elsewhere. The front's slope near the limit
   is about 0.04 dB/s (62.37 dB at +66 s, 61.70 at +82 s). But the search chose to be slow early (99 kt
   for 190 s), because 100 kt is the quietest speed per distance, so there may be little to save.
   It would matter for variant A, where time binds. 0 to -0.4 dB.
3. **Code.** One new key on fix legs, `decelerate_within`, mirroring `descend_within` in `fly()`'s
   guidance: a small `procedure.cpp` change, documented in MANUAL. No coordinate: a problem switch,
   `limits.late_deceleration`. `route_time_bound` stays a bound (it uses the fastest speed so far).
   Prescreen: (V1² - V2²)/2a fits the leg. It must not coincide with a late descent on the same leg
   (the energy rule), so order them: decelerate, then descend.
4. **Guards.** Speed changes of at least 10 kt; the deceleration ends at least 10 s before the fix.
5. **Rank 4.** Small effort; medium risk of missed fix speeds (the failure mode `route.md` records
   for unguided speed segments).

### V4. Intermediate descents given as a rate at a speed

1. **Pilot.** "At 2 nm before the fix, descend at 1,500 fpm and 100 kt to 2,000 ft." No instrument
   shows path angle; pilots fly rate of descent at an airspeed.
2. **Acoustic case.** None of its own. It turns `late_descent`'s angle (0.9 of the limit) into
   something briefable, and shows the trade: 1,000 fpm at 100 kt is 5.7°, the loud BVI angle;
   1,500 fpm at 100 kt is 8.5°; staying out of the loud angles at 100 kt needs about 1,750 fpm,
   which is the zero-power line. Intermediate descents should therefore be few, or flown slower.
3. **Code.** No new leg: `descend_within` from the rate and the leg's speed in calm air. A coarse
   problem choice (`limits.descent_fpm` from {1,000, 1,500}) in place of 0.9 x limit. Publishing
   prints the rate, the speed and the start distance.
4. **Guards.** Rates in 100 fpm steps; one rate for all intermediate descents; at most one
   intermediate descent.
5. **Rank 5.** Small effort, low risk.

### V5. Decelerating final with speed gates

1. **Pilot.** "Cross the final approach fix at 100 kt; 80 kt by 1,500 ft; then as published." Gates
   on the altimeter are flyable; a continuous deceleration schedule on a fixed path is not without
   guidance.
2. **Acoustic case.** Saves time on the final, and Q-SAM lets a gentler path with deceleration
   stand for a steeper one (0.5 kt/s is 1.5°). But the energy rule charges for it exactly as it
   credits it, and 100 kt at -10° is unmeasured (steepest -6°, and loud there). 0 to -0.4 dB in the
   model, with little behind it.
3. **Code.** Already expressible: a gate fix on the final (`track_to` with `alt`, `to_speed`,
   `rate`). One coarse coordinate, the fix's speed excess over the approach speed from {0, 10,
   20 kt}; the gate at a fixed share of the final. `route_time_bound` unchanged.
4. **Guards.** One gate. On speed by 1,000 ft above the pad.
5. **Rank 6.** Small effort, high risk of chasing extended spheres.

### V6. Slower, steeper steady final (existing coordinates)

A 13-14° final at 60-65 kt is inside the overspeed limit (power 0.05-0.1 of hover) at about 1,500 fpm,
and is the classic steep approach. The search avoids it because the database has nothing steeper
than -8° at 57-67 kt, so it hears a blend toward level-flight noise, for longer. Whether the real
aircraft is quieter there is a question for data, not for the optimizer.

### V7 and V8. Not recommended

- **Constant shallow descent from the start.** A 3° descent at 100-140 kt is the measured loud
  condition (2-5 dB over level). Hold altitude, then descend steeply: the measured basis for what
  `late_descent` does. Keep only its useful half: no climbing after the first descent (section 5).
- **Shallow high, steep low.** It puts the BVI angles over the community at lower height, and the
  steep part where sink rate matters most. No energy or acoustic argument for it.

## 5. Global flyability constraints the optimizer lacks

Each is a `limits` key (or a decode rule); each is on by default only if you say so.

| Guard | What it stops (seen in the study) | Where it goes |
| --- | --- | --- |
| Monotonic descent | 1,970 ft, then back to 3,180 ft | decode: each altitude a fraction between the final approach fix's and the previous one's, so no candidate is wasted |
| Monotonic slowing | (not seen, but allowed) | decode, the same way for speeds |
| Minimum change | 140 to 137 kt; a 20 ft step | decode: under 10 kt or 200 ft is "hold" |
| One change per leg | turning, descending 10° and slowing together | decode or prescreen (V2) |
| At most N changes | 3-4 speed changes per finalist | shapes searched one at a time; or a margin on `speed_changes` |
| Minimum leg | fixes seconds apart | prescreen: chord over speed at least 30 s (or 1 nm) |
| Descent rate | 2,170 fpm; 1,670 fpm on final | `max_descent` exists and was not set in the brief |
| Sink below a height | 1,190 fpm at 500 ft | flown margin: the fastest sink among states below H; needs V1 to be affordable |
| Stabilized by a height | arc ending low | prescreen: final approach fix at least H above the pad, wings level T seconds before |
| Torque floor | a final at zero engine power | flown margin on `engine_power` over hover power (say 0.10); stricter than overspeed, so it only adds reserve, and the pilot can read it |
| Tolerance check | published routes sitting 0.6 % from the limit | at publishing, re-fly at ±5 kt and ±1° (or ±100 fpm); all must pass the checks; report the noise spread |
| Measured share | answers built on extended spheres | report each finalist's exposure share from extended and synthesized spheres (`--provenance_file` has it); optionally a limit |
| Whole-degree angles, as rates | 12.2°; 0.5° publishing step | `rounded()`: 1°, printed as fpm at the speed, with a height-at-distance table |
| Simplicity breaks ties | complexity bought for under the seeds' spread | finalists within 0.2 dB ranked by fewest changes |

Two structural suggestions:

- **The flight-card family as the base case.** No free fix (or one, lateral only), one altitude to the
  final approach fix, one speed reduction, one steep final, with V1: "Maintain 3,500 ft; slow to
  100 kt; at the fix descend 12° at 75 kt; at 450 ft shallow and decelerate." About five coordinates.
  Then add one freedom at a time and report **noise against complexity**, as the tool already
  reports noise against time. It can be approximated today with `fixes.count` 0 and the altitude
  range pinned.
- **Search on the publishing grid.** MADS can hold a coarsest mesh per variable (granular variables;
  Audet, Le Digabel and Tribes, unverified). Then what is found is what is published, and the
  publishing stage's failures at the nearest values go away.

Cheap measurements with today's code, before any of this is written:

1. `limits.overspeed_margin` at 0.1, 0.25, 0.5: the price of margin, and so the most V1 and V2 could
   return by freeing it.
2. `limits.max_descent_fpm` at 1,500 and 1,000: the cost of a descent-rate rule on a single-angle
   final, which is V1's case.
3. `fixes.count` 0 with the altitude range pinned at 3,500 ft: the cost of the flight-card family.

## 6. Questions for the SME

1. Is a sustained descent at about zero torque acceptable in a published S-76D procedure? If not,
   what floor (10 %? 15 %)? This sets the steepest final more than anything else.
2. What descent rates are acceptable: en route at altitude (1,500 fpm? 2,000?), on the final above
   500 ft (the best route flies 1,670 fpm), and below 500 ft (1,000? 800?)?
3. Is 12° flyable without guidance as "75 kt and 1,600 fpm" plus a height-at-distance check, or does
   anything over about 9° need a visual glidepath aid or a sight-picture brief? Should the angle limit
   for an unguided procedure be lower than the brief's 14°?
4. Is a two-angle final acceptable if the break is at a stated height (450 ft above the pad) and
   distance (0.6 nm), with the deceleration starting there?
5. May a turning leg (the RF arc) also descend? Also decelerate? Or is "one change at a time" the rule?
6. Confirm: a procedure never climbs after its first descent, and never speeds up after its first
   slowing.
7. How many instructions can a procedure have? Proposed: at most two speed reductions and one
   intermediate altitude before the final approach fix, changes of at least 10 kt and 200 ft.
8. Is 1.3-1.5 kt/s to a hover from 900 ft on a steep path acceptable, or should the braking be
   gentler (1 kt/s) and start lower?
9. Is the measured S-76D run at 79.9 kt and -10.7° (sphere 27, 90.1 dBA mean, against 91.2 at -9.2°
   and 94.4 at -8.4°) representative, or a favorable run the optimizer should not lean on? It leads
   37 % of the best route's exposure.
10. Is a 13-14° final at 60-65 kt something you would expect to be quiet on the S-76D? The database
    cannot say (nothing steeper than -8° there), and the model avoids it.
11. Is level deceleration at 0.5 kt/s at 3,000 ft acceptable acoustically (a -1.5° condition for
    40 s), or would you rather decelerate inside the descent and keep margin by flying it shallower?
12. Should published routes be required to pass the flight checks at ±5 kt and ±1° (or ±100 fpm) of
    pilot scatter?
13. Should the S-76D's drag area (1.2 m²) be settled before the overspeed line is used as a published
    sink-rate rule? The 1,700 fpm figure moves with it.

## 7. Outside knowledge used (from memory, unverified)

- HAI's Fly Neighborly guidance: stay high, avoid shallow descents at moderate speed, approach steeper
  than normal; type-specific airspeed and rate-of-descent combinations.
- Schmitz, Gopalan and Sim, flight-path management to reduce BVI noise (J. Aircraft, about 2002):
  deceleration and descent angle as equivalent controls of the rotor's inflow; the basis of Q-SAM as
  THEORY 2.1 cites it.
- Jacobs and co-workers, S-76 noise abatement approach flight tests (AHS Forum, about 1997): segmented
  and decelerating approaches that needed guidance to fly repeatably.
- The 2017 and 2019 NASA/FAA/Army noise abatement flight tests (Watts, Greenwood, Pascioni, Stephenson
  and co-workers): the source of these spheres.
- Stabilized-approach practice for helicopters (FAA Helicopter Flying Handbook; USHST material): sink
  limits near the ground of the order of 500-1,000 fpm. The exact figures are for the SME.
- Audet, Le Digabel and Tribes, MADS with granular and discrete variables (SIAM J. Optim., about 2019).
