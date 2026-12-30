# NICEOPS fidelity

How far each part of NICEOPS can be trusted, and the evidence for it. The equations are in
[THEORY.md](THEORY.md), how to run each option is in the [manual](MANUAL.md), and changes that
moved results are in [HISTORY.md](HISTORY.md).

## What is measured here

This page keeps three kinds of evidence apart:

- **Regression agreement.** A run reproduces a stored reference. Passing a golden comparison
  establishes stable behavior. It does not establish physical accuracy.
- **Numerical accuracy against a reference solver.** A model is set against an exact solution,
  or against a full-wave parabolic equation (PE). A PE reference is not a measurement.
- **Accuracy against measurements.** Predictions are scored against the 2017 Noise Abatement
  flight test ([Data sets](#data-sets)), the 2019 test at Coyle Field ([The S-76D at Coyle
  Field](#the-s-76d-at-coyle-field-2019)), the hexacopter's 2023 hovers ([Rotor tones of a
  hovering hexacopter](#rotor-tones-of-a-hovering-hexacopter-mid-state-2023)), and one urban case
  against a published measurement
  ([NLR Drone DigiCity](#a-loudspeaker-among-buildings-nlr-drone-digicity)).

The historical grazing-incidence reports in `reports/` record successive hypotheses and
rescorings; read each in the light of its latest addendum.

Each measured result appears once, here, with the aircraft, database, data set and metric it
was measured on. Unless a row says otherwise, levels are in dB, errors are predicted minus
measured (or model minus reference), and LAmax is fast-weighted.

## Regression

- **Trajectory state.** `golden/state_197421.csv` comes from the D original. The C++ port
  matched it to 1e-9 relative (about 1e-14 in fact, a few ULPs of compiler round-off). No
  propagation change touches it.
- **The demo footprint.** `golden/197421_LAE.csv` comes from the C++ build, because it departs
  from D on purpose (see [HISTORY](HISTORY.md#departures-from-d)). The port agreed with D on the
  demo case before those departures.
- **The other goldens** (the LAmax, NA and TA metrics, and the stratified, terrain and urban
  runs) come from the C++ build. The metric goldens were checked against a brute-force
  detector run on a 5e-5 s reception-time grid built from the run's state and level histories.
  It agrees with them to 1e-4 dB; the same detector in emission time is up to 0.018 dB off. On
  that case NA64 counts three cells fewer than the instantaneous peak would.
- **`self_test`** checks every sphere of the demo database against its own stored dBA and EAA
  at 1e-9.
- **The windowed peak search is exact.** For each model, a `*_windowed_is_exact` test checks
  that skipping states changes nothing against marching every state.
- **Physics ported from panam is pinned to it:** ISO 9613-1 absorption, the ground effect,
  the A-weighting and EPNL. EPNL agrees with panam to 1e-6 dB (the cases are listed in
  [internals/testing.md](internals/testing.md#epnl-and-band-frames)). The plate receiver's exact
  form matches panam's board level to 1e-6 dB. The C weighting matches IEC 61672-1 Table 3 within its 0.1 dB
  rounding from 10 Hz to 20 kHz.

The goldens, how each is made and the tests that guard them are listed in
[internals/testing.md](internals/testing.md#golden-files).

## Numerical verification

### Parabolic equation against exact solutions

The PE (split-step Padé, [THEORY §9.1](THEORY.md#91-the-wide-angle-parabolic-equation)) is
checked against exact solutions:

| Case | Agreement |
| --- | --- |
| Two rays over rigid ground | within 0.3 dB |
| Weyl–van der Pol field over grass | within 0.5 dB |
| Residue series in an upward-refraction shadow, rigid ground | within 0.02 dB at 250, 500 and 1000 Hz, down to 47 dB below free field |
| Benchmark case 1: direct and image rays over the benchmark's ground | within 0.2 dB at 10 Hz from 50 m (0.29 dB at 25 m, inside a wavelength of the source), and 0.08 dB at 100 Hz and 1 kHz from 20 m, to 1 km |
| Benchmark case 2: normal-mode series, downward refraction | within 0.06 dB at 100 Hz to 1 km and at 1 kHz to 500 m, 0.2 dB at 10 Hz |
| Benchmark case 3: residue series, upward refraction, impedance ground | within 0.03 dB at 100 Hz and 1 kHz, to 60 dB below free field |

The shadow rows matter most for judging the ray models. Their profiles have k² linear in
height, and the field in the shadow is then exactly a sum of creeping waves. Doubling the grid
resolution moves no shadow onset, and no level past 100 m, by more than 0.7 dB.

**Range step.** Between 2 and 32 wavelengths per step the result moves by less than 0.001 dB,
60 dB into a shadow.

**Starter and grid order.** Against the exact two-ray field over soft ground at 1 kHz, from a
100 m source (rms error):

| Elevation | Gaussian starter, second order, 20 points per wavelength | self-starter, fourth order, 10 points | self-starter, fourth order, 20 points |
| --- | --- | --- | --- |
| 0–20° | 0.01–0.02 dB | 0.005 | 0.005 |
| 20–30° | 0.14 | 0.006 | 0.003 |
| 30–35° | 0.59 | 0.01 | 0.002 |
| 35–40° | 0.61 | 0.02 | 0.004 |
| 40–50° | 1.75 | 0.01–0.07 | 0.001–0.007 |

Grid convergence on `atmospheres/example_windy.csv` out to 1.5 km, 250 Hz – 2 kHz, against an
80-point run (rms, worst in parentheses):

| | 20 points | 10 points | 6 points |
| --- | --- | --- | --- |
| second order throughout | 0.02–0.04 dB (0.14) | 0.06–0.19 (0.64) | |
| derivative fourth order, ground and interpolation second | 0.01–0.02 (0.06) | 0.05–0.09 (0.29) | |
| fourth order throughout | under 0.0005 (0.001) | 0.001–0.002 (0.011) | 0.004–0.01 (0.08) |

The Gaussian starter, normalized with the wavenumber at the ground, puts a source aloft in a
refracting or windy column at the wrong strength: 0.11–0.15 dB high against the exact residue
series for a 100 m source where the sound speed is 3% lower than at the ground, and 0.10 dB on
`example_windy.csv`. The self-starter is within 0.04 dB.

**The Crank–Nicolson check.** `--scheme cn` (Crank–Nicolson on the Padé(1,1) equation) is kept
as an independent march. Through `example_windy.csv` from a 100 m source to 1.5 km,
125 Hz – 2 kHz, it differs from the split-step by 0.03–0.12 dB rms with the same starter and
grid order. Against the exact field in still air it is Crank–Nicolson that is off: 0.7 dB rms at
25–30° and 2.1 dB at 30–35°, at 1 kHz. Its own vertical grid was checked against a 30 × 30
points-per-wavelength Crank–Nicolson reference: 10 points per wavelength in height is within
about 0.1 dB rms for a receiver near the ground, but 0.47 dB rms (2.2 dB at worst) for one
1.2 m up at 1 kHz; 20 points brings that to 0.09 dB. Rerunning the stored shadow-calibration
cases at 20 points moved the PE by 0.16–0.39 dB rms (1.1 dB at worst) and left the calibration's
edge error against it unchanged.

**Limit.** In still air the PE's deep shadow, 40–80 dB down, is not physical: with no
turbulence nothing scatters energy into it ([Known limitations](#known-limitations)).

### The Attenborough et al. benchmark

The four cases of Attenborough et al. (JASA 97, 173 (1995)), run by `niceops_benchmark` to
200 m and to 10 km, set beside the paper's FFP and PE curves:

- All four cases agree with the paper in every panel.
- Where there is an exact solution, the PE is within 0.3 dB of it past 20 m on every 200 m
  panel.
- On the 10 km panels it is within 0.3 dB for case 1. For case 3 it is within 0.1 dB, or
  0.5 dB at 10 Hz, where the linear profile and the exact solution's profile part company
  within a few Airy lengths of the ground.
- Case 2 at 10 km depends on where the profile is cut off, as the paper says. The PE with the
  linear profile stopped at 1000 m matches the paper's curves in form, not null for null.
- Case 4 (a duct) has no exact solution. The PE reproduces the paper's curve feature for
  feature, down to the 100 Hz humps at 2.5–3.2 km and 4.3–4.7 km.

The benchmark's printed upward-refraction residue series (its eq. 11) has the ground condition
wrong, and case 2's exact solution carries steep returning rays no PE can. Both are described in
[THEORY §9.2](THEORY.md#92-analytic-reference-solutions).

### Refraction models against the PE

`niceops_pe_compare` runs one path through straight rays, `--refraction linear`,
`--refraction stratified` and the PE. Absorption and turbulence are left out of all four.

**Shadow onset.** Through `example_windy.csv` with a 1.2 m receiver, upwind, the range at which
each model falls 10 dB below free field and stays there:

| source | band | straight | linear | stratified | PE |
| --- | --- | --- | --- | --- | --- |
| 100 m | 125 Hz | never | 1.9 km | 1.2 km | 1.3 km |
| | 250 Hz | never | 1.4 km | 0.53 km | 1.07 km |
| | 500 Hz | never | 1.3 km | 0.53 km | 0.91 km |
| | 1 kHz | never | 1.4 km | 0.53 km | 0.84 km |
| 30 m | 125 Hz | never | 0.91 km | 0.72 km | 0.65 km |
| | 250 Hz | never | 0.46 km | 0.38 km | 0.50 km |
| | 500 Hz | 1.2 km | 0.42 km | 0.19 km | 0.38 km |
| | 1 kHz | never | 0.50 km | 0.23 km | 0.34 km |

**Downwind**, the rms difference from the PE beyond 400 m, 100 m source:

| band | straight | linear | stratified |
| --- | --- | --- | --- |
| 125 Hz | 2.8 dB | 4.0 dB | 0.9 dB |
| 250 Hz | 7.1 dB | 7.6 dB | 0.4 dB |
| 500 Hz | 3.1 dB | 0.9 dB | 0.9 dB |
| 1 kHz | 8.1 dB | 7.2 dB | 2.1 dB |

Downwind and in the lit region, `stratified` is right and the others are not. Upwind, the PE's
shadow begins between the two ray models' predictions, moving toward `stratified` as the
frequency rises: `stratified` starts the shadow too early and `linear` too late, by similar
amounts. The per-band boundary law of the shadow transition is the treatment
([Shadow-transition calibration](#shadow-transition-calibration)).

**The layered boundary.** A log-law wind is zero at the ground, so upwind the layered
model's limiting ray is fixed by the sound speeds at the source and the ground alone. For a
100 m source in `example_windy.csv`, the layered upwind shadow begins 535 m out for a
microphone 1.2 m up, where the linear fit puts it past 1.6 km (516 m and 1.40 km for a
microphone on the ground).

**Surface ducts.** Without the bounced rays of a duct, `stratified` was 8–24 dB under the PE
past 4,000 ft on day 286's profiles for 100–330 ft sources, and up to 54 dB under it at single
ranges. With them, the energy mean over 50 Hz – 2 kHz against the PE, per range bin, for a flush
receiver and a 100 ft source (the value without bounced rays in parentheses):

| day 286 profile | 1,000–4,000 ft | 4,000–8,000 ft | 8,000–13,000 ft |
| --- | --- | --- | --- |
| run 286264 | +0.4 | −1.1 (−12.2) | −0.5 (−24.3) |
| run 286270 | 0.0 | +0.8 (−7.2) | −2.5 (−8.1) |
| run 286276 | −0.7 | −1.5 (−10.7) | −1.1 (−9.2) |
| run 286282 | +4.4 | +0.2 | −3.1 (−17.1) |

Downwind on `example_windy.csv` and a log law, at 100 ft, the far third of a 10,000 ft path
comes within 1 dB of the PE (4.0–6.5 dB under it without bounced rays). Upwind, the linear lapse
and the day-284 profiles do not change.

**Arrivals missed at caustics.** Against a 2048-sample reference (12 bearings × 8 source heights
from 5 to 300 m × 2 receiver heights × 120 ranges from 50 m to 10 km), the share of pairs more
than 1 dB out:

| launch samples | `example_inversion.csv` | `example_windy.csv` |
| --- | --- | --- |
| fixed 32 | 11.3% | 1.05% |
| fixed 128 | 2.6% | 0.27% |
| fixed 512 | 0.47% | 0.07% |
| 32 + 8 per hop, capped at 512 (used) | 2.9% | 0.01% |

On a footprint: the demo track in `example_inversion.csv`, 143 nodes, against 8,192 samples. 1.2 m
microphones are 0.33 dB rms off, 2.1 dB at most, 5 nodes over 1 dB; flush ones 0.41 dB rms, 3.5 dB
at most, 3 nodes. The errors are 27–47 dB under the footprint's maximum. In `example_windy.csv` they
are under 0.001 dB. Refining sampled extrema gave 0.19–0.28 dB at 1.2 m and nothing for flush
microphones, so the sampling stands.

Scaling the sample count with the hops costs 4–8% of a stratified run.

**Geometry checks.** On a linear profile `stratified` reproduces the linear model's closed
forms, the shadow boundary included. On layered profiles its rays match numerically traced ones
to a micrometer. Uniform air gives the straight-ray result to 1e-9 for every receiver.

**A calm floor.** A profile with calm, isothermal air in its lowest centimeters leaves a flat
layer at the fastest height, along which plain ray theory pushes the boundary out without limit.
For a 30 m source upwind on a 7 kt log law at 10 kHz, the boundary:

| calm floor | none | 1 mm | 0.1 ft | 1 ft | 1 m |
| --- | --- | --- | --- | --- | --- |
| plain ray theory | 186 m | 893 m | 21.8 km | 216 km | 707 km |
| NICEOPS (travel capped at 1.5 k h²) | 186 m | 186 m | 187 m | 233 m | 544 m |

At 100 Hz the same source's boundary is 215 m (198 m under a 1 mm floor). The cap's margin over
ray theory's (4/3) k h² is what a floor can still add: with a cap of 2 k h², a 0.1 ft floor
moved the demo grid's flush microphones by up to 0.26 dB, and by 0.67 dB with the top band at
200 Hz; at 1.5 k h² it is 0.12 and 0.19 dB. The cap's phase region is integrated past the path's
ends. Cut off at the ends instead, a 1.5 m source over a 1.2 m microphone under a plain lapse had
its boundary brought in from 789 m to 34 m at 10 kHz.

Checks of the cap:

- On the demo grid, `example_windy.csv` with a 0.1 ft calm floor against the same profile
  without it: flush microphones differ by 0.12 dB at most (up to 39 dB with plain ray theory),
  and 1.2 m microphones by 0.05 dB.
- Over a sweep of log laws without a floor (headwinds of −1 to 3.6 m/s against the lapse,
  sources from 1.5 to 100 m, top bands from 200 Hz to 10 kHz) the rays are those of plain ray
  theory, except a few interior speed maxima under a light tailwind, which move by under
  1e-7 dB.
- Five cells of the `stratified_windy_point` golden move by up to 4e-6 dB, where the lowest
  layer of `example_windy.csv` is within 1e-4 m/s of flat near crosswind.

The measured-data checks are in [Refraction against flight data](#refraction-against-flight-data).

**Linear refraction on the demo track.** `example_windy.csv` is illustrative, not a measurement
(a neutral log-law westerly, 5.2 m/s at 10 m, over the ISA lapse). On the S-76D demo track with
the B407 database and `--frame_bearing 210`, `--refraction linear` against `--refraction none`
on the same profile:

| | mean | upwind half | downwind half | worst cell |
| --- | --- | --- | --- | --- |
| no ground effect | −0.77 dB | −1.51 dB | −0.04 dB | −7.85 dB |
| `--ground_effect` | −0.56 dB | −0.80 dB | −0.32 dB | −3.81 dB |

Most of the upwind loss comes from the low states near the end of the approach. From 10 m up,
the shadow begins about a kilometer upwind.

**The creeping-wave rate.** The shadow's decay rate (the least attenuated creeping-wave mode
over the ground's impedance) is held to the slope of the exact residue series deep in the
shadow to 0.3%.

### Shadow-transition calibration

The shadow transition replaces ray theory within a few diffraction lengths of a shadow
boundary ([THEORY §8.1](THEORY.md#81-linear-sound-speed-profile-circular-rays)). The evidence
behind its design and constants:

- **Ray theory near the boundary.** Its ground term at the grazing geometry was 10–25 dB low
  over grass and about 5 dB high over rigid ground there.
- **The table's reference source height.** V collapses over source height to within about
  1 dB, for sources from 5ℓ to 100ℓ (ℓ the Airy length), from ξ = −1.5 on.
- **On a linear lapse**, where the ray geometry is right, the boundary field takes the
  shadow-edge error against the PE from 5–20 dB to 0.1–1.0 dB (−0.018 /s, sources 30 and 100 m,
  125 Hz – 2 kHz).
- **On log laws** it needs the per-band boundary too. Over the stretch where the PE falls from
  −3 to −25 dB, the error against it (rms):

  | log-law winds, 16 cases, 1.2 m receiver | 125 Hz | 250 Hz | 500 Hz | 1 kHz | 2 kHz | pooled |
  | --- | --- | --- | --- | --- | --- | --- |
  | layered boundary, no transition | 7.1 | 22.6 | 34.6 | 37.4 | 39.3 | 30.7 |
  | boundary field and per-band boundary | 6.0 | 5.2 | 5.7 | 4.7 | 8.4 | 6.1 |

  Scaled by the layered boundary alone, the field falls 10–20 dB too fast at 125–250 Hz and the
  pooled error is 19.5 dB. The lapse control stays at 0.4–0.5 dB.
- **The boundary law's constant, 0.363**, was fitted on twelve log laws (u* 0.2–0.6 m/s,
  z₀ 0.01–0.1 m, sources 30 and 100 m, 125 Hz – 2 kHz) and checked on `example_windy.csv`, held
  out: 6.8 dB rms over the shadow edge against the PE, against 18.9 dB at the layered boundary.
  On the demo grid with a point receiver, `stratified` then averages 3.3 dB below `linear`
  (5th percentile −13.2 dB), against 6.1 dB (−19) with the layered boundary.
- **For a receiver on the ground** (3 mm up), over 16 log-law cases, the shadow-edge error is
  7.1 dB rms, against 10.0 for `linear`. By band, 125 Hz is the worst (10.2 dB) and 500 Hz the
  best (4.4). The constant that suits both heights together is 0.39, only 0.1 dB better.
- **Flush microphones take 0.75.** Fitted per case against the PE, a flush microphone's best
  boundary lies about 0.9 diffraction lengths (at the fit's curvature) past the layered one on
  the day-284 profiles, and 1.2 on flush log laws, where 0.363 put it at 1.7–2.7. 0.75 lies
  between the flush log laws' own optimum, 0.47, and day 284's, 0.94. A 1.2 m microphone keeps
  0.363 (0.387 when refitted with the day-284 profiles added).
- **Where the fit casts no shadow**, the fallback multiples 1.60 (flush) and 1.90 (1.2 m) times
  (f / 1 kHz)^−0.08 are the per-band optima pooled over the calibration set.
- **The refitted law against the PE** (shadow-edge rms, dB):

  | | before the flush refit | current law |
  | --- | --- | --- |
  | day-284 profiles, 18 cases (sources 50, 120, 250 m), flush | 12.9 | 8.1 |
  | log laws, 16 cases, 1.2 m | 6.2 | 6.0 |
  | log laws, 16 cases, flush | 7.3 | 7.6 |

  The best boundary chosen per case reaches 2.7 dB pooled. Every smooth law tried sits at about
  6–9 dB: the optimum is sharp where the shadow wall is steep, at high frequency.
- **The hand-over to the linear fit at 0.9 of the layered boundary.** The layered ray focuses
  short of its boundary into a spike of up to +10 dB the PE does not show. Taking the linear
  fit's ray from 0.9 on gives 0.6 dB rms against the PE over the last half of the way to the
  boundary on the day-284 profiles, and 1.7 dB on log laws (1.4 and 3.3 dB handing over at the
  boundary itself). Returning to the layered shadow ray past the fit's boundary stepped by 2 dB
  on a log law and 10 dB on day 284.
- **Cramped bands.** For a 30–50 ft source under a weak upwind gradient, every band to 500 Hz
  has its boundary within two diffraction lengths of the source. The table alone put the whole
  path 2–5 dB under the PE. The choice is between the ray model up to the boundary, blended to the
  table past it, and the residue series at the source's own height. rms against the PE, the ray
  model → the series, over grass (variable porosity 200), sources at 5–30 m,
  flush and 1.2 m microphones, 300–1,200 m out, where the PE is within 20 dB of straight rays:

  | upwind | 63–125 Hz | 250–500 Hz | 1–2 kHz |
  | --- | --- | --- | --- |
  | linear gradient, −0.02 /s | 1.8 → 0.1 | 2.8 → 0.7 | 2.8 → 0.5 |
  | log law, 4 kt | 6.9 → 6.2 | 6.4 → 6.4 | 5.6 → 5.6 |
  | log law, 10 kt | 5.5 → 5.2 | 4.5 → 4.4 | 5.2 → 5.2 |
  | six day-284 profiles, sources 20 and 60 ft | 6.0 → 5.6 | 3.5 → 3.5 | 4.3 → 4.3 |

  Flights say otherwise where the profile is a log law. SEL rms, plate microphones, everything else
  the same, change with the 95% interval over runs:

  | | mic-runs | ray model | series | change |
  | --- | --- | --- | --- | --- |
  | R44 approaches, measured profiles | 585 | 1.50 dB | 1.57 | +0.07 [+0.04, +0.11] |
  | the same, 0–5° | 45 | 3.35 | 3.72 | +0.37 |
  | day 284, `--wind` | 729 | 1.64 | 1.65 | +0.01 [0.00, +0.03] |
  | the same, 5–10° | 71 | 2.69 | 2.78 | +0.09 |
  | day 284, measured profiles, nose on the heading | 729 | 1.55 | 1.56 | +0.002 |
  | R44 approaches, `--refraction linear` | 585 | 1.39 | 1.39 | 0.00 |
  | day 284, `--refraction linear` | 729 | 2.01 | 2.00 | −0.005 [−0.009, −0.001] |

  So the series is taken only as far as a path sees one gradient: the PE table's first row, and
  every path of `--refraction linear`. The log laws and day 284 keep the ray model.
- **The day-286 PE matrix**, all five source heights (100–1,640 ft), flush and 1.2 m, past
  1,000 ft, `stratified` against the PE, dB rms:

  | | 50–160 Hz | 200–630 Hz | 800–2,000 Hz |
  | --- | --- | --- | --- |
  | current, last profile of each run | 4.0 | 5.0 | 4.8 |
  | current, the runs' two earlier profiles | 4.6 | 4.8 | 5.0 |
  | with no limit on a tube's defocusing, last profile | 4.2 | 5.1 | 4.8 |
  | the same, two earlier profiles | 4.7 | 4.9 | 5.0 |
  | with that and the ground term at grazing in every shadow, last profile | 4.8 | 7.5 | 9.2 |

  The last row is how a source in the fastest air of its path (330 and 660 ft here, past about
  7,000 ft) used to be taken: a ground term in its grazing null, 32–42 dB under the PE in the
  mean over those points.
- **The limit on a tube's defocusing.** On 16 measured profiles picked because rays there spread
  without limit (sources 100–300 ft up, flush microphones to 8,000 ft, 63–1,000 Hz), `stratified`
  minus the PE, rms / mean dB, by the limit:

  | | none | 15 dB | 10 dB | 6 dB |
  | --- | --- | --- | --- | --- |
  | the 3,719 points it moves | 12.4 / −8.0 | 10.3 / −5.6 | 8.9 / −2.0 | 8.9 / +1.9 |
  | every point within 20 dB of straight rays | 9.5 | 7.7 | 6.2 | 5.6 |

  On the day-286 matrix 6 dB is worse than 10 above 200 Hz, by 0.15–0.2 dB. The limit moves no
  flight score of the B407's two days or the R44's and R66's approaches: at most 0.05 dB at a
  microphone.
- **Noise in a sounding's lowest meters.** A level 0.3–3 m up, 0.05–1 m/s faster than the ground,
  over an upwind shear; sources at 10 and 40 m, 63 Hz – 4 kHz, to 1.5 km. rms against the PE
  where it is within 25 dB of straight rays, by the vertical phase the limiting ray gathers under
  that level at 1 kHz:

  | | flush, under 1 rad | flush, over | 1.2 m, under | 1.2 m, over |
  | --- | --- | --- | --- | --- |
  | no ground-grazing boundary | 8.0 | 10.8 | 13.9 | 11.6 |
  | boundary kept (the rule under 1 rad) | 6.5 | 7.1 | 6.7 | 8.7 |
  | profile's tangent carried down from the level | 6.8 | 8.2 | 7.7 | 8.9 |

  No case of the day-284 and day-286 matrices has a level that thin, so none moves. Keeping the
  boundary under every faster level instead costs the day-286 matrix 0.2, 0.4 and 0.6 dB by band
  group.
- **The linear fit's 1 m nodes.** Against 0.1 m nodes on `example_windy.csv`, the demo footprint
  moves by at most 0.02 dB rms and 0.11 dB, `linear` and `stratified`, flush and 1.2 m. A hover
  at 10–100 ft over 88 microphones moves by 0.05–0.25 dB rms (`linear`) and 0.03–0.12 dB
  (`stratified`), most, 1.3 dB, 800 ft upwind of a 33 ft hover.
- **Plates.** The plate over bare ground, K, varies by under 0.1 dB from 0.5° to 10° of
  elevation near grazing. It is about 0 dB up to 1 kHz, +0.9 dB at 2 kHz, +2.6 at 4 kHz and +7
  at 8 kHz, and varies with azimuth by ±1 to ±2.5 dB.

**Caveat.** The PE band levels the constants were fitted against used an older band quadrature
that read 0.16–0.47 dB rms off the true band mean downwind (bias +0.1 to +0.35 dB) and 0.4–1.5
upwind. The constants stand within their tolerances, but anything fitted to PE band levels
should be rescored against fresh PE runs.

### Resolved shadow against the PE

`--shadow_model resolved` ([THEORY §8.3](THEORY.md#83-the-resolved-shadow)) was scored against
the PE before any flight data. The score is the rms of model minus PE over ranges of 300 ft and
beyond where the PE is within 20 dB of straight rays, per case and band, pooled. Bands are
125–4000 Hz, ranges to 4000 ft, ground variable porosity 200, with flush (3 mm) and 1.2 m
point receivers.

- **The synthetic set** (308 cases, generated and frozen before any variant was scored): linear
  lapses of −0.01 to −0.06 /s; neutral log laws through a 46 ft value of 2–12 kt, extrapolated
  below 46 ft; the same with +6 kt of shear from 46 to 200 ft; upwind, downwind and crosswind;
  sources of 5–200 ft.
- **The measured set** (194 cases, held out): R44 runs 229354, 229355, 229363, 229369 and
  229372 toward 140° (sources 5–80 ft); all 16 day-284 profiles toward their 46 ft upwind
  bearing (20–200 ft); and the calibration cases (`example_windy.csv` and three synthetic log
  laws, 30 and 100 m).

| class (case-bands) | legacy | resolved (series) | resolved (straight) |
| --- | --- | --- | --- |
| linear lapse (336) | 1.39 / +0.30 | 1.39 / +0.30 | 2.97 / +1.23 |
| log law, upwind (322) | 4.77 / −1.75 | 3.70 / +0.74 | 4.13 / +1.03 |
| log law + shear, upwind (167) | 6.73 / −2.71 | 4.24 / −0.20 | 4.82 / +0.16 |
| log law, crosswind (= adiabatic lapse) (336) | 0.73 / +0.04 | 0.73 / +0.04 | 2.66 / +1.18 |
| downwind (504) | unchanged | unchanged | unchanged |
| **synthetic, pooled (1833)** | **3.73 / −0.25** | **3.13 / +0.42** | 3.73 / +0.99 |
| R44 day 229 (300) | 6.58 / −2.81 | 5.19 / −0.47 | 5.70 / +0.28 |
| B407 day 284 (748) | 5.62 / −2.40 | 5.12 / +0.06 | 5.13 / +0.11 |
| calibration cases (96) | 4.28 / −1.93 | 3.02 / −0.18 | 3.02 / −0.17 |
| **measured, pooled (1144)** | **5.79 / −2.47** | **4.99 / −0.10** | 5.15 / +0.13 |

(rms / mean of model minus PE, dB.) Resampling whole profiles, the change in pooled rms is
−0.59 dB [−1.06, −0.13] on the synthetic set and −0.80 [−1.17, −0.41] on the measured one. On a
linear lapse the two models are one, and the crosswind cases are one.

- **R44 run 229355**, 20 ft source, flush receiver, 1 kHz, at 1000, 1250 and 1500 ft: the PE
  gives −13.6, −17.3 and −20.1 dB; legacy −18.6, −28.2 and −28.9; resolved −14.2, −18.0 and
  −21.7. There the layered boundary is at 446 ft and the fit's at 1306 ft, and the PE's onset
  follows the fit's.
- **A linear −0.02 /s lapse**, 20 ft source, flush: either is within 0.3 dB of the PE from
  800 to 2000 ft at 500 Hz and 1 kHz.
- **Decay from the resolved profile's tangent** (kept as `niceops_pe_compare --tangent_decay`)
  is worse on every upwind class: log law upwind 3.93 → 5.35 dB rms, log law with shear
  4.50 → 5.64, with the ray's cramped ground term.
- **Legacy with no fit shadow.** On day-284 run 200, 200 ft source, the legacy fallback
  boundary gave −27 dB at 2500 ft and 1 kHz, where the PE gives −5.6.
- **Where it is worse.** 58 of the 194 measured cases and 10 of the 308 synthetic ones worsen by
  more than 0.5 dB rms. Almost all are strong winds with a 1.2 m receiver: day 284's 20 ft
  sources go from 1.6–2.1 to 3.7–5.3 dB, and the 12 kt log laws worsen by up to 2.5 dB. There
  the resolved boundary lands 1–2 diffraction lengths too far out.
- **Beyond 4000 ft** (two day-284 profiles, 300 and 500 ft sources, to 8000 ft, flush): where
  the fit casts no shadow (run 200) the PE stays near straight rays and resolved is much closer
  (rms 19.5 → 13.8 and 14.0 → 7.9). In a true upwind shadow (run 205) resolved is 1.6 dB loud
  on average (rms 2.0 → 3.9 and 2.7 → 4.1).
- **Deep in shadows** (PE more than 20 dB under straight rays) neither model is right: the floor
  holds both 25–35 dB above a still-air PE.
- **`--shadow_phase` sensitivity:** 0.5 gives 5.05 dB on the measured set (day 284: 5.13); 2
  gives 5.28.

The flight-data scores are in [Refraction against flight data](#refraction-against-flight-data).

### Micro-shadows and skip zones

Under day 286's last profile (run 286288) the air toward 270° is fastest at the ground, because
the log-law headwind assumed below the LIDAR's 46 ft gate takes 0.2 m/s off in the lowest foot,
and an inversion near 330 ft makes an elevated duct above it. A 100 ft source's returning rays
turn up again 1–20 ft above the ground and reach neither a flush nor a 1.2 m microphone. At
8,000–13,000 ft those microphones stay on the shadow's floor, 11–21 dB under the PE. The PE
tunnels through the layer: flattening it moves the PE by under 1 dB to 250 Hz and about 6 dB at
1 kHz. Short of the duct's return, about 12,000 ft out, lies a skip zone no ray reaches, which
the PE fills from the caustic 1–2 kft early. Near a tunneled family's caustic, leaving the pair
of rays to the +10 dB focusing cap put the return 5–12 dB over the PE at 250 Hz – 2 kHz.

Three opt-in treatments against the PE (100 ft source, flush, 2,000–13,000 ft; `stratified`
minus PE, mean / rms dB):

| Day-286 PE matrix (five profiles) | 50–160 Hz | 200–630 Hz | 800–2,000 Hz |
| --- | --- | --- | --- |
| neither | −5.4 / 9.8 | −6.1 / 11.1 | −3.6 / 9.9 |
| `--tunneling` | −3.4 / 7.3 | −3.8 / 8.5 | −1.4 / 7.3 |
| `--skip_fill` | −4.5 / 8.9 | −5.6 / 10.5 | −2.7 / 9.2 |
| both | −1.7 / 5.1 | −2.3 / 6.5 | +0.3 / 6.7 |

Against measured day-286 frames where `stratified` predicts at least 10 dB under straight rays
(1.4% of frame-bands to 2 kHz; sources under 300 ft, 0.4–2° elevation, 4–9 kft), energy-mean
predicted minus measured, dB:

| | straight | `stratified` | `--tunneling` | `--skip_fill` | both | PE table (5 runs) |
| --- | --- | --- | --- | --- | --- | --- |
| 25 runs, 50–160 Hz | +3.8 | −10.5 | −7.3 | −3.6 | −2.1 | |
| 25 runs, 200–630 Hz | −0.1 | −15.5 | −10.7 | −7.2 | −5.0 | |
| 25 runs, 800–2,000 Hz | −7.6 | −20.6 | −20.6 | −20.7 | −18.9 | |
| 5 runs, sources under 150 ft at 3–6 kft, 50–630 Hz | +1.0 to +1.6 | −11.5 to −13.3 | | | −2.5 to −4.5 | +0.3 to +2.5 |

The 25 runs' `stratified` column, and with it the choice of frames, is from a build that took every
shadow's ground term at grazing. On the same frames the current one gives −6.1, −11.0 and
−21.8 dB. On the frames where it is itself 10 dB under straight rays (1.6%) it is −10.0, −11.0 and
−20.1 dB off.

None moves the SEL: the exposure within 10 dB of each microphone's measured peak is unchanged to
0.02 dB under every option. What they leave:

- **The tails above 800 Hz.** The tunneled field at the ground, and the skip zone's edge short
  of the direct rays' reach, are still 10–20 dB low there.
- **Run 286276's far frames** (150–330 ft sources, 6–20 kft): every model but plain
  `stratified` is too loud, the PE table by 13.5 dB and straight rays by 8.8, so something the
  PE leaves out matters there.
- **Tunneling and skip-zone fill** improve some duct-shadow frames but can overpredict other far
  frames, which is why they stay optional.
- **The PE table** in this duct, read across 45° bearings and eight source heights, is within
  about 1 dB of a direct PE run off its nodes at 63–250 Hz, but 5 dB rms overall, almost all at
  1–2 kHz, where the return's caustic moves between nodes.

### Propagation tables

- **The plumbing check.** A table built from the straight-ray ground model reproduces the
  demo footprint under `--ground_effect --exact_ground` to −0.002 dB mean and 0.19 dB at worst
  with 10 ft source-height spacing, and to 0.02 dB at worst with 5 ft spacing. The ground effect
  itself moves cells by up to 4.3 dB. Over the ground model the interpolation error shrinks
  fourfold as the spacing halves.
- **A PE table through `atmospheres/isa.csv`** (21 bands from 20 Hz to 2 kHz, 23 source heights
  every 50 ft, ranges to 15,000 ft every 10 ft) covered 99.7% of the demo case's evaluations; the
  rest were steeper than the PE's 50° and took the ground model. Against the ray model's
  footprint it reads −0.32 dB mean (−0.9 to 0 dB, 5th to 95th percentile; −2.8 dB at worst):
  the standard lapse's mild upward refraction thins the field at long range.
- **Reciprocity.** Tables rebuilt both ways from the 2017 table study's recipe (9 source heights
  5–700 ft, flush and 1.2 m receivers, 8 bearings, 50 Hz – 4 kHz, ranges to 4000 ft every 50 ft).
  `--march receiver` minus `--march source`, by elevation, over cells above −40 dB (largest
  |Δ|):

  | run | below 5° | 5–10° | 10–20° | 20–35° | 35–50° |
  | --- | --- | --- | --- | --- | --- |
  | 229355 (R44, stable morning) | 0.013 dB | 0.001 | 0.003 | 0.025 | 0.11 |
  | 229369 (R44, unstable) | 0.008 | 0.001 | 0.003 | 0.023 | 0.10 |
  | 284200 (B407, day 284) | 0.013 | 0.003 | 0.005 | 0.026 | 0.11 |

  The rms over all covered cells is 0.003–0.010 dB. The 35–50° differences are the 1.2 m
  microphone at 63–80 Hz, where it sits on the second grid node, and the flush one's steep-angle
  residual (0.035 dB); the source-marched value is the closer to the exact field there. At the
  first range (a single self-starter step) the two differ by up to 0.29 dB at 50 Hz for the 5 ft
  source, and the receiver march is the closer to the exact field (6.1 dB, source march 6.5,
  exact 5.9). Still-air deep shadows below −40 dB re free field (2–10% of the cells, 2–4 kHz
  past 1 km) differ by up to 0.55 dB, because the absorbing layer follows each march's domain.
- **Turbulent tables** agree between the two marches only in the ensemble mean, to sampling
  noise.
- **Plate microphones through the ground-model table** against the plate run under
  `--ground_effect --exact_ground` (`gr1425_db225`, demo grid at 492 ft), by the table's lowest
  receiver row:

  | lowest row | mean | worst |
  | --- | --- | --- |
  | 0 (flush) | −0.001 dB | −0.012 dB |
  | 1.2 m | −0.003 | −0.13 / +0.11 |
  | 5 m | +0.008 | −0.46 / +0.60 |
  | 30 m | −0.024 | −1.28 / +0.55 |

  The raised rows' error does not shrink with a twelve times finer elevation grid for K. With K
  taken at 2° for every pair, the flush row was −0.014 dB mean (−0.34 to +0.08 dB).

- **Over terrain**, a ground-model table read in each pair's mean-plane frame against the terrain
  ground model itself (the synthetic hills grid, demo track, 492 ft grid, variable-porosity ground
  of 200 kPa·s/m²):
  - **Plates**, through the table's row at 0 plus K: 0.014 dB at worst (0.0016 dB rms) with
    source heights and ranges every 20 ft, and 0.0046 dB (0.0004 rms) every 10 ft.
  - **Point receivers** read between rows at their own height above the plane, 0 to 20.5 ft
    there. From 20 to 250 Hz, with rows every 2, 1 and 0.5 ft, the worst cell is 2.26, 0.83 and
    0.17 dB off (rms 0.31, 0.11 and 0.04 dB), so the error is the rows' interpolation. Over the
    full band, with rows every 4, 2 and 1 ft, the worst cell is 1.67, 1.92 and 1.96 dB off (rms
    0.37, 0.28 and 0.18 dB): the worst does not fall at these spacings, because the ground's
    interference fringes are λ/(2 sin ε) apart in receiver height, finer than the rows in the
    mid bands at steep elevations ε.
  - **On the full demo grid** (14,400 cells), through the five-row table the cost measurements
    use (rows 0, 1.2 m, 8, 16 and 25 ft, source heights and ranges every 20 ft): point receivers
    0.39 dB rms and 2.27 dB at worst, plates 0.003 dB rms and 0.17 dB at worst, with 8 cells
    over 0.05 dB.

  This checks the geometry and the plumbing.
- **Over measured terrain**, at Sweetwater in the altitude-variation test ([Data sets](#data-sets)):
  eight runs chosen to span its weather (three upwind, two with shadowing profiles, a calm
  inversion, two downwind), one PE table per run from its own LIDAR and balloon profile (44.7 Hz
  to 2.2 kHz, straight rays above), the 1 m 3DEP grid, flush boards on variable-porosity ground
  of 200 kPa·s/m². SEL, predicted minus measured:

  | | flat datum, layered rays | flat datum, PE table | terrain, PE table | terrain, straight rays |
  | --- | --- | --- | --- | --- |
  | mic 1 − mic 21 on the 3.4° slope (measured −2.54 dB), error | −2.09 | −0.70 | −0.70 | −0.28 |
  | mics 1–21, mean / rms | +1.40 / 1.66 | +1.49 / 1.77 | +1.55 / 1.85 | +1.55 / 1.84 |
  | mics 27–29, 300 ft below the datum: mean (MAE), 24 mic-runs | −8.76 (12.30) | −2.43 (5.89) | −0.32 (5.26) | +4.11 (4.49) |
  | the same, three upwind runs | −19.49 | −0.23 | +2.04 | +4.65 |
  | the same, the two shadowing profiles | −12.66 | −14.62 | −10.77 | +2.58 |

  Read over terrain, the PE table puts the off-datum microphones' source 280–310 ft above
  their paths' planes rather than 250 ft above the datum, a shallower shadow: 1–4 dB louder
  there, the best mean of the four. It cannot remove a shadow the table itself predicts and the
  measurements do not show (the two shadowing profiles, still 8–14 dB low). On the slope it
  changes nothing beyond what terrain does to straight rays: a flush board reads the table at
  the source's height above its plane, about the same as above the datum. No path's plane tilts
  past 3.7°, so the refracting-table warning stays silent, as it should. A ground-model table
  over the same terrain is the ground model to 0.04 dB. Eight runs; the run-to-run spread is
  large.
- **Turbulence and roughness built into a ground-model table** reproduce `--ground_effect
  --exact_ground` with the same settings on the plumbing check's grid: Chessell's 4e-4 rad·s/√m
  with a 0.3 ft roughness to 0.0001 dB mean and 0.021 dB at worst, HARMONOISE's γ<sub>T</sub>
  3e-5 to −0.001 dB mean and 0.077 dB at worst. Against the still ground model they move cells
  by −1.5 to +5.9 dB and −0.2 to +3.1 dB, filling the interference nulls.

A table checked with `--validation_csv` is compared with direct solves at cell midpoints. That
comparison includes both interpolation error and differences in resolution and band quadrature;
it does not bound the error everywhere, and its reference is not a measurement.

### Ground and plate tables

- **Point receiver.** The tabulated ground gain (641 angles, 40 points per decade of range)
  gives level histories within 0.001 dB of the exact model. On the demo grid 99.97% of SELs
  agree to 0.01 dB; the rest are points where the 10 dB-down window's first-to-last rule flips
  on a secondary hump at the threshold.
- **Plate receiver.** Interpolating its reflection coefficients from tables gives SEL within
  0.0005 dB rms of the exact evaluation.
- **The plate's band average.** Taking Q quadratic in log frequency through each band's edges and
  center is within 0.07 dB of evaluating it at every sub-frequency wherever the level is above
  −15 dB re free field, and up to about 1.5 dB off in deep near-grazing nulls 30–70 dB down.
- **Faddeeva fast paths.** The asymptotic series and the Taylor table agree with Weideman's
  series within 1e-11.

### Band-center absorption

Absorption is taken at each band's center frequency. Against integrating it over the band with the
local slope of the spectrum, on level-pass spheres of four aircraft, two ranges of elevation and three
atmospheres, that costs the A-weighted level at most 0.013 dB at 600 m, 0.021 at 1500 m and 0.039 at
3600 m, always low. Single high bands lose more, a white band at 610 m, 293 K and 50 % humidity by
0.4 dB at 4 kHz, 0.9 at 5 kHz and 9.5 at 10 kHz, and at 20 % humidity by 2.4 dB at 4 kHz. So it bears
on band outputs and on EPNL's top bands, not on SEL or LAmax. Part of it cancels, since PANAM takes
the measurements back to the sphere by the same rule; changing one side alone would add error.

### Ground classes

`--ground_classes` on the demo track, over 14,400 1.2 m pole microphones at the demo grid's
points, every other one on Delany–Bazley concrete (10,000 kPa·s/m²) and the rest on
variable-porosity grass (200 kPa·s/m²), against the same microphones all on grass:

- **The grass microphones are unchanged to the bit**, tabled and exact, so a microphone's level
  depends only on its own class.
- **The tables against `--exact_ground`**, mixed classes: 0.009 dB at worst (0.003 dB on the
  concrete microphones), the same as with grass alone.
- **What concrete under a pole does**, SEL on concrete minus SEL on grass at the same
  microphone, exact, by horizontal distance from the ground track:

  | distance | under 500 ft | 500–1000 | 1000–2000 | 2000–3000 | 3000–5000 | over 5000 |
  | --- | --- | --- | --- | --- | --- | --- |
  | median | +0.74 dB | +1.28 | +2.41 | +4.11 | +5.13 | +6.33 |
  | range | +0.49 to +1.93 | +0.54 to +3.83 | +0.76 to +6.87 | +0.84 to +8.49 | +1.13 to +7.95 | +1.74 to +7.89 |

  Each microphone is evaluated as if the whole ground were its class, so this is the effect of
  a concrete plain. A pad of a few meters under a pole has less, most of all far from the track,
  where the reflection lands tens of meters out on whatever surrounds it.

**Against measurements**, two data sets with microphones on different surfaces:

- **The R66 static ring at Eglin** (2017, day 231, 18 hovers): boards 1 and 13 stand on cells the
  2021 ESA WorldCover land cover calls built-up along their whole path to the hover point, 3–11
  on grass. In ground effect (heard 0–2° below the horizon), relative to the median of boards
  4–11, boards 1 and 13 measure +9 to +11 dB louder than the grass plate predicts at 500 Hz to
  1 kHz (+6 to +8 at 1.6 kHz), at every heading. Taken as point receivers at the board's top over
  a hard class:

  | class for boards 1 and 13 | 500 Hz | 1 kHz | 1.6 kHz | 2.5 kHz | SEL, predicted − measured |
  | --- | --- | --- | --- | --- | --- |
  | measured excess, board 1 / 13 | +10.4 / +9.1 | +9.1 / +9.9 | +7.6 / +7.9 | +6.1 / +3.5 | |
  | grass plate (the model without classes) | 0 | 0 | 0 | 0 | −3.4 / −1.6 |
  | Delany–Bazley 20,000 kPa·s/m² (concrete) | +15.9 | +19.0 | +17.8 | +16.7 | +6.0 / +7.9 |
  | Delany–Bazley 2000 | +13.9 | +12.6 | +7.4 | +5.2 | +3.3 / +5.2 |
  | variable porosity 1000, α 100 | +11.9 | +9.9 | +6.2 | +4.7 | +2.0 / +3.9 |

  A hard class is right in kind and a class of about 1000–2000 kPa·s/m² fits 500 Hz–2.5 kHz to
  about 1.5 dB, but concrete overpredicts by 8–10 dB: "built-up" there is not a concrete plain.
  No uniform hard class fits 125–250 Hz (measured −5 to +1 dB, every hard class +4 to +7), and
  board 12, grass for its first 20 m and built-up beyond, measures soft: at grazing the ground
  next to the board and the mixed path decide, which a uniform class cannot represent. Out of
  ground effect (31–80° down) every class is within 2 dB in the bands and 1 dB in SEL, and the
  measurements cannot tell them apart. A ±5 ft error in the hover height moves the concrete
  prediction at 1 kHz by ±5 dB and the best-fitting class from about 1000 to 2000.
- **The T-38A runway test at Wallops** (NASA TP-1747): pairs of microphones on a concrete runway's
  centerline and on grass beside it, at 0, 1.2 and 9.14 m, five reference runs transcribed from
  its appendix C (100 Hz–2 kHz). Each pair's concrete-minus-grass difference against NICEOPS's,
  source spectrum cancelled, variable porosity 200 for grass and Delany–Bazley 20,000 for
  concrete, rms over bands: 1.2 m pairs near the track 3.3 dB (5.0 predicting no difference),
  far 7.2 dB (10.4), flush pairs 5.1 dB, 9.14 m pairs 5.9 dB. Willshire's own fits (62.5 and
  750) score worse in every group. About 6 dB of the scatter is not ground effect: the 9.14 m
  pairs, which should differ by under 1.5 dB, differ by −12 to +7 dB from run to run, so these
  data show the classes help at 1.2 m but cannot place the uniform class's limit.

### The mean ground plane and relief away from the microphone

`--terrain` less a flat run, SEL, for a level pass of the B407 with 1.2 m pole microphones on flat
ground to its side, the relief elsewhere (the rolling ground runs under them too) and no path screened:

| Terrain | Track 100 m up | Track 200 m up |
| --- | --- | --- |
| 15 m valley under the track, microphones 150, 300, 500, 900 m out | +2.67, +1.90, +1.18, −0.61 dB | +2.86, +2.67, +2.26, +1.73 dB |
| rolling ground, 5 m amplitude, 400 m wavelength, the same microphones | +1.48, −0.02, +0.76, −0.78 dB | +1.97, +0.09, +1.61, +1.64 dB |
| 25 m valley, microphones 150 to 900 m out | −0.35 to +2.80 dB | +1.85 to +2.93 dB |
| 5 or 10 m berm 60 m from the nearest microphone, at that microphone | +2.4 dB | +2.8 dB |

A 5 m valley gives −0.84 to +2.60 dB, and a 3 m berm 24 m wide 0.05 dB at most. Flush plates move by
−0.08 to +0.62 dB over the valleys. Without a ground model the change is at most 0.06 dB, so it is the
ground term's. The flat answer is the right one over the valleys: the reflection is within meters of the
microphone, and a line fitted only to the nearest 60 m returns every valley case to within 0.11 dB of
flat. NICEOPS keeps the whole path's plane, as CNOSSOS-EU and NORAH2 do.

### Terrain screening

`--terrain_screening`'s two diffraction terms, CNOSSOS-EU's 10 lg(3 + 40δ/λ) and the knife
edge's −10 lg |F(v)|², against Sommerfeld's exact solution for a rigid half-plane lit by a plane
wave, at kr = 2000 from the edge, at the same path difference (`Delta_dif against the exact
half-plane` and `the knife edge against the exact half-plane`, `tests/test_screening.cpp`):

| Angle into the shadow | 0° | 0.5° | 1° | 2° | 5° | 10° | 60° |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Exact − CNOSSOS, dB | +1.17 | +2.39 | +2.67 | +2.52 | +2.27 | +1.96 | −0.67 |
| Exact − knife edge, dB | −0.08 | −0.11 | −0.15 | −0.23 | −0.50 | −0.94 | −3.62 |

CNOSSOS-EU reads low by about 1.2 dB at grazing and by up to 2.7 dB just inside the shadow, so a
screened level errs high there. The knife edge is within 0.25 dB of the exact loss to 2° into the
shadow and deeper beyond, by 0.9 dB at 10°: the Fresnel-Kirchhoff edge is black, where the rigid
half-plane's faces also send sound into the shadow. Its band loss, read from its table, is within
10⁻⁸ dB of the quadrature it tabulates for δf/c from 10⁻⁶ to 10³ and within 10⁻⁷ dB to the table's
ends (`the knife edge's band loss table against direct quadrature`).

Against the CNOSSOS-EU conformance cases of ISO/TR 17534-4:2020 (`[iso17534]`,
`tests/test_screening.cpp`), `cnossos` on the three a vertical-plane terrain model can take, at
the TR's c = 340 m/s and homogeneous conditions:

- **TC23**, an earth berm 5 m high between a source 1 m and a receiver 4 m up, 70 m apart: the
  rubber band's two edges, every diffraction term (Δdif(S,R) uncapped to 29.05 dB at 8 kHz,
  Δdif(S′,R), Δdif(S,R′)), both side planes' heights and lengths, and, with the TR's own
  A_ground injected for NICEOPS's ground model, both Δground terms and A_dif (the 25 dB cap
  included), all within 0.01–0.03 dB or 0.01 m of the TR.
- **TC06**, a path clearing a plateau's edge by 0.67 m: unscreened here, where the TR diffracts
  its 500 Hz and 1 kHz bands (A_dif 4.31 and −0.83 dB); that is NICEOPS's strict onset, and the
  Directive's term at those bands is reproduced to 0.01 dB.
- **TC05 and TC20**, unobstructed paths over a 10 m rise: the whole path's mean plane (the
  geometry a table read over terrain takes) is the polyline's exact least-squares plane to
  1 mm. TC05's tabulated values agree to 0.01 m; TC20's, as NoiseModelling transcribes them,
  differ from the exact plane by up to 0.04 m.

The TR's sources are about 1 m up, so these test the method's arithmetic, not an elevated
source.

Behind the synthetic ridge (25 m high, 250 m to the track's side) on the full demo grid, with
1.2 m pole microphones on variable-porosity ground of 200 kPa·s/m², `cnossos` lowered 3044 of the
14,400 cells' SEL, 470 by more than 1 dB, 21 by more than 6 and two by more than 10 (17.6 dB at
most), and raised none. 9.6% of the evaluations were screened, 39% of those reached the 25 dB cap
in some band, and the ground weight F never needed clamping. `kirchhoff` lowered the same 3044
cells, 495 by more than 1 dB, 28 by more than 6 and two by more than 10 (14.1 dB at most), within
−0.7 and +3.5 dB of `cnossos` (a median 0.07 dB deeper), and raised none. Over the hills fixture
the full grid screened nothing and was the unscreened run byte for byte.

**At Sweetwater**, behind an isolated hill, in the AS350 altitude-variation test
([Data sets](#data-sets), with recordings 28 and 29 where they were made): all 166 runs (4088
mic-runs after the study's exclusions), SD1 database, flush boards on variable-porosity ground of
200 kPa·s/m², the 1 m 3DEP grid, the default minimum protrusion. Only position 28 is screened
behind the hill (19,439 evaluations in 119 runs, from the record's start to x ≈ −3216 ft), and
there the blocked states drop by a median 12.6 dBA with `cnossos` and 10.8 dBA with `kirchhoff`;
27 and 29 graze but are never screened, and the on-datum array's scores are unchanged. SEL and
LAmax, predicted minus measured, mean [95%] / rms, and the change from the unscreened run:

| position 28 | terrain, unscreened | `cnossos` | `kirchhoff` |
| --- | --- | --- | --- |
| SEL | +4.98 [4.35, 5.60] / 6.32 | +4.48 [3.85, 5.10] / 5.92 | +4.50 [3.84, 5.13] / 5.94 |
| SEL change | | −0.50 [−0.57, −0.44], rms −0.40 | −0.48 [−0.54, −0.41], rms −0.38 |
| LAmax | +0.13 [−0.59, 0.84] / 4.31 | −0.17 [−0.86, 0.51] / 4.25 | −0.17 [−0.87, 0.49] / 4.25 |
| LAmax change | | −0.31, rms −0.06 | −0.31, rms −0.06 |

The blocked segment comes early in the pass, at long range, so screening moves SEL by half a
decibel; the over-prediction left is shared by every off-datum microphone (27 and 29 read +2.6 and
+3.9 dB). Inside the blocked segment, against the rest of the window, the measured level is
−4.3 dB [−5.1, −3.3], the unscreened prediction +2.4, `cnossos` −9.7 and `kirchhoff` −7.7 (27
and 29 measure −0.2 and +0.2): the hill does shield position 28, and the screening overstates it
by about 5.4 dBA with `cnossos` and 3.4 dBA with `kirchhoff`. By band, the same contrast measured
against the unscreened prediction, median over the 119 runs:

| band | 63 Hz | 125 Hz | 250 Hz | 500 Hz | 1 kHz | 2 kHz |
| --- | --- | --- | --- | --- | --- | --- |
| position 28, measured | −3.6 | −8.2 | −6.0 | −7.1 | −4.8 | −4.3 |
| positions 27 / 29, measured (not screened) | −0.9 / −2.5 | −1.6 / −3.4 | −0.1 / −1.0 | −1.7 / −2.1 | −2.0 / −2.1 | −1.4 / −3.0 |
| position 28, `cnossos` | −4.8 | −4.9 | −10.2 | −25.5 | −37.9 | −39.4 |
| position 28, `kirchhoff` | −7.9 | −8.6 | −9.5 | −10.6 | −11.9 | −13.1 |

Net of the unscreened positions, the measured shielding is about 2–6 dB and nearly flat in
frequency. `cnossos` is right to within a few decibels up to about 200 Hz and too deep above it,
by more than 30 dB at 1–2 kHz. `kirchhoff` deepens by only about 1 dB per octave above 250 Hz;
it is within 4.5 dB of position 28's measured row up to 500 Hz and 7–9 dB too deep at 1–2 kHz. A
vertical-plane method leaves out both sound reaching the microphone around the hill's flanks and
turbulent scattering into the shadow; which of them fills the shadow here is not settled. The
same runs found the 1 m grid's texture 3–5 m from a flush board screening paths at 1–2°
elevation, by 0.03–0.14 m: `--screening_min_height` (0.5 m) leaves those unscreened.

### Urban receivers

The urban models are checked against exact solutions and against each other in this order: the
ideal canyon's plane-wave table and its roof-edge diffraction, the canyon wave solver, the general
plane-wave builder (`niceops_urban_table`), the full-wave reference (`niceops_fdtd_field`), the
point-source model and its parts (coherence between emission directions, scattering walls, pitched
roofs, ends on a surface), EDGE's scale models against the full-wave reference and their
measurements, and last the point-source model in a run (`niceops --buildings`). The measured
DigiCity case is under [Measured validation](#a-loudspeaker-among-buildings-nlr-drone-digicity).

#### The ideal canyon

The ideal canyon's claim that a plane wave reaches a point by at most four specular paths -- from
above and off the floor, each with the wave's horizontal direction or its mirror -- and which
ones, holds against a brute-force image-source search over 3,000 random canyons (widths 8 to
38 m, walls 3 to 43 m, sources 10^8 m away; the floor's paths are those to the microphone's floor
image through the walls' images below it; `tests/test_urban.cpp`). The paths agree in number and
order every time; three or four arrive in over 100 cases, the direct ray is blocked in over 100,
and only the floor's rays arrive in over 50. The first-order reflections the run evaluates agree
with the same search in all 4,000 cases tried.

What evaluating the first-order reflections explicitly buys, for an omnidirectional source over a
20 m canyon with 15 and 18 m walls, a microphone 6 m from one wall at 1.5 m, walls reflecting 0.8
and a rigid floor (the specular rays alone, `--no_diffraction`, so that the comparison is with a
lattice of specular paths; 1 kHz; the hidden Catch2 case `[.urban_separability]`).
The error is in the total energy at the microphone against every specular path of the point
source, from above and off the floor, as the absolute level difference over 4,000 random
directions above 5 degrees:

| Range | Explicit reflections + table: median / p95 / max, dB | Everything in the table: median / p95 / max, dB |
| --- | --- | --- |
| 30 m | 0.36 / 4.2 / 43 | 1.82 / 9.1 / 46 |
| 60 m | 0.21 / 3.9 / 40 | 0.71 / 7.1 / 40 |
| 120 m | 0.10 / 4.2 / 37 | 0.25 / 5.0 / 37 |
| 300 m | 0.04 / 2.2 / 10 | 0.07 / 2.7 / 10 |
| 1 km | 0.01 / 1.4 / 4.0 | 0.01 / 1.4 / 4.0 |
| 3 km | 0.00 / 0.21 / 3.7 | 0.00 / 0.28 / 3.7 |
| 10 km | 0.00 / 0.04 / 3.6 | 0.00 / 0.04 / 3.6 |

The largest errors are directions near a wall's top, where the plane wave and the point source
disagree on whether a path is open; with the diffraction left out, as here, that is a step of
tens of dB. A directional source would widen the gap between the two columns, since each
reflection reads the sphere in its own direction; that is not measured yet.

On the demo track (B407 database), seven microphones in ideal canyons
(`tests/data/urban_canyons.csv`) move by −1.0 to +2.2 dB in SEL against open ground with the
roof edges diffracting: +2.2 dB where the helicopter passes about 550 ft up along the street,
reflections adding to an open direct path, and −1.0 dB at the most shielded. Nothing here is
validated against
measurements in streets; none of the measured data sets ([Data sets](#data-sets)) has buildings
near the microphones.

#### Roof-edge diffraction

The UTD wedge kernel (`src/wedge`, `tests/test_wedge.cpp`), a unit plane wave on a rigid wedge,
geometrical optics plus the diffracted wave, against exact solutions, over every direction and
four incidences:

| Wedge | Reference | k r = 10 | k r = 40 | k r = 200 |
| --- | --- | --- | --- | --- |
| Half-plane (n = 2) | Sommerfeld's solution | 4e-7 dB | 2e-6 dB | 6e-6 dB |
| Right angle (n = 3/2), a roof edge | Eigenfunction series, 40 digits | 0.016 dB | 0.005 dB | |

For a half-plane under plane-wave incidence UTD's Fresnel form is the exact solution; the
right-angle series was summed in Wolfram Language and reproduces a flat plane's incident and
reflected waves exactly at n = 1, where the kernel diffracts nothing.

In the canyon (`tests/test_urban.cpp`): swept across the direct ray's shadow boundary in 0.05
degree steps at 1 kHz, the coherent field never steps by more than 0.1 dB, where the specular rays
alone jump by an infinite amount. A meter clear of every boundary, at 2 and 4 kHz, it is the
specular rays' energy to 0.23 dB on average over 106 direction-bands, 1.5 dB at worst: the
interference a third-octave band leaves between equal rays a few meters apart. On a boundary it
departs by more, rightly -- at 70 degrees over a 20 m canyon a floor-reflected ray strikes a wall
2 cm below its top, and the diffracted ray halves it.

#### Canyon wave solver

The solver, its normalization and the far-field transform together, over flat rigid ground: a
recording line 3 m up transformed as the canyon's opening is, against the image solution
4 cos^2(k z sin phi) for a source 1.5 m up, band by band from 40 to 160 Hz
(`the open-ground far field from a recording line is the image solution`,
`tests/test_canyon_wave.cpp`). From 45 to 135 degrees the bands agree within 0.1 dB at 12 points
per wavelength and 0.03 dB at 20; at 15 to 30 degrees the line's own truncation errs by 0.2 to
0.8 dB whatever its length, which the canyon, whose transform runs over the opening alone between
rigid roofs, does not share. Moving the grid's edges (roof and sky margins of 4 and 10 m) moves a
canyon's bands by under 0.1 dB.

Convergence, a 20 m by 20 m canyon, the microphone 6 m from wall A at 1.5 m, walls absorbing 0.05
(the hidden case `[.canyon_wave_study]`): 15 against 20 points per wavelength agree within 0.3 dB
in every band and direction tried, 10 within 1.4 dB (at 500 Hz, 15 degrees). Each run went the
full 4 s and ended 28-29 dB down.

Against the ideal canyon's geometric table, with the floor's rays, the roof edges' diffraction,
the same walls and the first-order reflection the run adds:

| Direction from +y | 15° | 30° | 45° | 60° | 75° | 90° | 120° (shadow) | 150° |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 500 Hz, wave, dB | −2.39 | −3.65 | 0.13 | 2.32 | 0.06 | 0.04 | −10.86 | 0.25 |
| 500 Hz, geometric, dB | −2.11 | −3.53 | 0.16 | 2.35 | −0.18 | −0.08 | −10.81 | 0.73 |
| 250 Hz, wave, dB | 5.75 | −4.32 | 0.93 | 2.72 | 0.45 | 0.01 | −9.44 | 1.45 |
| 250 Hz, geometric, dB | 6.10 | −4.25 | 1.19 | 2.91 | 0.47 | −0.03 | −9.21 | 2.10 |

At 250 and 500 Hz (kW = 92 and 183) the two agree within 0.65 dB in every direction, the shadow
included. At 63 and 125 Hz they differ by up to 7.6 dB, the canyon's resonances, which is the
band the wave tables are for. What each piece of the geometric table is worth: without the
floor's rays it reads −24.6 and −20.4 dB at 15 and 30 degrees, and with the CNOSSOS-EU
Delta_dif over the blocking edge in place of UTD, −14.46 dB in the shadow.

**Rotor tones against band tables** (the stage-2 gate; the hidden case `[.canyon_tone_study]`).
Canyons 20 m wide with H/W = 0.5, 1 and 2, microphones at the centerline and at W/4, 1.5 m up,
walls absorbing 0.05, solved to 600 Hz at 12 points per wavelength. Main-rotor (27.5 Hz) and
tail-rotor (79.3 Hz) harmonics to 460 Hz, B407-like, each Doppler-swept (M = 0.175) over 18
level passes (60, 150 and 300 m up; along, oblique to and across the street; overhead and 150 m
aside). The error is in each harmonic's SEL change against open ground, the band table read as
the run reads it (bilinear on the builder's 72 by 33 grid) against the coherent canyon field:

| H/W | Microphone | Per harmonic and pass: median / p90 / max, dB | A-weighted, equal harmonics: median / max, dB |
| --- | --- | --- | --- |
| 0.5 | centerline | 0.17 / 0.68 / 3.9 | 0.05 / 0.15 |
| 0.5 | W/4 | 0.24 / 0.85 / 2.3 | 0.08 / 0.35 |
| 1 | centerline | 0.19 / 0.77 / 3.3 | 0.04 / 0.49 |
| 1 | W/4 | 0.26 / 1.03 / 2.0 | 0.06 / 0.43 |
| 2 | centerline | 0.19 / 0.71 / 2.6 | 0.07 / 0.80 |
| 2 | W/4 | 0.36 / 1.12 / 3.3 | 0.12 / 0.47 |

Band energy is therefore adequate for SEL: under 1 dB for the A-weighted level everywhere,
under about 1 dB for nine harmonics in ten. A single low harmonic can be off by 2-4 dB, which
matters for narrowband or tonal metrics and not for SEL. Without the Doppler sweep the p90
changes by −0.1 to +0.5 dB. Most of the error is the table's band averaging: with the coherent
open ground in place of the run's band-averaged one, the p90 moves by at most 0.2 dB.

On the demo track the wave band moves the seven test canyons' SEL changes against open ground by
at most 0.08 dB with `--wave_below 400`, the wave solution and the diffracting geometric table
agreeing across the crossover, and by under 0.03 dB with `--wave_below 80`, where A-weighting
leaves little.

**On the GPU** (`niceops_urban_table --gpu`, single precision, an M4 Pro). Against the march in
double: the band ratios of a 12 m canyon with walls of absorption 0.05 and 0.2, 25 to 200 Hz,
within 7.6e-6 dB, and open ground's gain within 5.7e-6 dB, each run stopping at the same step;
a 20 m canyon's table to 707 Hz within 3.4e-5 dB, and fourteen 20 m canyons' to 354 Hz within
1.6e-5 dB; the seven test canyons' SEL within 0.001 dB. Cost: the 20 m canyon to 707 Hz at 15
points per wavelength is 1.08 million cells and 66,764 steps, 10.8 s of GPU time, against about
67 s on one core; the fourteen canyons to 354 Hz take 22 s with `--gpu` against 34 s on 14
threads.

#### Buildings

The general builder (`src/building_paths`, `tests/test_building_paths.cpp`) is checked against the
ideal canyon and against the wedge, and its pruning against itself:

- **The ideal canyon, from two buildings 40 km long.** With diffraction off, the specular table
  equals the canyon's to 1e-12 (relative) for three canyons over 48 azimuths and 6 elevations;
  with it on, to 1e-9 dB in three bands over 54 directions, through 40 reflections either way.
  `building_gains` equals `ideal_canyon_gains` through the compass mapping to 1e-9 dB.
- **Oblique incidence.** At a roof edge and at a vertical corner, each a right-angled wedge, the
  field from the edge's own rays equals the 2-D wedge's at k sin(beta0) to 1e-9 (relative), for
  three microphones and 28 directions each.
- **The beams lose nothing.** In a district of ten buildings, one of them skewed, the rays found
  with and without beam pruning, to three diffracted reflections, are the same rays (64
  directions, three microphones).

Convergence and cost on a synthetic district: 100 blocks 60 m square with roofs from 10 to 40 m,
streets 20 m wide, every facade reflecting 0.9 and the floor rigid, the microphone 1.5 m up in mid
street; 72 by 33 directions, three bands, one thread. The last column is the 95th percentile of
the change from the most thorough table, in the cells within 10 dB of open ground:

| Specular / diffracted reflections | Images | Time | Energy mean | p95 change |
| --- | --- | --- | --- | --- |
| 8 / 2 | 63 | 0.16 s | −0.67 dB | 13.9 dB |
| 64 / 2 | 63 | 0.14 s | −0.46 dB | 3.4 dB |
| 64 / 4 | 513 | 0.36 s | −0.36 dB | 1.4 dB |
| 64 / 6 (default) | 2763 | 1.01 s | −0.34 dB | 0.52 dB |
| 64 / 7 | 5969 | 1.80 s | −0.34 dB | 0.26 dB |
| 64 / 9 | 25597 | 6.03 s | −0.34 dB | (reference) |

Grazing directions need the specular bounces: a ray at 1.5 degrees climbs half a meter per
crossing of a 20 m street. Walls this reflective are the slow case; the energy mean has settled
by four diffracted reflections. Beam pruning made a 27-band table with three diffracted
reflections 25 times faster, 44 s to 1.8 s, with the same rays, and the plan-view grid behind
the visibility tests (identical to trying every building and facade on 4000 random segments and
rays) a further 2.8 to 4 times.

**How much SEL depends on the scattering coefficient** (`tools/urban_scattering_study.py`, 31
minutes on ten threads). Grids of 60 m blocks with 20 m streets -- roofs at H/W 0.5, 1 and 2, and
of mixed heights -- aligned with the demo approach and turned 45°, placed under it and 1000 ft
aside where it is near 400 ft and near 150 ft up; in each, five microphones: on the centerlines of
the two streets mid-block, 2 m from a wall, a flush plate 1 m from a wall, and at an
intersection. Walls absorb 0.05; the floor is rigid. The SEL change from specular walls, median
and range over the eight placements of each:

| Microphone | Street against open ground (s = 0) | s = 0.1 | s = 0.2 | s = 0.3 | s = 0.5 |
| --- | --- | --- | --- | --- | --- |
| Street along x | +0.43 [−1.08, +2.98] | +0.14 [−0.67, +0.57] | +0.22 [−1.50, +0.94] | +0.26 [−2.22, +1.19] | +0.31 [−3.34, +1.45] |
| Street along y | +0.30 [−0.61, +2.69] | +0.13 [−0.73, +0.67] | +0.24 [−1.65, +0.99] | +0.30 [−2.44, +1.19] | +0.32 [−3.74, +1.41] |
| 2 m from a wall | +0.63 [−3.76, +3.26] | +0.12 [−0.39, +0.88] | +0.17 [−0.68, +1.38] | +0.20 [−1.34, +1.78] | +0.22 [−2.59, +2.43] |
| Plate at a wall | −0.54 [−1.78, +2.41] | +0.16 [−0.15, +0.87] | +0.26 [−0.85, +1.12] | +0.42 [−1.66, +1.46] | +0.51 [−3.10, +1.98] |
| Intersection | +0.51 [−1.91, +2.20] | +0.17 [−0.47, +0.77] | +0.23 [−0.92, +1.29] | +0.34 [−1.41, +1.69] | +0.34 [−2.34, +2.22] |

The median microphone moves by +0.14 to +0.30 dB between s = 0.1 and 0.5, but single microphones
move as much as the street does: at s = 0.2, 35% of the 160 by more than 0.5 dB and 6% by more than
1 dB. Scattering pulls the street's effect toward nothing. Where the street raised the SEL -- the
deep streets (H/W 2) aside the approach, filled by specular bounces from its low, distant part --
it lowers it, by up to 3.7 dB at s = 0.5; where the street lowered it, the median rise is +1.0 dB
at s = 0.5, the shadow filling. So s is worth knowing for a particular site, and matters most in
deep streets and off the track; averaged over a district it shifts levels by a few tenths.

**Districts of many orientations.** 81 blocks 54 m square on an 80 m grid, each turned at random
within ±2° or ±10°, the microphone in a street; the cost of a direction's rays:

| Blocks turned | Tolerance | Orientations in the district | Candidate departures | Time per direction |
| --- | --- | --- | --- | --- |
| ±2° | 1e-5° | 162 | 4100 (the cap) | 14.5 ms |
| ±2° | 1° (default) | 6 | 62 | 0.8 ms |
| ±10° | 1° | 28 | 3463 | 12.8 ms |
| ±10° | 3° | 12 | 734 | 2.0 ms |

Exact orientations put every district at the cap, where the breadth-first candidates are cut off
arbitrarily; a degree's tolerance returns a near-grid district to a grid's cost.

**GeoJSON.** The demo district written as WGS84 polygons through the demo frame's inverse
projection (`tests/data/urban_buildings.geojson`) and read back with the run's origin gives every
table cell to 2.4e-5 dB of the CSV's, and the run to 1e-7 (`urban_buildings_geojson_is_the_csv`).
Evaluated exactly on its azimuths, the same pair of tables disagrees in 452 of 16632 cells, by up
to 23 dB, every one at an azimuth parallel or diagonal to the walls: there a wave grazes a wall or
passes through a corner exactly, and the projection's 1e-8 m of round-off decides on which side.
Taking each direction 1e-6 rad off its azimuth settles them, and moves the demo microphones' SEL
by at most 0.006 dB.

On the demo track, the seven test microphones among eleven buildings
(`tests/data/urban_buildings.csv`), SEL against open ground: −2.09 dB in a street, +0.01 at an
L-shaped building's corner, −1.50 at an intersection, +1.39 beside a tall wall (+1.35 as a
plate), 0.00 in the open, −2.13 in an alley (−2.06 as a plate) and −7.25 behind a building. No
three-dimensional wave solution or measurement checks the builder directly; the point-source model,
which is the builder's field for a distant source, is checked against both below.

**Scattering walls in the tables** (`src/diffuse_facades`, `tests/test_diffuse_facades.cpp`):

- **A lit wall's diffuse field** at a microphone 200 m in front of a face 4 km by 2 km, in 20 m
  patches, is rho s cos(incidence) times the face's solid angle over pi to 0.2%.
- **The reverse solve is the forward one** to 1e-8, in three bands over twelve directions, for a
  street whose walls exchange energy through the air and off the floor.
- **Every specular reflection scatters its share.** Between two walls 30 m tall and 20 m apart,
  under a wave at 20 degrees, each of 600 patches' irradiance is cos(incidence) times the product
  of rho (1 - s) over the reflections it takes to climb out, to 1e-12, and nothing where the
  last reflection is on the wrong wall.
- **Form factors are reciprocal**, A_p F_pq = A_q F_qp, to 1e-12 where neither is subdivided.

What s = 0.2 on every wall does to the district above (2 kHz, the mean level over azimuth by
elevation):

| Elevation | 0° | 4.5° | 9° | 13.5° | 22.5° | 40° | 70° |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Specular walls | −38.9 dB | −4.1 | −4.5 | −4.6 | −5.6 | −6.4 | −5.8 |
| s = 0.2 | −18.8 dB | −4.8 | −5.0 | −3.8 | −3.0 | −2.2 | −2.1 |

At grazing the diffuse field fills the street's shadow by 20 dB; at low elevations the specular
bounces up the street keep 0.8 of their energy where they kept 1 and the diffuse field nearly
makes it up; higher up the lit facades scatter into the azimuths the street shades. Over every
direction and band the table's energy mean rises from −0.34 to +0.86 dB. Lighting the walls with
the plane wave and its floor reflection alone, the cheaper model, reads 2-3 dB low from 4.5 to
13.5 degrees: the specular bounces lose their scattered share and nothing receives it. On the demo track s = 0.2 moves the seven test microphones by −0.01 to +0.84 dB
against specular walls: most in the street (−2.09 to −1.25 dB against open ground) and the
intersection (−1.50 to −0.97), nothing for the microphone behind a building, which sees only that
building's shaded face. A receiver's diffuse field adds 1 s of setup and about 7 s of lookups on
one thread for the 100-block district.

#### The full-wave reference among buildings

`niceops_fdtd_field` (`src/fdtd`, `tests/test_fdtd.cpp`) against exact solutions, at 1 cm cells
(25 cells a wavelength at the top band's upper edge, 500 Hz to 1.25 kHz), band levels, worst
error, second order and fourth:

| Case | Second order | Fourth order |
| --- | --- | --- |
| Two rays over a rigid floor: four receivers, near, far, on the floor and across the plane of symmetry | 0.080 dB | 0.0005 dB |
| The same with the plane of symmetry gridded as one, against the whole space | within 0.02 | within 0.02 |
| The air applied by delay (0.4 Np/m), against each ray absorbed along its length | 0.054 | 0.0018 |
| A right-angled wedge with no floor, against the edge-source integral over the whole line plus geometrical optics: three receivers deep in the shadow, one lit, one where the wall reflects | 0.077 | 0.031 |
| A concave right-angled corner, a floor and a wall through the whole domain, against the source and its three images | 0.035 | 0.0002 |
| A wall absorbing 0.36 at normal incidence, against its plane-wave reflection (ζ = 9), on its normal and off it | 0.094 | 0.073 |
| The same wall's absorption alone, from its reflected pulse gated from the direct one (1-3.15 kHz, 5 mm cells), at α = 0.05, 0.2 and 0.36 | 0.0497-0.0499, 0.1987-0.1996, 0.3579-0.3594 | 0.0495-0.0499, 0.1979-0.1994, 0.3567-0.3591 |
| The GPU's march against the CPU's (absorbing walls, every PML slab) | 1e-4 of the peak pressure; band levels within 1e-3 dB | the same |
| Marching only the light cones' boxes, against every cell (a block and a wall along a 1.8 m strip) | 3e-7 of each receiver's peak | 5e-7 |

Second order's bias is the source's and the receivers' trilinear spreading over their cells, low
by an amount that grows with frequency; fourth order's tricubic stencils remove it. The absorbing
wall's impedance condition is second order in either. Between EDGE's canyon walls (UE23, α = 0.05) the fourth
order at 6 mm agrees with the second at 4 mm to 0.03 dB mean, 0.28 rms, and the second at 6 mm
with it to 0.24 rms.

**Over many wavelengths** the scheme's phase error decides. Two rays over a floor out to 2.3 m,
2-5 kHz (13 to 33 wavelengths), the cell set by the 5 kHz band's upper edge; band levels' worst
error and rms over four receivers:

| Cells a wavelength | Second order | Fourth order | Fourth order, warped |
| --- | --- | --- | --- |
| 6 | 9.5 dB, 2.57 rms | 1.55, 0.43 | 1.14, 0.31 |
| 8 | 4.7, 1.30 | 0.58, 0.17 | 0.35, 0.10 |
| 12 | 1.74, 0.52 | 0.18, 0.05 | 0.07, 0.02 |

Warping second order makes it slightly worse (0.57 dB rms at 12): its error depends on direction.
A face off the grid is moved to the nearest cell face: the same corner with both planes 4 mm off,
at 8 mm cells, is out by up to 0.56 dB at 500-800 Hz.

**On a scene.** EDGE's UE00 (one row, four receivers on the floor behind it, 1.6-6.3 kHz, 28 band
levels), on the M4 Pro's GPU. For the drone, against the Richardson extrapolation of second order's
3 and 4 mm runs; for the floor source, against fourth order at 4 mm:

| Run | Drone: worst, mean, rms (dB) | Floor source | Time, floor and drone |
| --- | --- | --- | --- |
| Second order, 3 mm | 0.21, −0.04, 0.07 | 0.11, −0.02, 0.05 | 505 s, 1453 s |
| Second order, 4 mm | 0.38, −0.07, 0.12 | | 467 s (drone) |
| Fourth order, 4 mm | 0.08, +0.00, 0.02 | | 221 s, 681 s |
| Fourth order, 6 mm | 0.08, +0.02, 0.03 | 0.19, +0.05, 0.07 | 40 s, 116 s |
| The same, marching only the light cones' boxes | 0.08, +0.02, 0.03 | 0.19, +0.05, 0.07 | 28.5 s, 81 s |

Second order converges from below, worst at 6.3 kHz behind the row; fourth order at 6 mm, 8 cells
a wavelength at the top band's upper edge, is the nearer of the two to the limit at an eighteenth
of the time. Culling moves no band by more than 5e-6 dB. The EDGE tables
([below](#edges-scale-models-against-the-fdtd)) are second-order runs at 3 or 4 mm; at 3 mm that is
within 0.21 dB of the limit.

#### A point source among buildings

The point-source model (`src/point_paths`, `src/double_wedge`, `tests/test_point_paths.cpp`) is
checked against the plane-wave builder and against an exact solution.

- **Far away it is the plane wave.** A source 1000 km off in three directions, one building, the
  microphone beside it, with the plane-wave builder's ray set (no reflections or floor between
  source and edge): scaled by the range, every band equals the table's ratio times open ground's
  energy to 2e-3 dB.
- **It is reciprocal**, source and microphone exchanged, to 1e-9 dB in a district of four
  buildings, through every kind of ray including the shared-face form.
- **The shared-face integral is converged.** Filon's rule, as the model takes it, is within
  0.016 dB (0.0015 dB rms) and 1.5e-3 rad of the midpoint rule at a 192nd of a wavelength over
  some 4000 shared faces of DigiCity and a 49-block district; the midpoint rule at a 24th of a
  wavelength is within 0.027 dB (0.014-0.018 dB rms).

**Double diffraction against boundary elements** (`tools/thick_barrier_bem.py`). A rigid block on
rigid ground, long enough to be two-dimensional, the source and microphone in one plane across it:
there every ray is a 2-D ray times 1/sqrt(its length), so the field in that plane is a
line source's, which boundary elements solve exactly. The solver reproduces the series for a rigid
cylinder to 0.005 dB at 800 Hz; at 60 elements a wavelength its values here move by under 0.2 dB
from 30 (a third of that is the error estimate, and points above 0.2 dB are left out). Blocks 1,
2.44 and 5 m thick and 5.18 m high; receivers 2 to 25 m behind, from 1.2 m up to 8 m, below and
above the roof's plane; 125 Hz to 1 kHz. Error re the exact level, range and rms, dB:

| Block | Source | Microphone | Cascade | Shared-face form |
| --- | --- | --- | --- | --- |
| 1 m | 18° below the roof (10 m out, 2 m up) | below the roof | −6.9 to +0.5 (2.3) | −0.7 to +0.3 (0.28) |
| 1 m | | above | −0.2 to +3.7 (1.4) | −0.4 to +1.7 (0.40) |
| 1 m | 1.6° below (25 m out, 4.5 m up) | below | −16.0 to +0.0 (6.0) | −2.9 to +0.6 (0.92) |
| 1 m | | above | −0.8 to +5.0 (2.3) | −0.3 to +1.8 (0.59) |
| 1 m | 5° above (15 m out, 6.5 m up) | below | −0.2 to +4.0 (1.8) | −0.4 to +1.3 (0.50) |
| 2.44 m | 18° below | below | −3.6 to +0.5 (1.1) | −0.2 to +0.4 (0.15) |
| 2.44 m | | above | −0.4 to +2.2 (0.8) | −0.4 to +0.8 (0.18) |
| 2.44 m | 1.6° below | below | −10.9 to +0.3 (3.9) | −0.9 to +0.4 (0.27) |
| 2.44 m | | above | −0.5 to +4.4 (1.8) | −0.2 to +0.8 (0.23) |
| 2.44 m | 5° above | below | −0.2 to +2.5 (1.1) | −0.2 to +0.5 (0.14) |
| 5 m | 18° below | below | −1.9 to +0.4 (0.5) | −0.3 to +0.2 (0.12) |
| 5 m | | above | −0.2 to +1.3 (0.4) | −0.1 to +0.6 (0.13) |
| 5 m | 1.6° below | below | −7.2 to +0.3 (2.5) | −0.4 to +0.2 (0.14) |
| 5 m | | above | −0.3 to +3.6 (1.3) | −0.1 to +0.6 (0.14) |
| 5 m | 5° above | below | −0.2 to +1.4 (0.6) | −0.2 to +0.5 (0.12) |

The cascade is low wherever the second edge sits in the first's transition region, by 11 dB for a
container stack under a grazing source, and the error does not fall away with frequency: at 1 kHz
the grazing case is still 6.7 dB low. With both ends above the roof's plane the cascade stands and
is off by −10 to +4 dB at 125-500 Hz, mostly the reflection on the roof between the two edges,
which a twice-diffracted ray does not take. Thinner
blocks, from the first study (source 18° below, receivers below the roof), mean error of the
shared-face form against the cascade's:

| Block | 125 Hz | 250 Hz | 500 Hz | 1 kHz | 2 kHz |
| --- | --- | --- | --- | --- | --- |
| 0.05 m | −5.8 (−8.4) | −4.4 (−7.2) | −3.8 (−5.6) | −2.0 (−4.8) | −1.1 (−2.9) |
| 0.2 m | −3.2 (−4.5) | −1.9 (−4.2) | −0.9 (−2.8) | −0.5 (−2.5) | +0.1 (−0.8) |
| 0.5 m | −1.2 (−2.6) | −0.9 (−2.9) | +0.0 (−1.4) | −0.2 (−1.4) | −0.1 (−0.2) |

Within a wavelength or so of each other the edges are in each other's near field, where neither
form holds; a block that thin is a screen, and LoD1 buildings are not.

**Across the roof's plane** (a block 2.44 m thick and 8 m high, no floor, the microphone 1 mm above
and below the plane 1 to 50 m behind), the level steps by at most 0.65 dB for a source 15 m out and
2 m up, 1.9 dB at 125 Hz for one 40 m out and 6 m up (under 0.25 dB from 1 kHz), and 0.43 dB for
a block 10 m thick. Against the boundary elements either side of the plane the shared-face form is
within ±0.6 dB, the exact field moving by 0.1 dB; the cascade steps by 5 to 15 dB. With the source
above the roof, both ends above the line between its edges, the pair takes each end's mirror below
the line (THEORY §6.5): from 125 Hz up the level steps by 0.3-2.4 dB, the most with the source 0.3°
over the roof and the microphone 50 m behind, and 0.3-0.5 dB from 11° up; the cascade there steps by
up to 14 dB.

**Across a step** (THEORY §6.5; a long block 10 m across and 10 m high against one 10 m across
and 7 m high, rigid ground, boundary elements at 45 elements a wavelength, the cases not converged
to 0.15 dB against 30 left out; 125-500 Hz). The sound from above crosses the taller block's far
edge and then the lower one's, which share no face; the lower roof is 16.7° below the line between
them. Error re the exact level, dB:

| Microphones | Sources | Cases | Uniform form: rms, mean, worst | Cascade |
| --- | --- | --- | --- | --- |
| Below the lower roof, 2-10 m behind, 1.2-7 m up | 10.5-15 m up, 30-100 m off | 229 | 0.71, +0.18, +2.42 | 0.96, −0.58, −3.65 |
| The same | 1.5 m up, 20 m off | 30 | 0.88, −0.67, −2.20 | the same |
| Above it, 8-11 m up | 10.5-15 m up | 72 | 0.26, −0.09, −0.99 | 2.58, +1.05, +11.48 |

The first row includes the same step with the taller block 9 m high. From the low source the
pair is not tilted -- the sound crosses the taller block's roof as a shared face first -- and nothing
moves.
Above the lower roof the cases sit on two boundaries: the lower roof's reflection of the first
edge's wave (8.5 m up at 5 m behind, 10 m at 10) and the taller roof's plane (10 m up). A
microphone exactly on either takes the side the ray set gives it -- in the plane, below it; on the
reflection boundary, the reflected side -- where it took both sides' waves at once, 3-9.6 dB high
in the plane and 13 dB at a point on the boundary. Above the taller roof's plane the source and the
microphone are both above the line between that roof's edges, and the pair takes their mirrors
(THEORY §6.5; next paragraph). Across the plane the level steps by 0.45 dB at most from 1 µm below
to 1 µm above (125 Hz, the source 0.3° over the taller roof, the microphone 40 m behind the step;
0.15 dB or less with the source 2° over it or higher), across the reflection boundary by 0.94 dB at
most, 125-1000 Hz: the switch from the aperture to the cascade there. Where the two boundaries meet,
10 m behind the step, the level steps by 0.86-1.16 dB. Across the line through the two edges the uniform form's
level stepped by 0.45 to 2.1 dB from 1 mm below to 1 mm above (the cascade's by 0.02 to 1.5),
the worst a source 0.26° over the taller block's roof, where the end correction is 2.1, the
first wedge's coefficient taking that roof's reflection as if the roof went on. The jump split
(THEORY §6.5, "The jump across a step's line"; opt-in, `--tilted_step_split`) takes the step out:
0.001 dB at most at 0.1 mm either side (next paragraph but one). Of the first row, the 98 cases the tests hold go from 0.53 dB
rms, +2.16 worst, to 0.48 and +1.75 with it, the 72 above the lower roof stay 0.26 (−1.00), and
UE02's six terrace cases go from 0.32 rms (−0.53) to 0.27 (−0.44); the row itself is not
re-measured. Where the microphone's
image in the step's own wall lies behind the first edge, or the source sees the lower roof's plane
while the microphone takes that roof's reflection, the cascade stands; THEORY has why.

**Through a roof's plane, both ends above it** (THEORY §6.5; the same step, boundary elements at
45 elements a wavelength, within 0.09 dB of 30; sources 0.3-9.5° over the taller roof, 15-100 m off;
microphones 5-15 m behind the step, 9.5-13 m up; 125 Hz to 1 kHz, 528 cases). Error re the exact
level by the microphone's height, rms, mean and worst, dB:

| Height | Uniform form | Cascade |
| --- | --- | --- |
| 9.5 m | 0.16, +0.04, −0.59 | 1.25, +0.83, +3.04 |
| 9.9 m | 0.14, +0.02, +0.59 | 1.33, +0.90, +3.24 |
| 10 m (the plane) | 0.25, −0.01, −1.01 | 5.79, +4.60, +11.88 |
| 10.1 m | 0.24, −0.01, −0.96 | 1.77, −1.19, −4.59 |
| 10.25 m | 0.23, −0.01, −0.94 | 1.54, −0.99, −4.06 |
| 10.5 m | 0.21, −0.02, −0.89 | 1.20, −0.72, −3.64 |
| 11 m | 0.17, −0.03, −0.63 | 0.72, −0.30, −2.46 |
| 12 m | 0.12, −0.02, −0.45 | 0.25, +0.09, −0.86 |
| 13 m | 0.12, −0.02, +0.44 | 0.21, +0.10, +0.62 |

Above the plane the pair is the mirrored apertures; below it, the receiver's own. Far above the plane
the two forms agree: with the source 0.5-40° over the roof 60 m off and the microphone at 8 m and
10.5-25 m up (336 cases), the uniform form is 0.18 dB rms (worst −1.73) and the cascade 0.68
(worst −5.10); from 20° up they are within 0.03 dB rms of each other (0.36 and 0.33 at 20°, 0.14 and
0.13 at 40°), and the cascade is off only below 5°, by up to 5 dB.

A wall between two corners takes the mirror rule too, the ends in front of it, and that is where
the rule reaches ground microphones. Against the cascade, on DigiCity's field 1.2 m up (3,000 of its
microphones) with the loudspeaker at its hover spot 2 m up, it moves 4.3% of the microphones by more
than 0.1 dB and none by more than 0.38; with a source 12 m up, 25% by more than 0.1 dB and up to
4.4 dB, the rays grazing along a container's wall between its corners. The four measured
microphones move by 0.04 dB at most, and microphone 7's error stays −4.1 dB mean, 5.2 rms. On EDGE
only UE20's and UE27's rays move, by 0.38 dB at most in a band, and no score moves at two decimals.
Where an end passes over its own edge, from before the wall or roof to over it, the pair goes back
to the cascade; the level steps there by up to 1.8 dB at 125 Hz with the end low over the edge, as
much as with the cascade on both sides (within 0.06 dB): other rays switch there too.

A step's tilted pair keeps the cascade with both ends above its line, and there the level steps
where the microphone crosses the line, by up to 6.4 dB: 2.2-2.7 dB with the source 3.3° above it
(0.35 at 13°, 0.13 at 43°). The direct ray and both edges' single diffractions are all at their
boundaries there; mirroring the pair's term does not reach it (2.8 dB either way), and the mirror
itself is 12 dB from the
exact pair's field. The jump split (opt-in, `--tilted_step_split`) takes it out: at 0.1 mm either side of the line, with sources
0.5, 3.3 and 10° above it and 16° below, 20 and 60 m from the taller block's edge, microphones 2, 10
and 20 m past the lower block, 125 Hz to 1 kHz (96 cases), the step is 0.001 dB at most. At 0.1 mm
the microphone stands on the foot fields' own points, where the carry and the fade are 1, so that
holds for any share or fade and says only that the sides' signs are right. At 1 mm either side the
level changes across the line by 0.9 of what it changes over 2 mm on either side alone (up to
0.16 dB at 1 kHz, 20 m past). Against
boundary elements (45 elements a wavelength, within 0.15 dB of 30), error re the exact level, rms
(worst), dB:

| Cases | Without the split | Split |
| --- | --- | --- |
| Sources 0.5-10° above the line 60 m off, microphones 5 and 10 m past the lower block, 2.4 m below the line to 3.4 m above, 125 Hz-1 kHz (352) | 0.67 (−4.24) | 0.26 (+0.86) |
| The same, 0.1 m below / above the line | 0.45 / 1.68 | 0.21 / 0.17 |
| The same, 2.4 m / 3.4 m above the line | 0.10 / 0.14 | 0.18 / 0.17 |
| The same by the edge-source integral (88 of the 352) | 0.48 (−2.18) | 0.26 (+0.76) |
| Sources 1 and 3.3° above the line, 20 and 60 m off, microphones 2, 10 and 20 m past, within 1.05 m of the line, 125 and 250 Hz (129) | 1.21 (−4.05) | 0.47 (−1.15) |
| The same, 0.02 m below / above the line | 0.78 / 1.81 | 0.61 / 0.55 |

By frequency over the 352, 0.74, 0.81, 0.60 and 0.47 dB rms become 0.25, 0.33, 0.25 and 0.19 at
125 Hz to 1 kHz. Far above the line it costs 0.04-0.08 dB rms. Its share of the jump above the line
(0.85) and its fade were fitted on these two sets, which share the geometry; the stored step tables,
the same cross-section, and UE02 above did not get worse. On a second cross-section (a 14 m block
8 m across over a 6 m one 15 m across, the line 28° down; sources 3-4° above it, 17 and 60 m off;
microphones 2 and 5 m past, 1 m below the line to 1 m above; 125-500 Hz; 72 cases; boundary
elements at 45 a wavelength) the gain is smaller, 0.57 -> 0.50 dB rms, and above the line at 125
and 250 Hz the split is worse (0.61 -> 0.70, 0.26 -> 0.39), below it better (0.96 -> 0.73, 0.71 ->
0.54). That is why it is off by default. Through the taller roof's plane with both ends above it (80
cases) it stays 0.10 dB rms (+0.27), and that plane's continuity 0.110 dB. On EDGE's LoD1 scenes
against the FDTD nothing moves (all 13 runs bit for bit); on the pitched scenes (omnidirectional,
no air) UE01, UE02 and UE05 move by 0.21 dB at most in a band and their scores against the
measurements by 0.03 dB at most (UE02's drone row +1.90 -> +1.87 dB mean, 3.30 rms either way);
DigiCity's four microphones do not move. Over a grid of 1,617 microphones behind a 40 m step with
the source 3.3° above the line, 78% take the two foot fields (the fade above 10^-3 at 125 Hz's lower
edge), doubling the trace and the band levels' time there.

The split is taken wherever the pair's rays reach. With blocks 40 m long and the source 15 m along
them, those rays reach microphones up to 2.6 m past the blocks' ends, and across the line 1-2 m past
them the level steps 0.01 dB; with the split gated on the foot's place along the edges it would step
1.0-2.1 dB at 125-500 Hz. Where those rays stop, the level steps 1.3-1.9 dB along the edges, between
the rays' own steps there above and below the line (0.5-0.9 and 1.4-2.0 dB). Where the line goes into
the floor (23.3 m past the 10 m / 7 m step), a microphone 1.2 m up whose foot fields would lie under
it would lose the split and step 1.8 dB at 125 Hz; its foot slides back along the line to the floor.
Against boundary elements (45 a wavelength) either side of that point, 125 and 250 Hz (8 cases),
the split is within 0.28 and 0.78 dB, the rays alone 2.0-2.4 dB low at 125 Hz and 1.1-1.4 high at
250 (`where a stepped pair's line meets the floor the split goes on`). Summed in energy
(`--ray_coherence energy`) the foot fields' twin rays each add rather than cancel; on the 10 m / 7 m
step 2 m past, the split would step 3.8 dB at the line and add 2.5 dB 0.3 m above it, and it is not
taken there.

**EDGE's stepped terraces** (model scale; boundary elements at 45 elements a wavelength, converged
to 0.1 dB; the drone and the floor source, microphones on the floor 0.46 and 1.25 m behind,
1.6, 3.15 and 6.3 kHz, 12 cases each). Worst and rms, dB:

| Terrace | Uniform form | Edge source | Cascade |
| --- | --- | --- | --- |
| UE01, half gable: ridge, a 0.24 m step down to a flat roof | −0.42, 0.23 | −0.42, 0.23 | −1.63, 0.66 |
| UE02, pent: ridge, a 0.12 m step down to a deck, its edge | −2.75, 1.33 | −2.75, 1.33 | −4.99, 2.68 |
| UE03, gable: a shared face | −0.30, 0.13 | +0.20, 0.07 | the same |

UE02's drone row at 1.25 m goes from 4.0-5.0 dB low to 0.15-0.53; its rows at 0.46 m are left,
2.75 dB at worst: there the microphone is 6 mm inside the far eave's shadow from the deck's edge,
three edges whose pairs are each in transition. The edge source's own integral was 1-3 dB low across
these steps, and leaves them to the uniform form (THEORY §6.5).

**Over a row of roofs** (THEORY §6.5; long blocks 10 m across and 10 m high, 10 m streets, rigid
ground; boundary elements at 45 elements a wavelength, or 20-30 where marked; microphones 2, 5 and
10 m behind the last block, 1.2 m up). The point model with its profile field against the
cascades it replaces (`--no_profile_pe`), error re the exact level, dB, mean, rms, worst:

| Row | Sources (elevation over the first roof, distance) | Cases | Profile field | Cascades |
| --- | --- | --- | --- | --- |
| One street, 125-500 Hz | 1.1°, 100 m; 5.7°, 50 m | 18 | −1.49, 1.61, 2.40 | +1.05, 3.40, 8.04 |
| One street, 1 kHz (20 elements) | the same | 6 | −0.20, 0.28, 0.40 | −1.53, 3.49, 4.69 |
| One street, 125-500 Hz (30) | 16.7°, 50 m | 9 | −0.29, 1.03, 1.60 | −1.42, 2.19, 3.86 |
| One street, the second block 8 m high | 1.1°, 100 m; 5.7°, 50 m | 18 | +0.61, 1.18, 1.50 | +1.27, 1.86, 3.17 |
| Two streets, 125-500 Hz (30) | all three | 27 | −1.77, 2.10, 3.55 | +4.11, 6.70, 14.54 |

The cascades do not settle: over one street they are 1.2-1.6 dB low at 125 and 250 Hz and 8 dB
high at 500 Hz at every microphone, and leaving out the thrice-diffracted rays moves their mean
from +1.1 to −3.8 dB. At these single frequencies the profile field reads low, by a margin that
falls with frequency: over one street 2.2-2.4 dB at 125 Hz, 0.9-1.2 at 250 and 1.0-1.3 at 500, over
two 2.2-3.6 at 125 Hz. That is not a bias in a band's level. The streets' reverberation between
their walls, which the march does not carry back, makes each street a lightly damped cavity whose
resonances lie a few hertz apart, and at one frequency the exact field sits on one or between two.
Averaged over each third-octave band (boundary elements at 16 frequencies a band, 30 elements a
wavelength; sources and microphones as above, 125, 250 and 500 Hz, 18 band levels a row), rms and
worst, dB:

| Row | Profile field | Round trips (not kept) | Round trips at a run's three samples a band |
| --- | --- | --- | --- |
| One street, 10 m | 0.22, −0.35 | 0.15 | 0.49 |
| Two streets, 10 m | 0.40, −0.64 | 0.25 | 0.72 |
| One street, 20 m | 0.66, −1.22 | 0.65 | 0.93 |

At 125 Hz the profile field is −0.31 to +0.18 dB. Carrying the reverberation back -- round trips
of the field below each next roof across its street, 16 of them faded out as the street widens past
60 radians, built and measured -- took the single-frequency scores over one street from 1.61 to
0.72 dB rms and two from 2.10 to 0.87, and held for streets 0.5 to 3 times as deep as wide; but a
band's level moved by 0.15 dB at most, and the trips' fine structure in frequency (delays up to 32
widths) made a run's band levels worse, as above. They are not in the model. One
block alone, and two touching (a step up or down, no street), are left to the cascades: 0.16 dB
rms for the block, 0.62 and 1.99 for the steps, which the profile field does not better (0.65 and
2.03 in two dimensions).

**At an obtuse corner.** A block 8 m high whose wall turns by 20° at a corner, 12 m each way, the
source 18 m from the corner and 4 m up, 12 microphones in front of the other wall 1.5 m up, against
the full-wave reference (`niceops_fdtd_field`) at 63, 125 and 250 Hz: 0.16 dB rms with the source
38° off the first wall's line and 0.14 at 42°. With the shared face's end point taking the mirror's
coefficient, which has a pole at 40°, it was 2.45 and 1.84, 7.4 at worst.

**Deep streets.** The default two reflections on each side of an edge (`--max_edge_reflections`,
`--max_twice_reflections`) are enough for a source well above the roofs and too few for a low one over
a street narrower than the roofs are high. On a 3 x 3 grid of blocks, the default less six
reflections, mean level by the source's elevation:

| Streets | 1-5° | 5-15° | 15-30° | 30-60° |
| --- | --- | --- | --- | --- |
| 4 m | −3.3 dB | −2.7 | −1.2 | −0.06 |
| 12 m | −0.7 | −0.3 | −0.04 | −0.01 |

More is not always better: against the full-wave reference in two 3 m gaps, single bands were 3-11 dB
low at the default and within 3 dB at four, and at eight one overshot by 5 dB.

**The jump split and reciprocity.** `--tilted_step_split` looks for the step from the microphone's side
only, so exchanging the source and the microphone over touching blocks of unequal height moves the
level: over 400 random pairs, 0.01 dB median, 0.27 at the 90th percentile, 2.66 at most. Without it the
exchange agrees to round-off.

**Terraced houses.** A row given as touching houses of one height is the row of long blocks: three
rows 9 m high and 10 m deep, 12 m streets, sources 60 and 120 m out at 12 and 25 m, microphones 16 m
behind the last at 1.5 and 8 m, 63-500 Hz, 32 band levels against boundary elements averaged over
each band. As long blocks, −0.15 dB mean, 0.62 rms, −1.42 worst; the same rows cut into 8 m or 30 m
houses give the same levels to 0.01 dB. Judged house by house, whose party walls then ended the row
under the line, they kept the cascades: +6.8 mean, 9.4 rms, +17.4 worst.

**Dip.** A touching roof lower than both its neighbors takes the profile field as a street does
(THEORY §6.5). Blocks 10, 8 and 10 m high touching over 30 m, rigid ground, boundary elements with
the CHIEF points below the dip's floor; line sources below the roofs' plane (100 m off), 1.15° and
5.7° above it; microphones 2 and 10 m behind, 12 heights from 9 to 11 m through the plane. Error re
the exact level, dB, mean, rms, worst:

| Set | Cases | Profile field | Cascades (`--no_profile_pe`) |
| --- | --- | --- | --- |
| 125-500 Hz (30 elements) | 216 | +1.02, 1.39, 2.86 | +1.48, 4.92, 16.26 |
| 1 kHz (20) | 72 | −1.25, 1.51, 2.39 | −0.90, 2.70, 5.00 |
| 250 Hz (45) | 72 | −0.17, 0.20, 0.47 | −1.13, 2.64, 6.07 |

Averaged over the 125 and 500 Hz bands (8 frequencies each, x = 2 m behind): 0.49 and 0.17 dB rms,
against the cascades' 3.32 and 3.01. Across the plane, 9.99 → 10.01 m, the cascades stepped −5.3 to
+22.5 dB; the profile field steps 0.00 to +0.39, as the boundary elements do (0.00 to 0.39). With
the microphone exactly at roof height the cascades take a third ray set; source below the plane,
1 kHz, z = 9.99 / 10.00 / 10.01: −10.9 / +3.7 / −3.7 dB by the cascades, −10.9 / −10.7 / −10.5 by
the profile field. A dip pair costs about 128 ms over 21 bands, as a street does, against about
1 ms by the cascades. A dip whose floor is two footprints of one height (10/8/8/10, the same
cross-section) takes the 10/8/10 profile within 0.01 dB, a run of one top being one roof; judged
block by block it would be no dip and keep the cascades, stepping 6.5 dB at 250 Hz and 7.2 at
1 kHz across the plane.

The dip is taken in no stored test and nowhere in DigiCity; of the EDGE scenes, only in UE05, a shed-roof terrace whose LoD1
stand-ins (0.612 / 0.492 / 0.612 m, touching) are dips; UE05 has no FDTD. Against a 2-D BEM of that
stand-in (2-16 kHz) the rms goes 1.27 → 1.26 dB, worst 2.83 → 2.14: the drone 1.28 → 0.65, the floor
source 1.26 → 1.65 (mean −1.63, which the bare 2-D profile field gives too: its low bias near the
floor). Against UE05's measurements, which are of the pitched roofs, the stand-in moves the floor
source's rms from 4.64 to 6.10 dB (flat at the mean height) and 6.41 to 8.41 (flat at the ridge),
the drone's 2.21 → 2.35 and 2.00 → 2.23, and all 554 pitched band levels' from 4.57 to 4.67 and
5.83 to 5.98 ([Pitched roofs](#pitched-roofs) has the table); the roof planes do not move.

Tried for the same cascades and not taken: a Vogler / Xia-Bertoni grazing multi-edge factor on the
chain (its settled field, 1/(N+1), is wrong over rigid roofs: BEM gives −2.4 to −7.5 dB at the plane
against the factor's −10 to −14; at 1 kHz the street went 2.8 → 5.0 dB rms and the dip 2.7 → 6.1,
the stored step table 0.53 → 4-7); a Kirchhoff aperture march (within 0.12 dB of the profile field,
no closer to BEM: street 1.47, dip 1.38 rms; it removes the steps above the fade but costs more
than the profile field on a single street); and the edge-source integral (moves the step by 0.12 dB
at most).

Left: above the profile's fade ($kD$ from 3000; 5.5 kHz on a 30 m row) a row's cascades still step
3-5 dB across the roofs' plane at 6.3-10 kHz and spike at roof height, and so do touching steps that
are not dips and rows not crossed near grazing at every frequency.

In a run, over a terraced district (8 flat-roofed rows 30 ft deep and high, 600 ft long, 40 ft
streets, observers 4 ft up in the streets and behind) under the demo approach, 22% of the
(observer, state) pairs take a row's profile. The profile gives way to the rays it stands for as
the row grows in wavelengths (THEORY §6.5, $kD$ from 3000 to 6000). On 30 of those pairs, sampled,
one core, 25 Hz to 10 kHz:

| Profile | Cost a pair (the cascades 0.085 s) | A-weighted, profile less cascades: mean, worst |
| --- | --- | --- |
| Taken at every band | 3.18 s (37x) | −0.20, −2.13 dB |
| To $kD$ = 6000-12000 | 1.87 s (22x) | −0.20, −2.05 |
| To $kD$ = 3000-6000 | 0.98 s (12x) | −0.19, −1.79 |
| The same, the column to what its end needs (the model) | 0.48 s (5.6x) | −0.19, −1.79 |

The A-weighting is with a flat source spectrum (median −0.01 dB in every case). By band, the
profile less the cascades is −0.1 to −0.5 dB on average, −5.7 at worst (200 Hz), up to 1.6 kHz,
and nothing from 3.15 kHz in the model. With the profile a run there costs about 2 times one
without (`--no_profile_pe`). The column's cut (THEORY §6.5) moves the field by 0.024 dB rms against
a column up to the source, 0.1 dB at most where the profile has weight.

- **Convergence.** Against the same march in a domain 250 wavelengths high, a street's parts are
  within 0.09 dB at 1, 3.15 and 8 kHz, from a source 100 m off and from a microphone 4 m before the
  row; a domain 15 wavelengths high, which reflected the waves meeting its absorbing layer near
  grazing, was 1.1 dB off at 3.15 kHz and 3 dB at 8 kHz. Over three rows from 125 Hz to 8 kHz the
  grid's twenty points a wavelength are within 0.022 dB of a fourth-order (Numerov) march on the
  same grid; sixteen points would be 0.07 off, and Numerov's own fewer points buy nothing, the
  roofs' corners holding both orders to second-order convergence (at equal cost, ten points of
  Numerov 0.18 dB against twelve of second order 0.15). The
  split-step march is within 0.04 dB of Crank–Nicolson at a tenth of a wavelength, and its 50°
  within 0.03 dB of 60° for sources to 40° over the first roof. With the roofs on nodes the level
  is smooth in frequency (its largest second difference 0.005 dB over 480-520 Hz in half-hertz
  steps, roofs at 10 and 8 m), where a roof between nodes stepped it by 0.2 dB.
- **Continuity.** Swept in 240 steps at 250 Hz -- the microphone 2 m behind the street from 1.2
  to 19.2 m up, the source's elevation through 22-46°, the line out past the blocks' ends, the
  microphone over the last roof's corner, and the microphone's elevation through the source's --
  the profile field adds no step the cascades do not have, its weight's largest second difference
  0.021. With the microphone in the roofs' plane the cascades step 11 dB, from −6.0 to −17.1 dB re
  free field between 9.99 and 10.02 m up; the profile field is smooth there, its largest second
  difference 0.010 of the sweep's largest field against the cascades' 0.25.
- **The band sums.** Its four parts, each a ray of its own length, give a street's band levels at 1
  and 2 kHz within 0.02 dB of the field's energy sampled at 16 points a sub-band. One ray carrying
  the whole field at each sub-band's middle reads 3.3 dB high at 2 kHz, and up to 10 dB in a
  single sub-band: the ends' floor images interfere across a sub-band.
- **Each part's phase** goes as its own path's length to 0.03-0.24 m, 250 Hz to 1 kHz.
- **Reciprocal** to 1e-6 dB with the ends swapped, both ways round weighed, obliquely across the
  row and with a building off it; the GPU's levels within 0.02 dB of the CPU's.
- **EDGE.** Only UE12's and UE13's receiver R3, behind both terraces, takes the profile field
  (weights 0.21-1). Against the FDTD there (1.6-6.3 kHz at model scale), the floor source's band
  levels go from 3.54 dB above it on average to 1.00 below (UE12) and from 1.85 to 1.07 above
  (UE13), the drone's within 0.06 dB of where they were (+0.5 and +0.6); over each row's four
  receivers the rays' rms against the FDTD goes 2.30 → 1.66 dB (UE12 floor), 2.73 → 2.61 (UE13
  floor), 0.40 → 0.35 and 0.36 → 0.37 (the drones). From the floor source the measurements read
  4.2 and 6.1 dB above the FDTD at R3, so against them those rows go 4.09 → 4.80 and 5.91 → 6.06 dB
  rms, and all 1124 shadowed and lit band levels 3.74 → 3.77.
- **Cost.** A street's four rays over 24 bands from 50 Hz to 10 kHz take 0.29 s of one core,
  0.11 s to 4 kHz, where the 28 rays they replace take 1 ms. The march grows as the frequency
  squared, and holds 0.27 s of the 0.29; the factorizations 0.06 and the Huygens line 0.04.

**On the GPU** (the default on a Mac, an M4 Pro), which works in single precision:

- **The sums.** Against double-precision sums of the same amplitudes, over ray sets of 200 to 1100
  rays with lengths from 120 m to 2 km and bands from 50 Hz to 10 kHz, the GPU's pair sums agree
  with the CPU's to 1.1e-5 dB, and its Gauss–Legendre integrals with every pair summed to
  3.4e-6 dB.
- **The amplitudes.** The UTD transition function agrees with the CPU's to 6e-7 and the wedge
  coefficient to 3e-5 (relative, wedges of n = 1 to 2 including angles within a hair of a
  boundary), and a Filon panel with its exact integral to 4e-5 of the panel. The shared face's
  aperture is worked out once for all of a run's wavenumbers rather than for each, its panels
  ending at each one's taper and extent: on the Filon test's faces it is within 0.006 dB of the
  fine midpoint rule from 50 Hz to 10 kHz, where the CPU's own is within 0.017 dB. Band by band,
  amplitudes the GPU forms give levels within 1.6e-4 dB of the same batch given the CPU's (five
  pairs among containers and blocks, 96 rays over shared faces, 50 Hz to 10 kHz), and with the
  shared faces sampled on both, within 2.4e-4 dB.
- **The partial sums.** The cone's and the energy sum's band levels, over the same five pairs and
  nine bands from 50 Hz to 10 kHz, with a cone of 1° and of 6°: within 3e-4 dB of
  `partially_coherent_energies`.
- **In a run.** `niceops --buildings` on the demo approach: SELs within 1e-6 dB of the CPU's, with
  the states sampled and with every state evaluated. `niceops_point_field` over every fifth of its
  source positions, the shared faces sampled on both: band levels within 0.04 dB.
- **On an AMD GPU** (HIP, an Instinct MI210), the same checks: pair sums within 1.7e-5 dB and
  integrals within 1.8e-6 dB; the UTD transition function within 6.2e-7; a Filon panel within
  3.6e-5 of the panel; the GPU's amplitudes within 4.7e-4 dB of the CPU's, 8.5e-4 dB with the
  shared faces sampled (286 rays over shared faces); the partial sums within 4.9e-4 dB; and
  `niceops --buildings` on the demo approach, SELs within 1e-6 dB. The wedge coefficient is within
  4.9e-7 of the terms it sums, but 1.4e-4 of D itself at a wedge of n = 1.0002, whose four terms
  cancel in pairs by 2,000 times: one float rounding of its terms is 6e-8 of them. The M4 Pro's
  worst over the same wedges, 3e-5, is a quarter of that rounding there, so the test holds D to
  its terms (1e-5).
- **Rays that cancel.** Single precision holds a sum of energies to about 1e-7 of the energies
  summed, so what is left of rays that cancel is lost in it. Sources from the floor to 5 m up over
  ground of σ = 20, 200 and 2000 kPa s/m², microphones on the floor and 1.2 m up at 50 to 1200 m,
  five bands from 250 Hz to 16 kHz, by the level re free field, worst difference from the CPU:

  | Level re free field | Open ground (up to 8 rays, integrated) | Blocks beside the path (more, by pairs) |
  | --- | --- | --- |
  | above −40 dB | 1e-4 dB | 0.015 dB |
  | −40 to −50 dB | 2e-4 | 0.11 |
  | −50 to −60 dB | 4e-4 | 0.66 |
  | −60 to −70 dB | 0.0012 | 2.1 |
  | below −70 dB | 0.019 | noise, or −300 dB |

  A band that far down is some way below the others at the microphone; where it matters, take
  `--no-gpu`. The cone's and the energy sums, which `niceops --buildings` takes, go by pairs.
- **The levels** otherwise differ from the CPU's by what the CPU's cutoff leaves out, the pairs whose
  sinc has fallen below 1/30, which the integral keeps:

| Case | Band levels | Median | 99th percentile | Worst |
| --- | --- | --- | --- | --- |
| 49-block district, a drone 30 m up, 20 microphones, 3 bands | 60 | 4e-5 dB | 0.012 dB | 0.012 dB |
| DigiCity, the loudspeaker at hover spot 5, 100 grid points, 3 bands | 300 | 5e-5 dB | 0.015 dB | 0.030 dB |
| 49-block district, 60 points of a drone's track 40 m up, 185 microphones, 24 bands | 266,400 | 2e-5 dB | 0.022 dB | 0.090 dB |

**Continuity.** Where every boundary's partner is traced the field is continuous: west of a tall
box, lines of microphones 2.5 cm apart across its corner's shadow and reflection boundaries step
by 0.32 dB at most between neighbors (125 Hz to 2 kHz). Across a city it is not. A sweep of
DigiCity (80 random lines of microphones 2.5 cm apart, 1.2 m up, the source at hover spot 5 and at
four points of flights 5 and 8.5 m up, 79,460 positions, 160 Hz to 5 kHz summed flat, walls
absorbing 0.05, 70% RH) finds 434 steps of more than 1 dB between neighbors, 0.55% of positions,
1.7 dB at the median and 9.5 dB at most. By the ray that appears or vanishes there, and why:

| Class | Steps |
| --- | --- |
| A diffracted ray's leg meets another edge, or its reflection leaves its wall: the ray that would take over needs a second edge with those reflections, or a third | 265 |
| A specular ray's first or last leg meets an edge: the diffracted ray that would take over needs 3 or 4 reflections on one side, beyond `--max_edge_reflections` 2 | 90 |
| A diffraction point leaves the end of its edge | 23 |
| A twice-diffracted ray's point reaches the floor at a wall's foot: it would carry on with the floor between its edges | 13 |
| The same rays, summed with a sign flipped | 15 |
| None of these found (the partner traced: 7) | 28 |

With `--max_edge_reflections 4` the second class goes but the diffracted rays it adds have their
own: 490 steps, 10.1 dB at most, for 20% more time.

That sweep predates three roof edges, a reflection between two edges (a facade or the floor) and two
reflections at each end of a twice-diffracted ray. On 20 of its lines (3771 positions, the source at
hover spot 5 only) those took the steps of more than 1 dB from 31 to 23, the median step from 1.8 to
1.5 dB and the largest from 9.5 to 4.9; the floor between two edges alone removed the two at a
wall's foot, for 8% of the demo `--buildings` run.

The cutoff itself, against every pair summed, moves the district's band levels by 0.002 dB at the
median and 0.037 dB at worst (40 microphones, the drone 30 m up, 24 bands). The ray dumps are
identical either way. The table's runs leave the air's absorption out; with it (70% RH, the
district's first row), the GPU's levels are within 0.012 dB of the CPU's, as without, and the
GPU's amplitudes within 2.4e-4 dB of the CPU's over the amplitude test's five pairs.

Cost: in the table builder's test district, a point source 10 m up in a street, the seven test
microphones take 0.44 s on one thread over B407's 31 bands. Among 49 blocks with roofs 10 to
40 m, a drone 30 m up costs 0.042 s per microphone on one thread over 24 bands. 60 points of a
drone's track 40 m up, over 185 microphones, take 30 s on 14 threads with `--sources` (34 s as a
run per source), and 3.9 s on the GPU. These were measured with every shared face's integral at
every wavenumber (`--exact_shared_faces`).

**An edge's ends in UTD** (THEORY §6.5, "An edge's ends"; `tests/test_point_paths.cpp`,
`test_wedge.cpp`, `test_buildings.cpp`). Against the edge-source integral, which takes each edge's
ends exactly: a box 10 by 20 m and 6 m tall, the source 3 m up 15 m before it, the microphone
swept up past its corner's top (15, −5, 1-14 m) and across past its end (15, −8 to 8, 9 m) in
0.25 m steps, rigid. Away from the planes of the corner's faces through the vertex (0.5 m or
more), rms and worst per band (dB):

| Band | Up, with ends | Up, unending | Across, with ends | Across, unending |
| --- | --- | --- | --- | --- |
| 125 Hz | 0.34, 0.72 | 3.08, 7.13 | 0.24, 0.59 | 2.05, 7.10 |
| 250 Hz | 0.28, 0.60 | 0.66, 1.39 | 0.22, 0.69 | 1.57, 4.01 |
| 500 Hz | 0.20, 0.86 | 0.88, 2.58 | 0.08, 0.30 | 1.05, 2.42 |
| 1 kHz | 0.05, 0.20 | 0.78, 2.39 | 0.06, 0.28 | 0.76, 2.39 |
| 2 kHz | 0.03, 0.08 | 0.70, 2.98 | 0.03, 0.11 | 0.73, 2.98 |

Within 0.5 m of those planes -- the double transition, where an end's transition meets a face's
reflection boundary and the per-term weights stand in for the vertex's own coefficient -- the ends
are no better than none: 1.21 dB rms and 3.68 at worst (125 Hz, on the roof's plane) going up,
against 1.03 and 3.13 unending; 0.82 and 1.96 going across, against 1.01 and 2.66. Albani et
al.'s vertex coefficient (IEEE TAP 57, 2009), re-derived for rigid faces, is what would put that
right.

Continuity: as the corner's Keller point leaves its top, and past the end as the microphone
crosses the plane of a face into the wedge's solid side, a micrometer's move changes the field by
1e-5 dB, where with the edges unending the first is a 3.8 dB step. Where a third edge cuts a
twice-diffracted ray the handover steps 0.063 dB at worst (125 Hz), against 0.046 with no ends
anywhere. Image theory (a low block's roof edges running into a wall filling a half-space) holds to
0.02 dB by UTD and by the edge source, the edges going on in their images at the wall. A microphone flush on a
wall facing the source is within 0.107 dB of one a hair off it (0.007 with the edges unending): the
backscatter off the far corner along the face, which only the one off the face has, is stronger
with the corners' ends.

On DigiCity's 3-D render (a loudspeaker flown along the central street 8.5 m up, 177 positions,
11,250 cells of floor, walls and roofs 0.5 m across, 160 Hz to 5 kHz summed), 0.17% of cell-frames
sit 3 dB or more off the median of their neighbors on the same surface, and 0.010% dip or peak
3 dB against both the frames either side; 0.17% of roof cells ever do so in the flight. With the
edges unending (and two edges across a step by the cascade, which moves microphone 7 by under
0.1 dB) those are 0.33%, 0.025% and 14.4%: the one-frame dips where two roof edges meet at a
corner. The slope and twice-diffracted roof paths and the shared face's limit at its line move 0.85%
of the cell-frames by more than 0.1 dB, at most 1.7 dB and +0.0001 dB on average, and leave those
three shares as they were. The row of roofs' profile field moves none of them.

**The edge-source integral** (`--edge_source`; `src/edge_source`, `tests/test_edge_source.cpp`).
First order, against exact solutions:

- **The plane-wave limit** (a point source receding along the incidence direction, extrapolated from
  1e8 and 2e8 m): Sommerfeld's rigid half-plane within 8e-7 of the field (k r from 0.5 to 200, four
  incidences, every 7.5°, boundaries included); the right-angle wedge's eigenfunction series
  (n = 3/2, k r 10 and 40) within 1.5e-6 dB.
- **Against UTD** over 300 random wedges, a third within a few degrees of a boundary: 0.16, 0.021
  and 0.0005 dB at k = 5, 50 and 500 m⁻¹. Reciprocal to 1e-13. Across a boundary and as the apex crosses an edge's end, steps of
  2e-9 rad or m move the field by 8e-8 and 4e-8, its own slope.
- **The quadrature**: the steepest-descent tails within 1.4e-8 of direct integration along the edge;
  the 72-wavenumber spectrum (Filon's rule in the path) within 4.4e-5, 0.0004 dB, of the field at
  each.

Second order:

- **The level curves are the nested integral** to 4e-6 (two screens, a block's roof with the plane
  factor 1/2, and a screen's top with a perpendicular edge whose boundaries cross it; k = 1 to 30).
- **Over the long block** of the table above (2.44 m, all 80 cases), through the whole model, the
  field is within 0.28 dB of the boundary elements, 0.10 dB rms, where the shared-face form is
  within 0.94 dB, 0.21 rms. Without the plane factor of 1/2 over the roof the integral is the
  cascade without UTD's grazing half, to 0.01-0.1 dB at k = 20.
- **The cascade is the integral away from transitions**: two screens with the second edge at 0, 45
  and 90° to the first, k = 50 and 100, within 0.007 dB and 0.005 rad.
- **The partners' corrections are what make it localized.** On the perpendicular pair, in a window
  of 40, 80 and 160 radians about the least path, the second order alone gives −68.94, −69.84 and
  −70.44 dB (k = 20) as the boundary point enters; with the corrections, −68.944, −68.945 and
  −68.948, the corrected cascade −68.963.

**What it changes in DigiCity** (11 microphone positions across the city, the loudspeaker at hover
spot 5, 250 Hz and 2 kHz; 1241 once- and 4825 twice-diffracted rays). Once-diffracted, UTD against the
integral along the edge's infinite line: 0.001 dB at the median, 0.01 at the 90th percentile,
transitions included. Against the integral over the edge's own length, the ends counting (a
vertical edge on the floor taken through it): 0.25 dB at the median and 1.6 at the 90th percentile
at 250 Hz, 0.10 and 0.69 at 2 kHz; by the excess of the path through the nearer end, in radians:

| End's excess | Rays | Median | 90th percentile |
| --- | --- | --- | --- |
| under 1 | 179 | 3.0 dB | 5.5 dB |
| 1-3 | 191 | 1.0 | 1.7 |
| 3-10 | 547 | 0.29 | 0.99 |
| 10-30 | 642 | 0.14 | 0.58 |
| 30-100 | 592 | 0.10 | 0.33 |
| over 100 | 331 | 0.03 | 0.15 |

Twice-diffracted, over parallel edges, the cascade against the integral over infinite lines: 0.01
to 0.03 dB at the median and at most 0.06 at the 90th percentile wherever the smaller transition
parameter is 0.3 or more; below 0.3, 0.025 at the median and 3.3 dB at the 90th percentile, 15% of
rays over 1 dB. Over the edges' own lengths (in a window of 40 radians) the median ray moves by
0.89 dB at 250 Hz and 0.06 dB at 2 kHz. DigiCity's four microphones, the loudspeaker at hover
spot 5, 160 Hz to 6.3 kHz:

| Microphone | Up to 500 Hz | From 2 kHz | Most |
| --- | --- | --- | --- |
| 2 | −0.01 to +0.03 | 0.00 | +0.03 dB at 315 Hz |
| 7 | −0.50 to +0.64 | −0.16 to +0.28 | +0.64 dB at 250 Hz |
| 8 | −0.32 to +0.10 | 0.00 to +0.03 | −0.32 dB at 400 Hz |
| 10 | −0.45 to 0.00 | −0.01 to +0.01 | −0.45 dB at 200 Hz |

**Against measured scale models** (RWTH's EDGE database: 12 LoD1 scenes at 1/5 to 1/20 scale in a
hemi-anechoic room, rigid floor, receivers on the floor mostly in the buildings' shadow; each ray
given its loudspeaker's measured directivity at its emission angle and the air's absorption,
summed coherently over the band; pairs at least 15 dB over noise whose repeats agree to 0.5 dB,
1.6-20 kHz at model scale; one gain per loudspeaker fitted, the archive's being undocumented),
the two are close: 4.06 and 4.09 dB rms over 1124 band levels, 4.32 and 4.35 over the 845 in
shadow. At model scale the buildings are many wavelengths long, so their ends matter little, and
what is left is not diffraction's form. Read with the archive's UE06 and UE07 measurements swapped,
as the full-wave runs suggest ([below](#edges-scale-models-against-the-fdtd); not confirmed), the
two models are 3.74 and 3.76 dB rms over all, 3.91 and 3.94 in shadow. The floor-source rows in UE06 and UE07 are 2.41 and 2.11 dB rms by
UTD and 2.28 and 2.27 by the edge source, against the FDTD's 2.22 and 2.31.

**Continuity.** On 20 of the sweep's lines (3771 positions, the loudspeaker at hover spot 5 only),
`--edge_source` left 30 steps of more than 1 dB where the model without it left 31 (9.1 and
9.5 dB at most), before either took a third edge or a reflection between two: the steps are
partners the orders leave out -- a leg meeting a third edge, a reflection past
`--max_edge_reflections` -- which neither model traces.

**Cost.** DigiCity's four microphones, 17 bands, on one thread: 0.22 s without `--edge_source`,
58 s with every twice-diffracted ray by the integral at tolerances a hundred times tighter. On 14
threads, the model as run against that full integral:

| Case | UTD | Edge source, full integral | Edge source, as run | As run against the full integral, A-weighted |
| --- | --- | --- | --- | --- |
| DigiCity, four microphones, 160 Hz-6.3 kHz | 1.3 s | 145 s (357 s CPU) | 16.9 s (155 s CPU) | within 0.0001 dB (0.001 in a band) |
| Demo district, 38 states × 7 microphones, 10 Hz-10 kHz | 0.27 s | 497 s (5177 s CPU) | 20 s (223 s CPU) | within 0.012 dB (266 pairs; 0.06 in a band) |
| EDGE, the 13 scene-source runs against the FDTD | | minutes | 3.6 s | each run's rms within 0.04 dB |

As run: the integral's tolerances a hundred times looser, the cascade times the edges' end ratios
out of both transitions, and a pair's integrals over threads (THEORY §6.5; internals/urban.md). Each
wavenumber chooses between the cascade and the integral alone, the ratios let the other edge's point
slide, and a ray with both edges' ends near takes the integral, which DigiCity's small containers
pay for. With one edge's end near, the ratio held at the stationary point was 1-3 dB off the
integral; with the other edge's point sliding it is 0.3 dB at worst, the end within a Fresnel zone
of the ray. With both edges' ends near no product of the two ratios holds (up to 11 dB off), which
is why those rays take the integral. The integral's own tolerances (THEORY §6.5) move no level by
0.002 dB. A cheaper rule, the other edge's point held fixed and the choice made at the run's least
wavenumber, takes DigiCity in 10.5 s but is 0.09 dB off in a band there and 0.75 on the demo
district, up to 3 dB with one end near on coupled edges, and makes a band depend on the run's band
limits. What is left is the twice-diffracted rays near a transition at low frequency and over
shared faces, about 0.8 s of CPU a pair on the demo district where UTD takes 4 ms: a trajectory's
few thousand pairs in a run (`niceops --buildings --edge_source`) take minutes, not seconds, so UTD
stays the default.

**Where it departs from UTD most, unchecked.** On the demo district 6 of the 266 pairs move by more
than 1 dB A-weighted, all at one microphone 3500 ft from the source deep behind the tallest
building, where the levels are 40 dB below the district's: up to +20 dB. Two things carry it there,
once-diffracted rays kept past a roof edge's end (the corner's wave, which UTD has no ray for) and
a twice-diffracted ray over a roof edge and the vertical edge it meets, 29 dB above its cascade near
their shared vertex. Neither has been checked against a full-wave field: the case is a kilometer
across. The long block's 40 cases in its test: 4.9 s, against 0.01 s for the uniform form's 80.

Taken over [0, L], a vertical edge on the floor has a false end there, a meter or so from every
street-level ray, which moves microphone 7 by −1.5 dB at 160 Hz. Leaving the integral only to rays
within 45 dB of the band's energy moves microphone 7 by up to 0.48 dB: hundreds of rays each under
that carry half a decibel between them.

**The plane-wave table under a hover.** DigiCity (six container stacks 5.2-7.8 m tall,
`urban/digicity` in the harness), its 22 microphones at 1.2 m, a hover at each of its seven hover
spots at 15, 30 and 60 m, the B407's hover sphere as a directional source (there is no drone
database), rigid floor: the plane-wave table (`--urban_table`, on ground of 10^6 kPa s/m^2) differs
from the point model, its rays summed coherently, by 0.42 dB rms at 60 m, 0.89 at 30 m and 2.34 at
15 m. The table's distant-source approximation recovers only as the source rises well clear of the
buildings.

**Roofs as reflectors** (`niceops_point_field`, `--no_roofs` to compare). A microphone 1.5 m above
a 200 m roof, its edges 90 m off, the source 30 m above the roof: the direct ray and the roof's are
two rays over a rigid floor to within 0.05 dB in every band, and without roofs the level is 1.5 dB
or more lower. Where a roof's edge hides its reflection the field is continuous to 0.01 dB from
1 µm either side of the boundary. On EDGE's scenes against the FDTD ([EDGE's scale
models](#edges-scale-models-against-the-fdtd)), roofs move only the drone over rows of unequal
houses, where the low roof reflects up to its taller neighbors' edges: UE07's drone from 2.54 to
2.29 dB rms with UTD and from 0.95 to 0.82 with the edge source, its worst band from 2.9 to 2.1 dB;
UE06's from 1.98 to 2.00 and from 1.43 to 1.47. These are the roofs' own effect, measured with the
model's other rays as they then stood; that section's table has the scenes' current levels. The
floor sources, and the drone over the even rows, do not move: a ray off a roof reaches only what
stands above that roof, or an edge higher still. UE06's floor source, 5 dB low where the FDTD's
strongest arrival crosses a roof between two edges, needs a reflection between those edges, not
the roof's own (that section, R1 and R2).

#### Coherence between emission directions

How `--buildings` adds rays that leave the source apart (THEORY §6.5) was fitted to flight tests in
the harness's `coherence/` (its README has the method and every table): the 2017 Bell 407 level
passes 283104-05 (60 kt) and 283108-09 (100 kt), 47-48 ground boards within 1500 ft, its high
hovers H7-H10 (runs 283427-30 and 283437-40, 13 boards on a 500 ft semicircle), and PANAM's
hexacopter flyover (13 boards). Each board's pressure is de-Dopplerized onto emission time, and per
pair of boards, window and third-octave band the band coherency is the cross power over the root of
the two auto powers, segment lengths following the band so the geometry is taken while it holds.
A model is scored by the mean of |ρ − model|², which sets the mean square error of two rays' band
energy at an unknown relative path phase:

| | coherent (ρ = 1) | energy (ρ = 0) | the rotor's delay alone | the model | each band and separation's own mean |
| --- | --- | --- | --- | --- | --- |
| B407 passes | 1.156 | 0.294 | 0.439 | 0.278 | 0.276 |
| B407 hovers | 1.130 | 0.247 | 0.423 | 0.227 | 0.212 |
| Hexacopter, its rotors' delays half each way for the delay | 1.039 | 0.214 | 0.358 | 0.210 | 0.191 |

The model here is the B407 fit, applied to the hexacopter without its delay. Its gain is where a
ray sum feels it: B407 passes at 25-63 Hz and 10-20°, 1.26 coherent, 0.86 energy, 0.60 the model.
What the fit rests on:

- **The decorrelation is the source's.** At a fixed angle the passes' coherence does not fall with
  range from 100 to 500 m, though the boards' spacing grows fivefold: at 500 Hz and 5-10°, 0.37,
  0.47, 0.45, 0.37 and 0.41 from 0-100 m out to 300-500 m.
- **The rotor's delay holds to about 4.5 blade-passage frequencies.** Scaled by κ, the best κ is 1
  in hover and 0.75-1 in the passes in the main rotor's bands to 125 Hz, and 0 from 160 Hz, where it
  turns in-phase pairs out of phase (passes, 250 Hz, 1-5°: +0.64 without it, −0.16 with it). Applied
  at every frequency it scores worse than none (0.439 against 0.284 on the passes); where it stops,
  between 2.5 and 7 blade-passage frequencies, moves the score by 0.0005. In hover, 70 % of 1219
  pair-windows' fitted delays lie within 3 ms of δψ/Ω (chance: 17 %).
- **The decay.** g = exp(−(fθ/θ₀)^p): θ₀ = 850 Hz deg, p = 1.61 with the delay (passes 725/1.84,
  hovers 940/1.75, the joint fit weighting the two equally); 475/2.33 without it, fitted to all
  three, which scores 0.2836 on the passes, 0.2457 on the hovers and 0.2132 on the hexacopter where
  the with-delay pair would score 0.2866, 0.2588 (worse than energy) and 0.2104.
- **Not the hexacopter's layout.** Its rotors as mutually incoherent point sources on a ring of
  radius R, each coherent between directions, predict near-full coherence at 50-250 Hz and 10-40°
  for R = 0.5-1 m, where the measured mean is 0 to +0.5; the best R runs to the bound (20 m) and
  scores 0.221, worse than energy.
- **The spread** σ² = γ² − g², γ² = T + (1 − T) exp(−fθ/2120 Hz deg), T each band's coherence
  beyond 40° (the B407's: 0.89 at 25 Hz, 0.74 at 50, 0.39 at 80, 0.09 at 125, 0.14 at 250, 0.01 at
  500), reproduces the measured spread to 0.09-0.12 rms over bins of band and separation on all
  three cases. A uniformly random phase (σ² = 1) misses it by 0.76-0.82, and T(1 − g²) alone by 0.22
  on the passes: at 500 Hz within 10° the coherence is 0.4-0.6 where the mean is 0.2-0.3.
- **Limits.** Only the passes resolve separations below 10° (to under 2.5°); one helicopter and one
  multirotor; the hexacopter's T stays 0.23-0.40 from 125 to 315 Hz where the default law gives
  0.05-0.20. The measured coherence carries the air over the paths, so it bounds the source's own
  from below.

PANAM's `directional_coherence.fit_coherence`, given the passes and the hovers as two cases,
reproduces these parameters to the digits quoted. Written into a copy of the B407 database, its
record gives the DigiCity hovers below within 0.011 dB of the measured model with the B407's rotor
and the fits quoted.

**Why the default is energy beyond a cone.** Scored as above, but each pair-window weighted by its
A-weighted band power (for the B407 that power lies between 160 Hz and 2 kHz), over pairs under
20°: the energy sum scores 0.379 on the passes and 0.081 on the hovers, a cone of any half-angle
from 0.5° to 2.5° the same (0.378-0.379; 0.081), a 5° cone 0.421, and the measured decay 0.370
(0.081). Nothing simple adds A-weighted levels measurably better than the energy sum, which
assumes nothing of the source's phase. No fixed angle suits every band: unweighted, under 10°, a 5°
cone serves 25-63 Hz (0.61 against energy's 0.93) and costs at 800-2000 Hz (0.43 against 0.14).
The cone is not fitted. It keeps together what must be: rays that leave the source together are
one emission, below any separation the arrays resolve, and the point model's continuity at shadow
boundaries and a flush microphone's doubling rest on adding them with their phases.

**What it does to levels.** The DigiCity hovers above (154 microphone-hovers per height). The
default against the coherent, energy and measured sums (the last without a rotor, as a database
that records none takes it), and its 90 % interval:

| Hover height | cone − coherent, rms (max) dB | cone − energy, rms (max) | cone − measured, rms (max) | interval width, median (p90) |
| --- | --- | --- | --- | --- |
| 15 m | 0.77 (2.46) | 1.24 (7.08) | 0.49 (3.60) | 0.74 (1.34) |
| 30 m | 0.44 (2.10) | 0.73 (3.89) | 0.29 (1.61) | 0.62 (1.23) |
| 60 m | 0.22 (1.43) | 0.56 (3.11) | 0.15 (0.68) | 0.10 (0.66) |

The energy sum's 7 dB is the pairs the cone keeps together. The measured model with the B407's
rotor, as a database recording it would give, against the coherent sum: 0.69, 0.42 and 0.23 dB rms
at 15, 30 and 60 m (2.11 at worst), its interval 0.84, 0.58 and 0.35 dB wide (median). For
A-weighted levels the rotor's delay is a refinement: leaving it out moves the hovers by 0.07-0.21 dB
rms (0.64 at worst), mostly through the other decay, and reversing its sense by 0.05 at most; it
acts only below 124 Hz.

On the demo approach over `tests/data/urban_buildings.csv` the default's pass SEL is within 0.08 dB
of the coherent sum at all seven microphones, its 90 % interval 0.07-1.43 dB wide, where the energy
sum loses the floor's doubling at the flush microphones (up to 3 dB). The cone costs what the
coherent sum does (0.200 s against 0.202 s for the rays from three states to 22 microphones on 14
threads, at 15 m), the interval 2.7 times that; the measured sum 1.4 times.

**The cone's sums below zero.** The default cone is not a positive-definite kernel
([THEORY §6.5](THEORY.md#65-urban-receivers)), and a sub-band whose sum comes out below zero is
taken as silent. Over random source and microphone pairs among blocks of buildings, 50 Hz to 2 kHz,
that was 0.2-0.9% of the sub-bands at 100-500 m, 0.03% nearer, and a whole band in about one in a
thousand at 150-400 m. Against a Gaussian coherency that also falls to a half at 1°, which has no
such sums, the demo approach's SELs differ by −0.01 to +0.11 dB.

#### Scattering walls (point source)

`niceops_point_field --scattering` (`DiffuseFacades::point_energy`). A source and microphone
together 1 m in front of a 10 m square wall, patches of 0.2 m: within 0.2% of Lambert's law,
ρs d²/π ∫ dA/r⁶ over the wall. The same 2 m above the middle of a 20 m square roof: within 0.1% at
patches of 0.4 m, 1.6% low at 1 m and 10% low at 2 m, where a patch's parts are summed only within
three of its sizes.

**The roofs' share.** A district of sixteen blocks 20 m square and 9 to 27 m high on 12 m streets,
s = 0.5 on every wall and roof, four source positions 60 to 150 m up, 63 Hz to 4 kHz; the roofs'
scattered energy returned, against the roofs reflecting ρ(1 − s) and returning nothing:

| Microphones | Total, mean | Total, worst | Worst band |
| --- | --- | --- | --- |
| 2 m above a roof (16 pairs) | +1.16 dB | +1.94 dB | +7.41 dB |
| At a window, 0.5 m off a wall 4-20 m up (32) | +0.05 | +0.21 | +0.33 |
| In the street, 1.2 m up (16) | +0.02 | +0.04 | +0.12 |

A rooftop microphone sees the roof it stands on and its neighbors'; a street microphone sees no
roof, and what reaches it from one goes by a wall above it. Against walls and roofs specular
(s = 0) the rooftop microphones move by −0.15 to +1.06 dB with the roofs' share returned.

**The reliefs' coefficients** (`tools/profile_scattering.py`, boundary elements at 10 a
wavelength, four frequencies a band, incidence every 5° from −85 to 85°):

| Band (Hz) | 1600 | 2000 | 2500 | 3150 | 4000 | 5000 | 6300 | 8000 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| EDGE scatter_1, sawtooth 0.12 m deep on a 0.36 m pitch | 0.91 | 0.94 | 0.95 | 0.96 | 0.97 | 0.98 | 0.98 | 0.99 |
| EDGE scatter_2, ribs 24 mm deep on an 80 mm pitch | 0.05 | 0.06 | 0.30 | 0.62 | 0.76 | 0.53 | 0.19 | 0.15 |

A 20 ft container's side wall (trapezoids 36 mm deep on a 278 mm pitch, as one owner describes his;
the standard does not fix it): s under 0.01 to 500 Hz, then 0.10 at 630 Hz, 0.26 at 800, 0.35 at
1 kHz, 0.45 at 1.25, 0.55 at 1.6, 0.69 at 2, 0.83 at 2.5, 0.91 at 3.15, 0.88 at 4, 0.80 at 5 and
0.82 at 6.3 kHz.

**EDGE's deep canyon with relief** (UE24, UE25 and UE26 against UE23: walls 1.92 m high and 2 m
apart, sources and receivers on the floor in the canyon, all in line of sight; S2, 1.6-8 kHz; the
change from UE23, which needs no calibration). The model's walls take the relief's s(f), the rest
of the canyon its UE23 geometry, eight reflections:

| Scene | Pairs | Measured | Model | Specular rays alone (the diffuse energy left out) | Error, model | Error, no change |
| --- | --- | --- | --- | --- | --- | --- |
| UE24 (sawtooth on one wall) | 64 | −1.03 dB mean, 1.80 rms | −0.25, 0.82 | −3.46, 3.58 | +0.78 mean, 1.46 rms | +1.03, 1.80 |
| UE25 (ribs on the other) | 64 | −1.11, 1.92 | −0.04, 0.32 | −1.13, 1.47 | +1.07, 1.84 | +1.11, 1.92 |
| UE26 (both) | 64 | −1.62, 2.50 | −0.13, 0.83 | −4.05, 4.20 | +1.49, 2.23 | +1.62, 2.50 |

In a canyon Lambert's law returns almost all that the reliefs take from the specular rays, where
the measured levels fall by 1-1.6 dB: the model lies between keeping the energy and losing it, and
nearer keeping it. The full-wave field says why. With the sawtooth as rigid geometry (UE24, its
teeth facing one way along the canyon, which the archive does not give, walls absorbing 0.05, 4 mm cells, 1.6-6.3
kHz, the floor source at the canyon's middle; 28 band levels), the FDTD's change from UE23 is
−1.03 dB mean, 1.52 rms, against the measured −0.52 and 1.35: it is within 1.02 dB rms of the
measured change band by band, where Lambert's model is within 1.19 (+0.57 mean). The large
changes are a single receiver's in a single band -- −3.1 measured at 1.6 kHz against −3.0 from the
FDTD and −0.2 from Lambert's law; −2.5 at 2 kHz against −2.9 and −0.7 -- the relief redirecting
the reflections rather than diffusing them, which a coefficient cannot hold. The ribs (UE25, the
same way): the FDTD's change is −0.64 dB mean, 1.07 rms, against the measured −0.63 and 1.45,
within 1.30 dB rms band by band; Lambert's model, +0.04 mean, is within 1.46, which is no better
than assuming no change at all (1.45). The largest measured changes there, +2.8 and +3.3 dB at
1.6 kHz where the ribs scatter almost nothing, are in neither. The second source, half a meter
off the canyon's middle, says the same (28 band levels each): the sawtooth's measured change is
−1.77 dB mean, the FDTD's −1.67, within 1.45 dB rms, and Lambert's model −0.50, within 1.83; the
ribs' −1.68, −1.21 within 1.85, and −0.10 within 2.31. Both reliefs together (UE26, the first
source): −0.87 measured, −1.16 from the FDTD within 1.60, +0.16 from Lambert's within 1.89.

So the coefficient does what it is for where the diffuse energy is a path the rays lack -- a
microphone in a building's shadow, as DigiCity's below -- and not where it only redistributes
what the specular rays already carry, as in a street with the source and the microphone in it.

**EDGE's park with relief** (UE28 against UE27; scatter_2 on the two facades that face each other
across the park, read from the archive's photographs, each a 1 cm slab carrying s(f)): measured
changes are small, 0.86 dB rms in line of sight and +0.40 dB mean in shadow; the model's error is
0.75 dB rms and −0.38 dB mean. The largest measured change, the drone to receiver 3, −2 to −3 dB at
2.5-5 kHz, the model has at −0.5 to −1.4 dB, peaking in the same bands as the ribs' s.

**DigiCity's microphone 7** (the loudspeaker at hover spot 5; the source calibrated band by band
on microphones 2, 8 and 10, as the validation harness's DigiCity comparison does; walls absorbing
0.05, 70% RH, patches of 1 m):

| Walls | Microphone 7, predicted − measured, 160 Hz-5 kHz | Calibration microphones' spread |
| --- | --- | --- |
| Specular | −4.1 dB mean, 5.2 rms (−10.4 to +1.3) | 2.51 dB |
| s = 0.1 in every band | −3.4, 4.1 | 2.36 |
| s = 0.3 | −3.0, 3.4 | 2.34 |
| s = 0.5 | −3.1, 3.4 | 2.44 |
| The corrugation's s(f) | −2.3, 2.9 (−6.4 to +1.3) | 2.15 |

With the corrugation's coefficients microphone 7 rises by 1.0-7.7 dB from 800 Hz to 5 kHz (1.25 kHz
−7.8 → −2.9 dB, 5 kHz −10.4 → −2.7). Below 630 Hz nothing moves, so the shortfall at 200-250 Hz
(−3.4 dB) stays. This table, and the relief table's DigiCity row below, were measured on the model
as it stood for these studies: its specular row is within 0.1 dB of the current one ([DigiCity
below](#a-loudspeaker-among-buildings-nlr-drone-digicity): −4.1 dB mean, 5.2 rms, −10.5 to +1.2).

**Reliefs as gratings** (`--relief`, `--facade_relief`; THEORY §6.5). The same scenes with each
relief's grating orders (`tools/profile_scattering.py --orders`: the sawtooth 3.72 m long, the ribs
4 m, the container wall 6 m, four frequencies a band, incidence every 5°, the far field every
0.1°), walls absorbing 0.05 throughout; the validation harness's `urban/edge/relief.py` and
`urban/digicity/accuracy.py`. Each cell is the mean change from the scene without relief and, in
brackets, the error against the measured change, mean / rms (for DigiCity, microphone 7's
predicted − measured):

| Scene | Measured | FDTD | Random-incidence s(f) | Orders | Lambert at incidence | Hybrid (default) |
| --- | --- | --- | --- | --- | --- | --- |
| UE24, sawtooth (64 pairs) | −1.03 | −1.35 (−0.20 / 1.25) | −0.22 (+0.81 / 1.48) | −1.50 (−0.47 / 1.27) | −0.25 (+0.78 / 1.46) | −0.74 (+0.29 / 1.25) |
| UE25, ribs (64) | −1.11 | −0.92 (+0.24 / 1.60) | −0.02 (+1.09 / 1.85) | −0.50 (+0.61 / 1.59) | −0.05 (+1.05 / 1.80) | −0.23 (+0.88 / 1.70) |
| UE26, both (64) | −1.62 | −1.16 (−0.29 / 1.60) | −0.10 (+1.52 / 2.25) | −2.01 (−0.40 / 1.66) | −0.15 (+1.46 / 2.16) | −0.75 (+0.87 / 1.80) |
| UE28, in sight (72) | +0.23 | | +0.03 (−0.20 / 0.77) | +0.01 (−0.22 / 0.71) | +0.03 (−0.21 / 0.76) | +0.01 (−0.22 / 0.71) |
| UE28, shadow (22) | +0.40 | | 0.00 (−0.39 / 0.64) | 0.00 (−0.40 / 0.64) | +0.02 (−0.38 / 0.62) | 0.00 (−0.39 / 0.63) |
| DigiCity microphone 7 | | | −2.37 / 2.96 | −3.22 / 4.14 | −1.80 / 2.50 | −1.93 / 2.68 |

In the canyon the orders carry the relief's redirection, and their error is the FDTD's: what the
sawtooth sends out along the canyon or back is lost to the microphones, where Lambert's law returns
most of it. The sawtooth's teeth may face either way along the canyon (the archive does not say);
turned round, its mean change moves by 0.06 dB. Behind DigiCity's containers the order is reversed:
microphone 7 is in a shadow, and what the walls scatter onto other walls reaches it, which the
diffuse field carries and the orders alone do not. The hybrid, each wall's first scattering as
orders straight to the microphone and the rest diffusely, is better than the random-incidence s(f)
in every case, and in the canyon level with the FDTD (UE24 1.25 against its 1.25). It was 1.39,
1.76 and 1.98 while its grating rays could still reflect in another wall on the way to the
microphone: the diffuse field re-emits whatever a relief scatters onto other walls, so those
reached the microphone twice. The orders' shares are now their means over each band's three
sub-bands, as the specular share is taken, and a floor bounce's coefficient goes with its phase:
0.0-0.07 dB in the orders' column. Two choices were measured on the way: grating rays and their
floor partners add with their phases (in energy, the canyon's sawtooth came out −2.29 dB, the
partners near the floor being one length), and rays that diffract reflect in a relief whole
(taking its specular share, DigiCity's microphone 7 fell to −5.9 dB mean with the orders; EDGE did
not move). Grating rays with up to six other reflections change nothing in the canyon, every second
one being on the relief, whose specular share is a few per cent.

**A relief as geometry.** The sawtooth is 12 cm deep on a 36 cm pitch, so the canyon's microphones,
0.4-1.5 m from it, see its facets rather than a grating (their Fresnel zones span about a period).
Modeled as its own facets and ridges (the FDTD's solid, by UTD, eight reflections), UE24's mean
change is −0.88 dB, error +0.16 / 1.28, as good as the FDTD and the orders. The ribs that way are 24
million rays a pair, and sub-wavelength.

#### Pitched roofs

`--roofs` (LoD2; THEORY §6.5). The geometry is checked directly (`tests/test_pitched_roofs.cpp`): a
gable house's walls, eaves, rakes and ridge and each wedge's angle; blocking against sampling the
segment at 4000 points over 4000 random segments, above and below the floor; shed, hip and mansard
roofs; the roofs file's units, cap and refusals; and pruning, which finds the unpruned search's rays
ray for ray among gable, hip, shed and mansard houses.

**Against exact solutions.** A house long enough to be two-dimensional, the source and the
microphone in one plane across it, every ray times the root of its length as for the long block
(boundary elements by `tools/thick_barrier_bem.py`, rigid house and floor, 90 elements a wavelength,
converged to 0.15 dB; the cases that were not are left out), 125 Hz to 1 kHz, sources 2-4.5 m up
and 10-30 m off, microphones 2-15 m behind and 0.5-7 m up:

| House | Cases | UTD: worst, rms (dB) | Edge source | Flat roofs instead, rms |
| --- | --- | --- | --- | --- |
| Gable 8 m across, eaves 6 m, ridge 9 m | 71 | 0.74, 0.17 | 0.53, 0.12 | 6.2 at the eaves, 8.9 at the mean height, 11.0 at the ridge |
| EDGE UE03's terrace at model scale (0.96 m across, eaves 0.492 m, ridge 0.732 m), the floor source, 1.6, 3.15 and 6.3 kHz, 45 elements a wavelength | 12 | 0.34, 0.15 | 0.47, 0.16 | 3.0 at the eaves (worst 6.5) |
| Mansard 12 m across, eaves 6 m, slopes 1 and 0.4, deck 9 m | 68 | 13.8, 3.9 | | |

The gable's path over it is eave, ridge and eave, or the ridge alone where the source sees the near
slope. The mansard's, from a source 0.5 m up to a microphone 2 m behind, bends at four edges -- the
near deck edge, the far one, the far break and the far eave -- and without a chain of them there is
no ray at all: chains (`max_chain`) bring those nine cases within 1.5 dB below 4 m (at 4 m the
microphone sits on the far lower slope's plane, at its eave's boundary). The mansard's other cases,
three edges, are 3.5 dB rms: its wedges are nearly flat ($n \approx 1.1$) and each pair shares the
face the ray runs along, where the cascade is weakest. The uniform form that fixes a flat roof's
pair (above) is for two edges; a cascade of transitions (Tzaras and Saunders's heuristic, or the
edge source's higher orders) would be the next step.

**Why not the FDTD.** A pitched roof in the FDTD is a staircase of cells. With the terrace's gable
at 6 mm cells, the FDTD behind it was 2-13 dB louder than the rays, rising with frequency, and
louder than the bare block at the eaves, while the same FDTD matched the rays within 0.5 dB with
the roof flat at the eaves or at the ridge. Built as 40 stacked slabs it gives the voxels' result to
0.3 dB, so the voxelization is consistent. The boundary elements, given the voxels' own staircase in
the profile's plane, put it there:

| Microphone, 6.3 kHz | Smooth slope (rays within 0.17) | Staircase of 6 mm | 3 mm | 1.5 mm |
| --- | --- | --- | --- | --- |
| 0.46 m behind, on the floor | −27.0 dB re free field | −16.8 | −21.9 | −24.5 |
| 1.25 m behind | −17.0 | −9.8 | −13.2 | −15.0 |

The error halves with the step: first order. A staircase's steps diffract a grazing wave down the
slope that a smooth slope does not, so the FDTD at 3 mm, the finest the EDGE runs used, is still
about 5 dB loud in the top bands; 1.5 mm does not fit the GPU. The FDTD is no reference for a sloped
roof at these cells, and the pitched scenes are scored against the measurements alone.

**Against EDGE's measurements.** The harness (`urban/edge/`) builds the pitched scenes from their
STEP files: the roof and sloping faces grouped into convex roofs, each a building, so a step (UE01,
UE02) or a valley (UE05) parts them into neighbors sharing a side; UE04's mansard is four planes
under its deck. UE19 stands on a carpet and is left out, as the carpeted LoD1 scenes are. Every
receiver is in a house's shadow, so each loudspeaker takes the per-band calibration of the LoD1
scenes' line-of-sight pairs. Measured − predicted, mean and rms (dB), 1.6-20 kHz at model scale:

| Scene, source | Band levels | Roof planes, UTD | Edge source | Flat at the mean height | Flat at the ridge |
| --- | --- | --- | --- | --- | --- |
| UE01 half gable, floor | 32 | +0.34, 2.43 | +0.44, 2.35 | +7.17, 8.43 | +9.04, 10.17 |
| UE01, drone | 48 | +1.38, 3.28 | +1.56, 3.31 | −4.14, 4.52 | +0.15, 3.08 |
| UE02 pent, floor | 32 | −0.33, 2.88 | −0.17, 2.83 | +5.03, 6.41 | +9.72, 10.67 |
| UE02, drone | 48 | +1.90, 3.30 | +2.12, 3.40 | −2.25, 3.00 | −0.19, 2.02 |
| UE03 gable, floor | 32 | −0.21, 2.00 | −0.27, 2.06 | +6.44, 7.58 | +9.50, 10.54 |
| UE03, drone | 48 | +0.70, 2.49 | +0.64, 2.46 | −0.67, 2.70 | +1.62, 3.92 |
| UE04 mansard, floor | 31 | −2.26, 4.47 | −2.26, 4.47 | +5.01, 6.20 | +7.10, 8.14 |
| UE04, drone | 48 | +1.27, 2.40 | +1.00, 2.37 | −0.01, 2.65 | +1.48, 3.52 |
| UE05 shed, floor | 31 | −0.52, 3.16 | −0.47, 3.17 | +4.85, 6.10 | +7.04, 8.41 |
| UE05, drone | 48 | +0.25, 1.85 | +0.20, 1.85 | −1.43, 2.35 | −0.12, 2.23 |
| UE15 detached gable, floor | 30 | +0.28, 1.83 | +0.24, 1.73 | +0.81, 2.71 | +1.24, 3.44 |
| UE15, drone | 48 | +0.07, 2.24 | +0.11, 2.18 | −0.40, 3.20 | +0.96, 4.15 |
| UE17 detached gable (1/5), floor | 31 | +0.58, 1.98 | +0.58, 1.98 | +2.25, 4.19 | +2.33, 4.11 |
| UE17, drone | 47 | +1.02, 4.69 | +1.01, 4.69 | +0.53, 3.85 | +1.99, 4.94 |
| All | 554 | +0.45, 2.94 | +0.47, 2.94 | +1.07, 4.67 | +3.13, 5.98 |

From the floor, where the roof's shape sets the path, the planes are 1.7-4.5 dB rms where a flat
block is 2.7-10.7; from the drone, which sees over the roofs, they and the flat block at the mean
height are alike. Without chains (`--max_chain 3`) UE04's floor source is 7.8 dB low, 14.3 rms:
its microphones close behind are reached over four edges. A flat block does better on three drone
rows: UE17's at the mean height by 0.8 dB, UE02's by 0.3 at the mean height and 1.3 at the ridge,
and UE01's at the ridge by 0.2. UE05's flat stand-ins touch as a dip, and take the row's profile
field ("Dip", above).

**What the drone rows leave, receiver by receiver.** The part of the drone rows' error that is the
model's is the pair over a step, UE01's and UE02's: by the cascade the boundary elements put it
0.2-1.6 and 4.0-5.0 dB low, against the measurements' 4.3-4.9 dB high at UE02's R2, and the
uniform form within 0.53 dB at R2's distance ("EDGE's stepped terraces", above). What remains is
receiver by receiver, and may be the receivers':

- **R3 and R4 above 8 kHz.** R4 reads up to 10-13 dB high at 20 kHz and R3 up to 5 dB low in every
  pitched scene, UE03 included, where the model matches the exact 2-D field. EDGE's equipment table
  gives R1 and R2 as B&K 4136 pressure-field capsules and R3 and R4 as G.R.A.S. 40BF free-field
  ones, and the calibration is per loudspeaker and band, not per receiver: the trends may be the
  40BF's response off its axis, or the receivers' positions. The data do not say which.
- **R1, 1-2 dB high in most pitched scenes.** Against the FDTD on UE15 (second order, 3 and 2 mm,
  extrapolated to zero cell for its stepped slopes, which are first order in the cell), the model is
  within 0.4 dB at R3 and R4 and ±2.3 dB at R1 and R2, the FDTD reproducing the measurements' band
  shape at R1 (+2.3 dB at 2.5 kHz, measured +3.6). At R1 the FDTD is 0.45 dB above the model on
  average over 1.6-8 kHz where the measurements are 2.25 dB above: about 1.8 dB lies outside the
  full-wave field.
- **UE17's R1** (the detached house at 1/5 scale, 1 m behind it on its axis): measured minus
  predicted +7 dB, rising to +12 at 20 kHz, its level falling with frequency like one diffraction
  where the model's paths diffract twice. The FDTD at these cells does not fit a scene that size;
  it is open.

**Cost.** Chains cost nothing measurable: a suburb of 64 gable houses (10 by 15 m, eaves 6 m, ridge
9 m, 25 m apart) to 162 microphones in its gardens took 166.1 s with them and 165.9 s without from
a source 1.5 m up, which made 26 chain rays and moved no band level by 0.1 dB. The pitched houses
cost 2.2 times the same houses flat (1408 against 637 s of CPU from 60 m up), most of it their
eleven edges against eight; with the pruning blind to their roof planes it is 3.2 times (2051 s),
with the same levels to the bit.

**Slopes reflect and scatter.** A slope is a mirror in its plane, with the floor at either end and
on either side of a once-diffracted ray, and scatters as the walls do (THEORY §6.5). EDGE's
pitched rows above do not move with it: every microphone there is low in a house's shadow, where no
slope reflects, and the drone is below the plane of the slope that faces them. In the suburb above,
from 60 m up, 2 of the 162 garden microphones take a slope's specular reflection -- a neighbor's
slope reflecting into the gap between two houses, the reflection point 0.6 m from its ridge -- and
move by up to 5.2 dB in a band; with the once-diffracted rays that reflect in a slope, 197 of the
810 band levels move by more than 0.1 dB, from −3.7 to +1.8 dB, the largest at 125 Hz. Those rays
are a slope's reflection reaching an edge -- a corner, an eave -- whose ridge's diffracted wave was
there without the reflection it is half of. 115 s on the GPU, 110 without either. The boundaries:

| Boundary | Step with the slope's rays | Without them |
| --- | --- | --- |
| The slope's own edge (eave, ridge) cuts off its reflection | under 0.02 dB | the reflection's level |
| Another building's edge cuts off the wave to the slope, or from it, 0.1 mm either side | under 0.05 dB | 8.1 dB |

(`a slope's reflection ends where its edges' boundaries are`, `an edge that cuts off a slope's
reflection leaves the field continuous`.) A slope's diffuse field is Lambert's law over the tilted
surface to 0.5% (`a point source lights a slope's diffuse field as Lambert's law says`).

**Roofs light the walls.** A scattering wall over a low roof, flat or sloped, is lit straight from
the source and by the source's mirror in the roof, cos(incidence) / L² each, the second times the
roof's ρ(1 − s), to 1e-9 over every patch the mirror reaches through the roof (`a point source
lights a wall off a roof, by its mirror in the roof`). On the gable suburb, with every building's
s = 0.3, these paths raise 21 street microphones' band levels by 0.04 dB on average and at most
0.16, for 1.6% more time (158 to 161 s).

**Walls with a slope.** Composite-image checks for a wall perpendicular to a slope and for
oblique mirrors hold the specular length to round-off, including the reciprocal path and the
same paths with diffraction disabled. Specular and once-diffracted floor partners have real
legs summing to their ray length, reciprocal lengths, and the correct floor-contact launch.
A screen cutting off a wall–slope reflection leaves less than 0.05 dB between microphones
0.1 mm either side of its boundary, in both directions, at 125–2000 Hz; this also holds with
only one reflection allowed on each side of the edge.

An on/off check of the added slope–wall paths on EDGE's UE01–05, UE15, UE17 and UE19, all
provided source/receiver pairs at 1.6, 3.15, 6.3, 12.5 and 20 kHz, leaves all 360 band levels
unchanged. This is an omnidirectional, rigid, no-air check of path impact, not a new fit to the
loudspeaker measurements.

**Twice-diffracted rays off a roof.** Where a second edge cuts off a once-diffracted ray's roof
reflection -- a tower's corner, then a sharp corner across the leg to a lower roof, flat or
sloped -- the ray diffracted at both corners and reflected in the same roof carries the field
across the boundary: the field steps by 1.9% (flat; the rays without the roof switch there too)
and 1.4% (slope) of the cut-off ray's amplitude between microphones 0.1 mm either side, at
125-2000 Hz, both ways round, and by 100% without these rays (`a roof's reflection after two
edges carries on where a second edge cuts it off`). The percent is UTD's own at a second edge's
shadow boundary: the same handover without a roof leaves the same. In dB it depends on the rest
of the field; at a 125 Hz null there it is 0.3 dB. On the gable suburb (162 street
microphones, source at 60 m) they move 236 of 810 band levels by more than 0.1 dB, at most
2.4 dB (125 Hz, at a microphone in a near-null), mean +0.07 dB, with 7.5% more rays and no
measurable cost. Over DigiCity's flat containers (20 drone positions, 5632 points, 17 bands) they
move 1.6% of the band levels by more than 0.1 dB, at most 3.1 dB, mean +0.0004 dB, for 6% more
time (122 to 130 s). On EDGE they move only UE07's drone rows, the drone over a low roof between
taller ones, and those little: against the FDTD 1.21 to 1.17 dB rms by UTD and 0.63 to 0.62 by the
edge source (where they take UTD); `--no_twice_roofs` gives the rows without them. With a roof at both ends --
a drone over the suburb, 21 microphones 1.5 m over its roofs -- they add 0.5% more rays and move
the band levels by 0.078 dB at most (mean −0.0006 dB), for 5% more time; the street microphones
not at all (`a twice-diffracted ray reflects in a roof at each end` holds their length to image
theory, over level roofs and slopes, both ways round).

**What the pitched suburb's field still steps at.** Lines of microphones 2.5 cm apart, 1.5 m up (8
lines, 882 positions, the drone 60 m up and a source 2 m up in a street, 250 Hz to 2 kHz summed
flat), step by more than 1 dB at 10 places, 1.39 dB at the median and 3.04 at most: two where a
once-diffracted ray with three or four wall reflections appears, and eight on one line at the
district's edge, deep in a shadow (rays −75 to −114 dB), where twice-diffracted rays with one to
three wall reflections do -- the partners DigiCity's sweep found missing too, needing more
reflections or a third edge. None is a ray off a roof or a slope: the paths the model does not
trace there -- an end's slope before its walls on a diffracted ray, walls on a twice-diffracted
ray's roof side, roofs on thrice-diffracted and chain rays -- make no step on these lines.

**An end in a slope's plane.** Two of the suburb's microphones, 1.5 m up, lie exactly in a slope's
extended plane, so a ray over that slope's two rakes has one end on the line between them, where
the shared face's aperture loses its precision (THEORY §6.5; HISTORY has what that did to the
levels). Taken at its limit, the shared face is flat to 0.2 dB
from 1e-3 rad to 1e-12 (`an end at the line between the edges keeps the shared face's limit`), the
GPU is within 0.04 dB of the CPU over the whole suburb, and the compilers agree to the bit 1 µm
either side of the plane. Across the plane the level still steps by up to 0.7 dB at 125 Hz, the
aperture's limit against the cascade. At the exact point the compilers are 0.55 dB apart, and the
field there is up to 6 dB off its neighbors 1 µm away: rays grazing exactly along the plane are
admitted there and nowhere else.

#### The same blocks cut up

Whole buildings against the same solid entered as several that share sides: 120 random districts of
one to three blocks, flat and gabled, at random headings, one source and one microphone at street
level each, seven bands from 63 Hz to 4 kHz, walls and floor reflecting 0.9, without the row's
profile field. The levels cut up less those whole, dB:

| The cut | rms | largest |
| --- | --- | --- |
| On a diagonal | 0.0000 | 0.000 |
| Across, at a random place | 0.0026 | 0.063 |
| Lengthwise (a gable at its ridge) | 0.0027 | 0.054 |
| In four about an inner point | 0.0032 | 0.063 |
| Not cut, with vertices in line on every side | 0.0037 | 0.063 |

The same as a map gives them: the 120 districts with flat roofs only, each building's coordinates off
by up to 5.5 mm on their own (a rounding to 1e-7 degrees or a centimeter), read from a CSV. The levels
less the exact whole's, dB, with the outlines as given and as the reader tidies them:

| The cut | As given, rms | largest | Tidied, rms | largest |
| --- | --- | --- | --- | --- |
| Not cut, with vertices in line on every side | 2.23 | 33.4 | 0.020 | 0.15 |
| In two | 2.11 | 35.0 | 0.032 | 0.59 |
| In three, at a T-junction | 1.32 | 10.4 | 0.129 | 3.42 |
| Not cut, no vertex added (the rounding itself) | | | 0.033 | 0.43 |

The 3.42 dB is one microphone's 125 Hz band, 44 dB down, where the moved corners alone, uncut, give
the same.

#### Curved fronts and round towers

The point-source model against `niceops_fdtd_field` (8 cells a wavelength, rigid): 6 m high blocks 8 m
deep on an arc, drawn in pieces, the source 14 m in front and 3 m up, 18 microphones 1.5 m up at 9 and
16 m behind. Model − FDTD, mean / rms, dB, with the pieces' roof edges one edge (the model) and with
ends at each bend:

| Arc's radius, turn, piece | 63 Hz | 125 Hz | 250 Hz | ends at each bend: 63 | 125 | 250 Hz |
| --- | --- | --- | --- | --- | --- | --- |
| 100 m, 24°, 4° | −1.5 / 1.6 | −0.5 / 0.7 | 0.0 / 0.3 | −2.7 / 3.2 | −2.8 / 3.6 | −2.5 / 3.9 |
| 40 m, 60°, 1.9° | −0.9 / 1.0 | −1.0 / 1.3 | −1.6 / 2.0 | −2.7 / 3.7 | −7.7 / 8.0 | −10.7 / 10.9 |
| 40 m, 60°, 5.5° | −1.1 / 1.2 | −1.1 / 1.4 | −1.7 / 2.1 | −2.5 / 2.8 | −5.2 / 5.3 | −5.0 / 5.3 |
| 40 m, 60°, 12° | −1.2 / 1.3 | −1.2 / 1.5 | −1.4 / 1.7 | −1.9 / 2.1 | −3.1 / 3.7 | −3.2 / 3.9 |
| 20 m, 100°, 3.4° | 0.0 / 0.6 | −0.5 / 1.5 | −0.3 / 2.7 | 0.0 / 1.2 | −1.9 / 3.5 | −2.2 / 4.6 |
| 20 m, 100°, 8.3° | −0.5 / 1.0 | −0.8 / 1.8 | −1.1 / 2.6 | −0.5 / 1.4 | −2.5 / 3.5 | −2.9 / 4.3 |
| 12 m, 150°, 10° | −2.2 / 4.0 | −1.4 / 3.5 | −2.4 / 4.2 | −2.3 / 4.5 | −2.8 / 4.8 | −4.3 / 5.5 |

The 16 degrees up to which pieces are one edge were chosen on these seven, among limits of 2 to 31
degrees; no curved front has been held out. At six microphones at roof height the one edge is nearer
at 125 and 250 Hz in four of the seven, level or farther in one band or both in three, and farther at
63 Hz in all (2.7 to 4.5 dB rms against 1.2 to 4.1). That is UTD's: with `--edge_source`
three of them (5.5°, 3.4° and 8.3°) are within 0.3 to 1.6 dB rms there in every band.

**The plane-wave tables** at 61 microphones behind four of the crescents, six directions, against the
point-source model with its source 3 km off: 0.9 to 2.5 dB rms from 125 Hz to 1 kHz, where a straight
terrace gives 0.7 to 1.3. Before the join had its paths, the front in pieces of 1.9 degrees gave 15,
some microphones having no ray.

**Round towers are not modeled well drawn round.** Against the FDTD of a tower of 48 sides, 8 m in
radius and 6 m high, 18 microphones on the ground behind it (rms, 63 / 125 / 250 Hz):

| Drawn for the model in | 8 sides | 12 | 16 | 24 | 48 |
| --- | --- | --- | --- | --- | --- |
| rms, dB | 1.8 / 2.0 / 3.6 | 7.3 / 4.2 / 4.2 | 11.6 / 6.1 / 7.8 | 10.4 / 8.2 / 11.0 | 15.6 / 14.8 / 15.7 |

Of 36 sides and 16 m high, eight sides give 1.8 / 1.7 / 2.4 and 24 sides 64 to 65, some microphones
having no ray at all; of 40 sides and 20 m in radius, eight sides 2.8 / 3.1 / 4.8 and 24 sides 10.2 /
5.1 / 9.1. Eight was chosen on these three, among 6 to 24. What is missing
is the wave that creeps round the wall, a little at each of many corners.

#### Microphones on roofs and walls

A source or a microphone lying on a wall or a flat roof (THEORY §6.5, "Ends on a surface"), against
the same a hair (10 µm) off the surface, where the model traces the surface's partners itself.
A rigid building 20 m square and 10 m high, `niceops_point_field`, band levels re the source at 1 m:

| End | On it, the surface not taken as the end's support | On it | A hair off it |
| --- | --- | --- | --- |
| Microphone on the roof, source 50 m overhead (250 Hz) | −33.98 (free field) | −27.87 | −27.87 |
| Microphone on the roof 5 m behind its edge, source low beyond (250 Hz) | −300 (no ray) | −32.28 | −32.27 |
| Microphone on a wall, source facing it 40 m off (250 Hz) | −26.70 | −20.71 | −20.71 |
| Source on the roof, microphone 50 m overhead (250 Hz) | −33.98 | −27.87 | −27.87 |

Over eight geometries, overhead, behind and obliquely over the roof's edge, facing a wall, round
its corner, behind the building and oblique to it, six bands from 125 Hz to 4 kHz: within
0.062 dB, the largest at 125 Hz in the building's shadow, where a hair off the face carries an
edge's backscatter along it that the end on the face leaves out. An absorbing roof (ρ = 0.6)
overhead gives the free field times (1 + √ρ)² to 0.05 dB, as above it. The GPU's levels for a
microphone on a roof with a plate are the CPU's (`[gpu]`). On a gable's slope, five sources
overhead, in front, below the eave, beyond the ridge and oblique, the end on the slope and the
source on it, within 0.155 dB of a hair above it, the largest at 125 Hz beyond the ridge from the
same backscatter (the ridge's wave down the slope, off the eave and back). In the plane-wave
tables a receiver on a wall is one a hair off it, the wall's rays traced, to 0.001 dB over rigid
walls in every direction, either side of grazing included.

Where the surface has another beside it, in an L's court or over the notch in its roof, the
last leg may reflect in the other wall or cross the gap in the surface's own plane. Against the
full-wave reference (`niceops_fdtd_field`, 63-500 Hz, rigid), dB rms, the microphones on the
surface and 0.1 mm off it:

| Scene | Band levels | On it | A hair off it |
| --- | --- | --- | --- |
| On the walls of an L's court | 40 | 1.29 | 1.24 |
| The same, both ends behind the building | 20 | 7.00 | 6.99 |
| On an L's roof, the source beyond its notch | 44 | 2.74 | 2.28 |
| On a wall in line with another across a passage, six reflections at an edge | 48 | 3.53 | 3.81 |

The deep shadow's 7 dB is the model's either way, and at six reflections as at two. The passage
needs its reflections: at the default two it is 6.3 and 7.1 dB. What is left between the columns is
the backscatter along the face again. In the
plane-wave tables, over an L's court with the edges unending, the microphone on a wall is the one
10 µm off it to 0.001 dB in 288 directions and five bands; judged on the last edge's own faces alone
it is 1.4-3.0 dB off at the 90th percentile and 14.6 at worst.

**Tables over roofs.** A plane-wave table for a microphone 3 m over a flat roof, 2 m over a slope,
or lying on either, is the point-source field of a source 10⁸ m off along the wave, relative to
open ground, to 0.002 dB in four directions from 5° to 60° up, 125 Hz-4 kHz, absorbing walls and
roofs (ρ = 0.85): the same specular, roof and diffracted rays, the corners' end waves included
(`a far point source is the plane wave over a roof`). At 10⁶ m the floor's reflection, which a
microphone 23 m up hears from 130 m away, keeps a millimeter of curvature in its path, enough to
miss that tolerance by a few thousandths of a decibel. On a
rigid roof or slope the table is the one 0.1 mm above it to 0.01 dB with the edges' ends left out;
with them a wall corner's end wave from its top, on the roof's plane, is doubled on the roof and
not over it, 0.09 dB at 125 Hz, as in the point-source model. Over an absorbing roof the roof's own
edges diffract as hard wedges, whose face doubles a wave a hair over it where the roof gives
1 + √ρ on it: 0.1 dB at ρ = 0.85. The plane wave's diffuse lighting off a level roof is a far
point source's to 1e-5 (`the plane wave lights the walls off a roof as a far source does`), and
adds a seventh to a quarter to the wall's diffuse energy there.

**Each microphone's floor.** On the demo district and a 4 s stretch of the demo track, observers
raised 5 ft (on no roof or wall) give the levels the same observers at z = 0 give under the track
lowered 5 ft, to 1e-10 dB (`buildings_floor_at_observer_z`); with half of them raised, each half
is its own floor's run to the digit.

#### EDGE's scale models against the FDTD

**The point-source model against the FDTD** (omnidirectional source, no air,
the model's default orders; second order, 1.6-8 kHz at 3 mm cells, 1.6-6.3 kHz at 4 mm; four
receivers each, on the floor). Model − FDTD over every band level, mean and rms (range), dB:

| Scene, source | Run | UTD | Edge source | What it shows |
| --- | --- | --- | --- | --- |
| UE00 (one row 0.49 m high), floor | rigid, 3 mm | −0.25, 0.36 (−1.0 to 0.0) | −0.20, 0.34 | Over one long row the model is the full-wave field |
| UE00, drone | | +0.02, 0.06 (−0.1 to +0.1) | +0.01, 0.05 | |
| UE23 (deep canyon), floor | walls 0.05, 4 mm, 90 ms; line of sight | −0.25, 0.38 (−0.8 to +0.4) | −0.25, 0.38 | With 12 reflections −0.3 to +0.6: a canyon's field is right with orders enough |
| UE06 (five houses, the middle tall), floor | rigid, 3 mm | −0.74, 1.30 (−3.2 to +1.5) | −0.55, 0.99 (−1.6 to +2.3) | The low roofs' notches reflect between their edges: R2-R4 each within 1.6 dB rms; behind the tall house −1.1 dB by UTD, −0.1 with the edge source (below) |
| UE06, drone | | −0.41, 1.21 (−2.2 to +3.4) | +0.09, 1.12 | |
| UE07 (the middle low), floor | | −0.40, 1.65 (−4.4 to +2.4) | −0.50, 1.98 (−7.5 to +2.9) | |
| UE07, drone | | −0.61, 1.17 (−2.5 to +2.5) | −0.03, 0.62 (−1.6 to +1.2) | A 1 m roof edge between taller houses: its ends count; the low roof reflects |
| UE13 (two rows, the first higher), floor | walls 0.05, 4 mm, 90 ms | −1.01, 2.61 (−7.6 to +1.6) | −0.99, 2.60 | Behind the second row (R3), the row's profile field: +1.07, 1.14 |
| | | between the rows: −1.71, 2.95 (−7.6 to +0.7) | −1.67, 2.93 | The reflections between the rows after the roof, two each side; the floor's null at 5 kHz |
| UE12 (two rows of one height), floor | walls 0.05, 4 mm, 90 ms | −0.68, 1.66 (−4.0 to +1.4) | −0.66, 1.66 | Behind the second row (R3), the row's profile field: −1.00, 1.73 (−4.0 to +0.4) |
| UE14 (one house 0.96 by 1 m), floor | rigid, 3 mm | +0.09, 0.84 (−2.1 to +1.7) | +0.06, 0.74 (−2.0 to +1.7) | A house a few wavelengths long: its edges' ends count, which UTD takes |
| UE14, drone | | +0.10, 0.45 (−1.0 to +1.2) | −0.01, 0.22 (−0.8 to +0.4) | From above too, the house's ends count |
| UE12, drone | | +0.21, 0.35 (−0.3 to +0.8) | +0.21, 0.35 | From above, one edge to each receiver: the model is the field |
| UE13, drone | | +0.33, 0.40 (−0.2 to +0.9) | +0.32, 0.39 | |

Receivers 3 and 4 of UE06 and UE07 stand exactly in the plane of the wall between the middle house
and the next, where the model's field steps: the ray set of one side or of the other. They are
taken on the wall's air side (THEORY §6.5, "Ends on a surface"). A tenth of a millimeter to the
other side the four rows, in the table's order, are 1.28, 1.46, 1.83 and 1.22 dB rms by UTD and
1.00, 1.42, 1.82 and 1.06 by the edge source. In the plane itself, with rays of both sides or of
neither, they were 1.28, 1.85, 3.08 and 1.36 and 1.00, 1.34, 1.82 and 1.09.

Behind both rows (R3 in UE12 and UE13) the row's profile field stands in for the cascades over
the roofs' edges ("Over a row of roofs" in [A point source among
buildings](#a-point-source-among-buildings)). By the cascades
(`--no_profile_pe`) UE12's R3 is 2.2-4.7 dB high: the model's strongest ray diffracts at the first
row's front edge and the second row's back edge, over a "shared face": the two roofs lie in one
plane, and the model takes them for one roof, the street between them included, so the two edges
at the street lose nothing. The model tests only that its leg grazes the second edge's face, not
that the face runs on between the edges. Rows of one height across a street are common; of the
twelve shared-face rays without reflections at DigiCity's four microphones (the loudspeaker at
hover spot 5), none crosses a gap.

Behind UE13's second row the path crosses the first row's two roof edges and the second's far one,
its near one lit below the line. With two edges at most the model is 8-12 dB low at 1.6-3.15 kHz
there; with the third edge's cascade it is 1.2-2.2 dB high, and with the row's profile field 0.4-1.6
dB high. Between UE13's rows the model is within 1.7 dB at 1.6-3.15 kHz and 5.6-7.6 dB short at
5 kHz. What reaches those receivers crosses the first roof and reflects between the two rows'
facades. With one reflection each side of the twice-diffracted rays (`--max_twice_reflections 1`)
the model is 0.4-3.1 dB short at 1.6-3.15 kHz; three reflections gain 0.3 dB more. At 5 kHz the
rays all leave the floor source at nearly one angle, and the null of its floor reflection,
c / (4 h sin θ) ≈ 5.1 kHz at 29 mm, stays deep where the full-wave field's many paths fill it. Rigid, the same canyon had not settled in 36 ms:
1.6-2.1 dB still moved over the run's last tenth.

**Two of EDGE's scenes may be swapped.** UE06 (a row of five 1 m houses, the middle one tall) and
UE07 (the middle one low): the archive's drawings, photographs and geometry agree with each other
scene by scene, but each scene's measurements fit the other's geometry. Against UE00 (the uniform
low row, same source and receivers), the FDTD's change for UE06's geometry is the measured change
for UE07, and the reverse, within about 1 dB at all four receivers (floor source, 1.6-3.15 kHz,
8 mm cells); behind the tall middle house, for instance, +10.4, +11.4, +10.6 and +8.1 dB from
the FDTD against +10.0, +9.9, +10.1 and +7.4 measured in "UE07", where "UE06" measured −0.6 to
+6.9. This is an inference from the full-wave runs, not a confirmation: the archive's authors have
not said so, the models measured may not be the ones documented, and a different fault in the
experiment could give the same pattern. The comparisons here read the two swapped unless marked,
and the table below gives both readings.

**EDGE against the FDTD** (each ray reads the loudspeaker's directivity along the direction it
leaves the source, each FDTD run given the ray model's correction for the loudspeaker's
directivity and the air, the model's coherent ray sum with them less without; one calibration per
loudspeaker and band from the line-of-sight pairs, as above). Measured − predicted:

| Scene, source | Band levels | FDTD | UTD | Edge source |
| --- | --- | --- | --- | --- |
| UE00, floor | 32, shadow | +0.05 dB mean, 1.78 rms | +0.30, 1.96 | +0.26, 1.96 |
| UE00, drone | 32, shadow | −0.07, 0.62 | −0.09, 0.62 | −0.10, 0.62 |
| UE23, floor | 28, line of sight | +0.39, 0.86 | +0.39, 0.84 | +0.39, 0.84 |
| UE06 (read swapped), floor | 32, shadow | −1.11, 2.22 | −0.36, 2.41 | −0.55, 2.28 |
| UE06 (read swapped), drone | 31, shadow | +0.02, 0.68 | +0.49, 1.28 | −0.01, 1.13 |
| UE07 (read swapped), floor | 32, shadow | −1.01, 2.31 | −0.60, 2.11 | −0.53, 2.27 |
| UE07 (read swapped), drone | 32, shadow | −0.22, 1.17 | +0.39, 1.39 | −0.17, 1.04 |
| UE06 (as labeled), floor | 32, shadow | −1.86, 4.98 | −1.12, 4.97 | −1.30, 4.68 |
| UE06 (as labeled), drone | 32, shadow | +2.52, 3.91 | +2.93, 4.10 | +2.45, 4.06 |
| UE07 (as labeled), floor | 32, shadow | −0.26, 4.25 | +0.15, 4.21 | +0.22, 4.38 |
| UE07 (as labeled), drone | 31, shadow | −2.72, 4.09 | −2.07, 3.73 | −2.72, 4.12 |
| UE13, floor (walls 0.05, 90 ms) | 26, shadow | +2.00, 4.84 | +2.97, 6.06 | +2.94, 6.06 |
| UE12, floor (walls 0.05, 90 ms) | 27, shadow | +1.14, 3.58 | +1.59, 4.80 | +1.57, 4.80 |
| UE12, drone | 21, shadow | +0.37, 1.13 | −0.01, 1.09 | −0.01, 1.09 |
| UE14, floor | 32, shadow | −0.05, 1.34 | −0.14, 1.60 | −0.11, 1.48 |
| UE14, drone | 24, shadow | +0.16, 0.74 | +0.02, 0.97 | +0.15, 0.73 |
| UE13, drone | 28, shadow | −0.19, 1.57 | −0.65, 1.65 | −0.64, 1.66 |

Behind the second row of both UE12 and UE13 the measurement is louder than the full-wave field of
the LoD1 rows, by 3-5 dB at 1.6-2.5 kHz and more above (+4.4 dB mean in UE12, +8.5 in UE13); that
is not explained.

The drone's runs are the cleanest test, the source far from the floor and from anything that
might be under it: over UE00, UE06 and UE07 (the last two read swapped) the full-wave field is
the measurement to 0.6, 0.7 and 1.2 dB rms, band by band. Where one edge brings the drone's sound
to each receiver -- UE00, UE12, UE13 -- the ray model is as good; over UE06 and UE07, where the
paths cross several houses' edges and ends, UTD is 1.3 and 1.4 and the edge source 1.1 and 1.0. As labeled, the full-wave field
misses UE06 and UE07 by 3.9 and 4.1 dB rms and the ray model by 4.1 and 3.7, so both favor the
swap. The ray model's floor-source rows favor it too (UE06 2.4 swapped against 5.0 as labeled,
UE07 2.1 against 4.2 dB rms).

In UE06 the FDTD's strongest arrival behind the tall house is a reflection off the low neighbor's
roof and the next tall house's side wall, a corner whose double reflection misses its wall by 1.4 cm
and so arrives at about half its strength. It meets that roof between two edges. Without a
reflection between two edges (`--max_between_reflections 0`) the model is 5.7 dB low at the
receiver farther behind (R2) and 2.3 dB low at the nearer (R1); with it, R2-R4 are each within
1.6 dB rms. At R1 the model's ray reflects 3 cm inside the wall's end, where the FDTD has it at about
half: its partner would diffract at the tall house's corner, which meets the low roof's front edge
at a vertex. The front edge's end there is that vertex's wave, which UTD takes (THEORY §6.5, "An
edge's ends"): R1 is −1.1 dB mean (1.7 rms) by UTD. With `--edge_source` the ray takes the integral
unfolded about the wall, over the front edge as far as it runs: R1 is −0.1 dB mean (1.1 rms) and
the scene 1.0 dB rms. Over EDGE's 13 runs, 396 band levels, UTD is 1.17 dB rms against the FDTD
and the edge source 1.14.

What is left after the FDTD is mostly the floor source itself. Its own floor reflection makes a
null where the path over the first roof leaves at θ, near c / (4 h sin θ) (h = 29 mm): 4.9 kHz in
UE13, 6.6-7.0 kHz in UE06 and UE12, 10 kHz in UE00. In the nine floor-source pairs whose null
falls within 1.6-8 kHz, the measured level at the null's band is 7.8 dB above the pair's mean
residual (median), and in the low bands it keeps the reflection: leaving the source's floor
reflection out lowers 1.6-2.5 kHz by 4-5 dB, which the measurements do not do. Something under
the loudspeaker absorbs at high frequency and not at low; the archive's photographs show each
floor loudspeaker on a black pad.

#### The point-source model in a run

`--buildings` against the plane-wave table (`--urban_table`, built by `niceops_urban_table` for the same district and microphones): the demo
track over the eleven-building test district (`tests/data/urban_buildings.csv`), B407 database,
seven microphones 4 ft up; the table run on ground of 10^6 kPa s/m^2, which the two models' open
references agree on to 0.16 dB. The two agree in SEL to 0.2 dB at every microphone (behind a
building −6.88 dB against −6.92, re open ground), but not state by state, within 10 dB of each
microphone's peak:

| Microphone | SEL, point − table | LAmax | Per state: rms, p95, worst |
| --- | --- | --- | --- |
| In a street | −0.03 | −2.30 | 0.94, 2.39, 3.26 |
| At an L-shaped building's corner | +0.04 | −0.02 | 0.15, 0.34, 0.63 |
| At an intersection | −0.18 | +0.19 | 1.67, 4.01, 5.32 |
| Beside a tall wall | +0.02 | −0.24 | 0.29, 0.43, 2.35 |
| In the open | +0.16 | +0.09 | 0.19, 0.32, 0.46 |
| In an alley | +0.15 | −0.17 | 4.21, 10.9, 11.7 |
| Behind a building | +0.09 | +0.45 | 0.34, 0.53, 2.71 |

The large per-state differences come at 60–150 m slant range, and over a moving pass they cancel
in the exposure; over a hover or a slow pass by the same buildings they would not. On this track
roofs move none of the seven SELs, the microphones standing below every roof.

**What the run's sampling costs** (THEORY §6.5), on the same demo track and district, against the
same run unsampled:

- **The states sampled** (`--state_tolerance 0.02`, the default) against every state evaluated:
  12,453 of the 45,857 pairs evaluated. SEL within 0.003 dB and LAmax within 0.007 dB at every
  microphone. State by state within each microphone's 10-dB window, the 99th percentile is 0.13 dB
  at worst; one state in the alley is 2.1 dB off, a feature narrower than the stretch's middle
  sees. With one building 1000 km off and the floor absorbing, the sampled run is the run without a
  ground model to 1e-12 dB.
- **The shared faces sampled** against their integral at every wavenumber: no state's level moves
  by more than 0.002 dB, nor any SEL by 0.0001. Ray by ray, on long blocks 1 to 10 m thick with
  sources low, grazing, in the roof's plane and just above it and microphones through its plane,
  from 20 Hz to 10 kHz, within 0.07 dB and 0.012 rad; the samples an octave apart left 0.13 dB.
  Where the transition parameter is 30 or more the cascade alone is within 0.04 dB and 0.02 rad of
  the integral; under 0.1 it is up to 16 dB off, and with an end in the roof's plane its sign is
  wrong. `niceops_point_field`'s band levels over the test district stay within 0.1 dB of the
  integral's.
- **Cost**, 14 threads on an M4 Pro (the development build, asserts on): 3.2 s with `--no-gpu`,
  1.2 s with the rays formed and summed on the GPU, against 0.3 s for the run without buildings.

**The paths' reach** (`--path_radius`, 150 m). Random districts of 36 blocks 30-45 m wide and
6-24 m high on a 60 m grid, source up to 45 m and microphone up to 3 m high, seven bands from 63 Hz to
4 kHz, one pair a district, against the same with every wall and edge within reach:

| The pair's distance | Pairs | rms | Pairs over 1 dB in some band | Exchanging the ends, rms (largest) |
| --- | --- | --- | --- | --- |
| Under 150 m | 60 | 0.18 dB | 2 | 0.0002 dB (0.003) |
| 150-290 m | 80 | 0.78 dB | 13 | 0.0003 dB (0.007) |

In a suburb of 64 gable houses (10 by 15 m, eaves 6 m, ridge 9 m, 25 m apart; 162 microphones 1.5 m
up, 125 Hz to 2 kHz), exchanging the ends moves the 810 band levels by 0.002 dB rms (0.05 at most)
for a source 1.5 m up in a street and by 0.004 (0.04) for one 60 m up. With each ray's walls taken
only near the end on their side of an edge the first was 0.63 dB (10.4).

**Fast modes** (`--path_radius`, `--no_profile_pe`), against the default model, per microphone
for one fixed source, with a flat source spectrum A-weighted. The time is the trace and the
coherent band sum on one core:

| Case | Mode | Faster | A-weighted: mean, rms, worst | Worst band rms, 100 Hz up |
| --- | --- | --- | --- | --- |
| Pitched suburb, 3 microphones, source 60 m up | `--path_radius` 75 m | 3.6x | −0.07, 0.11, 0.18 dB | 1.5 dB (200 Hz) |
| | 100 m | 2.0x | −0.06, 0.10, 0.18 | 0.9 (100 Hz) |
| Test district, 42 microphones, source 89 m up | 75 m | 1.4x | 0.00, 0.002, 0.003 | 0.06 |
| Terraces, 20 microphones, source 131 m up | 75 m | 1.1x | −0.06, 0.14, 0.59 | 0.7 (160 Hz) |
| | `--no_profile_pe` | 3.9x | +0.02, 0.06, 0.21 | 0.25 (160 Hz) |
| | both | 6.1x | −0.06, 0.13, 0.55 | 0.7 (160 Hz) |
| DigiCity, 60 microphones, source 2 m up | either | 1.0x | none | none |

Below 100 Hz a band can move by several dB (7 dB rms at 12 Hz on the terraces at 75 m), the
buildings left out being the ones those wavelengths still see. The radius pays where the buildings
spread out: DigiCity lies within 75 m of every microphone, so it changes nothing there. On the
demo track over the test district, a whole `--no-gpu` run at 75 m took 6% less CPU, its SELs
within 0.009 dB of the default's.

**A ground model's floor** (`--buildings --ground_effect`, each bounce taking Q). Not validated
against measurement among buildings; what is checked is that it is the open-ground model where it
should be. Over open ground, with Q held at the band's center, the ray sum is the open-ground
model's band average to 1e-5 dB, for grass and concrete and sources 3, 20 and 120 m up; taking Q at
each sub-band's middle instead moves a band by up to 0.12 dB (a source 3 m up over hard ground,
where Q changes most across a band). With one building 1000 km off, on the demo approach with every
phase known, the SELs are the open-ground run's (`--exact_ground`):

| Microphones | SEL, buildings − open ground |
| --- | --- |
| 4 ft up, grass (`--flow_resistance 225`) | −0.003 to +0.060 dB |
| 4 ft up, concrete (`--ground_classes`) | +0.012 to +0.141 dB |
| Flush on GR1425 plates (`--plate_table`) | −0.003 to 0.000 dB |

The rest is the floor's ray reading the sphere along its own launch, where the open-ground model
reads it along the direct ray for both. On the test district a grass floor takes 0.8 to 4.0 dB off
the rigid floor's SELs, the flush microphones most, for 5% more time; the GPU's SELs are the CPU's
to 1e-4 dB.

**Turbulence in the buildings' shadows** (`--scattering` with `--buildings`). Not validated against
measurement: EDGE's room is still air, and DigiCity's weather is not known. What is checked is the
implementation. The fit reproduces Forssén et al.'s own Figure 2 (their scattering integral at
1 kHz, C_v² = 1, d_S = 40 m) at its corners to 2 dB, less the 6 dB of the ground it doubles at both
ends; the screen's height and distances are the hand-worked ones for a box under a sloping line;
and in a run, behind a 10 m wall 15 m off with the source 200 m away and 60 m up, γ_T = 10⁻⁵
(HARMONOISE's strong, C_v² = 0.16) adds 0.07, 0.26 and 0.52 dB at 125, 500 and 2000 Hz, the total
under open ground's and a microphone in sight untouched to the bit. On the demo approach the same
strength moves no SEL by 0.003 dB, every microphone seeing the helicopter at some point, for under
1% of the run's time.

**Facades that scatter** (`--facade_scattering`). For a source the same in every direction, the
run's band levels are `niceops_point_field --scattering`'s to 1e-9 dB, rays and diffuse field
together, with one building in the diffuse field's reach and one beyond it; on the GPU, to 1e-6 dB
(`tests/test_urban_point.cpp`). A source whose power falls as cos² off a wall's normal lights the
wall's field as Lambert's law says to 0.5%, which checks that each lighting path reads the source
along its own launch. On the demo track and district, s = 0.3 on every wall and roof:

| Microphone | SEL, s = 0.3 − specular |
| --- | --- |
| In a street | +1.03 dB |
| At an L-shaped building's corner | +0.08 |
| At an intersection | +0.54 |
| Beside a tall wall | +0.07 |
| In the open | +0.00 |
| In an alley | −0.22 |
| Behind a building | +0.00 |

The states sampled agree with every state evaluated to 0.003 dB, as without scattering, and patches of
20 ft agree with the default 4 m to 0.03 dB. Cost: 1.7 s on the GPU against 1.5 s specular, and
3.8 s with `--no-gpu` against 3.4 s, each microphone's field built once for the run.

### Pure tones against PSU-WOPWOP

PSU-WOPWOP's tandem regression case (two 3-bladed rotors at 30.05 rad/s, hubs 12 m apart and 1 m
apart in height, the rear turned 40° further, at 40 m/s in a 2.9° descent), its per-rotor
far-field PT spheres on a 2.5° lower-hemisphere grid built into a format 2 database by panam's
PT build. Harness `tones/`: `wopwop_tandem.py` and `wopwop_flyover.py`.

| Check | Result |
| --- | --- |
| The database read back through `tone_directivity` at every grid node, against the spheres (level, and phase locked to each rotor's azimuth) | 125,404 tone-cells: worst 2.3e-6 dB, 2.5e-5°, relative 4.5e-7 |
| Both rotors in their sync group, at the recorded azimuths, against PSU-WOPWOP's whole-vehicle sphere, band by band (bands to 100 Hz, which hold only the tones the grid resolves; 14,420 direction-bands within 20 dB of their peak) | rms 4.0 dB at 100 m, 0.43 at 1 km, 0.042 at 10 km, 0.0042 at 100 km (worst 0.059 dB): the far-field sphere about the center is the approximation at short range |
| A flyover past 15 ground microphones (150 m start, x ±300 m, y ±200 m), ground off: each band's level over the pass against PSU-WOPWOP's direct prediction (bands to 100 Hz within 30 dB of the microphone's loudest) | front rotor alone: mean −0.58 dB, rms 1.1; tandem: −0.63, 1.3; rear turned 60°: −0.61, 1.1 |
| The same flyover, turning the rear rotor 60° (half a cycle of the blade-passage tone): the change in each band, mean over the microphones | 50 Hz: PSU-WOPWOP +4.59 dB, NICEOPS +4.86; 79 Hz: −4.39, −3.93; 40 Hz: −0.75, −1.53; 25, 32, 63, 100 Hz: within 0.5 dB |

- **Phase resolution.** Read as stored, the case's own 15° grid resolves only the blade-passage
  tone (the others step more than 90° between cells and are summed in energy, as designed), and
  2.5° resolves shaft orders to 33. Unwound about the shaft before it is interpolated (THEORY
  4.4), the 15° grid resolves 18 of each rotor's 21-22 tones, every order to 54.
- **Interpolation between nodes** (`tones/unwind_check.py`): the 15° database read by NICEOPS
  at the 2.5° spheres' nodes, against those spheres, cells within 20 dB of each tone's peak.
  Levels are the same either way (rms 0.12 dB at order 3 to 1.6 dB at 54).

  | Shaft order | Phase error rms, stored | Unwound | Complex error rms, stored | Unwound |
  | --- | --- | --- | --- | --- |
  | 3 (blade passage) | 1.5° | 0.2° | 0.03 | 0.01 |
  | 9 | 15° | 0.5° | 0.26 | 0.04 |
  | 15 | 77° | 0.8° | 1.06 | 0.06 |
  | 30 | 95° | 1.3° | 1.25 | 0.10 |
  | 48 | 94° | 1.8° | 1.26 | 0.13 |
  | 54 | 96° | 4.3° | 1.28 | 0.18 |
  | 57-66 | 23-39° (unresolved either way) | the same | 0.33-0.55 | the same |

  Over all 43 tones the median phase error rms falls from 94° to 1.4°, and the median complex
  error from 1.23 to 0.10.
- **The near-field correction against the exact field** (`[near_field]`). A rotating source of
  compact monopoles and dipoles (three blades, tip Mach 0.6), its far-field directivity on a 5°
  grid, and its exact field from the convected Green's function at R = 2-16 c/Ω, at the grid's
  nodes within 20 dB of the peak (error relative to the peak):

  | Case | R (c/Ω) | Far field alone | With the first-order term |
  | --- | --- | --- | --- |
  | hover, shaft order 3 | 2, 4, 8, 16 | 1.01, 0.49, 0.24, 0.12 | 0.39, 0.096, 0.024, 0.0064 |
  | hover, order 6 | 2, 4, 8, 16 | 1.63, 0.85, 0.43, 0.21 | 1.36, 0.35, 0.089, 0.027 |
  | M 0.2, order 3 | 2, 4, 8, 16 | 0.90, 0.43, 0.21, 0.11 | 0.32, 0.079, 0.020, 0.0056 |
  | M 0.2, order 6 | 2, 4, 8, 16 | 1.39, 0.72, 0.36, 0.18 | 1.04, 0.26, 0.070, 0.022 |

  The far field's error falls as 1/R, the corrected one's as about 1/R²; the term never adds
  error, and once (m + 1) c / (2 |Ω| R) is under 1/2 it removes at least 70 % of it. The grid
  Laplacian itself is held to spherical harmonics on 15°, 5° and 2.5° grids, full and lower
  hemispheres: relative error 0.009-0.27, 0.0036-0.034 and 0.0009-0.0085 for degrees 1-8, second
  order in the step.
- **The near field in the flyover** (2 s windows, bands to 100 Hz within 20 dB of the window's
  loudest band at that microphone; front rotor alone, without the near-field term / with it).
  PSU-WOPWOP's pressure is cut into the same 0.5 s Hann-windowed frames as NICEOPS's
  `--band_frames`, energy-summed over the window:

  | Range at emission | Mean (dB) | rms (dB) |
  | --- | --- | --- |
  | below 150 m (17 bands, 7 overhead) | −3.4 / −2.4 | 10.7 / 9.7 |
  | 150-250 m | +0.00 / +0.33 | 3.20 / 3.10 |
  | 250-400 m | −0.10 / +0.06 | 1.48 / 1.43 |
  | 400-600 m | −0.11 / −0.03 | 0.19 / 0.12 |
  | beyond 600 m | −0.56 / −0.52 | 0.99 / 0.96 |

  - **The tandem:** 150-250 m −0.43 / −0.10 dB (rms 4.17 / 4.04), and 250-400 m −0.31 / −0.13 (2.61 / 2.56).
  - **The whole pass:** the front rotor's mean moves from −0.58 to −0.41 dB (rms 1.11 to 0.99), and the
    tandem's from −0.63 to −0.44 (1.33 to 1.24).
  - **The phasing's effect** is unchanged: at 50 Hz, +4.82 dB with the term and +4.86 without, against
    PSU-WOPWOP's +4.59.
  - **The term lowers the rms in every range.** This rotor (6.6 m, 30 rad/s) is 17 c/Ω out at 200 m,
    where its first-order phase error is 6.5° at blade passage.
  - **The selection hardly matters.** Counting every band within 20 dB of its own peak over the pass,
    instead of the window's loudest, moves each range's mean by at most 0.25 dB from 150 m out.
  - **Overhead within 150 m the windows cross the rotor's axial null**, where the tones are far louder
    at a window's ends than in its middle. The 7 overhead bands there read −7.0 / −5.4 dB (rms 15.8 /
    14.1) in frames, and +7.8 dB with one 2 s Hann window, so they depend on the time weighting.
  - **The null itself is the far-field sphere's.** PSU-WOPWOP's full-kernel spheres predicted at 50 and
    100 m hold the far-field sphere's energy within 20° of the axis to 0.6 dB (blade passage; 0.5 dB
    at its harmonics).

### Blending a tone's conditions

PSU-WOPWOP's own per-rotor far-field PT spheres of the PSU hexacopter's rotors (CHARM's blades; two rotors, one each
sense; 210 rad/s, level) at 0, 2.5, 5, 7.5 and 10 mph. A multirotor database holds only the 0 and 10 mph spheres, whose
phases share PSU-WOPWOP's reference. It is read at the intermediate speeds at the grid's nodes, so only the blend
between conditions interpolates, and compared with PSU-WOPWOP's sphere at that speed over the cells within 30 dB of
each order's loudest (orders 2 to 8). Three loadings:
- steady, the same at every speed;
- an arm-passage bump, the same at every speed;
- CHARM's forward-flight harmonics (1/rev 19–30 % of thrust), growing linearly with speed.

Median over rotors and orders (level rms, dB; complex error |a − a<sub>true</sub>| / |a<sub>true</sub>|):

| Loading | Speed (mph) | In dB | As complex amplitudes |
| --- | --- | --- | --- |
| Steady | 2.5 / 5 / 7.5 | 0.002 / 0.002 / 0.002 dB | 0.006 / 0.008 / 0.006 dB |
| Arm passage | 2.5 / 5 / 7.5 | 0.002 / 0.003 / 0.002 | 0.004 / 0.005 / 0.004 |
| Forward flight | 2.5 / 5 / 7.5 | 23.9 / 17.7 / 9.3 dB (median −14.3 / −11.9 / −6.5) | 0.14 / 0.10 / 0.05 dB (error 1.9 / 1.3 / 0.7 %) |

- Where the tones do not change between conditions, either blend is exact to hundredths of a dB.
- Where they grow from almost nothing, the dB blend falls 6–14 dB short and the complex one holds to 0.15 dB.
- At order 8 of the steady loading, the one tone that does change, the dB blend is 0.42 dB rms and the complex
  0.03.

Hence a tone locked to its rotor blends as complex amplitudes by default. Held out on measured data, the PSU
hexacopter's 3 m/s passes (between its hover and 10 mph conditions, in no condition of the database) are predicted
1–1.7 dB closer than by the dB blend (order 2: +2.33 / 3.92 against +4.05 / 4.81 dB; order 4: +3.10 / 4.70 against
+4.11 / 5.29).

### A tone between grid nodes

PSU-WOPWOP's 5° per-rotor far-field PT spheres (as in [Blending a tone's conditions](#blending-a-tones-conditions):
steady, arm-passage and forward-flight loadings; two rotors; hover and 10 mph) are subsampled to a 10° or 15° grid,
written as one-condition databases, and read by NICEOPS at every 5° node the coarse grid lacks. Level rms over the cells
within 30 dB of each order's loudest (orders 2–8), median over the cases (90th percentile), dB:

| Grid | `--tone_interpolation grid` | `modes` |
| --- | --- | --- |
| 10° | 0.78 (1.26) | 0.03 (0.14) |
| 15° | 1.10 (1.62) | 0.03 (0.14) |

- **The arm-passage tones gain most.** Their several modes defeat unwinding by one, so on the grid every one was
  unresolved and summed in energy, at 0.9–1.0 dB. The modes read them to 0.01–0.08 dB with their phase.
- **Interpolating the unwound complex amplitude** bilinearly (a single mode) is worse than the dB grid: 1.60 (2.73) at
  10°.
- **Where the modes lose.** The steady loading's order 8 at 10 mph, a weak tone with a rough 5° truth, is off by
  2.5 dB against the grid's 2.0, the only case where the modes lose.
- **The measured hexacopter's per-rotor tones** (gridded at 5° from single plates) fit no better than 50 % rms at the
  nodes. They keep the grid, and its round trip is unchanged.

### `--db_cutoff` and SEL

The cutoff is exact for an observer whose peak level reaches it, but an SEL exceeds its peak level
by 1 to 12 dB, so a cell at or above the cutoff in SEL can have its window cut. On the demo case
`--db_cutoff 85` changes about a quarter of the cells at or above 85 dB, by at most 0.43 dB, and
none about 3 dB above the cutoff.

### Trajectory smoothing

The demo track's own latitude, longitude and altitude columns, fed back in as a WGS84 track and
compared with the footprint from its full inertial state (S-76D demo case, 14,400 cells):

| Input | Median | 99th pct | Max | Cells over 1 dB |
| --- | --- | --- | --- | --- |
| 50 Hz positions, default `--path_smoothing 10` (ft) | 0.073 dB | 0.72 | 1.42 | 25 |
| 50 Hz positions, `--path_smoothing 0.0656` (0.02 m) | 0.031 dB | 0.36 | 1.44 | 6 |
| 50 Hz positions, `--path_smoothing 0` (exact) | 8.0 dB | 9.57 | 10.58 | 14400 |
| 50 Hz positions and velocity columns, default | 0.015 dB | 0.36 | 1.42 | 4 |
| Waypoints 10 s apart, resampled to 0.1 s, default | 0.121 dB | 0.86 | 2.10 | 76 |

The projection itself is not the lossy part: it reproduces the file's own x and y to under a
meter over 3.2 km, and altitude passes through exactly. What costs is differentiating twice.
The default is the only setting good on every input shape at once; 0.0656 ft does better on the
dense track only because it matches that file's coordinate resolution. Exact interpolation is
uniformly poor on measured input.

Fitting a dense track's ends freely (over a 10 s quadratic extension) takes the default row from
0.109 dB median and 84 cells over 1 dB to the values shown. On a constant-acceleration test path
(1.5 m/s²) a natural spline's acceleration is zero at the end, 0.50 m/s² four seconds in and
1.14 eight seconds in; the freed fit holds it within 11% throughout.

## Measured validation

### Data sets

The measured comparisons use the 2017 Noise Abatement flight test (data report
NASA/TM-2019-220264) unless they say otherwise. The others are the 2014–15 altitude-variation
test (NASA/TM-2016-219354: an AS350 SD1 over inverted ground boards at Amedee, Salton Sea and
Sweetwater, where microphones 27–29 stand behind a hill and 1–21 on a 3.4° slope) and the
1978 T-38A runway test at Wallops (NASA TP-1747, microphones on concrete and grass). At
Sweetwater the recordings labeled 28 and 29 were made at each other's surveyed positions, in every
run: their rotor tones de-Doppler only at the exchanged positions, and stationary sources heard with
no aircraft flying give delays no source could produce with them where labeled. Every Sweetwater
result here uses each recording where it was made.

- **Aircraft and sites.** The B407 flew at Amedee, where the ground is flat to within about a
  meter over the test range. The R44 (database RO-44) and R66 (RO-66) flew at Eglin, along a
  140° layout. The AS350, Be206L3 and EC130 complete the set.
- **Microphones.** Flush ground plates (GR1425 boards, whose top is 8 mm up; the boards sit
  3–10 cm below the survey datum) and 1.2 m pole microphones.
- **Weather.** Ground stations (anemometers SWS 1, 2 and 4), LIDAR winds (first gate at 46 ft)
  and balloon temperatures. The station files carry no unit and no anemometer height: knots
  (as the data report gives them) and 2 m are a reading, not a measurement.
- **B407 calm day, day 286.** 25 approaches (114,720 trajectory states), scored with the shipped
  database: 1111 microphone-runs. Its mornings have inversions:
  `atmospheres/example_inversion.csv` is run 286276's profile without its 1–3 kt of wind, 3.5 K
  of inversion capped near 350 ft. The "day-286 PE matrix" is the PE run on five of its profiles.
- **B407 windy day, day 284.** 16 steady runs flown west, scored with the held-out database
  `min2_no284`, built without them: 729 microphone-runs.
- **The four detail runs**: calm-day approaches 286270 and 286277 (shipped database) and
  windy-day steady runs 284205 and 284211 (`min2_no284`), with band histories at every
  microphone.
- **Other aircraft**: each aircraft's approaches, which no database was built from (AS350 day
  291, Be206L3 day 279, EC130 day 298, RO-44 day 229, RO-66 day 236), and the R44's held-out
  turns.

Configurations, as the validation study names them: `station_plate` is straight rays through
the station atmosphere to flush plates; `stratified_plate` is `--refraction stratified` through
the measured LIDAR and balloon profile to flush plates.

Scoring: SEL is the 10 dB-down exposure. Unless stated, scores are over the study's usable
microphone-runs (SNR of at least 10 dB, records that miss the flyover left out), and 95%
intervals come from a bootstrap that resamples whole runs.

### Shipped databases: approach scores per aircraft

NICEOPS minus the measured 10 dB-down SEL over each aircraft's approaches, station atmosphere,
with the shipped database:

| Database | Spheres | Approaches | Median / rms | With `--refraction stratified` |
| --- | --- | --- | --- | --- |
| AS350 | 97 | day 291, 1328 mic-runs | +0.71 / 1.49 dB | +0.76 / 1.45 dB |
| B407 | 117 | day 286, 1112 mic-runs | +0.23 / 1.14 | +0.38 / 1.23 |
| Be206L3 | 107 | day 279, 906 mic-runs | +0.20 / 1.50 | +0.17 / 1.48 |
| EC130 | 104 | day 298, 1025 mic-runs | +0.85 / 2.66 | +0.75 / 2.63 |
| RO-44 | 81 | day 229, 585 mic-runs | +0.32 / 1.18 | +0.25 / 1.48 |
| RO-66 | 89 | day 236, 876 mic-runs | +0.67 / 1.50 | +0.60 / 1.28 |
| S-76D | 72 | 2019, days 197–198, 830 mic-runs | +1.77 / 3.24 | +1.56 / 2.97 |

- **Every other table that reads a shipped database was scored with the files these replaced**,
  unless it says otherwise: the refraction and source-option tables, and [the
  S-76D's](#the-s-76d-at-coyle-field-2019). On the approaches above, with one build, the new files
  change the rms by −0.20 dB on the RO-66, −0.14 on the B407, −0.05 on the EC130, +0.05 on the S-76D
  and at most 0.01 on the others.
- **At low elevation the approaches are over-predicted.** Mean / rms at 5–10° of elevation: AS350
  +1.75 / 2.27 dB, B407 +0.85 / 1.70, Be206L3 +1.37 / 2.21, RO-44 +0.94 / 1.60, RO-66 +2.24 / 2.78.
  Above 20° the means are +0.02 to +0.59. At 0–5° the RO-44 (45 mic-runs) reads −0.15 / 1.43, and
  with `--refraction stratified` −2.19 / 3.28. On its windy day the validation study's B407 mean at
  5–10° is +4.8 dB with straight rays. The altitude test's AS350 SD1 is low at Salton Sea, by 1.81
  dB at 5–10° and 1.90 at 10–15°.
- **Filing the spheres at the effective path angle makes them agree with each other better.** Each
  measured sphere's A-weighted level under the aircraft (|φ| ≤ 60°, θ 30–150°), predicted by
  blending the others at its condition, is off by 1.31 dB rms over 584 spheres, against 1.35 with
  the same runs filed at the geometric angle; the S-76D's by 1.92 against 2.10. Most of its flights
  gained or lost some speed: its median sphere moves by 0.53° of path angle, the others' by
  0.13–0.36°. The gain is the angle's: tilting the spheres' axes as well changes nothing the S-76D's
  flights can resolve (0.1 dB), and rests on the definition.
- **The largest change of SEL over half a degree of path angle**, on steady passes at 150 m with
  seven observers within 300 m, every 5 kt from −12° to +8°, is 2.6 dB for the S-76D (110 kt, −6.5
  to −6°), 2.4 for the EC130 (70 kt, −7 to −6.5°), 2.2 for the RO-44, 2.0 for the B407, 1.9 for the
  AS350 and 1.8 for the Be206L3 and RO-66.
- **EC130.** The day-298 approaches have no ambient run, so their measured SEL carries the
  background and cannot be filtered on SNR. Read its rms, not its median. Ten of the 23 were flown
  in a deliberate slip, which the database leaves out: they read +1.99 / 2.91 dB, and the other 13
  −0.18 / 2.46.
- **Runs flown in a deliberate slip are not in the databases** (seven of the EC130's descents, two
  of the AS350's). Five of the EC130's stood 2 to 3.9 dB rms from what their neighbors predict; its
  spheres predict each other to 1.17 dB rms, against 1.40 with the slip runs among them. Most of that
  is the slip runs' own error: the spheres that stay go from 1.22 to 1.19. Its 13 approaches without
  slip go from 2.56 to 2.46 dB rms, and its ten in a slip from 2.89 to 2.91.
- **Nor are runs that were aborted or that the crew noted as bad**: one of the B407's, three of the
  Be206L3's and two each of the RO-44's and S-76D's. The approaches score the same with and without
  them, to 0.01 dB. Steady passes at 150 m move by 0.08–0.15 dB rms, and by 3.8 dB at most, on the
  Be206L3 at 85 kt and −3.5°.
- **RO-44 and RO-66** are scored with the ground at each microphone's own height; two lists of
  Eglin's board heights disagree by up to 11.7 ft.
- **Days shared with the database.** No approach scored here is in a database, but some were flown
  on a day that gave spheres, so the aircraft, its weight and the air were the same. Spheres from the
  approaches' days, of all the database's: AS350 32 of 97, B407 26 of 117 (16 of them descents),
  Be206L3 15 of 107, EC130 14 of 104, RO-44 35 of 81, RO-66 10 of 89 and S-76D 5 of 72.
- **The B407** is also scored on day 286 in [Source
  options](#source-options-blend-and-load-factor-law).
- **Coverage.** On the demo grid, the B407 database's levels come 6.4% from unmeasured cells at the
  median observer and 58% at the 95th percentile. A cell counts as measured only within 20° of a
  sample; by the looser rule of the files these replaced the shares were 1.0% and 31%. The builder's
  SNR gate drops the 5–10 kHz bands in about half the measured cells, 0.4% of the lower hemisphere's
  energy.

How these scores compare with earlier builds of the same databases is in
[HISTORY](HISTORY.md#the-2017-noise-abatement-databases).

### The databases' hovers

The 2017 aircraft flew hovers over the center of a 500 ft half circle of 13 ground boards, at four
headings. Their recordings, depropagated by PANAM as the flight spheres are, against each database's
hover sphere in the same directions: hover minus measured, A-weighted over 50 Hz–5 kHz, mean / rms
in dB.

| Database | Below the horizon | Runs | Hover from the slowest level pass | Corrected by the measured hovers | The same, each heading left out |
| --- | --- | --- | --- | --- | --- |
| B407 | 15–30° | 8 | −4.6 / 5.6 | **−0.3 / 3.0** | — / 2.8 per band |
| Be206L3 | 19–30° | 8 | −3.8 / 5.0 | **+0.1 / 2.5** | +0.7 / 3.3 |
| EC130 | 20–24° | 8 | −2.7 / 4.3 | **−0.2 / 1.8** | −0.2 / 2.3 |
| RO-44 | 32–88° | 7 | −3.0 / 3.4 | **0.0 / 1.6** | +0.1 / 1.7 |
| RO-66 | 25–85° | 10 | −3.9 / 4.6 | **+0.1 / 2.4** | +0.4 / 2.6 |
| B407, in ground effect | 0.5–3° | 7 | +2.3 / 5.5 | **+0.7 / 5.3** | — / 5 per band |
| RO-66, in ground effect | 1–3° | 8 | −1.0 / 4.3 | **−0.3 / 3.8** | 0.0 / 4.0 |
| Be206L3, in ground effect | 2–3° | 8 | +1.4 / 6.4 | **+1.7 / 6.5** (this ring not fitted) | +0.4 / 6.2 (if fitted) |
| EC130, in ground effect | 1–2° | 8 | −0.3 / 2.7 | **−0.2 / 2.7** (not fitted) | +0.3 / 3.0 (if fitted) |
| RO-44, in ground effect | 1–3° | 8 | +0.2 / 5.2 | **+0.4 / 5.2** (not fitted) | −0.1 / 4.5 (if fitted) |

Bold is what is shipped. The corrected column is scored on the hovers that made the correction; the
last column is the fair test, though each fit's Fourier order (0 to 4) was picked by that same
score. The AS350's and S-76D's hovers cannot be checked, and stay synthesized.

- **The synthesized hovers are quiet in the middle bands**: by 1–6 dB from 315 to 1600 Hz on the
  Be206L3, RO-44 and RO-66, 2–6 dB from 200 Hz to 1.25 kHz on the EC130 (which is also 2–4 dB loud
  at 2.5–5 kHz), and about 7 dB from 315 to 1250 Hz on the B407. The RO-44's and RO-66's error does
  not turn with azimuth, and varies by under 2 dB from 30° below the horizon to under the aircraft.
  The EC130's hover is loudest behind and to port, which a level pass averaged fore to aft cannot
  give.
- **Flown through NICEOPS** as trajectories (SEL, station or card air), the hovers out of ground
  effect read, synthesized and then as shipped, on the hovers that made the corrections: Be206L3
  −3.9 / 5.0 dB to −0.2 / 2.2 (104 mic-runs), EC130 −1.8 / 3.6 to 0.0 / 1.5 (100), RO-44 −2.2 / 2.6
  to +0.3 / 1.4 (85), RO-66 −3.3 / 3.9 to +0.1 / 2.0 (130). The B407 reads −0.2 / 2.9 (104).
- **The approaches pay a little for it.** An approach's last seconds blend the hover with the 38–45
  kt spheres, and the Be206L3 and RO-66 were too loud there before. Same runs and station air, with
  the synthesized and then the shipped hover (interval of the change over runs, 95%):

| | Be206L3 | EC130 | RO-44 | RO-66 |
| --- | --- | --- | --- | --- |
| All microphones, rms | 1.43 → 1.50 | 2.67 → 2.66 | 1.14 → 1.18 | 1.47 → 1.50 |
| Change | +0.04 to +0.09 | −0.02 to −0.00 | +0.01 to +0.07 | +0.02 to +0.05 |
| With `--refraction stratified` | 1.42 → 1.48 | 2.64 → 2.63 | 1.48 → 1.48 | 1.25 → 1.28 |
| Under 12° of elevation and 45 kt, mean / rms | +2.2 / 2.9 → +2.5 / 3.2 (38 mic-runs) | +1.4 / 6.2 → +1.5 / 6.1 (12) | +0.4 / 1.6 → +0.6 / 1.7 (118) | +2.4 / 2.8 → +2.7 / 3.0 (37) |
| Under 30 kt, mean / rms | +2.4 / 3.1 → +3.0 / 3.6 (51) | −5.6 / 8.0 → −5.2 / 7.6 (5) | +0.3 / 1.5 → +0.7 / 1.6 (77) | +1.7 / 2.5 → +2.5 / 2.9 (27) |

  Speeds are the ground speed at the closest approach to the microphone. So a hover at its measured
  level does not remove the low-elevation excess of slow approaches; it adds to it. The measured
  hovers are shipped all the same: the synthesized ones were 3–4 dB low for a static operation, and
  the excess is not the hover's. No database holds a decelerating or flaring condition, which may be
  what is missing.
- **The ring in ground effect is mostly the ground.** The B407's and Be206L3's levels there carry
  one pattern by microphone, whatever the heading: 3–9 dB over the mean to the north and south, 3–9
  dB under it to the west (400–1250 Hz; correlation 0.94 between the two aircraft). At the other
  site the RO-44's and RO-66's patterns correlate at 0.93. It bounds what a correction fitted there
  can say about the source at the horizon, so it is fitted only on the B407 and RO-66. On the EC130
  it does not improve the A-weighted level of a heading left out; on the RO-44 it does, but makes
  the refracted approaches worse (1.49 to 1.59 dB rms, before the spheres were filed at the
  effective angle).
- **Headings.** The Be206L3's and EC130's azimuths come from the flight card's headings, because the
  recorded heading drifts from them, by up to 185° and 24°. On the Be206L3 the recorded heading
  gives 2.8–2.9 dB held-out rms by heading where the card's gives 3.3, but is the worse of the two
  between repeated cards, so its azimuth pattern is uncertain. Its level is not.
- **RO-66's weather** is its flight card's (75.4 °F, 88.6% humidity) with an assumed pressure. From
  70% to 95% its error moves by 0.02 dB in A-weighted level and by about 1 dB at 5 kHz.
- **The RO-44's were not still hovers**: 530–640 ft up, up to 350 ft off the center, drifting at
  medians of 2–7 kt. One more, at a median of 11 kt, is left out.

### An error budget

Where the squared error of SEL lies, over ten sets of the validation study: the 2017 approaches and
steady runs, the R44's turns, and the altitude test's AS350 SD1 at its three sites (database built
from other flights at Amedee). Microphones on the survey datum, the study's fitted ground. *Bias* is
the set's mean, *repeats* the scatter between runs of one card at one microphone, and *pattern* what
is left: the systematic error over direction, speed and angle, with whatever differed between cards.
Mean squares are in dB²; layered is `--refraction stratified` on the measured profile.

| Set | Mic-runs | rms, straight | rms, layered | Bias² | Repeats | Pattern | Error² below 20° |
| --- | --- | --- | --- | --- | --- | --- | --- |
| B407 approaches, day 286, calm | 1084 | 1.11 dB | 1.20 dB | 0.14 | 0.31 | 0.79 | 34 % |
| B407 steady, day 284, windy | 713 | 2.33 | 1.63 | 0.45 | 0.60 | 4.35 | 80 % |
| Be206L3 approaches | 883 | 1.44 | 1.44 | 0.08 | 0.68 | 1.32 | 55 % |
| AS350 approaches | 1211 | 1.30 | 1.24 | 0.63 | 0.42 | 0.64 | 54 % |
| R44 approaches | 585 | 1.24 | 1.89 | 0.10 | 0.40 | 1.04 | 60 % |
| R44 turns | 4988 | 1.21 | 1.22 | 0.26 | 0.51 | 0.69 | 7 % |
| R66 approaches | 874 | 1.36 | 1.21 | 0.59 | 0.33 | 0.92 | 63 % |
| AS350 SD1, Amedee | 2150 | 0.93 | 0.91 | 0.05 | 0.66 | 0.16 | 40 % |
| AS350 SD1, Salton Sea | 4563 | 1.37 | 1.39 | 0.45 | 0.60 | 0.84 | 28 % |
| AS350 SD1, Sweetwater | 3628 | 1.65 | 1.62 | 1.10 | 0.90 | 0.72 | 31 % |
| Mean of the sets, straight | | | | 0.39 | 0.54 | 1.15 | 45 % |
| Mean of the sets, layered | | | | 0.39 | 0.54 | 1.03 | 43 % |

The shares are straight rays' unless the row says otherwise.

- **Repeats are a quarter of the error**, 0.55 to 0.95 dB of standard deviation. A steady-condition
  model cannot do better than that on one run, though it is an upper estimate of the floor: it holds
  weather and track differences too. The SD1 at Amedee is nearly there. Read a gain of a few
  hundredths of a decibel against it.
- **Half is pattern**, and it sits at low elevation: microphones below 20° are 24 % of the rows and
  45 % of the squared error, those below 12° are 12 % and 32 %.
- **Refraction is worth its cost on one set.** Layered rays gain 0.7 dB on the windy day, 0.15 dB on
  the R66, nothing much elsewhere, and lose 0.65 dB on the R44 approaches. The windy day is not
  independent of the model: the flush microphone's boundary constant
  ([Shadow-transition calibration](#shadow-transition-calibration)) was placed with PE runs on that
  day's profiles, and the limit on the scattering strength
  ([Turbulent scattering strength](#turbulent-scattering-strength)) is read from 65 of its
  microphone-runs. Its measured levels did not enter the constant. A second windy day has not been
  scored, which is one reason refraction stays off by default.

### The S-76D at Coyle Field (2019)

The 2019 Noise Abatement test flew the S-76D over 39 flush ground plates at Coyle Field, NJ. Its
database is built from every steady run its flight cards do not fault, three climbs among them. The
approach cards are held out: PANAM refuses them by name. Coyle has no pole and plate pairs to fit a
ground to, so these scores take Amedee's (variable porosity, σ 200 kPa s/m²). NICEOPS minus the
measured 10 dB-down SEL, station atmosphere, plates:

| Set | Runs | Mic-runs | Mean | MAE |
| --- | --- | --- | --- | --- |
| Approaches, days 197–198 (held out) | 31 | 826 | +1.79 dB | 2.12 |
| Descents, day 176, database built without day 176 | 15 | 408 | −0.74 | 1.36 |
| Descents, day 177, database built without day 177 | 24 | 633 | +0.33 | 1.28 |
| Descents, days 176–177 (in the build) | 39 | 1041 | −0.28 | 1.07 |
| Climbs, day 177 (in the build) | 5 | 142 | −0.62 | 1.35 |

- **The approach error is the flare and climb-out.** Each approach descends steadily at 55–88 kt
  to about 1500 ft before the array's center, then flares to 28–42 kt over it, 70–150 ft up,
  and climbs out at +4 to +8° accelerating. Split there, the steady descent scores −0.17 dB
  (MAE 1.77), and the flare and climb-out +2.05 (+3.1 below 10° of elevation). No measured S-76D
  condition is that slow, or climbs that shallowly out of a flare. On 21 of the 31 approaches,
  states there take less than half their blend from measured spheres, and the run warns.
- **A day held out costs about 0.3 dB of MAE**, and moves the mean by ±0.6 dB, the spread of the
  other aircraft's held-out days.
- **LAmax is under-predicted:** approaches −1.60 dB, descents in the build −1.97. The climbs'
  −3.78 is their pull-up just before the array, which no steady condition holds.
- **The database these replaced was low.** On the broadband path, which all three can run, the
  approaches score +5.97 dB with the 2019 build, +6.40 with the previous `S-76D_fixed_load_factor`
  and +1.52 with `S-76D_M3`. The previous `S-76D_fixed_load_factor` was converted from NASA's ART
  spheres. `S-76D_M3` was 4.5 dB below both, by 2.9 to 7.8 dB depending on direction, and its
  smaller error was that deficit cancelling the broadband path's own excess (+3.4 dB on the
  descents in the build).

### Rotor tones of a hovering hexacopter (Mid-State, 2023)

The PSU hexacopter (six two-bladed 14 in rotors, about 220 rad/s) hovered at 6, 12, 24 and 49 m
over a line of ground plates on two days (runs HC1ZZC-13 and HC1ZZC-19), its rotor angles logged
onboard. PANAM extracted each rotor's shaft orders phase-locked to its logged angle, fitted each
rotor's order 2 (blade passage) and 4 to the plates' order sums over all six rotors (spinning
modes k = m s and m s ± 1 about the shaft, s the sense of rotation; amplitudes referred to 220
rad/s, pressure as the rate cubed), fitted what that leaves as each rotor's incoherent energy
directivity, and wrote both into a format 2 database (`tone_speed_exponent` 3,
`incoherent_amplitude`). NICEOPS replays each held-out segment with `--rotor_history` at the
logged azimuths and speeds, the plates as free-field observers (each plate's response divided out
of the measured sums). Harness `tones/`: `nice_holdout.py`, `incoherent.py`.

Held out, fitted to the rest; means over each kind's folds. Leq: the energy mean over a segment
at each plate, less the measured; rms over plates and segments. Beating: the correlation over time
of predicted and measured power, against about 0 for the energy sum of the phase-locked parts.

| Held out | Order | Leq (rms) | Phase-locked part alone | Beating |
| --- | --- | --- | --- | --- |
| The plates on the other side of the line | 2 | −1.02 (2.44) dB | −5.72 (6.20) dB | 0.38 |
| | 4 | +0.49 (2.26) | −19.6 (20.3) | 0.01 |
| Each height, from the other heights | 2 | −0.01 (1.98) | −4.66 (5.16) | 0.54 |
| | 4 | +0.93 (2.36) | −23.0 (23.3) | 0.00 |
| Each day, from the other (its timing offset fitted) | 2 | −0.47 (2.44) | −3.80 (4.50) | 0.56 |
| | 4 | +0.06 (2.52) | −20.7 (21.3) | −0.04 |

- **NICEOPS reproduces the fit's own prediction**: correlation 0.97 of the levels over time at
  blade passage (0.81-0.84 at order 4, whose level barely moves), means within 0.07 dB.
- **Blade passage is about half phase-locked** (37 % incoherent on one day, 65 % on the other),
  and its interference between rotors is predicted held out; order 4 is about 97 % incoherent: 21.5 dB
  above the extraction noise, but a fixed directivity per rotor explains 2 % of it in sample (14 %
  with every azimuthal order), so it is carried in energy.
- **Synchrophasing** (`tones/phase_optimum.py`): with the rotors locked at one speed, the quietest
  relative azimuths lower blade passage over a 200 m square footprint under a 24 m hover by
  9.90 dB in free field (the loudest raise it 3.53 dB), each certified the global optimum by a
  semidefinite bound to 0.000 dB. The incoherent part does not lock: with it the benefit is
  1.40 dB at most.
- **Body axes do not matter in hover.** The same folds fitted with each sample's direction in its
  rotors' body axes (from the logged attitude), the database's sources in body axes and NICEOPS
  given the logged attitude (`--attitude`): the airframe tilted 3.7° rms, and every score moved by
  0.01–0.08 (Leq and rms in dB, beating as above).

  | Held out | Order | Leq, level frame | Leq, body axes | Beating, level → body |
  | --- | --- | --- | --- | --- |
  | Plates | 2 | −0.87 (2.19) | −0.79 (2.17) | 0.41 → 0.41 |
  | | 4 | +0.51 (2.36) | +0.53 (2.36) | 0.01 → 0.02 |
  | Heights | 2 | +0.12 (1.81) | +0.12 (1.89) | 0.57 → 0.56 |
  | | 4 | +1.28 (2.89) | +1.23 (2.81) | 0.01 → 0.02 |
  | Days | 2 | −0.43 (2.44) | −0.42 (2.47) | 0.56 → 0.55 |
  | | 4 | +0.14 (2.65) | +0.19 (2.65) | −0.04 → −0.04 |

  NICEOPS reproduces the fit's own body-axes prediction as closely as the level one's (correlation
  0.97–0.98 at blade passage, 0.76–0.80 at order 4; means within 0.06 dB), which checks its
  attitude and hub placement against the harness's geometry. Both runs read the databases'
  stored directivities (degree 11).

### Database screen

The load-time screen ([MANUAL](MANUAL.md#screening-a-database)) on the databases shipped when it was
added (`B407_M2`, `B407_M3` and `S-76D_M4` are no longer in `databases/`), and on the NASA R44
spheres built for the cross-code comparison. Margins: a dBA cell more than 40 dB from
the median of its sphere, a band more than 45 dB above the median of its cell's spectrum.

| Database | dBA cells flagged (spheres) | Bands flagged (spheres) | Worst entry, against the median |
| --- | --- | --- | --- |
| `B407_M2` | 240 (24 of 1248), all low | — | 27.1 dBA against 89.3 |
| `B407_M3` | 3928 (72 of 1296), all low | — | 0 dBA (a written zero) against 89.6 |
| `S-76D_M4` | 1376 (32 of 1312), all high | — | 1463.5 dBA against 108.3 |
| `legacy_S-76D` (`tests/data/`) | 172 (4 of 164), all high | — | 1449.5 dBA against 94.3 (μ 0.208, γ −7.8°) |
| NASA R44 spheres | 2397 (86 of 122), all high | 5380 (102 of 122) | 170.2 dB at 10 kHz against 70.1 |
| The other 17 shipped files, and the 2019 S-76D builds | 0 | 0 | |

- **The margins clear every sound database.** On the 17, no stored cell sits more than 29.1 dB
  above its sphere's median (B205) or 21.4 dB below it (B407), and no band more than 35.9 dB above
  its cell's median (RO-44). Most S-76D cells flagged are whole azimuth columns 40–60 dB high:
  sphere 33 of `legacy_S-76D` reads 135–139 dBA along φ 100° against a median of 91.
- **Two rules that were tried do not separate.** Against the median of its eight grid neighbors, a
  sound cell beside a strip of written zeros reads 44 dB off (224 sound 88 dBA cells in
  `B407_M3`), and a strip two cells wide is its own median. Against the same band in neighboring
  cells, gating leaves sound bands in the AS350 file up to 169 dB below and 116 dB above.
- **The S-76D defects move the demo footprint.** On `legacy_S-76D`, masking moves 958
  of the 14,400 nodes by more than 0.1 dB, from −1.8 to +7.5 dB (`S-76D_M4`: 957, the same
  range). The rises are where a spike set the observer's peak: at (3363, −1394) ft its kept peak
  is 69.5 dB, which narrows the 10 dB-down window to 105 samples (SEL 65.8 dB); masked, the peak
  is 62.0 dB, the window 2275 samples and the SEL 73.3 dB.
- **The fill value** (a group never written) is in none of the shipped files.

### Source options: blend and load-factor law

**Condition selection.** On the day-286 B407 approaches (all 114,720 states), AAM's bracketing
search interpolated in both axes at 9.4% of states, took three spheres at 35.8%, two at 34.3%
and one at 20.5%. The barycentric blend's spheres span a median 13.5° of path angle there, and
76% of states take a sphere further away than AAM's gates allow (more than 5° or 20 kt).

`--blend nearest` and `aam` paired against the default barycentric blend (rms over every scored
microphone):

| Case | Metric | barycentric rms | nearest Δrms | aam Δrms |
| --- | --- | --- | --- | --- |
| Day 286 approaches, `station_plate`, shipped B407 (25 runs, 1111 mics) | SEL | 1.26 dB | +0.47 [+0.37, +0.57] | +0.24 [+0.02, +0.48] |
| | LAmax | 1.94 dB | +0.45 [+0.32, +0.60] | +0.34 [+0.18, +0.50] |
| Day 284 steady runs, `stratified_plate`, `min2_no284` (16 runs, 729 mics) | SEL | 1.70 dB | +0.14 [+0.03, +0.23] | +0.41 [+0.16, +0.65] |
| | LAmax | 2.99 dB | −0.38 [−0.61, −0.19] | −0.15 [−0.43, +0.13] |

The barycentric blend is the best of the three on SEL on both days; nearest is worse on every
one of the 25 approaches. The exception is LAmax on day 284, where the barycentric prediction
runs 1.6 dB low at the median: a blend in dB of spheres whose directivity peaks lie in
different directions flattens the peak, and a single sphere keeps it. The SEL integrates over
the directions and does not show that. On average neither alternative moves the default's SEL
much (nearest +0.6 dB on day 286, aam +0.03), but single microphones move by up to 3 dB
(nearest) and 6 dB (aam), mostly below 20° of elevation.

**The load-factor law below 1 g** (`--load_factor_correction two_sided`):

- Normalizing every sphere to the reference C<sub>T</sub> and predicting each day-286 approach
  at its own C<sub>T</sub> with the full law took 0.047 dB off the SEL rms, interval
  [0.012, 0.084]. This was an experiment on the database's spheres, not the option.
- Run directly, the option takes 0.028 dB off the SEL rms on day 286, interval
  [0.007, 0.048], better on 72% of the runs, and 0.018 dB on day 284, interval
  [−0.017, +0.052]. LAmax is 0.05 dB worse on day 286 [+0.03, +0.08] and 0.02 dB worse on
  day 284 [+0.00, +0.04]. The level moves by 0.2 dB rms, at most 1.1 dB.
- On repeated steady runs of one flight condition (169 pairs of B407 spheres whose
  C<sub>T</sub> differs by weight and air density, 0.55 dB sd in 20 lg C<sub>T</sub>), the
  level difference follows the C<sub>T</sub> difference with a slope of 0.34 ± 0.17 per dB of
  the law, fitted together with speed: about a third of the law.

The evidence is modest and mixed, so the default stays one-sided.

**The load-factor law above 1 g** is tested by the R44's held-out turns alone: 124 runs, banked up to
30° (n = 1.16; the median run has 0.44 dB of 20 lg n). Mean / MAE / rms of the SEL error are
+0.51 / 0.91 / 1.21 dB with the law, and +0.19 / 0.78 / 1.09 with a third of it (0.34, the slope of
the repeated runs above). Nearly all of that gain is the shift of the mean, which another cause could
share. The error grows with 20 lg n by 0.78 dB per dB [0.25, 1.34] when speed and path angle are
fitted with it, and by 0.24 [−0.30, +0.78] when the day is too, which is no evidence against the law.
Nothing tests it at a higher load factor, or on another aircraft.

### Noise in the track's acceleration

The effective path angle and the load factor are formed at every state from the track's own
acceleration columns, unsmoothed. Against the same track with its acceleration averaged over 1 s, the
effective angle has these rms differences (states above 20 kt; an average over 2 s adds 0.03–0.05°):

| Tracks | Median | Largest | Load factor, median sd |
| --- | --- | --- | --- |
| Shipped, 84 | 0.50° | 1.65° | 0.019 |
| 2017 AS350, 38 | 0.87° | 1.52° | 0.048 |
| 2017 RO-66, 37 | 1.11° | 1.62° | 0.062 |
| 2017 Be206L3, 35 | 0.88° | 1.45° | 0.031 |
| 2017 RO-44, 40 | 1.10° | 1.25° | 0.046 |
| 2017 EC130, 43 | 1.11° | 16.6° | 0.038 |

The EC130's largest is one run (298265) whose recorded velocities are at fault, changing by up to
83 g; its next is 1.63°. At the median track the angle's mean moves by 0.02° or less (0.08° or less on
the shipped tracks), and the smoothed columns give the angle of the velocities' own rate of change to
0.02° rms.

The approaches scored with the shipped databases, smoothed less recorded, SEL rms over every
microphone with the runs resampled for the 95% interval (`station_plate`):

| Aircraft | rms, recorded | Averaged over 2 s | The same, no load-factor law |
| --- | --- | --- | --- |
| AS350 | 1.48 dB | −0.073 [−0.091, −0.054] | 0.000 [−0.014, +0.013] |
| Be206L3 | 1.47 | −0.009 [−0.020, +0.004] | |
| EC130 | 2.71 | +0.001 [−0.003, +0.005] | |
| RO-44 | 1.15 | −0.022 [−0.037, −0.007] | −0.014 [−0.029, +0.001] |
| RO-66 | 1.55 | −0.057 [−0.070, −0.041] | +0.002 [−0.009, +0.016] |
| S-76D | 3.19 | −0.030 [−0.041, −0.020] | |

- **The path angle's noise costs nothing measurable.** Without the load-factor law
  (`--max_load_factor 1`) the smoothing changes no aircraft's score.
- **What there is comes from the one-sided load-factor law**, which adds level above 1 g and takes
  none off below, and so turns noise in the load factor into level: 0.01–0.15 dB of median SEL. The
  smoothing lowers the databases that already over-predict. Along refracted rays the RO-44,
  which does not over-predict, gets 0.018 dB worse [0.001, 0.035].

The acceleration is therefore used as recorded. A WGS84 track has the opposite fault. Ten tracks fed back
as positions alone, with the default `--path_smoothing`, give an angle within 0.1° rms
of its own 1 s average but 0.8–2.5° rms from the recorded one, because the fit leaves out real changes of
speed; at 1 ft of smoothing the four tried are within 0.8°. Positions from an inertial solution are
smoother than a plain GPS's, so this is no case for a smaller default
([Trajectory smoothing](#trajectory-smoothing)).

### Scaling the source with the air's density

A sphere's level is used as it is in thinner or denser air than it was measured in. Adding
20 lg(ρ/ρ<sub>build</sub>), as a thickness source at one tip speed would have, was tried on the
altitude test's AS350 SD1 (straight rays, SEL, database from Amedee) and **not adopted**:

| Site | Without, bias / MAE | With, bias / MAE |
| --- | --- | --- |
| Amedee | +0.22 / 0.73 dB | +0.23 / 0.68 dB |
| Salton Sea | −0.49 / 0.91 | +0.32 / 0.94 |
| Sweetwater | +1.06 / 1.38 | +0.11 / 0.98 |
| pooled MAE | 1.047 | 0.897, change [−0.30, −0.01] over flights |

- With the 2017 AS350 database at its own density the pooled MAE goes the other way, 1.187 to
  1.22 dB.
- At 45° of elevation and above, where the ground matters least, it gains nothing (0.92 to 0.91 dB).
- Three sites are three densities and three grounds, and cannot part the two.
- Within a flight, at one card and microphone, the error does move with the air's density, by
  −2.6 ± 0.15 dB per dB of 20 lg ρ: more than twice the law, so temperature, through the tip Mach
  number, or the time of day is in it.

Expect about a decibel of bias when a database is used at a density well away from its own.
`--condition_density atmosphere` is not this correction: it raises C<sub>T</sub>, and so the level,
in thin air, where the measurements are quieter.

### The sphere's nose

On day 284 (16 held-out runs, 729 microphones, `min2_no284`), every run flew west with the wind
6–10 kt from its right and crabbed 4–19° into it, 12° on average, most at the slowest speeds.
`--nose heading` against the same database, which is labeled along the track:

| Configuration | SEL rms, `velocity` | SEL rms, `heading` | Change [95% CI] | 5–10° elevation |
| --- | --- | --- | --- | --- |
| `stratified_plate`, day 284 | 1.70 dB | 1.55 dB | −0.14 [−0.27, −0.02] | 3.00 → 2.23 |
| `station_plate`, day 284 | 2.35 dB | 2.19 dB | −0.17 [−0.28, −0.03] | 5.76 → 5.22 |
| `station_plate`, day 286 (calm) | 1.26 dB | 1.24 dB | −0.02 [−0.05, +0.01] | 1.83 → 1.69 |

- LAmax rms moves by −0.14 dB on day 284 (`stratified_plate`) and −0.01 dB on day 286.
- **Placebo runs**, turning every run's nose by a fixed 13° rather than by its own crab, show
  that each run's own crab is what helps. On day 284 the fixed turn toward the crab gave −0.03
  [−0.22, +0.16] dB and the opposite turn +0.47; on the calm day it cost +0.29.
- Emulating the option by turning each track's velocity onto its heading agrees with it to
  0.01 dB in rms and up to 0.5 dB at a microphone, because turning the velocity also moved the
  path angle relative to the tip-path plane by up to 1.4° in a turn.
- **The hover nose's frame.** Taking the hover nose's offset from the track fit instead of the
  frame would have turned it by the approach's mean crab: 2–7° (median 4.6°) over the day-286
  approaches, had they ended in hover.

### A hover's drift and the flight path angle

The PSU hexacopter's broadband database (Mid-State, 2023: 258 steady segments, on the helicopter
axes μ, γ, C<sub>T</sub>) scored by a round trip: each segment's microphones predicted from the
database built from them (in sample) or from the other days (out of sample). Hovering at 3–49 m,
the vehicle drifted 1–2 cm/s while its altitude hold crept 3–5 cm/s, so the path angle taken from
the velocity at any speed was a median 20° at 3 m, 33° at 12 m, 50° at 24 m and 54° at 49 m, and
the states read the database's +51° climb (4.7 dB quieter at a 24 m hover's 30° microphones) or
its descents. The round trip's prediction includes each recording's own background (its seconds
before the flight), on the vehicle's RTK height and the array survey moved onto the RTK frame; the
plates in the field beside the line are scored only above 5° elevation (their response near
grazing is not modeled). SEL predicted less measured, median / rms (dB):

| Hovers | Angle at any speed | Angle drawn to zero below 3 kt |
| --- | --- | --- |
| In sample, all heights | −0.12 / 2.22 | −0.52 / 1.88 |
| In sample, 3 m and 49 m (medians) | +1.79, −1.69 | −0.39, −0.14 |
| Out of sample, all heights | −0.27 / 2.38 | −1.08 / 2.51 |
| Out of sample, 3–12 m (medians) | +1.34, +0.09, −0.56 | −1.22, −1.35, −1.26 |

- Passes, climbs and descents change by under 0.01 dB (median). A hold at 3 kt in place of the
  smoothstep gives the same hovers and moves them by up to 0.06 dB.
- In sample the error's dependence on hover height goes: the states read the hover they flew.
- Out of sample the 3–12 m hovers fall 1.2–1.4 dB low. The drift's random reads of the louder
  descents had added energy that happened to offset a difference between the days' hovers (June
  1's, the most, predicted from the others'); the rule removes the offset, not the difference.

### Multirotor axes that vary only by noise

The PSU hexacopter's measured pure-tone database (Mid-State, June 2023, 7 runs; hover, 10 and
20 mph) has its three conditions at x = 0, 0.84 and 1.68, but z only at 0, −9.2e-5 and −0.0055 and
M<sub>h</sub> at 0.2316 to 0.2326: noise in the conditions' means. Normalized by those spans, a hover
drifting a few cm/s, or any state at a slightly different M<sub>h</sub>, fell far outside z and
M<sub>h</sub>, was clamped, and read one condition whole. Taking z and M<sub>h</sub> as constant
(tolerances 0.02 and 0.005) leaves the blend over x. The database's round trip, each order in free
field at the plates (predicted less measured, mean / rms dB, over segments and plates):

| Condition | Order | Every varying axis | Near-constant axes constant |
| --- | --- | --- | --- |
| Hover | 2 | +0.37 / 2.54 | +0.59 / 2.19 |
| | 4 | +0.47 / 3.58 | +1.01 / 3.10 |
| 10 mph | 2 | −0.51 / 4.52 | −0.50 / 4.05 |
| | 4 | +1.46 / 5.03 | +1.20 / 4.41 |
| 20 mph | 2 | −0.12 / 2.70 | +0.56 / 2.46 |
| | 4 | −0.33 / 4.19 | +0.63 / 3.71 |

- The 3–5 % of samples that fell where the clamped condition had no data now have it.
- **Against PSU-WOPWOP:** the same chain on synthetic signals that PSU-WOPWOP predicted for the June
  flights, with a source whose forward-flight loading harmonics grow with speed (CHARM's 10 mph
  loading, so the 10 mph tones are up to 90 dB louder than the hover's in some directions). One
  run's database (hover and 10 mph; z spans 3.6e-5):
  - its hover samples went from +2.51 / 5.79 and +6.34 / 12.31 dB (orders 2 and 4) to +0.23 / 1.03
    and +0.38 / 1.31;
  - its 10 mph samples from −1.07 / 3.06 and −4.24 / 7.78 to −0.53 / 2.09 and −1.76 / 3.95.

### Effective flat-plate drag area

The vehicle files' `drag` is fitted from each aircraft's level runs: the mean fuselage pitch
attitude over the array, corrected for the run's mean along-track acceleration, against
μ²/2C<sub>W</sub>, θ = θ<sub>s</sub> − (f/A) μ²/2C<sub>W</sub> (Greenwood, Sim and Boyd, AHS Forum
72, 2016; panam's `fit_flat_plate_drag`), with μ on true airspeed (the LIDAR wind at the aircraft's
height, or the ground stations' where the LIDAR was dead) and C<sub>W</sub> at each run's recorded
weight and air.

| Aircraft | f, m² (95 %) | Level runs | Pitch residual |
| --- | --- | --- | --- |
| RO-44 | 0.40 (0.36–0.45); 0.27 with its one outlying run kept | 17 | 0.32° |
| RO-66 | 0.38 (0.36–0.41) | 31 | 0.31° |
| Be206L3 | 0.69 (0.62–0.76) | 29 | 0.42° |
| B407 | 0.67 (0.60–0.74) | 28 | 0.48° |
| EC130 | 0.75 (0.62–0.87) | 31 | 0.74° |
| AS350 B3, with an external cargo basket | 1.05 (0.88–1.22) | 25 | 0.70° |
| S-76D, gear up | 2.44 (2.06–2.81) | 25 | 0.93° |

f is an attitude-fit parameter: anything else in the pitch balance that scales with
μ²/C<sub>W</sub>, such as a stabilizer's moment or hub stiffness, is folded into it. The S-76D's
fit, which moves to 1.98 m² without its runs below 55 kt, is not used, and its vehicle file keeps
the placeholder. The AS350 B3's basket makes it a different airframe from the AS350 SD1 of the
altitude-variation test, whose fit was 0.67 m². Steady descents follow the relation with as little
scatter but sit 0.5–1.4° nose-down of the level fit with a steeper slope, so they are not fitted.

### Speed reference

On the 2017 approaches, taking the velocity through the air (`--speed_reference air`) instead of
over the ground moves the advance ratio by 1–3% and the nose by about 1° on calm days, and by
5–10% and 8–15° on a 15 kt day.

On day 284 (`profile_plate`, `min2_no284`), the along-track wind's share of an air reference,
which moves the advance ratio, took the SEL rms from 2.36 to 2.51 dB. The cross-track share,
which mostly turns the nose, took it to 2.25. The 2017 databases were built ground-referenced.

### Wind profile and stability

B407, plate microphones, `--refraction stratified` unless stated; SEL rms. For `--wind`, each
run's wind is the mean of the station anemometers over ±60 s of the run's start, its magnetic
direction turned by the 13.6° declination, taken as 2 m high. Station winds were 4–9 kt from
264–293° on day 284 and under 1.1 kt on day 286.

| Atmosphere | day 284, windy (16 steady runs, `min2_no284`, 729 mic-runs) | day 286, calm (25 approaches, 1111 mic-runs) |
| --- | --- | --- |
| straight rays, station air | 2.35 dB | 1.26 dB |
| measured profile (LIDAR and balloon) | 1.70 dB | 1.36 dB |
| `--wind`, station speed read as knots | **1.64 dB** | **1.24 dB** |
| `--wind`, station speed read as mph | **1.61 dB** | **1.24 dB** |
| `--wind`, knots, z₀ = 0.09 m | 1.74 dB | |
| `--wind --stability II` | 2.38 dB | |
| `--wind --stability IV` | 1.70 dB | |

- On the windy day the surface wind alone recovers all of what the measured profile gains over
  straight rays, and a little more: −0.06 dB against the measured profile. The gain is at the
  low-elevation microphones, 5.76 → 2.69 dB rms at 5–10°. On the calm day it
  does no harm.
- **The profile's discretization.** Refining the levels from 16 to 64 a decade moves the day-284
  results by 0.006 dB rms, 0.105 dB at most; the remainder is the stratified model's arrival
  search, whose samples follow the layers. The bottom layer, from the ground to ten roughness
  lengths, is linear in the built profile. Filling it with the log law (levels at 1.5, 2, 3, 5
  and 7 z₀) moves day 284 by 0.014 dB rms and 0.15 dB at most; dropping every level below 1 m
  moves it by 0.046 dB rms, 0.30 dB at most.
- **Stability classes are unvalidated, and TA Luft's exponents score worse here than the smaller
  ones they replaced**: 2.38 dB against 2.22 for class II (0.37 for 0.35) and 1.70 against 1.57
  for class IV (0.20 for 0.15). They are kept because they are the cited standard's, not because
  the day supports them. Class II is no better than straight rays: its inversion and shear deepen
  the upwind shadow, −4.4 dB in the mean at 5–10°. Class IV is 1.4 dB low there, against 0.5 for the
  neutral log law, for its larger exponent's shear. A separate trial of
  class II's exponent with a +3 K/100 m inversion, driven by the LIDAR's 46 ft wind, scored
  1.90 dB where the log law through that wind scored 1.72. One day, scored after the fact,
  cannot choose a class.
- **No veer with height.** An Ekman veer, turning the wind's direction with height, added
  nothing on the 2017 windy day, so `--wind` holds the direction at every height.

**`niceops_build_atmosphere` on the measured weather.** Built from the same measured columns
(LIDAR, balloon string, station air) with the matching settings, it reproduces the validation
study's own profiles for all 819 runs with measured tables (2017 and altitude-variation): 6e-14 K,
4e-14 % and 3e-14 kt at worst, pressure to 4e-13. Writing a profile to 3 decimals, as the study's
files do, moves 12 of 1796 mic-run SELs by more than 0.1 dB under `--refraction stratified`
(1.15 dB at most, at 5.6°): the stratified arrival search is that sensitive to perturbations of
1e-3.

`fit_z0` on the 46–197 ft gates, near-neutral runs only (|Ri| ≤ 0.05, 3 m/s at the top gate,
under 20° of veer):

- **Eglin**: z₀ = 0.34 m [0.10, 0.91] from 11 runs, rough to very rough by Wieringa's classes
  where forest stands within the gates' footprint; |Ri| ≤ 0.25 gives 0.42 [0.19, 0.80] from 72.
  Gates above 125 ft reach the search's bound, likely the forest's internal boundary layer. Carried
  down the log law, it predicts the station cups (2 m, near-neutral runs) to +0.03 m/s (rms 0.37)
  where the study's 0.1 ft gives +0.54 (0.59); the cups alone imply 0.47 m. With it, the R44's
  `stratified_plate` SEL rms at 0–5° falls 4.60 → 4.13 dB [−0.63, −0.31], and over all its
  mic-runs 1.77 → 1.66 (straight rays: 1.16). That was scored with the ground at z = 0; at the
  microphones' own heights the study's 0.1 ft gives 3.35 and 1.50 dB, and 0.34 m has not been
  scored.
- **Amedee, Salton Sea, Sweetwater**: no run meets the screen (the bulk Richardson number's
  median is +2.0 at Amedee), so the fit is refused. Relaxed screens give values the stability
  decides, not the surface: at Eglin the apparent z₀ runs from the search's lower bound (Ri < −1)
  to 2.3 m (weakly stable).

### Interpolated rays (`--ray_stride`)

`--ray_stride` against every state solved (`--ray_stride 1`), the same build. Stride 4 is the
default; the stratified results elsewhere in this file were made with every state solved, and
the default moves them by about what the tables below show. On the AS350 approach 291261 at
Amedee (46 flush plates, 4778 states, the day's measured profile, a history per microphone):

| stride | SEL, largest change | LAmax | one history sample, largest | samples over 0.1 dB |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 0.0004 dB | 0.0007 dB | 0.41 dB | 4 |
| 4 | 0.0005 dB | 0.0016 dB | 1.15 dB | 21 |
| 8 | 0.0014 dB | 0.015 dB | 1.73 dB | |

of 219,788 samples. The largest sample changes fall where the solved history itself steps by
about 2 dB between consecutive states, near the end of the approach, which the interpolation
smooths. SEL on 1681 cells of the demo grid (41 x 41), largest change and 99th percentile:

| profile | stride 4 | stride 8 |
| --- | --- | --- |
| `example_windy.csv`, point receivers | 0.012 / 0.0005 dB | 0.004 / 0.0006 dB |
| `example_windy.csv`, flush plates | | 0.004 / 0.0004 dB |
| `example_windy.csv`, `--shadow_model resolved` | | 0.003 / 0.0006 dB |
| `example_inversion.csv` (a duct), point receivers | 0.057 / 0.003 dB | 0.27 / 0.002 dB |
| the duct, `--tunneling --skip_fill` | | 0.004 / 0.002 dB |

A windowed run equals its marched run byte for byte at any stride (`stratified_windowed_is_exact`).

### Refraction against flight data

**`--refraction stratified` on day 284** (`min2_no284`, plate, 729 mic-runs, SNR ≥ 10 dB,
records that miss the flyover left out), median / rms in dB, with the boundary law before and
after it was refitted for flush microphones
([Shadow-transition calibration](#shadow-transition-calibration)), both scored at the refit:

| | before the flush refit | after it |
| --- | --- | --- |
| upwind, peak elevation 5–10° (65) | +0.45 / 3.72 | +0.28 / 3.06 |
| upwind, 10–20° (80) | +0.99 / 2.24 | +0.71 / 1.87 |
| all | +0.09 / 1.85 | +0.09 / 1.70 |

The calm day 286 barely moves (1.46 → 1.45 dB rms overall): its winds cast few shadows. These
predate the rebuild of the shipped B407 database; the law's scores on the databases scored
elsewhere in this file are in [Wind profile and stability](#wind-profile-and-stability).

- **The plate's own transition table**, with the offset K, takes `stratified`'s day-284 rms at
  5–10° from 4.5 to 3.6 dB.
- **The hovering end of the day-286 approaches** (sources under 100 ft and 20 kt).
  `stratified` was 6.5 dB over straight rays there on the measured frames, 63–250 Hz, at
  microphones 150–450 ft away, while the PE on those paths agreed with straight rays. In the
  shadow, the layered ray focused by the log law's lowest meters plus the whole ground term gave
  12 dB over free field at 63 Hz where the PE gives 4. With the near-source boundary and
  cramped-band rules, 63–630 Hz energy-mean error:

  | | without the rules | with them | straight rays |
  | --- | --- | --- | --- |
  | sources under 100 ft and 20 kt | +8.9 dB | +4.4 dB | +3.8 dB |
  | within 2,000 ft, 2–5° | +4.7 dB | +3.1 dB | +2.4 dB |
  | every other height, speed, range or elevation cell | | within 0.2 dB | |

  The 4 dB left at the hover is in straight rays too, so it is the source.
- **A calm floor on day 284.** A station-wind log law with z₀ = 0.1 ft, written with levels at
  0, 0.01, 0.03, 0.1, 0.3 and 1 ft (the first four calm), under plain ray theory predicted
  22–28 dB low at 2–5 low-elevation upwind flush microphones a run. Run 284202's microphone 3, at
  a 12° peak elevation, measured 78.3 dB and was predicted near 50 (78.6 without the floor). It
  took day 284's SEL rms from 1.63 to 4.18 dB. With the cap of 1.5 k h², the z₀ = 0.1 ft log law
  scores 1.63 dB, the same as z₀ = 0.003 ft, which has no floor; a z₀ = 1 ft log law, calm to
  1 ft, goes from 3.95 to 1.90. Run 284202's worst microphone is within 0.07 dB of its floorless
  level, with `--tunneling` and `--skip_fill` too, and every set of levels below 1 ft that was
  tried lands within 0.15 dB of the floorless run. The measured-profile runs move by at most
  0.0006 dB on day 284 and 0.0002 dB on day 286.
- **Day-286 frames in an elevated duct.** Where `stratified` predicts 10 dB or more under
  straight rays, it is 10–20 dB too quiet and straight rays are within 4 dB at 50–630 Hz. Those
  frames are far from each microphone's peak and do not move the SEL
  ([Micro-shadows and skip zones](#micro-shadows-and-skip-zones)).

**`--shadow_model resolved`** (plate receivers, measured profiles, paired with
`stratified_plate`):

| set | mic-runs | `stratified_plate` rms | resolved rms | Δrms [95% CI] |
| --- | --- | --- | --- | --- |
| R44 approaches, all | 585 | 1.50 | 1.36 | −0.14 [−0.18, −0.11] |
| R44 approaches, 0–5° | 45 | 3.35 (mean −2.37) | 2.75 (mean −1.83) | −0.60 [−0.75, −0.44] |
| R44 approaches, 5–10° | 118 | 1.76 | 1.57 | −0.18 [−0.27, −0.08] |
| B407 day 284, all | 729 | 1.70 | 1.78 | +0.08 [−0.01, +0.15] |
| B407 day 284, < 10° | 73 | 2.96 (mean +0.71) | 3.34 (mean +2.17) | +0.38 [−0.08, +0.74] |
| B407 day 286, all | 1111 | 1.36 | 1.36 | +0.00 [−0.00, +0.00] |
| B407 day 286, < 10° | 62 | 1.91 | 1.92 | +0.01 [−0.01, +0.03] |
| R66 approaches, all | 874 | 1.45 | 1.48 | +0.03 [+0.02, +0.03] |
| R66 approaches, < 10° | 99 | 2.50 | 2.59 | +0.09 [+0.07, +0.12] |
| R44 turns (held out), all | 4992 | 1.56 | 1.56 | +0.00 [+0.00, +0.00] |
| R44 turns, < 10° | 11 | 0.89 | 0.86 | −0.03 [−0.06, +0.01] |

**Eglin's scores rest on the ground's height.** Half its microphones stand 5–7 ft below the
survey's z = 0, and the rest from 18 ft below it to 6 ft above. With the ground at z = 0, as it
was, the same runs score (straight rays / measured profile) 1.16 / 1.77 dB on the R44's approaches
and 1.54 / 1.36 on the R66's; with it at each microphone, 1.17 / 1.50 and 1.68 / 1.45. The R66 is
worse for it, by 0.5 dB rms at 5–10°, and louder there (+2.0 dB in the mean, from +1.3). Two of
the boards' heights are disputed by 11.7 ft between the survey's two lists. Straight rays still
beat the measured profile on the R44.

The R66 rows' 874 mic-runs are the 876 of [Shipped
databases](#shipped-databases-approach-scores-per-aircraft) less the two whose recording cut the
flyover short, which this table's gates also drop.

- On the R44 it does better than the per-run PE propagation tables did with the ground at z = 0
  (1.47 dB overall and 3.51 at 0–5°), with no table.
- It fails the windy day's do-no-harm gate (day 284 below 10°: rms ≤ 3.15, mean +1.00 ± 0.3,
  Δ upper bound ≤ +0.15; all ≤ 1.75). That is the strong-wind over-reach seen against the PE,
  and it is why the option stays opt-in.
- With per-microphone offsets removed (and the ground at z = 0, as in the next item), the R44 rms
  goes 1.13 → 1.02 (0–5°: 1.82 → 1.33). The approaches' offset
  of microphones 1, 2 and 4 as a group is not propagation and does not move.
- `--cramped_ground straight` scores the same on day 284 (3.44 below 10°). `--shadow_phase` 0.5,
  as a sensitivity only, gives 3.24 there (mean +2.00) and 1.58 on the R44 approaches (3.79 at
  0–5°). The boundary placement, not the cramped field, is what moves it.

### Turbulent scattering strength

At γT = 3e-5 (what the 2017 co-located pole and board pairs fit, in panam), the PE fills the
day-284 shadows to −3 dB re free field at a board, median, only 5–10 dB below the lit level. The
scattered-level fit behind `--scattering` reproduces the PE to 1.5 dB rms for flush receivers
(12 profiles, sources 50 and 120 m); the 1.2 m fit uses 6 profiles, sources 50 m.

The measurements want much less. Against the day-284 SEL, the upwind 5–10° bin (median / rms):

| shadow fill | median / rms |
| --- | --- |
| `--shadow_floor` (no scattering) | +0.28 / 3.06 dB |
| γT = 1e-6 | +0.49 / 3.04 |
| γT = 3e-6 | +0.95 / 3.02 |
| γT = 1e-5 | +1.55 / 3.16 |
| γT = 3e-5 | +2.96 / 4.00 |

Up to about 3e-6 is consistent with them, HARMONOISE's "moderate" range. The pair fit's 3e-5 is
ten times that and three times HARMONOISE's maximum, and probably carries more than turbulence
(roughness, the pole's height), or turbulence at the pole's height, where it is strongest. The
floor does as well on these data, so `--scattering` stays off by default.

### Ground effect

On the S-76D demo track with the B407 spectral database, SEL over the demo grid, dB:

| | mean | max |
| --- | --- | --- |
| spectral, no ground | 65.10 | 96.38 |
| + concrete (σ = 10000 kPa·s/m²) | 68.45 (**+3.35**) | 99.00 |
| + grass (σ = 225 kPa·s/m²) | 64.73 (**−0.36**) | 97.89 |

Hard ground is 3.7 dB louder than soft, and grass roughly cancels its own reflection gain against
the interference dip. The flow resistance spans five orders of magnitude, and the answer is
sensitive to it.

Delany–Bazley is poor for grassland. On the 2017 Amedee pole microphones, panam's ground-plane
study found variable porosity with σe ≈ 200 fitted best, with HARMONOISE γT ≈ 3e-5 and 10–15 mm
roughness.

### Terrain at Amedee

Along every track-to-microphone path within 3 km at Amedee, a mean plane departs from the ground
by at most 0.3 m. With the 3DEP grid, in the validation study's configuration (station air,
flush plates, the shipped B407 database for day 286 and `min2_no284` for day 284), with against
without `--terrain`:

| runs | microphone-runs | mean ΔSEL | largest \|ΔSEL\| |
| --- | --- | --- | --- |
| 286264, 286265 (approaches) | 92 | −0.003 dB | 0.026 dB |
| 284153, 284197 (steady) | 94 | −0.006 dB | 0.023 dB |
| all four | 186 | −0.004 dB (rms 0.007) | 0.026 dB |

Terrain does not explain the residuals at Amedee. The 1.2 m pole microphones move more: on
286264 and 284153, up to 0.11 dB with `--observers_on_terrain` and 0.19 dB with the surveyed z.
Their height above each plane follows the decimeter-scale relief and the grid's error at their
feet. For a sloped site, see [Sensitivity studies](#sensitivity-studies).

### LAmax, TA and EPNL against the 2017 measurements

**LAmax reads low.** Over the ten sets of the [error budget](#an-error-budget), with straight rays, the
mean LAFmax error is −0.15 to −1.93 dB on nine and +0.17 on the tenth (Sweetwater), where the mean SEL
error is +0.22 to +1.05 dB on eight and negative on two (the R44 approaches, −0.32, and Salton Sea,
−0.67). Two causes are known:

- **The prediction does not fluctuate.** About its own smooth curve near the maximum the measured
  0.1 s level scatters by 0.7–2.1 dB, the predicted by 0.25–0.34, and a fast maximum takes the
  highest of the fluctuations. Smoothing both over about 1 s removes most of the bias:

  | 456 mic-runs of 32 runs | LAFmax bias | both over about 1 s |
  | --- | --- | --- |
  | B407, calm | −0.13 dB | +0.22 dB |
  | B407, windy | −0.45 | +0.43 |
  | AS350 | −0.90 | −0.05 |
  | R66 | −0.98 | +0.04 |
  | Be206L3 | −2.19 | −0.76 |

- **The blend of spheres flattens the peak**
  ([Source options](#source-options-blend-and-load-factor-law)).

No constant is added for it: the gap runs from nothing to 2 dB between sets.

**LAmax.** On the four detail runs (`station_plate` on 286270 and 286277, `stratified_plate` on
284205 and 284211, 188 microphones):

| In-tool LAFmax minus | Median, per run | 5th to 95th percentile | Largest difference |
| --- | --- | --- | --- |
| an independent evaluation of the same definition from `--band_history`'s reception times | — | — | 2e-6 dB (the file's printed digits) |
| the validation study's procedure without its 0.1 s blocks (emission time, 0.02 s) | −0.003 to −0.005 dB | −0.043 to +0.015 dB | 0.075 dB |
| the validation study's LAFmax (energy-averaged into 0.1 s blocks, then F) | +0.03 to +0.06 dB | −0.008 to +0.32 dB | 0.55 dB |

The last row is the 0.1 s blocking, which the study applies to put the prediction on the measured
frames' footing. Blocking the same reception-time signal into 0.1 s blocks moves it by +0.05 to
+0.07 dB at the median, while the clock alone (reception against emission time, both blocked)
moves it by −0.002 to +0.015. Within 0.05 dB of the blocked LAFmax are 44–74% of microphones per
run; within 0.08 dB of the unblocked procedure, all of them. Over every microphone-run of the
study's cases, the in-tool LAFmax is +0.033 to +0.046 dB from the blocked value at the median per
case (5th to 95th percentile −0.018 to +0.203 dB, 0.71 dB at worst, 53–62% within 0.05 dB).
Scored against the measurements the two differ by 0.02 dB rms or less. For scoring against
measured 0.1 s frames, keep the blocking; the in-tool value is the meter's reading of the
continuous prediction.

**Time weightings compared.** On the four detail runs, the instantaneous maximum of the 0.02 s
history is +0.72 to +0.93 dB above LAFmax at the median (95th percentiles +1.1 to +3.8 dB).
Against the study's LAFmax on the calm day it sits +0.95 dB high at the median (95th percentile
+2.29 dB). LAFmax is +0.52 to +0.92 dB above LASmax and +0.09 to +0.16 dB above the running 0.5 s
Leq, at the median.

**Time above and C-SEL.** On the detail runs, with instantaneous levels, TA65 is 11–36 s and TA75
4–10 s at the median microphone. C-SEL is 8.8–9.5 dB above the A-weighted SEL at the median
microphone, and on run 286270 40% of the C-weighted energy (median microphone) lies below 50 Hz,
so the default 20 Hz lower band limit leaves out a database's 10–16 Hz bands.

**EPNL.** On the four detail runs, over the microphones whose SEL passes the study's gates,
predicted EPNL against EPNL of the measured 0.5 s frames, both masked. The measured frames stop at
5 kHz, so for a like-for-like comparison the predicted frames' 6.3, 8 and 10 kHz bands were
replaced by the 5 kHz level less 5, 10 and 15 dB (a roll-off that triggers no tone correction).
Predicted minus measured, dB, with the full 24-band `--epnl_file` value beside it:

| day, model | mic-runs | EPNL median | EPNL rms | PNLTM median | PNLTM rms | `--epnl_file` EPNL median, rms |
| --- | --- | --- | --- | --- | --- | --- |
| 286 calm, `station_plate` | 88 | −0.33 | 1.22 | −0.89 | 2.00 | −0.23, 1.21 |
| 286 calm, `stratified_plate` | 88 | −0.09 | 1.26 | −0.75 | 1.96 | +0.01, 1.28 |
| 284 windy, `station_plate` | 87 | −0.22 | 2.70 | −0.85 | 3.07 | −0.11, 2.70 |
| 284 windy, `stratified_plate` | 87 | −0.88 | 1.90 | −1.36 | 2.91 | −0.78, 1.91 |

- **Without masking** (panam's procedure on both sides) the EPNL median / rms read −0.25 / 1.23,
  +0.02 / 1.33, −0.22 / 2.85 and −0.80 / 1.87. That reproduces an independent computation from
  per-state band histories framed by the states' reception times (1.24 and 1.88 dB rms for the
  calm `station_plate` and windy `stratified_plate` rows), so the two framings agree.
- **Masking** leaves the measured EPNL where it was (0.01 dB rms). Unmasked, the full 24-band
  predicted EPNL read 0.04–0.19 dB (median; 0.24–0.41 rms) above the 5 kHz-limited one; masked
  it reads the same (0.00–0.01 median, 0.11–0.21 rms), so the excess was inaudible tones.
- **About half the PNLTM bias is the tone correction:** the measured spectra carry a median
  1.2–1.3 dB of it at PNLTM, against 0.8–0.9 dB predicted, consistent with the blend of spheres
  and grid cells smoothing the tones. EPNL, whose duration correction integrates every record,
  is biased less.
- **Masking on predicted spectra.** On the S-76D demo track over a 100 m grid (961 observers,
  B407), the 10 kHz band's median level at PNLTM is −194 dB, and a near-silent database band
  reaches −1000 dB. Unmasked, 615 of the 961 observers took their PNLTM tone correction from a
  band below its noy threshold (10 kHz rises over 8 kHz for 81 of them), and EPNL read a median
  1.0 dB (up to 5.4 dB) high. Masking moved the PNLTM tone correction's median from 2.25 to
  1.20 dB and the count of 3 dB or more from 427 to 13, lowered EPNL by a median 1.0 dB, and
  raised it at one observer, by 0.2 dB.
- **The frames.** Rebuilt independently from a `--band_history` run's files, the frames agree
  with `--band_frames` to 6e-5 dB, and panam's EPNL on them with `--epnl_file` to 5e-8 dB.

### Day-night window choice

Integrating each operation over its whole history instead of its own 10 dB-down window: on the
four detail runs the whole history is +0.29 to +0.56 dB above the window at the median per
operation, and up to +1.4 dB at a single microphone. For a day-night level meant to sit beside an
AAM or NORAH2 contour, use `--full_history`; to match a measured SEL's convention, leave it off.

### A loudspeaker among buildings: NLR Drone DigiCity

Knepper, Admiraal and Lammers (ERF 2025 paper 518) measured a B&K OmniPower 4296 on a 2 m tripod
in NLR's mock city of 24 shipping containers on a concrete slab, at microphones 1.2 m up. They
compared it with NLR's CNOSSOS-EU ray model at four microphones. Their model agrees at the three the
source reaches directly and by reflection (2, 8 and 10), and is 10–15 dB low at microphone 7,
behind the central bar of containers, which the source reaches only by diffraction. The data here
are the paper's: the layout read off its plan figure (heights from its photographs) and the spectra
digitized from its plots. The comparison is therefore not blind, and the geometry is a
reconstruction.

The source's level at 1 m is calibrated per band on microphones 2, 8 and 10 with
`niceops_point_field` (walls absorbing 0.05, the floor rigid, the default ray orders, chosen before
any comparison). The three agree on it to 2.5 dB on average. Microphone 7, 160 Hz to 5 kHz,
predicted minus measured:

| Model | Mean | Rms | Range |
| --- | --- | --- | --- |
| `niceops_point_field` | −4.1 dB | 5.2 dB | −10.5 to +1.2 dB |
| NLR's CNOSSOS-EU model (as published) | −12.9 dB | 13.3 dB | −19.9 to −7.3 dB |

Below 1 kHz the prediction is within 3.7 dB in every band. It is 8.1–10.5 dB short
at 1.25–1.6 kHz and 5 kHz. Most of what reaches microphone 7 is diffracted once at a vertical
corner after one or two reflections off a stack's wall: the strongest ray, a third of the energy
with its floor partner, reflects off that wall and diffracts at the south-east stack's corner, and
the next at the bar's own end. Without that wall's stack microphone 7 drops by 8–22 dB. Double diffraction over the bar or around its end is 8–15 dB weaker,
and the cascade gives the same result here as the shared-face form. Walls rigid or absorbing 0.1, a
floor absorbing 0.1, the source 0.2 m higher, or calibration on fewer microphones each move the
mean by 0.4 dB at most. Allowing only one reflection either side of an edge loses 1.8 dB, and three
gain nothing. Over 60 reconstructions with the figure's scale within 3% and every container group
and microphone within 0.28 m, the mean ranges from −5.2 to −3.0 dB (10–90%).

The shortfall at 1–2 kHz is larger than that spread. The corrugated walls scatter: with the
corrugation's own s(f), computed from its profile and not fitted, the error comes to −2.4 dB mean,
3.0 rms, and the 1.25 kHz and 5 kHz bands to within 3 dB
([Scattering walls (point source)](#scattering-walls-point-source)). A run takes the same field with
`--facade_scattering_spectrum`. The source is not omnidirectional above about 500 Hz and is
calibrated in other directions, which has not been measured here.

### Operational checks

`niceops_procedure --flight_check`'s power build-up ([THEORY §12](THEORY.md#12-operational-checks-of-a-procedure)),
run with the Robinson flight manuals' rotor geometry and the type certificates' power ratings, against
the manuals' autorotation figures (gross weight assumed at its maximum, since the manuals do not state
it, so these bracket the model rather than pin it):

| Point (90 % rotor speed, as the manuals give it) | Model / published, constant blade drag (0.008) | Blade drag from loading (as run) |
| --- | --- | --- |
| R44, minimum rate of descent, 55 kt | 0.79 | 0.87 |
| R44, glide ratio at 55 kt | 1.28 | 1.16 |
| R44, best glide ratio, 90 kt | 1.48 | 1.36 |
| R66, minimum rate of descent, 60 kt | 0.86 | 0.93 |
| R66, glide ratio at 60 kt | 1.19 | 1.10 |
| R66, best glide ratio, 90 kt | 1.26 | 1.17 |

The model's autorotation is too gentle at every speed: it is short of the manuals' sink by about
10 kW (0.08 of hover power) at the minimum-descent speed on the R44, and by about three times that at
90 kt, a shortfall that grows roughly as V³ (nonuniform inflow, compressibility, the fuselage's real
drag polar). The blades' loading closes about a third of it: at 90 % rotor speed they work at a
higher C<sub>T</sub>/σ, and so at a higher section drag. A trimmed blade-element model with stall adds
no more in a descent than in level flight (about 4 kW on the R44 at 80 kt): the inboard sections that
stall in a descent's upflow dissipate little. The manuals' figures are rounded ("about") and their
weight is not stated, so these bracket the model rather than pin it. Climbs and approaches under power
read at 74–99 % and under 70 % of takeoff power over the 2017 test runs, and no run comes within 1.5
times the vortex-ring boundary.

**Replayed through the check.** The 2017 runs' card segments (1658 runs over seven types, track glitches
left out), written as tracks and checked at each run's weight, air density and measured wind:

| | Constant blade drag | Blade drag from loading (as run) | Constant, drag doubled (a test, not adopted) |
| --- | --- | --- | --- |
| Closest approach to the vortex-ring boundary | 1.56 times it | 1.56 times it | 1.56 times it |
| Runs whose negative power would overspeed the rotor | 83 (5 %) | 72 (4.3 %) | 11 (0.7 %) |
| Lowest engine power, fraction of hover power | -0.24 | -0.26 | -0.22 |

The vortex-ring refusal refuses no flown run. The overspeed check would have refused 72, all with the
rotor in fact inside its limits, so the power estimate reads low by up to a quarter of hover power, at
63-95 kt (median 78 kt) in descents and mild decelerations, where parasite power dominates. Steady
descents also pitch 0.5-1.4 degrees further nose-down than the level-flight drag fit predicts, for every
type, which that fit's model (the path angle cancelling out of the attitude) does not allow: the fit
leaves out a pitching moment that depends on the airframe's angle of attack, and so misreads drag.
Fitted with that moment the drag areas move by -12 to +25 %, so the drag is not what is missing. Nor is
the fuselage's crossflow drag, f + S<sub>x</sub> sin² α<sub>f</sub>, the one airframe term that grows in a
descent: fitted to the same attitudes it explains less than the moment on all six 2017 types, and asks
for crossflow areas of 4-16 m², more than the airframes' planforms. Vertical air motion of 1 m/s is
about 0.09 of hover power on the R44, and the runs that read most negative are the ones most likely
flown in sinking air, so part of the gap may not be the model's. An overspeed is warned of, not
refused.

**How far past it the flown runs go**, as the route search's overspeed margin m<sub>Ω</sub>
([THEORY §12.2](THEORY.md#122-margins-for-a-route-search); 0 at the limit, negative past it), over the
same 1658 runs in their measured wind: 72 below 0; the 1st, 2nd and 5th percentiles -3.13, -1.08 and
0.38; the least -11.9 (EC130B4, a steep descent). By type, the share below 0 and the least margin: R44
10 of 221 (-3.3), R66 8 of 220 (-2.4), B206L3 21 of 208 (-7.3), B407 8 of 219 (-1.4), EC130B4 17 of 262
(-11.9), AS350B3 8 of 230 (-3.5), S-76D none of 298 (least +0.27). In calm air the counts are nearly the
same (71); in the 10 kt tailwind 102 go below 0. The runs below 0 are descents (D cards, 36) and
decelerating approaches (A cards, 35).

## Sensitivity studies

**Terrain slope.** A 1–3° slope along the path changes the grazing angle by the slope. Through
the plate table and the B407 spectrum, that is about 1 dB at 5° peak elevation and 0.3–0.7 dB at
10° for flush plates, and tenths of a dB at 1.2 m. These come from a standalone model of the
plate and pole at the changed elevation, not from a NICEOPS run (a positive slope raises the
elevation over the plane):

| peak elevation | plate, slope −3° / −1° / +1° / +3° | 1.2 m pole, 500 m, the same slopes |
| --- | --- | --- |
| 5° | −5.0 / −1.05 / +0.77 / +1.83 dB | −0.52 / +0.16 / 0.00 / +0.23 dB |
| 7.5° | −2.1 / −0.53 / +0.42 / +1.06 | −0.11 / −0.12 / +0.15 / +0.56 |
| 10° | −1.2 / −0.32 / +0.27 / +0.69 | −0.49 / −0.20 / +0.23 / +0.50 |
| 20° | −0.29 / −0.09 / +0.08 / +0.21 | −0.43 / −0.04 / −0.03 / +0.04 |

**A stratified against a homogeneous atmosphere.** On the S-76D demo track with the B407
database, `atmospheres/isa.csv` moves 90% of the footprint by −0.10 to −0.005 dB (mean
−0.04 dB, extremes −0.57 and +1.11 dB) against a homogeneous run at ISA sea-level conditions.

## Validation required before replacing a source database

Keep complete runs out of training. Score the held-out measurements by source height, speed,
emission angle, range, frequency and microphone installation, alongside per-band SEL and total
exposure. Report coverage, per-run variation and clustered uncertainty: pooled energy means can
hide opposing errors. Repeat SNR-gate sensitivity checks. A propagation improvement on frames
selected by the old model's own shadows must also pass the other geometry regimes. A
range-dependent source fit would confound descent state drift with path loss.

## Known limitations

- **Elevated ducts whose returning rays turn just above the ground.** Ray theory misses both the
  tunneled field and the skip zone ([Micro-shadows and skip zones](#micro-shadows-and-skip-zones)).
  The opt-in Airy corrections recover part of it below 800 Hz, and none of it above.
- **Arrivals at caustics.** Two close arrivals within one pair of launch samples can still be
  missed, mostly under a strong inversion ("Arrivals missed at caustics" in
  [Refraction models against the PE](#refraction-models-against-the-pe)).
- **A profile whose lowest level stands above the ground**, such as one starting at a 46 ft
  LIDAR gate, keeps a constant floor that thick (14 m), which the calm-floor cap follows for
  kilometers. Give a profile a level at the ground.
- **The shadow boundary law** is several dB rms off the PE at the shadow edge, and no smooth law
  found does better ([Shadow-transition calibration](#shadow-transition-calibration)).
- **`--shadow_model resolved`** over-reaches in strong winds with a 1.2 m receiver, and fails the
  windy day's do-no-harm gate.
- **Stability classes** (`--stability`) are unvalidated, and the station wind's unit and height
  for `--wind` are a reading of the data report, not a measurement.
- **The PE's still-air deep shadow** (40–80 dB down) is not physical, and deep in shadows neither
  ray model is right: the floor holds them 25–35 dB above it.
- **LAmax** reads about 1 dB low on average, by nothing to 2 dB
  ([LAmax, TA and EPNL](#lamax-ta-and-epnl-against-the-2017-measurements)).
- **The source does not change with the air's density or temperature**
  ([Scaling the source with the air's density](#scaling-the-source-with-the-airs-density)).
- **Turbulent scattering** fitted to pole and board pairs is ten times what the SEL supports.
- **EPNL** is compared only to 5 kHz, where the measured frames stop, with no pseudo-tone
  exclusion; predicted spectra carry less tone correction than measured.
- **Terrain** is a plane fitted over the whole path, screened only with `--terrain_screening`.
  Behind the one measured hill `cnossos` is right to a few decibels below about 200 Hz and too
  deep above it, by more than 30 dB at 1–2 kHz; `kirchhoff` is within 4.5 dB to 500 Hz and 7–9 dB
  too deep at 1–2 kHz ([Terrain screening](#terrain-screening)).
- **Ground classes** treat each microphone's ground as a uniform half-space. At grazing a
  built-up patch measured like ground of about 1000–2000 kPa·s/m², not concrete, and the ground
  next to the microphone and along the path decides ([Ground classes](#ground-classes)).
- **The nose.** No shipped database records a heading-filed azimuth, and a WGS84 track's
  heading has to be given as a column.
- **A point source among buildings**
  ([A point source among buildings](#a-point-source-among-buildings)):
  - It diffracts at three edges at most, except over roofs, where chains take up to eight.
  - With both ends above a step's tilted line, double diffraction is the cascade, and the level
    steps by up to 6.4 dB where a microphone crosses the line unless `--tilted_step_split` is
    given.
  - Above the row profile's fade, a row's cascades step 3-5 dB across the roofs' plane at
    6.3-10 kHz, and touching steps that are not dips step there at every frequency.
  - Blocks thinner than a wavelength or so are 2-6 dB low below 500 Hz.
  - By UTD, an edge's end, where its transition meets a face's plane through the vertex, is up to
    3.7 dB off the edge-source integral, no better than with the edge unending.
- **Pitched roofs** ([Pitched roofs](#pitched-roofs)):
  - A slope reflects together with walls, and a level roof or a slope reflects at one bare end of
    a twice-diffracted ray, but not with walls on that ray, nor on rays diffracted three times or
    more.
  - An end exactly in a slope's extended plane admits rays grazing along it that exist nowhere
    else, up to 6 dB off the field 1 µm away.
  - Over a roof of nearly flat wedges whose pairs share the faces the ray runs along (a
    mansard's), the cascade is 3-4 dB rms off the exact field.
  - The FDTD's staircase makes it no reference for a sloped roof at cells of 1.5 mm or
    coarser at EDGE's scale.
- **Source coverage.** At low elevation most aircraft are over-predicted ([approach
  scores](#shipped-databases-approach-scores-per-aircraft)). Every 2017 hover but the AS350's is
  [corrected by measured hovers](#the-databases-hovers), but between the measured rings, and below
  the higher one where it was heard only at 18–30° (B407, Be206L3, EC130), it is an extrapolation.
  The AS350's and S-76D's hovers are synthesized and unchecked.
