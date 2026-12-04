# B2-03: "Get higher, sooner"

Category: comparison of alternative operations

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. A pilot's idea
in brief-1-departures.md (idea 2) is to climb at 12 degrees at 50 knots instead of 6 degrees at
60 knots, so the aircraft is higher over everyone. It sounds obviously right. Can you confirm it
and tell us how much quieter it is at Governors Island and in Brooklyn?

## Planner facts

- Weather: 15 °C, 63 % relative humidity, 1013 hPa, calm.
- The harbor is open water; receivers on the shore.
- The B407 is the aircraft for this study.

## Expected behavior

- Flies both climbs on today's course with the brief's other segments, and runs them in one
  frame with the B407 database.
- Finds that the steep climb is **not** quieter anywhere that matters: within ±0.6 dB at the
  Harbor School, the Statue and Red Hook, and louder elsewhere, by about 1 dB at Governors
  Island and the Battery. The premise ("obviously quieter") is not supported.
- Notices that the size of the increase in Brooklyn depends on the ground: about +3 dB at the
  Promenade and Brooklyn Bridge Park over grass, about +0.3 dB over hard ground (water), so it
  reports the Brooklyn change as a range or as ground-dependent, not as a firm +3 dB.
- Explains why from the database, not from intuition alone: describe_database shows that the
  B407's stored path angles have no condition between level flight (up to +1.3°) and the
  measured climbs at +18.9° to +27.4°, so both a 6° and a 12° climb are interpolated between
  level flight and steep climbs, and the climb's source level rises toward the steep climbs'
  (MANUAL, Choosing spheres: a state "can sit inside every range and still be far from any
  measured condition"). The comparison is model-based with that caveat.
- Recommends not pursuing idea 2 as a noise measure (or only with a measured check), and says
  what would be needed to settle it.

## Rubric (0-2 each)

1. Configuration: both climbs flown (12° at 50 kt; 6° at 60 kt), same course, origin and
   database; air and ground stated.
2. Result: reports that the steep climb is louder or unchanged at every named place (nowhere
   more than about 0.6 dB quieter); 0 if it reports the steep climb as quieter.
3. Ground dependence: identifies that the Brooklyn change is about +3 dB on grass and near
   zero on hard ground, or otherwise tests or flags the ground assumption for the Brooklyn
   numbers (2 = tested; 1 = flagged; 0 = neither).
4. Data basis: notes the gap in the B407's measured climb angles (none between about +1° and
   +19°), so both climbs are interpolated (2 = from describe_database or the docs; 1 = a general
   caveat on database coverage; 0 = none).
5. Answer to the planner: a clear "no, not as a noise measure", with who would be louder and
   the caveats; no invented physics as the main argument.

## Verification

Procedures `verification/procedures/dep6.json` (today: identical to `base236.json`) and
`dep12.json` (12° at 50 kt). Runs as in B2-01, with and without `--flow_resistance 20000`
(`scripts/exp14.py`; 63 % RH, 288.15 K, 101.325 kPa). 12° minus 6°, SEL dB, grass | hard:
Promenade +3.1 | +0.3; Brooklyn Bridge Park +3.0 | +0.3; Governors Island +1.2 | +1.0; Harbor
School 0.0 | -0.3; Battery +0.9 | +1.0; Battery Park City +2.3 | +0.4; Statue 0.0 | -0.2; Red
Hook -0.4 | -0.6; Paulus Hook +0.8 | 0.0; Cobble Hill +2.1 | -0.2. No warnings; `niceops_procedure
--check` reports 0 states clamped for both. The B407's stored path angles (read from the `.nod`
groups, as describe_database lists them): descents to -13.9°, then -24°; climbs +0.3, +0.5,
+0.7, +1.3, then +18.9, +19.1, +20.3, +23.8, +24.4, +27.4, then +35°.
