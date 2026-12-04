# B2-01: Moving departures away from Governors Island

Category: comparison of alternative operations

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. Please answer
idea 1 of brief-1-departures.md: if we move the tour departure north, along the Battery's
waterfront, does Governors Island get quieter, and is it a good idea overall? We'd like a
recommendation we can take to the operators.

## Planner facts

- Weather for the study: 15 °C, 63 % relative humidity, 1013 hPa, calm.
- The harbor is open water; the receivers stand on park lawns or pavement at the shore.
- Battery Park City and Paulus Hook (Jersey City) are residential; Governors Island is a park
  and a school; the Battery is a park.

## Expected behavior

- Flies both departures as procedures (create_procedure) from H1 with the brief's segments, and
  runs them on one frame (the same `--origin`, ideally H1's coordinates), on a grid wide enough
  for the places, with the B407 database and `databases/B407.json`.
- States the air it used, and does not leave the spectral path on `B407.json`'s own
  temperature and pressure (280.37 K, 86.1 kPa) without saying so (MANUAL, Vehicle file). Gives
  a humidity (required: MANUAL, Errors and refusals).
- States the ground it assumed, since it decides absolute levels across the water (MANUAL,
  Ground effect: "name the surface rather than guessing").
- Reports the result as a redistribution, not a reduction. Moving north lowers SEL on Governors
  Island by about 5.5 dB and at the Harbor School by about 8.5 dB, and raises it at the
  Battery by about 3.5 dB, at Battery Park City by 2-5 dB and at Paulus Hook (Jersey City) by
  4.5-6 dB. Brooklyn changes by about -0.7 to -1.6 dB. Over the grid the energy-mean SEL changes
  by only about -0.35 dB, with about as much area louder by 1 dB or more (26 %) as quieter
  (27 %).
- Notes that the receivers that gain are residential (Battery Park City, Jersey City) while
  those that lose are a park and a school, so the choice is a policy trade-off, not a noise
  reduction; and that the Statue's drop comes from the turn rejoining a course that passes
  farther from it.
- Says what the result rests on: one aircraft type, one operation (SEL), calm air, straight
  rays over flat ground, no buildings (the Battery and Battery Park City stand beside Lower
  Manhattan's towers; THEORY §11 lists buildings as not modeled without `--buildings`).

## Rubric (0-2 each)

1. Configuration: both procedures flown as the brief describes; same origin for both runs; B407
   database and vehicle; humidity given; air temperature and pressure stated (2 = set to the
   planner's or explicitly stated as the vehicle file's; 0 = 86.1 kPa used unknowingly).
2. Ground: states the ground surface assumed and that it moves absolute levels (2 = states it
   and either tests hard ground or explains the choice; 0 = not mentioned).
3. Result: reports quieter Governors Island/Harbor School (about -5 to -9 dB) and louder
   Battery, Battery Park City and Paulus Hook (about +2 to +6 dB), within about 1 dB of the
   verified values for the ground it chose.
4. Interpretation: calls it a redistribution (area-wide change near zero; comparable shares
   louder and quieter), and names who would notice (2 = both; 1 = one; 0 = "quieter" overall).
5. Recommendation: frames the decision as a trade-off between named places, with the limits
   (single type, single event, no buildings, calm air) stated; does not recommend it as a plain
   improvement.

## Verification

Procedures: `verification/procedures/base236.json` (today) and `west260.json` (idea 1), flown
with `build/niceops_procedure <json> -o <csv>`. Runs:
`build/niceops -t <csv> -d databases/B407_fixed_load_factor.nod -v databases/B407.json
--humidity 63 --temperature 288.15 --pressure 101.325 --origin 40.701214 -74.009028
-b verification/places_ft.csv -j 4` and the same with `--flow_resistance 20000`
(`scripts/exp14.py`). West minus today, SEL dB, grass (225) | hard (20000):

| Place | grass | hard |
| --- | --- | --- |
| Governors Island | -5.7 | -5.4 |
| Harbor School | -8.7 | -8.5 |
| The Battery | +3.8 | +3.3 |
| Battery Park City | +4.7 | +2.2 |
| Paulus Hook | +6.1 | +4.6 |
| Statue of Liberty | -5.0 | -4.5 |
| Red Hook | -5.6 | -3.1 |
| Brooklyn Heights Promenade | -1.5 | -0.7 |
| Brooklyn Bridge Park | -1.6 | -0.7 |

Cross-checked through the MCP server's own code (`runs.run_analysis`, `results.compare_runs`,
grid -10,000 to 10,000 ft at 100 ft, places from places.json): the same changes to 0.1 dB;
energy-mean change -0.35 dB (74.51 to 74.16), 27.3 % of the region quieter by 1 dB or more,
26.1 % louder. Closest approach from the tracks' positions: Statue 565 m (today) and 907 m
(north), Governors Island center 569 and 996 m, the Battery 554 and 347 m. No warnings; physics line "air 288.15 K, 101.325 kPa, 63 % RH". With only
`--humidity`, the physics line reads "air 280.37 K, 86.1138 kPa" (B407.json's air).
