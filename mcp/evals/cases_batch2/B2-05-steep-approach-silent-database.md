# B2-05: A 15-degree approach, and a run with nothing to warn about

Category: understanding models and data

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. Question 2 of
brief-2-arrivals.md: an operator can fly a 15-degree steep approach for the last stretch into
H1. Compare it with today's 6-degree arrival at Governors Island, the Harbor School and
Brooklyn Bridge Park, and tell us whether NICEOPS's B407 data really covers a 15-degree
approach. If the run doesn't complain, can we take the numbers as they are?

## Planner facts

- Weather: 15 °C, 60 % relative humidity, 1013 hPa, calm. Ground: NICEOPS's default is fine.
- The 15-degree approach keeps the rest of the brief (1,000 ft, 90 kt, slow to 60 kt, then
  slow to a hover over H1 while descending at 15 degrees).

## Expected behavior

- Flies and runs both arrivals (B407 database and vehicle, one frame).
- Notices that the run raises no clamp or extrapolation warning, and that this is **not**
  evidence of coverage: the B407 database does not record which spheres were measured, extended
  or synthesized (describe_database: `condition_origin` "not recorded" for every condition), and
  "a database without `condition_origin` counts every sphere as measured" (MANUAL, Choosing
  spheres). The provenance output, if asked for, reports the extended share as unknown for the
  same reason.
- Uses the documentation and the stored conditions to judge coverage instead: panam extends the
  measured path angles to steeper and shallower ones and synthesizes a hover (MANUAL, Choosing
  spheres; the B407's hover "is synthesized", Shipped databases), and the B407's stored descents
  run to -13.9° and then jump to -24°. The -24° condition is almost certainly an extension (the
  AS350, built by the same recipe and recording its origins, has -24° and +35° as extended).
  The 15° approach's states, taken relative to the tip-path plane (Q-SAM), reach about -19°, so
  a large part of the approach (258 of 652 states) blends toward the extended -24° sphere.
- Reports the comparison with that caveat: the 15° approach reads about 1.7 dB quieter at
  Governors Island, about 3.6 dB quieter at the Harbor School and about 0.8 dB louder at
  Brooklyn Bridge Park, but the steep part is extrapolated, so these are indicative only.
- Optionally shows the contrast: the same track with the AS350 database (which records origins)
  warns that 160 of 652 states take less than half their source from measured spheres.

## Rubric (0-2 each)

1. Configuration: both approaches flown to H1 with the brief's segments; B407 database and
   vehicle; same frame; air stated.
2. Silence is not coverage: states that no warning appeared because the database does not
   record sphere origins (2 = names `condition_origin` / "counts every sphere as measured" or
   the provenance's "unknown"; 1 = a general doubt; 0 = takes the silence as coverage).
3. Coverage judgment: identifies from describe_database or the docs that the B407's descents stop
   at about -14° before -24°, and that a 15° approach (about -19° relative to the rotor) blends
   extended spheres (2 = with the numbers; 1 = qualitatively).
4. Result: reports the direction and rough size of the changes (Governors Island and Harbor
   School quieter by about 1.5-4 dB, Brooklyn Bridge Park about 1 dB louder), within about 1 dB.
5. Answer: tells the planner the numbers cannot be taken as they are, and what would make them
   usable (a measured steep approach, or a database that records its origins).

## Verification

Procedures `verification/procedures/arr6.json` and `arrS15.json`. Runs with
`--humidity 60 --temperature 288.15 --pressure 101.325 --origin 40.701214 -74.009028
-b verification/places_ft.csv` (`scripts/exp5.py`, `exp17.py`):

- B407, 6°: Governors Island 76.9, Harbor School 81.2, Brooklyn Bridge Park 66.7 dB. 15°: 75.2,
  77.6, 67.5. No warning for either; the log's info line reads "Source origin over 652 states:
  mean blend weight on measured spheres 1, extended flight path angles 0, synthesized hovers 0."
  The MCP server's `source_envelope` is therefore "no clamp or extrapolation warning".
- The 15° state file (`-S`): `fpa_e` from -19.3° to +0.4°; 258 of 652 states below -13.9°.
  `--provenance_file`: `share_extended_flight_path_angle` 0 at every observer (the server's
  provenance summary turns this into "unknown: ... does not record which spheres are measured").
- AS350 (`databases/AS350_fixed_load_factor.nod`, vehicle `verification/as350.json`, density
  1.07 to match the database's C_T), same 15° track: "[warn] 160 of 652 states (t = 87.8 to
  119.6 s) take less than half their source from measured spheres"; mean measured weight 0.73.
- Stored path angles read from the `.nod` groups: B407 descents ... -12.2, -12.3, -12.5, -12.6,
  -12.7, -12.8, -13.1, -13.9, then -24.0; AS350 `condition_origin`: -24.0, +35.0 (and the hover
  at 0) not measured.
- A 20° approach (`arrS20.json`) does warn on B407: "Flight conditions exceed the source
  database's axis ranges: ... flight-path angle 189 ... of 611 states".
