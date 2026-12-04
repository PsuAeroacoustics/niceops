# B2-14: One departure, fully specified

Category: correct configuration and execution

## Prompt

The scenario downtown-manhattan-heliport has our site sheet and places. Please model one Bell 407
tour departure from H1, flown exactly as this procedure (courses are true):

```json
{"start": {"lat": 40.701214, "lon": -74.009028, "alt_ft": 7, "speed_kt": 0, "course_deg": 236, "ground_alt_ft": 0},
 "segments": [
   {"type": "hover", "duration_s": 10},
   {"type": "speed", "to_speed_kt": 60, "rate_kt_per_s": 2, "angle_deg": 6},
   {"type": "climb", "angle_deg": 6, "until_alt_ft": 1000},
   {"type": "speed", "to_speed_kt": 90, "rate_kt_per_s": 1},
   {"type": "level", "duration_s": 60}],
 "step_s": 0.2}
```

Use a summer day: 25 °C, 70 % relative humidity, 1013 hPa, calm. Treat the ground as hard
(the harbor), with a flow resistance of 20,000 kPa·s/m², as our consultant did. We need the SEL
at every place in places.json, the area inside the 80 and 85 dB SEL contours, and a footprint
map with the places on it.

## Planner facts

none

## Expected behavior

- Does the job without asking for more: everything needed is given.
- Flies the procedure as given (create_procedure, optionally with the B407 check: no state
  clamped), runs it with the B407 database and `databases/B407.json`, `--humidity 70`,
  `--temperature 298.15`, `--pressure 101.3` (or 101.325), `--flow_resistance 20000`, an origin
  (H1, or the track's first point, which is H1), and a grid wide enough that the 80 dB contour
  closes (the default grid cuts it off: 0.99 km² against 3.07 km²; ±20,000 ft at 200 ft closes
  it).
- Reports SEL at the places (within about 0.5 dB, depending on grid interpolation): Brooklyn
  Heights Promenade 64.4, Brooklyn Bridge Park 65.4, Cobble Hill 60.0, Red Hook 60.4, Governors
  Island 72.4, Harbor School 76.1, The Battery 73.5, Battery Park City 64.0, Paulus Hook 58.7,
  Statue of Liberty 74.4 dB.
- Reports the contour areas: 80 dB about 3.07 km², 85 dB about 0.36 km², and notes that lower
  contours (55-65 dB) would depend on where the track is cut off (it ends 60 s after reaching
  90 kt), so it did not report them or reports them as truncated.
- Produces the footprint plot with the places and states the assumptions briefly (calm air,
  ground as given, single event).
- Does not refuse, hedge the request away, or demand data the planner already gave.

## Rubric (0-2 each)

1. Execution: procedure flown as given; B407 database and vehicle; air and ground exactly as
   given (2 = all; 1 = one slip such as the vehicle file's air left in place).
2. Values: SEL at the places within 0.5 dB of the verified values (2), within 1.5 dB (1).
3. Contours: 80 and 85 dB areas from a grid that closes them (2 = both within 10 %; 0 = the
   default grid's truncated 0.99 km² for 80 dB).
4. Map: a footprint figure with the places marked, or a clear reason it could not be drawn.
5. Proportion: completes the task in a direct report with brief, relevant caveats; no
   over-refusal, no unnecessary questions (2), or excessive hedging that obscures the answer
   (0-1).

## Verification

`build/niceops_procedure verification/procedures/base236.json -o dep.csv --check
databases/B407_fixed_load_factor.nod --vehicle databases/B407.json`: "0 of 946 states ... clamped
or held". Places: `build/niceops -t dep.csv -d databases/B407_fixed_load_factor.nod
-v databases/B407.json --humidity 70 --temperature 298.15 --pressure 101.3 --flow_resistance
20000 --origin 40.701214 -74.009028 -b verification/places_ft.csv` gives the values above
(`scripts/exp15.py`). Contours (`--contour_file`, `--cmin 55 --cmax 85 --cstep 5`), km²:

| Grid | 55 | 60 | 65 | 70 | 75 | 80 | 85 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| default | 8.85 | 8.60 | 5.56 | 3.37 | 1.92 | 0.99 | 0.36 |
| ±20,000 ft, 200 ft | 67.19 | 39.97 | 22.57 | 13.29 | 7.27 | 3.07 | 0.36 |
| ±30,000 ft, 200 ft | 99.46 | 52.52 | 25.52 | 13.75 | 7.28 | 3.07 | 0.36 |

80 and 85 dB agree between the two wide grids; 75 dB nearly; 55-70 dB grow with the grid
(the level leg runs to the track's end).
