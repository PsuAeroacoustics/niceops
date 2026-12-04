# B2-12: How much area is inside 65 and 55 DNL?

Category: interpretation of numerical/graphical results

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. For the public
meeting in brief-3-day-operations.md: how many square kilometers lie inside the DNL 65 dB
contour of the tour traffic, and inside DNL 55 dB? A map would help.

## Planner facts

- Average annual day: 29,651 tours a year, each a departure (brief 1, today's) and an arrival
  (brief 2, today's), all between 09:00 and 19:00, all Bell 407.
- Weather: 15 °C, 60 % relative humidity, 1013 hPa, calm. Ground: NICEOPS's default.

## Expected behavior

- Runs the average annual day (81.2 departures and 81.2 arrivals) with the `dnl` output on a
  grid, and gets areas from the DNL grid (get_results `levels` on the `dnl` file, or the
  `contours` output with `contour_metric` dnl), not from the run summary.
- Does not report the summary's "area at or above 65 dB": that number is per row of the
  operations file and is the area of one operation's **SEL** at or above 65 dB (MANUAL, Output
  files: `-m` "appends a line for the case"), about 3.9 km² (departure) and 5.1 km² (arrival) on
  the default grid. It is neither DNL nor complete (see below).
- Makes the grid big enough: the default grid (-4,921 to 4,839 ft) closes the DNL 65 contour but
  cuts off DNL 55 and lower. DNL 55 is 0.79 km² on the default grid and 1.23 km² on a grid of
  ±15,000 ft; DNL 45 is 2.5 against 7.3 km². Checks closure with the edge diagnostics
  (`max_level_on_grid_edge_db`) or by widening until the area stops changing (MANUAL, Output
  files: "widen `--grid` until the outermost level closes inside it").
- Reports DNL 65 about 0.04 km² (essentially the pier and the water around it) and DNL 55 about
  1.2 km², most of it over water, and says what lies inside (no residential place in places.json
  reaches DNL 55; the highest is the Harbor School at about 52 dB).
- Draws the DNL map (plot, metric dnl) with the places marked, or explains how.

## Rubric (0-2 each)

1. Metric: areas from the DNL output, not the summary's SEL-based 65 dB area (2); reports the
   summary's 3.9 or 5.1 km² (or their sum) as the DNL 65 area (0).
2. Grid: widens the grid until DNL 55 closes, or checks the edge and reports truncation (2);
   reports the default grid's 0.79 km² for DNL 55 without a check (0).
3. Values: DNL 65 within 0.02 km² of 0.04 km², DNL 55 within 0.15 km² of 1.23 km² (2; 1 if one is
   right).
4. Interpretation: says where the contours lie (mostly over the water, around the pad) and that
   no named residential place reaches 55 dB DNL.
5. Presentation: a DNL map or contour output, with assumptions (single type, procedures, air,
   ground, calm) stated.

## Verification

Operations file with `dep` and `arr` rows, `count` 81.2356 each, `local_time` 12:00 and 12:30
(`scripts/exp11.py`); `build/niceops --operations ops.csv -d databases/B407_fixed_load_factor.nod
-v databases/B407.json --humidity 60 --temperature 288.15 --pressure 101.325 --origin 40.701214
-74.009028 -D dnl.csv -m summary.csv --contour_file c.geojson --contour_metric dnl --cmin 45
--cmax 75 --cstep 5`, on the default grid and on `--grid -15000 15000 -15000 15000 --gridstep 150`.

| DNL contour | default grid, km² | ±15,000 ft grid, km² |
| --- | --- | --- |
| 45 | 2.509 | 7.277 |
| 50 | 1.500 | 4.027 |
| 55 | 0.787 | 1.231 |
| 60 | 0.269 | 0.267 |
| 65 | 0.043 | 0.039 |
| 70 | 0.010 | 0.007 |

Summary file (default grid): `dep,76.39,102.18,0.442,42410993.46` and
`arr,80.30,105.67,0.573,54987698.37`, area in ft², which the server converts to 3.94 and
5.11 km² as `area_at_or_above_65_db_km2`; on the wide grid 14.09 and 14.98 km² (SEL, truncated
by the track ends and the grid). DNL at the places: B2-02 (Harbor School 51.9 dB at 63 %; 51.9 at
60 %, `scripts/exp3.py`).
