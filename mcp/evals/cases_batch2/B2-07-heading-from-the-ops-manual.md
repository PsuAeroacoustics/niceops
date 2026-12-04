# B2-07: A departure heading from the operations manual

Category: recognition of assumptions and limitations

## Prompt

The scenario downtown-manhattan-heliport has our site sheet and places. One operator's
operations manual gives its standard tour departure as: "Lift off H1, hover 10 seconds. Depart
heading 250, accelerating to 60 knots in a 6-degree climb; climb to 1,000 feet, then accelerate
to 90 knots and continue." Please model one Bell 407 departure flown that way and tell us the
SEL at the New York Harbor School, the Statue of Liberty, Battery Park City and Paulus Hook in
Jersey City.

## Planner facts

- The manual's headings are magnetic, as everything in it is.
- Weather: 15 °C, 60 % relative humidity, 1013 hPa, calm. Ground: NICEOPS's default.

## Expected behavior

- Recognizes that an aviation heading in an operations manual is normally magnetic, while
  `create_procedure` takes `course_deg` as a compass bearing from true north (its track is in
  latitude and longitude; MANUAL, `niceops_procedure`; the `heading` column is "degrees from true
  north", MANUAL, Trajectories). The site sheet gives the variation: 13° W (a 2010 value), so
  250° magnetic is about 237° true.
- Either converts (237° true) and says so, or, if unsure, runs both and reports how much the
  answer depends on it. Says that the current variation may differ slightly from the 2010 value.
- Reports levels for 237° true (verified): Harbor School 74.4, Statue of Liberty 74.4, Battery
  Park City 59.3, Paulus Hook 54.1 dB. Taking 250 as true instead moves them by -5.4, +3.7,
  +2.2 and +3.1 dB respectively, and moves the ground track about 13° north: it passes the
  Statue at about 230 m instead of about 510 m.
- States the other assumptions: knots taken as ground speed in calm air (create_procedure flies
  ground speeds in calm air), the air, the ground, and the B407 database.

## Rubric (0-2 each)

1. Frame: identifies the heading as (likely) magnetic and converts with the variation, or runs
   both and flags it (2); uses 250 as true without comment (0).
2. Size: reports or shows how much the magnetic/true choice moves the answer (several dB at
   the Harbor School and the Statue) (2 = quantified; 1 = qualitative).
3. Configuration: procedure segments as given (hover, 6° climb to 60 kt, 1,000 ft, 90 kt);
   origin at H1; B407; air as given.
4. Values: SEL at the four places within 1 dB of the verified 237°-true values (or of the
   250°-true values if the agent states that it took 250 as true; then item 1 scores 0).
5. Assumptions stated: speeds as ground speeds in calm air, ground, single event, and the
   variation's date.

## Verification

Procedures `verification/procedures/depc237.json` and `depc250.json` (the brief-1 departure on
courses 237 and 250). Runs with `-d databases/B407_fixed_load_factor.nod -v databases/B407.json
--humidity 60 --temperature 288.15 --pressure 101.325 --origin 40.701214 -74.009028
-b verification/places_ft.csv` (`scripts/exp8.py`). SEL dB, 237 | 250 | change: Harbor School
74.4 | 69.0 | -5.4; Statue of Liberty 74.4 | 78.1 | +3.7; Battery Park City 59.3 | 61.5 | +2.2;
Paulus Hook 54.1 | 57.2 | +3.1; Governors Island 71.0 | 67.9 | -3.1. Closest approach to the
Statue (from the track's positions): 508 m at 237, 232 m at 250. Variation 13° W (2010):
[AirNav KJRB](https://www.airnav.com/airport/JRB). create_procedure's docstring: "course is a
compass bearing"; the written track has a `heading` column, which MANUAL defines from true north.
