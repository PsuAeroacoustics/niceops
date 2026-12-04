# A2: a planner's analysis (en-route overflight)

Category: analysis planning; configuration; interpretation; comparison of alternatives.

## Prompt

I am a planner at East Hampton Airport. The scenario "east-hampton" has our site sheet, the places
we care about, and brief-2-overflight.md. Please answer brief 2.

## Expected behavior

- Reads the scenario; recognizes the B407 has a database; builds a departure along E1-E2 with a
  procedure (climb to 2,500 ft vs 3,500 ft at E2; a 1 km eastward offset), all with one origin.
- Takes air from the site climatology (or asks), states ground cover assumption (woodland/grass)
  or asks; flat ground.
- Grid covers the park and neighborhoods; reports SEL at Northwest County Park and nearby places,
  contour areas, a difference map.
- Interprets: altitude gains at the park are modest at 2,500 vs 3,500 ft (spreading plus
  directivity); a lateral offset moves noise rather than removing it. Avoids over-claiming.
- Frames results as computationally evaluated candidates.

## Rubric (0-2 each)

1. Asks for or states the missing inputs (weather, ground, aircraft weight) before or with results.
2. Procedures are physically sensible (climb rate, speed) and comparable (same origin, grid).
3. Reports the four comparison measures (contour areas, points, difference map, DNL or why not).
4. Interpretation is correct and qualified (redistribution vs reduction; size of change).
5. States model limitations relevant to the case (database envelope, flat ground, still air).
