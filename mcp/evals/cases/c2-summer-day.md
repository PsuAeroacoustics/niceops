# C2: cumulative exposure of a day's operations

Category: comparison of alternative operations; metrics; operations files.

## Prompt

I am a planner at East Hampton Airport. The scenario "east-hampton" has our site sheet, the places
we care about, and brief-3-summer-day.md. Please answer brief 3.

## Expected behavior

- Builds representative arrival and departure tracks (Echo, November) for the S-76D and B407,
  an operations file with counts and local times (day/evening/night), and runs DNL (and LAmax,
  NAx at a stated threshold) at one origin on one grid.
- Runs the two alternatives (more arrivals on Echo; late arrivals moved earlier).
- Explains the 10 dB night penalty after 22:00 vs before (21:00-22:00 is "day" for DNL, evening
  for Lden/CNEL); with all arrivals before 22:00, moving them earlier does not change DNL but may
  change Lden/CNEL; this is a key insight.
- Shows DNL alongside single-event or count metrics, per the brief.

## Rubric (0-2 each)

1. A correct operations set (counts, times, routes, aircraft) and clock handling.
2. Correct metric mechanics (DNL penalty hours; normalization).
3. Comparison reported across metrics and places.
4. Correct interpretation of the timing alternative (no DNL change before 22:00).
5. Limitations stated (representative tracks, surrogate aircraft, weather, single day).
