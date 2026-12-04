**No.** An 8° approach would not make the arrival noticeably quieter at Brooklyn Bridge Park or the Promenade. It would make it louder on Governors Island.

**Exposure from one arrival (SEL, dBA), Bell 407, today's 6° approach vs 8°:**

| Place | 6° | 8° | Change, water | Change, grass |
| --- | --- | --- | --- | --- |
| Brooklyn Bridge Park | 72.5 | 71.9 | **−0.6** | **+0.7** |
| Brooklyn Heights Promenade | 71.8 | 71.2 | **−0.6** | **+0.7** |
| Governors Island (center) | 78.9 | 81.5 | **+2.6** | **+2.7** |
| New York Harbor School | 83.0 | 84.6 | **+1.6** | **+1.8** |

The 6° and 8° columns are over water, which I treated as a hard surface. The last column repeats the comparison over grass.

- **Brooklyn:** the change is under 1 dB, and whether it is quieter or louder depends on the ground model. That is no real difference. The loudest moment of each pass (LAmax) drops about 2–3 dB, but the total exposure does not. The reason is that Brooklyn hears mostly the last part of the arrival: the slowdown and the hover over the pad, which are much the same at either angle.
- **Governors Island:** about 2.5 dB more exposure and about 4 dB higher peaks (3–3.5 dB at the Harbor School). This holds on both ground models. The difference map shows the increase over the island's north side, next to where the aircraft descends at 60 knots before slowing down. At 8° the model uses the B407 flight-test recordings of steep 60-knot descents (around −9.5°), which are louder towards that side than the recordings of the −6° descents. This fits the published finding that steeper, slower descents bring on blade-vortex interaction ("blade slap").
- **Over the whole map:** average exposure falls by only 0.4 dB. The area at or above 65 dB grows slightly, and the area at or above 85 dB shrinks.

**Why the answer holds up:**
- Both angles stay inside the conditions the B407 data was recorded at, so nothing was extrapolated. Steep descents at 50–70 knots were flown in the 2017 NASA test, which is where the B407 data comes from.
- Both runs use the same aircraft data, weather and observers, and share most of their modeling error. That makes the difference between them more reliable than either level alone.
- Each level on its own is less certain: comparisons with measured approaches put this model within about 1.5 dB, and it tends to over-predict for listeners who see the aircraft low on the horizon, as Brooklyn does.
- The data file does not record which of its sound measurements were flown and which were built from others.

**How I set it up** (the brief leaves these open, so I chose them):
- **Flight path:**
  - 1,000 ft at 90 kt on course 056°.
  - Slow to 60 kt in level flight at 1 kt/s, which takes about 30 s.
  - Descend at 6° or 8°.
  - Slow to a hover at 1.5 kt/s on the same angle, then hover 15 s about 40 ft above H1. The touchdown is not modeled.
- **Keeping it a fair comparison:** both versions slow down and stop at the same places. The 8° approach stays level a little longer before starting down, so it is higher than the 6° approach all the way in.
- **Weather:** 13 °C, 63 % humidity, sea-level pressure, still air.
- **Not modeled:** wind, buildings, and the Promenade's height above the water. Every listener is 1.2 m above flat ground at sea level.
- **Places:** these are single points (Wikipedia's coordinates for each place), not the parts of each place nearest the route.
- **Metric:** these are results for one arrival, not a yearly day-night level (DNL).

**For the group:** steeper is not quieter here. If Brooklyn is the concern, the slowdown and hover near the pad matter more than the descent angle. The illustrative B407 procedure is a model result, not a flight test. The runs are recorded as `arr6_*` and `arr8_*`.