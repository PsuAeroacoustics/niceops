# DNL contour areas for the tour traffic (Brief 3)

The tour traffic covers **about 0.05 km² at DNL 65 dB and about 1.3 km² at DNL 55 dB.**

| Contour | Area | Where it lies |
| --- | --- | --- |
| **DNL 65 dB** | **0.048 km²** (0.019 sq mi) | A spot about 120 m across, centered on helipad H1 |
| DNL 60 dB | 0.28 km² (0.11 sq mi) | Around the pad and along the first part of the harbor route |
| **DNL 55 dB** | **1.27 km²** (0.49 sq mi) | A strip about 2.5 km long, heading southwest from the pad toward the Statue of Liberty |

I ran the model twice. The coarse run (150-ft spacing over a wide area) gave 0.046 km² at 65 dB, and a fine run (30-ft spacing) gave 0.048 km², so the 65 dB figure holds steady. For 55 dB I used the coarse run, because its contour closes well inside the mapped area. The fine run's area was too small and cut off part of the 55 dB contour.

**Map:** the plot above shows the DNL from the wide run, with the 45, 55 and 65 dB contour lines, the flight path and the named places. The contour shapes, with their areas, are saved in `runs/tours-dnl-20261204-091707/contours.geojson` (latitude and longitude), ready to load into a GIS.

Almost all of the 55 dB area is over the harbor's water. Nowhere on land in Brooklyn or Lower Manhattan reaches 55 dB:

| Place | DNL |
| --- | --- |
| New York Harbor School (Governors Island) | 51.9 dB |
| Governors Island (center point) | 47.7 dB |
| The Battery | 43.9 dB |
| Brooklyn Bridge Park | 36.6 dB |
| Brooklyn Heights Promenade | 35.5 dB |
| Battery Park City | 33.5 dB |

## How I set it up
- **Traffic:** I read the cap of 29,651 flights a year as 29,651 tours. Each tour is one departure and one arrival, which gives 81.2 tours on an average day of the year (FAA DNL averages over all 365 days). All of them are daytime, so no night penalty applies. I used the Bell 407 database.
- **Flight paths:**
  - **Departure (Brief 1, as flown today):** a 10-second hover over H1, then a 6° climb on a heading of 236° while speeding up to 60 kt, continuing the climb to 1,000 ft, then speeding up to 90 kt.
  - **Arrival (Brief 2, as flown today):** in at 1,000 ft and 90 kt on a heading of 056°, slowing to 60 kt, descending at 6°, slowing to a hover from about 225 ft, and a 10-second hover over H1.
  - All of both flights stays within the conditions the database covers, so nothing was extrapolated.
- **Air:** 13.2 °C, 63 % humidity and sea-level pressure. The vehicle file's default pressure (86 kPa, an inland test site) would have been wrong here, so I replaced it.

## Choices that change the numbers
- **Idling on the pad is not included,** since the brief treats it as a separate question. Several minutes of idling per tour right on the pad would mainly enlarge the 65 dB area. I can model it next.
- **If "flight" means one takeoff or one landing** rather than a whole tour, the traffic halves. Every level would then drop by 3 dB and both contours would shrink: the new 55 dB area would be about today's 58 dB area.
- **Busy days are louder than the annual average.** Spread over the roughly 313 days that tours run (no Sundays), the daily level is about 0.7 dB higher than the FAA's 365-day average.
- **Every tour flies the same line.** I didn't spread flights to either side of the route, and the departure and arrival share one line. Real paths vary, which would make the contours wider and shorter.
- **The ground model is NICEOPS's default with no buildings.** It doesn't represent open water or the reflections and shielding of Lower Manhattan's towers.

Run IDs: `tours-dnl-20261204-091707` (wide area) and `tours-dnl-fine-20261204-091722` (fine detail near the pad). The traffic table is `runs/inputs/tours-annual-avg-day.csv`.