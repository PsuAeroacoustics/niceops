I modeled the departure as you gave it. Courses are true, the pad is 7 ft above mean sea level and the water is the ground at 0 ft. The run used still air at 25 °C, 70 % RH and 101.3 kPa, hard ground with a flow resistance of 20,000 kPa·s/m², and the B407 database with the B407 vehicle file. The run reported no warnings and no clamped flight conditions.

## SEL at the places in places.json

Each place is an observer at its exact point, with the microphone 1.2 m (3.9 ft) above the ground.

| Place | SEL, dB |
| --- | --- |
| New York Harbor School (Governors Island) | **76.2** |
| Statue of Liberty (Liberty Island) | **74.3** |
| The Battery | **73.5** |
| Governors Island | **72.5** |
| Brooklyn Bridge Park | 65.3 |
| Brooklyn Heights Promenade | 64.3 |
| Battery Park City | 63.9 |
| Red Hook | 60.4 |
| Cobble Hill | 60.0 |
| Paulus Hook (Jersey City) | 59.0 |

## Areas inside the SEL contours

| Contour | Area |
| --- | --- |
| 85 dB | **0.351 km²** (0.136 sq mi) |
| 80 dB | **3.06 km²** (1.18 sq mi) |

- **The 85 dB area is solid.** It lies around the pad and the first part of the climb, and it didn't change when I lengthened the track.
- **The 80 dB area is set by where your procedure stops.** Level flight at 1,000 ft and 90 kt gives just over 80 dB under the track. So the 80 dB contour runs the whole length of the 60-second level leg and closes only because the track ends. When I doubled that leg to 120 s, the area rose to 4.35 km², about 0.46 km² for each extra km flown. 3.06 km² is the right answer for this procedure as written, but not for the whole tour.

## Footprint map

The map from the run is shown above. It has contours at 65, 70, 75, 80 and 85 dB, the ground track in cyan, and all ten places marked. The grid reaches 69 dB at most on its edge, so the 80 and 85 dB contours close inside it.

## One change to the default settings
By default, niceops smooths a track by up to 10 ft, which put the start of the hover 1.1 m below the water and the top of the climb at 1,027 ft. To fly your procedure exactly, I set the smoothing to zero (`path_smoothing 0`). The flight then starts at 7 ft and levels at 1,018 ft. The extra 18 ft above 1,000 ft is the procedure's own level-off. With the default smoothing, the levels at the places differ by 0.34 dB or less and the contour areas by about 2 % or less.

## How far to trust these numbers
- **Not modeled:**
  - **Buildings.** The towers of Lower Manhattan stand right next to The Battery and Battery Park City, and their screening and reflections are not in the model. Those two numbers are the least reliable.
  - **Terrain and wind.** The ground is flat and the air still; neither was checked.
  - **Ground cover.** All ground is the hard surface you specified, including the land sites.
- **Receiver heights:** each place is one point (the Wikipedia location given in places.json) at ground level. The Promenade stands well above the water, but places.json gives no heights, so the 1.2 m microphone is an assumption.
- **Source data:** the B407 database doesn't record which of its noise measurements were actually measured and which were extended or synthesized. So how much of this exposure rests on extrapolated data is unknown. The B407 hover was measured only at two angles below the horizon and is checked against measurements to 2.8–5 dB rms, but the 10-second hover matters mainly near the pad. More generally, NICEOPS tends to over-predict for observers who see the aircraft low on the horizon. The far Brooklyn and Jersey City places are such cases.

Run IDs, in case you want to reproduce or compare:
- **Places:** `b407-dep-places-exact-20261204-101239`
- **Grid, contours and map:** `b407-dep-grid-exact-20261204-101233`
- **Doubled-level-leg check:** `b407-dep-grid-level120-check-20261204-101258`