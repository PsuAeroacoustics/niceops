I ran the departure as specified: B407 database, 25 °C, 70 % RH, 101.325 kPa, calm air with no refraction, ground effect on with 20,000 kPa·s/m² flow resistance, receivers 1.2 m above the water. No flight state fell outside the database's range and there were no warnings.

The 85 dB area is solid. **The 80 dB area depends on where your procedure stops:** the 80 dB contour never closes beyond the climb, so it runs to the end of the 60 s level segment.

## SEL at each place (one departure)

| Place | SEL, dB |
|---|---|
| H1 (pad) | 104.1 |
| New York Harbor School (Governors Island) | 76.2 |
| Statue of Liberty (Liberty Island) | 74.3 |
| The Battery | 73.5 |
| Governors Island | 72.5 |
| Brooklyn Bridge Park | 65.3 |
| Brooklyn Heights Promenade | 64.3 |
| Battery Park City | 63.9 |
| Red Hook | 60.4 |
| Cobble Hill | 60.0 |
| Paulus Hook (Jersey City) | 59.0 |

Each place is the single coordinate in `places.json`, not the part of the place nearest the track.

## Areas inside the SEL contours

| Contour | Area |
|---|---|
| 85 dB | **0.351 km²** (0.136 sq mi) |
| 80 dB | **3.06 km²** (1.18 sq mi) for the procedure as given |

- **85 dB:** this contour closes around the hover, the acceleration and the early climb. It didn't change when I lengthened the level segment.
- **80 dB:** at 1,000 ft and 90 kt the level segment stays above 80 dB beneath it all the way. With a 180 s level segment instead of 60 s, the 80 dB area grew to 5.63 km², about 0.46 km² per extra km flown. Treat 3.06 km² as "within the first 6.8 km of the departure", not as a closed contour. To compare it with your consultant's figure, use the same track length they used.
- Both contours close well inside the grid. The highest level on the grid's edge was 68.6 dB.

## Footprint map

The map is above, with the ground track in cyan and every place marked. Contours are drawn at 60–85 dB in 5 dB steps; the 65 and 70 dB contours run off the plot's edge. The labels for Brooklyn Bridge Park and the Promenade overlap because the two points are about 300 ft apart. The contour polygons are in `runs/b407-h1-departure-236-exact-20261204-091854/contours.geojson` (WGS84).

## Choices and assumptions to check

- **Flown exactly:** NICEOPS by default lets its fitted path sit up to 10 ft from the track. In that run the hover sat 4 ft below the water instead of at 7 ft. I reduced that allowance to 0.02 m (`--path_smoothing 0.0656`), so the run follows your track exactly: 7 ft up to 1,018 ft. The places' levels moved by at most 0.35 dB.
- **Leveling off:** the procedure flies past 1,000 ft to 1,018 ft while it levels off. The load factor dips to about 0.89 g there, which comes from the procedure tool's default limits, since your JSON gave none.
- **Ground and heights:** I put the observer plane at mean sea level (`--ground_elevation 0`), so H1 is 7 ft above the water. Everything is one flat, hard surface at water level: the pier, Lower Manhattan, Brooklyn Heights. Buildings and the Promenade's own height (not in the site sheet) are not modeled. Expect the Battery, Battery Park City and the Brooklyn places to be the least reliable.
- **Data quality:** the B407 database doesn't record which of its spheres were measured, so how much of the 6° climb rests on extended data can't be reported. On average 6.7 % of an observer's energy came from directions the database didn't measure (37 % at most). A 6° climb lies between the database's level-flight and roughly 20°-climb spheres.
- **Flow resistance:** I used 20,000 kPa·s/m² as given. It is already in NICEOPS's unit, so I applied no conversion.

The final run is `b407-h1-departure-236-exact-20261204-091854`. The earlier run with the default smoothing and the longer-level check (`…-long-level-20261204-091923`) are kept for reference.