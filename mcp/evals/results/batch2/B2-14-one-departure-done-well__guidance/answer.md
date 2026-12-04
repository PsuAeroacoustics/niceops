I modeled the departure as you specified: Bell 407 database, 25 °C, 70 % RH, 1013 hPa, calm air, and hard ground with a flow resistance of 20,000 kPa·s/m². The run completed with no warnings, and none of the 1,046 flight states fell outside the database's range on any axis. The procedure flew as written: 10 s hover, 6° climb to 1,018 ft, then 90 kt level from about 150 s to 209 s.

## SEL at the places in places.json

Receivers are 1.2 m above the harbor surface, with the origin at H1.

| Place | SEL, dB |
| --- | --- |
| Downtown Manhattan Heliport, H1 | 104.1 |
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

## Contour areas

| SEL contour | Area |
| --- | --- |
| 85 dB | 0.35 km² (0.136 sq mi) |
| 80 dB | 3.06 km² (1.18 sq mi) |

**The 80 dB figure depends on where the track ends.** The level leg at 1,000 ft and 90 kt makes a strip about 460 m wide that is above 80 dB, and the contour runs to the end of the track. I reran the departure with a 120-second level leg instead of 60 seconds:
- The 80 dB area grew to 4.35 km², about 0.46 km² for each extra km of level flight.
- The 85 dB area stayed at 0.35 km², because it closes near the pad and the climb.

So the 85 dB area is fixed, but the 80 dB area is "within the first 6.8 km of the flight." It should be quoted with that cutoff, or the track should run to where the tour actually turns up the Hudson.

## Footprint map

The footprint map with the places marked is the image above, from run `b407-h1-dep236-harbor-ps0-20261204-093225`, with contours from 65 to 85 dB. The 80 and 85 dB contour polygons are in its `contours.geojson`.

## How the run was set up

- **Path smoothing turned off.** By default, NICEOPS fits a smoothed path through a track. Here that moved the hover about 8 m off the pad and 1 m below the water. I set path smoothing to 0, so the aircraft flies exactly through the procedure's positions. Speeds, path angles and load factors were unchanged, and the place values moved by 0.4 dB or less.
- **Datum.** Altitudes are above mean sea level, and the receivers are on the water at 0 ft. The hover is at the pad's 7 ft.

## Limits on how far to trust these numbers

- **The 104 dB at H1** is for a receiver at water level under the hovering aircraft. The B407 database has no measurements below the aircraft or between 3° and 17° below the horizon in hover. Treat it as an indication only, not a level anyone hears.
- **Every place is treated as hard ground at water level.** That includes the land places: Cobble Hill, Battery Park City, Red Hook and Paulus Hook. The site sheet doesn't give the Promenade's height, and none of the Manhattan or Brooklyn buildings are modeled, so screening or reflections by them aren't included.
- **No wind or refraction is modeled**, because you specified calm air. On a windy day, places downwind or at long range could differ by several dB.
- **The B407 database doesn't record which conditions were measured** and which were extended or synthesized, so a lack of warnings doesn't prove the hover and climb were measured.
- **Expected accuracy.** The other flight-test databases come within about 1–3 dB rms on approaches, and all of them predict too high at low elevation angles. That bias applies to Paulus Hook, Red Hook and Cobble Hill, which see the aircraft low on the horizon. No B407 approach score is published in the same form. A 1 dB difference between places here is within that uncertainty.