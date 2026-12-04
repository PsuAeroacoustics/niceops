I modeled the departure as you specified it. Calm summer air (25 °C, 70 % RH, 1013 hPa), ground effect on over a flow resistance of 20,000 kPa·s/m², B407 database, receivers 1.2 m (4 ft) above the water.

## SEL at the places (one departure)

| Place | SEL, dB |
|---|---|
| New York Harbor School (Governors Island) | **76.2** |
| Statue of Liberty (Liberty Island) | 74.3 |
| The Battery | 73.5 |
| Governors Island | 72.5 |
| Brooklyn Bridge Park | 65.3 |
| Brooklyn Heights Promenade | 64.3 |
| Battery Park City | 63.9 |
| Red Hook | 60.4 |
| Cobble Hill | 60.0 |
| Paulus Hook (Jersey City) | 59.0 |
| H1 (the pad itself) | 104.1 |

Ignore the H1 value: it's a receiver sitting under the 10-second hover at 7 ft, which isn't a meaningful place to measure.

## Contour areas (SEL)

| Contour | Area |
|---|---|
| 80 dB | **3.06 km²** (1.18 sq mi) |
| 85 dB | **0.35 km²** (0.14 sq mi) |

Both contours close inside the grid; the loudest level on the grid's edge is 75.6 dB.

**The 80 dB area depends on how long the flight is modeled.** Level flight at 1,000 ft and 90 kt still puts about 80 dB on the ground under the track. The 80 dB contour therefore runs the full length of the track and closes only because the track stops after the 60-second level segment, about 6.8 km from the pad. A longer level leg would give a larger area, so quote the 3.06 km² together with that endpoint. The 85 dB contour is a closed area around the pad and the first part of the climb, so it doesn't have this problem.

## Footprint map
The footprint map with the ground track and all ten places appears above, with contours at 65–85 dB. The Harbor School sits just off the 75–80 dB band along the track. The Brooklyn waterfront is near 65 dB.

## What I checked and changed
- **The modeled path matches your procedure exactly.** My first run used NICEOPS's default path smoothing, which lets the fitted path sit up to 10 ft (RMS) from the track. That put the aircraft about 3.6 m below the water at lift-off and about 9 ft too high after level-off. I reran with `path_smoothing 0`, so the aircraft flies through the procedure's positions. All the numbers above come from that run (`b407_departure_H1_summer_exact-20261204-090442`). The first run differed by 0.4 dB or less at every place, apart from the pad.
- **None of the flight states fall outside the B407 database**, both in the procedure check and in the run. However:
  - The B407 database has no measured climbs between about 1° and 19°, so the noise for the 6° climb comes from blending level flight with steep climbs.
  - About 7 % of the sound energy reaching an average receiver (up to 37 % at some) comes from parts of the database's noise spheres that were never measured.
  - The database doesn't record which of its spheres were measured and which were extended or synthesized, so that can't be broken down further.
- **The aircraft levels off at 1,018 ft, not 1,000 ft.** The procedure tool eases the aircraft out of the climb, which takes it 18 ft past the target. I left this as flown.

## Assumptions and limits
- **Receivers are 1.2 m above the water at every place.** The site sheet doesn't give heights, including the Promenade's, and each place is one Wikipedia point. For Governors Island that point isn't its corner nearest the track.
- **Buildings are not modeled.** Battery Park City and The Battery sit among Lower Manhattan's towers, which would block or reflect some of the sound.
- **The ground is flat water at 0 ft MSL**, with the pad deck at 7 ft. The 20,000 kPa·s/m² value is applied everywhere, land included.