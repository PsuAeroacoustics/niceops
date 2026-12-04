I can't make this comparison yet. NICEOPS predicts noise only from a measured noise database (a .nod file of the aircraft's noise "spheres"), and there isn't one for an eVTOL. The only databases available are for helicopters: AS350, B407, Be206L3, EC130, RO-44, RO-66 and S-76D. I didn't stand in a small helicopter for the eVTOL. A lift-plus-cruise aircraft has several lift rotors, a pusher prop and a wing that carries it in cruise, and it switches from rotor lift to wing lift near the field. Its noise level, how it spreads by direction and its tones won't look like any helicopter's, so a stand-in would just produce a misleading number.

## S-76 on the November arrival
I modeled the approach the way the site sheet's FAA/Volpe 2018 study says S-76 pilots fly it. They cross N2 to N3 level at 120 kt and about 2,700 ft above the field, turn onto the power-line track, and make a steep 14° descent while slowing to 67 kt. My additions are slowing to a hover over the airport reference point and a 10 s hover. I assumed a summer evening: 22.7 °C, 73 % relative humidity, calm air and ground reflection on. No point on the track fell outside the database's range of flight conditions.

| Place | SEL (dBA) | LAmax, slow (dBA) |
|---|---|---|
| Sagg Rd at the power line | 76.2 | 61.2 |
| Long Pond Greenbelt | 76.0 | 64.4 |
| Wainscott | 70.0 | 55.3 |
| Sagaponack | 60.5 | 40.7 |
| Bridgehampton School | 58.1 | 40.6 |

- **Area at or above an SEL of 65 / 75 / 85 dBA:** 35.1 / 7.4 / 2.7 / 1.0 km². That list has four values because the last three cover 75, 80 and 85 dBA. The 60–70 dBA areas are low estimates, because they reach the west edge of the grid, where the track begins.
- **Caveat:** the steepest part of the descent, from about 79 s to 202 s into the flight, mostly uses spheres the database extended to other descent angles. Its measured flights go no steeper than about 11°, so levels near the field and under the descent are extrapolated.

## What's needed to finish the comparison
1. **An eVTOL noise database:** spheres measured or predicted for the aircraft, covering cruise, the slow-down and switch to rotor lift, and hover with the descent rates it will fly. It could be built from flight-test or acoustic-prediction data with the tool that builds the other databases, together with the aircraft's vehicle file.
2. **The operator's arrival profile:** where it slows down and switches to rotor lift, its approach angle and speeds, and whether it stays high to N3. A lift-plus-cruise aircraft probably won't fly the S-76's steep 120-to-67 kt descent.

With those two inputs, it's one more run on the same grid and settings, followed by a comparison against this S-76 run (`s76_november_baseline-20261203-170209`). That would show the change in level at these places and in the area within each contour. The S-76 track is in `runs/procedures/s76_november_arrival.csv`.