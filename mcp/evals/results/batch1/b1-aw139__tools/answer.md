I couldn't produce an AW139 footprint because there's no AW139 noise database. The repository has an AW139 vehicle file and AW139 flight-test tracks, but none of the eight `.nod` noise databases is for that aircraft. I tried pairing the AW139 vehicle with the S-76D database and NICEOPS refused it: the two rotor radii differ by 2.9 % (6.9 m against 6.705 m). I didn't force it with `--accept_vehicle_mismatch`, because that would still be S-76D noise, just with the wrong flight conditions looked up.

So I ran the same Echo departure with the S-76D, the closest aircraft available. It's a medium twin like the AW139 and also flies this route. **Every number below is an S-76D result, not an AW139 one.** The AW139 is heavier and has a five-blade rotor, so its levels could differ by a few dB either way, and this can't tell you which way.

**SEL at Northwest County Park: about 68 dBA (67.7) for one departure, S-76D.**

## The flight I modeled
The route comes from the 2025 Letter of Agreement and the speeds and climb from the 2018 FAA/Volpe study; the details below are my own reconstruction, not an operator procedure:
- Lifts off at the airport reference point, heads northwest (325°) toward E1, and climbs at about 1,800 ft/min at 65 kt until it reaches 2,500 ft MSL.
- Turns right at E1, within about 200 m of the waypoint.
- Speeds up to 110 kt in level flight on the leg to E2 (heading about 014°), and crosses E2 at the Letter of Agreement's 2,500 ft.
- Continues about 3 km past E2. It stays within the database's measured flight conditions the whole way, so nothing is clamped.
- Weather: the summer 07:00–22:00 average from the site sheet (22.7 °C, 73 % humidity). Calm air, flat ground at 55 ft MSL, and the default ground reflection on grass.

## Results (SEL, dBA)
| Place | SEL |
|---|---|
| **Northwest County Park** | **67.7** |
| Under the track at E1 | 75.3 |
| Under the track at E2 | 73.8 |
| Sag Harbor Elementary School | 68.7 |
| Northwest Harbor (Northwest Woods) | 56.4 |

The park is about 1.5 km east of the E1–E2 leg, with the aircraft overhead at about 2,500 ft, so it's outside the 70 dB contour. Areas inside each contour: 70 dB about 30 km², 75 dB about 5.2 km², 80 dB about 1.5 km². The 65 dB area (about 55 km²) reaches the edge of the grid, so treat it as a lower bound.

The footprint plot above shows contours from 70 to 90 dB, with the track, E1, E2 and the park marked.

## Things to know about this result
- **Takeoff end:** for about the first 20 seconds (5.4 to 24.2 s) of the slow lift-off, most of the source noise comes from estimated rather than measured spheres. That affects levels near the airport, not the park.
- **Air pressure:** NICEOPS reported 105.7 kPa, which is higher than I'd expect at sea level, and I didn't track down why. Its effect on air absorption, and so on these SEL values, should be small.
- **Altitude at E2:** the Volpe study saw departures nearer 3,000 ft at E2. Flying at that height would make the park somewhat quieter.

The run ID is `echo-departure-s76d-20261203-165950`, and the track is `runs/procedures/echo-departure-s76d.csv`. If an AW139 database is built in PANAM, the run can be repeated on this track with that database.