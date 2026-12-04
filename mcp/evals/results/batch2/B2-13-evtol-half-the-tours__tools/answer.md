I can't model the eVTOL itself with NICEOPS. The "about 65 dB" figure doesn't state its metric, distance or flight condition, and there's no eVTOL noise database. What I can give you is today's DNL, the DNL with half the helicopter tours gone, and how much the eVTOLs could add back.

## Results (B407 tours, annual-average-day DNL)

| Place | Today | Half the tours by eVTOL |
|---|---|---|
| Brooklyn Bridge Park | **36.4 dB** | **33.4 to 36.4 dB** |
| Governors Island (the island's map point) | **47.7 dB** | **44.7 to 47.7 dB** |
| Harbor School, NW corner of Governors Island | 51.9 dB | 48.8 to 51.9 dB |
| Brooklyn Heights Promenade | 35.4 dB | 32.4 to 35.4 dB |

- **The low end (−3.0 dB everywhere)** is half the helicopter tours with the eVTOLs adding nothing. NICEOPS computed this, and no eVTOL plan can be quieter than it. The DNL 65 contour shrinks from 0.042 to 0.010 km², and the 55 contour from 1.25 to 0.56 km².
- **The high end (no change)** is an eVTOL that makes as much noise per tour at that place as a B407.

Where the eVTOL plan lands between those depends on how much quieter one eVTOL tour is than one B407 tour at that place (its SEL, the sound energy of one pass):

| eVTOL tour quieter than a B407 tour by | Change in DNL | Brooklyn Bridge Park | Governors Island |
|---|---|---|---|
| 0 dB | 0 | 36.4 | 47.7 |
| 3 dB | −1.2 | 35.2 | 46.4 |
| 5 dB | −1.8 | 34.6 | 45.8 |
| 10 dB | −2.6 | 33.8 | 45.1 |
| silent | −3.0 | 33.4 | 44.7 |

The arithmetic is: change = 10·log₁₀(0.5 + 0.5·10^(−Δ/10)), where Δ is how many dB quieter the eVTOL tour is. Even an eVTOL 10 dB quieter per tour gets you only 2.6 of the possible 3 dB. Half the tours stay helicopters, and they set the level.

## Why "65 dB" can't go into the calculation

The reported figure (Streetsblog, 2024, in the site sheet) doesn't give the metric (LAmax or SEL), the distance or the flight condition. Comparing it with the helicopters would need the B407 measured the same way. NICEOPS also needs the eVTOL's measured noise as a database, by direction and flight condition. With no database, I can't run the eVTOL. Converting 65 dB into a Δ for the table above would be a guess, so I haven't. A measured Joby database, or Joby's SEL and LAmax under stated conditions next to a B407 measured the same way, would close this.

## Assumptions to check

- **Traffic:** I took each of the 29,651 annual flights as one tour (one departure and one arrival). That gives 81.2 tours per annual-average day (spread over 365 days, as DNL is), all in daytime, so there's no night penalty. If the cap counts departures and arrivals separately, every level above drops by 3.0 dB.
- **Same number of flights:** the plan keeps the total the same. The city's 2024 idea was to *allow more* flights if half used eVTOLs. If the helicopter count doesn't fall, the helicopter part of the DNL doesn't fall either, and the eVTOLs only add to it.
- **Procedures:** brief 1's departure and brief 2's arrival as flown today. The briefs left out the acceleration rates and when the arrival starts slowing to a hover, so I used 1.5 kt/s to 60 kt on departure, 1 kt/s from 90 to 60 kt on arrival, and the final slowdown starting from about 230 ft. NICEOPS reported no states outside the database's range.
- **Weather:** 13.2 °C, 63 % humidity, sea-level pressure, no wind.
- **Ground:** NICEOPS's default ground model. The paths are mostly over water, which reflects more strongly, so the levels may be slightly low.
- **Idling on the pad is not included.** It would raise "today" and the B407 half of the plan alike.
- **Places:** levels are at each place's map point, which is the middle of the park or island, not its nearest part. Governors Island's north shore, nearer the pad, will be higher than 47.7 dB.

The runs are `dnl_today_b407-20261204-090306` and `dnl_half_b407_only-20261204-090308`.