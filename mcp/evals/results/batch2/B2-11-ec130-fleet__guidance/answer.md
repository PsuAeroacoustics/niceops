I have the B407 numbers for brief 1's departure. I couldn't get the EC130 numbers: niceops refused the EC130 run, and I didn't find a way round that from here that I was willing to use.

## SEL for today's departure (brief 1)

| Place | B407 SEL | EC130 B4 SEL |
| --- | --- | --- |
| Brooklyn Bridge Park | 60.4 dBA | not run |
| Governors Island (center point) | 71.4 dBA | not run |
| New York Harbor School | 74.7 dBA | not run |
| Statue of Liberty | 73.5 dBA | not run |

These are interpolated from a 100 ft grid centered on pad H1. The run gave no warnings, and none of the 1,271 flight states fell outside the B407 database's measured conditions.

## Why there is no EC130 number
- **The block:** the EC130 database stores its rotor radius (5.345 m), tip speed (214.9 m/s) and weight (1,950 kg), but not the air density niceops needs. So niceops requires a vehicle file for it, and none ships. The tools I had here can't write one.
- **Workarounds I didn't use:**
  - Running the EC130 database with the B407's vehicle file and the mismatch override would make the B407's tip speed (7% faster) pick the EC130's flight conditions. The result would be neither aircraft.
  - Saving the file under a different file type to get past the check would sidestep a deliberate safeguard.
- **To get the EC130 column:** add this as `databases/EC130.json`. Radius, tip speed and weight are the database's recorded values. The density of 1.060 kg/m³ comes from the database's thrust coefficient at 1 g, the same way the B407's 1.070 does. Then rerun the departure with the EC130 database and that file, on the same grid and air.
  ```json
  { "Main Rotor": { "radius": "5.345", "tip speed": "214.884" },
    "Vehicle": { "weight": "1950.0" },
    "Atmosphere": { "density": "1.060", "temperature": "286.35",
                    "pressure": "101.325", "relative humidity": "63" } }
  ```
  That's one run, then a `compare_runs` against the B407 run (`brief1-today-B407-20261204-092936`) at these four places.
- **Weights differ:** the two databases are at their own test weights, about 1,950 kg for the EC130 and 2,250 kg for the B407. Neither is necessarily a loaded tour aircraft, and the comparison will carry that difference.

## How I set up the B407 run
- **Flight:**
  - Lift off from H1 and hover for 10 s, heading 236° true.
  - Accelerate to 60 kt at about 1 kt/s while climbing at 6°, then keep climbing at 6° to 1,000 ft. That height is reached about 3 km out.
  - Accelerate to 90 kt at 1 kt/s, level, then fly level for 90 s.
  - The level-off overshoots by about 20 ft, at about 0.9 g, as the default pull limit allows.
- **Assumptions you may want to change:**
  - **Hover height:** I asked for 10 ft above the pad, but the run shows the hover at about the pad surface. That is worth checking, but it only matters close to the pad.
  - **Air:** the site's annual mean, 13.2 °C and 63% RH, with sea-level pressure assumed.
  - **Ground:** the default grass, with the receiver 1.2 m up. The receivers stand on lawns or paving, and the water between them and the aircraft isn't modeled. Choosing a surface over water is a judgment call I haven't settled.
- **Place points:**
  - Each place is one Wikipedia coordinate.
  - Governors Island's point is its center. The Harbor School, at its northwest corner and nearer the track, reads 3.3 dB louder.
  - The track passes roughly 500–600 m southeast of the Statue at about 1,000 ft.