I could only run half of this. **The EC130 departure didn't run, so there are no EC130 numbers.** The B407 numbers for today's departure are below.

## Why the EC130 run didn't happen

NICEOPS needs a vehicle file for every run. There is no EC130 vehicle file in `databases/` (only AW139, B205, B407 and S-76D). The EC130 database doesn't carry one either: NICEOPS said it "records no vehicle at its root".

- **Using the B407's vehicle file:** NICEOPS refused it. The EC130 database was built at a rotor tip speed of 214.884 m/s and the B407 file gives 230.7 m/s, 7.4% off. With the wrong file, the run would look up the wrong recorded flight conditions. NICEOPS offers `--accept_vehicle_mismatch` to run anyway, but that would give numbers that look like EC130 results and aren't, so I didn't use it.
- **Writing an EC130 vehicle file:** the MCP server's `write_input_file` only accepts atmosphere, observers, operations and track files. The latest prototype commit (0ae3273) says it added a vehicle input kind, but the running server doesn't have it. Either the server is out of date or the change didn't land.

**To fix it,** add `databases/EC130.json` (or the missing vehicle input kind) and I'll rerun the same track with nothing else changed. The database lists the EC130 values the file should hold:
- main rotor radius 5.345 m
- tip speed 214.884 m/s
- weight 19,123 N
- fixed load factor 1.0

## B407, today's departure (brief 1)

Run `b407-dep-today-20261204-090134`. The aircraft stayed inside the B407 database's recorded flight conditions the whole way (0 of 1,066 states clamped).

| Place | SEL, B407 (dBA) | EC130 |
| --- | --- | --- |
| Brooklyn Bridge Park | 59.7 | not run |
| Governors Island (island's center point) | 71.4 | not run |
| New York Harbor School | 74.9 | not run |
| Statue of Liberty | 73.6 | not run |

Each place is one map point (the Wikipedia point for parks and islands), so these aren't the loudest spots on each site.

## Assumptions to check

- **Track:** 10 s hover at 10 ft above the pad (17 ft above sea level). Then a 6° climb on 236° true while accelerating to 60 kt at **1.5 kt/s**; the brief gives no rate for this, so I picked it. Then a 6° climb to 1,000 ft, 60→90 kt at 1 kt/s, and 60 s level, about 6.8 km in all. The 236° course passes south-east of the Statue rather than over it.
- **Air:** 13.2 °C, 63% relative humidity, 101.325 kPa, from the site sheet's annual means. I set the pressure myself because the B407 vehicle file's default is 86.1 kPa, which is high-altitude air.
- **Ground:** NICEOPS's default grass ground, with observers at sea level and 1.2 m up. Most of these paths cross water, which reflects more, so the absolute levels are probably a little low. The B407–EC130 difference should depend little on this.
- **Hover near the pad:** the B407 database includes a correction based on measured hovers; the EC130 database records none. Once the EC130 runs, part of any difference at Brooklyn Bridge Park and the Harbor School may come from that rather than from the aircraft.

The track (`runs/procedures/jrb-dep-today.csv`) and these settings are fixed, so the EC130 run will be a like-for-like comparison.