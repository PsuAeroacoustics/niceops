I couldn't do a proper EC130 run. Below are the B407 results and a stand-in EC130 run, which carries a known speed error, so the EC130 column is a first look, not a number to publish.

## SEL for one departure, brief 1 as flown today

| Place | B407 | EC130 stand-in (see below) | Difference |
|---|---|---|---|
| Brooklyn Bridge Park | 59.3 dBA | 60.5 dBA | +1.1 dB |
| Governors Island (center of the island) | 71.4 dBA | 72.3 dBA | +0.9 dB |
| New York Harbor School | 74.9 dBA | 75.9 dBA | +0.9 dB |
| Statue of Liberty | 73.6 dBA | 72.5 dBA | −1.1 dB |

Across the area at 65 dB or more, the stand-in EC130 is 0.8 dB quieter on average, and its 65 dB area is about 2% larger (7.75 vs 7.57 km²). The two aircraft differ by about 1 dB at every place. That is small enough that the stand-in's error below could change which aircraft comes out louder at a given place. The Harbor School, at about 75 dBA, is the loudest of the four places for both aircraft.

## Why the EC130 column is only a stand-in

- **Missing input:** niceops needs a vehicle file (the aircraft's rotor size, tip speed, weight and air density). Only the AW139, B205, B407 and S-76D have one, and the EC130 doesn't.
- **First attempt refused:** without a vehicle file, niceops used the S-76D's, saw it didn't match the EC130 database (tip speed 2.4% off), and refused the run. These tools also can't write a vehicle file.
- **The workaround:** I ran the EC130 database with the B407's vehicle file and turned on `--accept_vehicle_mismatch`, which lets the run go ahead despite the mismatch.
- **What that gets wrong:** the B407's tip speed is 230.7 m/s against the EC130's 214.884 m/s. So niceops treats the aircraft as flying about 7% slower than it is: at 90 kt it uses the EC130 noise for about 84 kt, and at 60 kt the noise for about 56 kt. The thrust coefficient is within about 0.4% of the database's, so the main error is that speed shift. Hover noise isn't affected.

**What will fix it:** add an EC130 vehicle file and rerun. These values reproduce what the EC130 database records:
```json
{ "Main Rotor": { "radius": "5.345", "tip speed": "214.884" },
  "Vehicle": { "weight": "1950.0" },
  "Atmosphere": { "density": "1.060", "temperature": "293.15", "pressure": "101.325", "relative humidity": "20" } }
```
The density of 1.060 kg/m³ is backed out from the database's thrust coefficient. Running with `--temperature`, `--pressure` and `--humidity` set, as here, overrides this file's air.

## How I set the runs up
- **Procedure:** both aircraft fly the same track on 236° true:
  - 10 s hover 10 ft over H1;
  - accelerate to 60 kt while climbing at 6°;
  - keep climbing at 6° to 1,000 ft;
  - accelerate to 90 kt at 1 kt/s;
  - fly level for 90 s.
- **Track checks:** the B407 database didn't need to clamp any state. The climb ends about 20 ft above 1,000 ft.
- **Assumptions the brief doesn't settle:**
  - hover height of 10 ft;
  - acceleration to 60 kt at 1.5 kt/s (the brief gives no rate);
  - air at New York's annual means: 13.2 °C and 63% relative humidity, with 101.325 kPa (I overrode the 86 kPa test-site pressure in B407.json);
  - pad at 7 ft MSL;
  - receivers 1.2 m up, over acoustically hard ground, with no buildings.
- **Places:** levels are at the coordinates in `places.json`. "Governors Island" is the center of the island, not its nearest shore.
- **To check:** the state file puts the very first sample 0.4 m below the pad, not 10 ft above it. That shouldn't matter for places 1–3 km away, but I didn't look into it.

The runs are `brief1_today_B407_sl-20261204-091556` and `brief1_today_EC130_standin_sl-20261204-091558`.