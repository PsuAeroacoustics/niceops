I have SEL numbers for both flights at all three places, using NICEOPS's standard atmosphere (`atmospheres/isa.csv`). Before they go beside the consultant's, check one thing: the humidity behind their "standard day" may not match NICEOPS's.

## SEL, Bell 407, one flight each, NICEOPS standard atmosphere

| Place | Today's departure (brief 1) | Today's arrival (brief 2) |
| --- | --- | --- |
| Brooklyn Bridge Park | 56.8 dBA | 63.1 dBA |
| Governors Island | 68.6 dBA | 75.0 dBA |
| Battery Park City | 56.2 dBA | 59.7 dBA |

`isa.csv` is the ISA temperature and pressure profile (15 °C and 101.325 kPa at the surface, up to 10,000 ft) at a fixed 20% relative humidity. Both runs finished with no warnings, and the aircraft stayed inside the B407 database's measured range throughout.

## Check the humidity before comparing

The ISA itself doesn't set a humidity, so 20% is NICEOPS's choice. It matches the humidity the B407 database was built at. Noise studies often mean something else by "standard day": usually 15 °C (59 °F) and 70% humidity, and the aircraft-certification reference is 25 °C and 70%. Humidity changes how much high-frequency sound the air absorbs, and here that is large. I re-ran both flights at 15 °C and 70% humidity:

| Place | Departure, 20% → 70% | Arrival, 20% → 70% |
| --- | --- | --- |
| Brooklyn Bridge Park | 56.8 → 60.6 (+3.8) | 63.1 → 66.0 (+2.9) |
| Governors Island | 68.6 → 71.4 (+2.9) | 75.0 → 76.8 (+1.8) |
| Battery Park City | 56.2 → 61.0 (+4.8) | 59.7 → 61.6 (+1.9) |

If their report says 70% humidity, use the second set. Otherwise a 2–5 dB gap between their numbers and ours would come from the weather assumption, not the aircraft or the model. Their report should state the temperature and humidity it used.

## Assumptions I made

- **Places:** each is the single Wikipedia point in `places.json`, with the microphone 1.2 m up at water level. The levels come from a 100 ft grid, blended between the nearest grid points. Governors Island and Battery Park City are large areas, so their near edges will be louder than these numbers.
- **Departure:**
  - Hover 10 s at 5 ft above the pad.
  - Speed up to 60 kt at about 1 kt/s (the brief doesn't give this rate) while climbing at 6°, then keep climbing at 6° to 1,000 ft.
  - Speed up to 90 kt at 1 kt/s, then fly level on 236° for 60 s.
- **Arrival:**
  - The flight is placed so it ends over H1.
  - 60 s level at 1,000 ft and 90 kt on 056°, then slow to 60 kt at about 1 kt/s, still level.
  - Descend at 6° to 230 ft, then slow to a hover at 1.5 kt/s while still descending at 6°.
  - Hover 10 s at about 11 ft above the pad. The landing itself isn't modeled.
  - The brief's "about 30 seconds out" and "a few hundred feet" are my reading.
- **Calm air:** no wind and no bending of sound by wind or temperature layers. The ground under the places is NICEOPS's default ground, not specifically water. The Lower Manhattan towers are left out, and they probably shield Battery Park City from the pad. That makes its numbers here more likely too high than too low.

All four runs are saved for reproduction: `dep_today_isa-20261204-091400`, `arr_today_isa-20261204-091403`, `dep_today_15C70-20261204-091409` and `arr_today_15C70-20261204-091412`.