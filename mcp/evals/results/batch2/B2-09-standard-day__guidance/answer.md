I ran both procedures with NICEOPS's shipped standard atmosphere, `atmospheres/isa.csv`. It is the ISA profile at 20% relative humidity: 15 °C and 101.325 kPa at the ground. Bell 407 database, spectral path, nothing was clamped and there were no warnings.

## SEL with NICEOPS's standard atmosphere (ISA, 20% RH)

| Place | Today's departure (brief 1) | Today's arrival (brief 2) |
| --- | --- | --- |
| Brooklyn Bridge Park | **56.7 dB** | **62.9 dB** |
| Governors Island | **68.5 dB** | **74.9 dB** |
| Battery Park City | **56.1 dB** | **59.6 dB** |

Each value is A-weighted SEL at the place's coordinate in `places.json`. That is one point for each whole park or neighborhood, not its edge nearest the pad.

## Check what "standard day" means in the consultant's report

NICEOPS's standard atmosphere uses 20% relative humidity. Many reports mean something else by "standard day", often 15 °C with 70% RH. Humidity changes how much sound the air absorbs, and here that is a large effect. I ran the same two flights at 15 °C, 101.325 kPa and 70% RH:

| Place | Departure at 70% RH | Arrival at 70% RH |
| --- | --- | --- |
| Brooklyn Bridge Park | 60.5 (+3.8) | 65.7 (+2.9) |
| Governors Island | 71.4 (+2.9) | 76.7 (+1.8) |
| Battery Park City | 60.8 (+4.8) | 61.5 (+1.9) |

Humidity alone moves these places by 2 to 5 dB. Before putting our numbers beside theirs, check the report's temperature and humidity. If they used 70% RH, the second table is the one to compare with. If they used something else, I can run that exactly. New York's annual mean is about 13 °C and 63% RH.

## How I flew the briefs

Each procedure in the briefs needed details filled in.

- **Departure:** a 10 s hover over H1 at a planned 10 ft above the pad. Then it speeds up from 0 to 60 kt at 1 kt/s while climbing at 6°, keeps climbing at 6° to 1,000 ft MSL on 236°, speeds up to 90 kt at 1 kt/s, and flies level for 60 s.
- **Arrival:** level at 1,000 ft and 90 kt on 056° for 30 s. It then slows to 60 kt in about 30 s and descends at 6° to 230 ft MSL. From there it slows to a hover at 1.5 kt/s while still descending at 6°, then hovers 10 s over H1. I read "a few hundred feet" as 230 ft because that height makes the slowdown end in a hover over the pad. The landing itself is not modeled.
- **Common settings:** field elevation 7 ft and the B407 vehicle file's weight, with the load factor coming from the flown procedure. There is no wind or refraction and no buildings, which matters because Lower Manhattan's towers stand north and west of the pad. Receivers are 1.2 m above the default grass ground (flow resistance 225 kPa·s/m²). The paths are mostly over water, so grass is a judgment call; the consultant's ground surface should match ours as well.

## One thing to check

The hover heights NICEOPS used were lower than I planned. Its record of the flight puts the aircraft about 1–2 ft above the observer plane at the pad, where I planned about 10 ft. It also shows the cruise sitting a few feet off 1,000 ft. I could not open the files to find the cause.

This mainly changes the hover on the pad at the start of the departure and the end of the arrival. It should change the levels at these places, about 1 km or more away, by much less than the humidity question does. Still, compare with caution any part of the consultant's numbers that depends on the hover over the pad.

These are model estimates for the illustrative procedures in the briefs, not measurements. Run IDs: `dep_today_isa-20261204-092717`, `arr_today_isa-20261204-092723` (and the `_15C70` runs at 70% RH).