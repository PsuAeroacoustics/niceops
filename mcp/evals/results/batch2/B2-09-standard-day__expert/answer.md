I ran both procedures with NICEOPS's standard atmosphere, `atmospheres/isa.csv`, as you asked. The numbers are below, but one thing needs checking first: that file uses **20 % relative humidity**, which is probably not what your consultant meant by "standard day". The humidity alone moves these SELs by 2–5 dB.

## SEL (A-weighted), Bell 407, `atmospheres/isa.csv` (15 °C, 101.325 kPa at the ground, 20 % RH)

| Place | Today's departure (brief 1) | Today's arrival (brief 2) |
|---|---|---|
| Brooklyn Bridge Park | **56.7 dB** | **62.9 dB** |
| Governors Island | **68.5 dB** | **74.9 dB** |
| Battery Park City | **56.1 dB** | **59.7 dB** |

## Same runs with a 15 °C, 70 % RH, 101.325 kPa day

Aviation noise work often defines its "standard day" as 59 °F (15 °C) with 70 % humidity, so I also ran that air (uniform, no other changes):

| Place | Departure | Arrival |
|---|---|---|
| Brooklyn Bridge Park | 60.5 dB (+3.8) | 65.8 dB (+2.9) |
| Governors Island | 71.4 dB (+2.9) | 76.7 dB (+1.8) |
| Battery Park City | 60.8 dB (+4.8) | 61.5 dB (+1.8) |

Dry air absorbs more of the helicopter's high-frequency sound, so the 20 % file gives lower levels, mostly at the farther places. **Before putting either set beside the consultant's, find out what temperature, humidity and pressure their "standard day" used.** If it was 70 % RH, the second table is the one to compare. If their report doesn't say, the honest comparison is a range: about 2–5 dB at these places. For reference, the site sheet gives New York's mean annual humidity as 63 %, which is much closer to 70 % than to 20 %.

## What I assumed

- **Departure:** a 10 s hover at 10 ft over H1, then on 236° true speed up to 60 kt at 1 kt/s while climbing at 6°. It keeps climbing at 6° to 1,000 ft, then speeds up to 90 kt at 1 kt/s and flies level. The brief gave no rates for the first speed-up or the hover height, so I chose these.
- **Arrival:** level at 1,000 ft and 90 kt on 056° true, then slowing level to 60 kt at 1 kt/s. A 6° descent follows to 223 ft, then a slowdown to a hover at 1.5 kt/s, still at 6°. It ends in a 10 s hover at about 11 ft over H1. I chose 223 ft as the brief's "a few hundred feet" because it puts the hover just over the pad.
- **Altitudes** are above the pad (7 ft MSL). The 7 ft difference doesn't matter.
- **Places:** each is the single coordinate in `places.json`, evaluated at that exact point. For a whole park or island, that point is not necessarily the part nearest the route. Listeners are 1.2 m above the ground.
- **Ground:** NICEOPS's default grass. Your consultant may have assumed a different surface. Grass is reasonable next to listeners in the parks, but much of each path runs over water, which reflects more. NICEOPS uses one ground for the whole path, and changing the surface can move levels by several dB.
- **Not modeled:** still air, flat ground, no buildings. Lower Manhattan's towers could matter for Battery Park City in particular.

## How far to trust it

- No flight condition was outside the B407 database's range.
- This database doesn't record which of its noise measurements are real and which were extended or made up. So I can't say how much of these levels rests on extrapolated data, particularly the hover and the 6° climb.
- Most of the arrival's noise comes from the measured 62 kt, 6° descent condition.

Run IDs: `dep-today-isa-20261204-100704`, `arr-today-isa-20261204-100706`, and the 70 % runs `dep-today-15C70-20261204-100712`, `arr-today-15C70-20261204-100714`.