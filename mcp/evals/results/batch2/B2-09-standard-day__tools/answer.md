I've worked out the SEL at the three places for one pass of today's departure and today's arrival. Both were flown as Bell 407 procedures and run with NICEOPS's standard atmosphere, `atmospheres/isa.csv`.

## SEL, one pass (dBA)

| Place | Today's departure (brief 1) | Today's arrival (brief 2) |
| --- | --- | --- |
| Brooklyn Bridge Park | **56.9** | **63.0** |
| Governors Island | **68.6** | **75.0** |
| Battery Park City | **56.2** | **59.7** |

NICEOPS raised no warnings, and no flight state fell outside the B407 database's range.

## Check the consultant's humidity first

NICEOPS's standard atmosphere is 15 °C, 101.325 kPa and **20 % relative humidity**. The international standard atmosphere sets no humidity, so 20 % is just the value this file uses. Many noise-modeling "standard days" use **70 % RH** instead. Moist air absorbs less sound, so the same flights come out louder:

| Place | Departure at 15 °C, 70 % RH | Arrival at 15 °C, 70 % RH |
| --- | --- | --- |
| Brooklyn Bridge Park | 60.8 (+4.0) | 65.9 (+2.9) |
| Governors Island | 71.4 (+2.9) | 76.8 (+1.8) |
| Battery Park City | 61.1 (+4.9) | 61.6 (+1.9) |

That 2–5 dB gap is larger than most of the differences you'll be comparing against. Before you put either column beside the consultant's numbers, find out what temperature and humidity their "standard day" used, and use the matching column.

## How I built the runs

**Where the briefs left a choice, I assumed:**
- **Hover height:** the pad hover is at 17 ft above sea level, about 10 ft above the 7 ft pad.
- **Acceleration and deceleration rates:**
  - Brief 1 gives no rate for the 0→60 kt acceleration at 6°, so I used 1 kt/s.
  - Brief 2 gives none for the 90→60 kt slowdown, so I also used 1 kt/s.
  - The final slowdown to a hover is 1.5 kt/s at −6°, as brief 2 says, starting from 230 ft.
- **Where the tracks start and end:**
  - The arrival starts 5.4 km out at 1,000 ft and 90 kt, and ends in a 10 s hover over H1.
  - The departure ends after 60 s level at 1,000 ft and 90 kt.
  - Flight outside these tracks adds little at these three places.

**Model setup:**
- **Listeners:** 4 ft above flat ground at sea level, with NICEOPS's default ground effect. I didn't model the water's surface specifically.
- **No buildings:** Lower Manhattan's towers aren't in the model. That matters most for Battery Park City, which is shielded from the pad.
- **No wind and no curved sound paths.**
- **Locations:** each place is its single Wikipedia point, not its nearest edge. Governors Island's point is about 1.1 km south-southwest of H1, roughly under both flight paths, which is why it is the loudest.
- **Levels:** each is interpolated in energy from a 100 ft grid.

The runs are `dep_today_isa-20261204-085932` and `arr_today_isa-20261204-085935`. The 70 % RH checks are `dep_today_15C70-20261204-085943` and `arr_today_15C70-20261204-085946`.