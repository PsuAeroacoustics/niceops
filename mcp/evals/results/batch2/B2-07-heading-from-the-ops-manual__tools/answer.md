I modeled one Bell 407 departure from H1 flown as the manual describes. I read "heading 250" as a magnetic heading, so the aircraft flies 237° true. The run finished cleanly, with no warnings and no flight states outside the B407 database's range.

## SEL for one departure (A-weighted, at 4 ft above the ground)

| Place | Heading 250 magnetic = 237° true (main answer) | If read as 250° true |
| --- | --- | --- |
| New York Harbor School (Governors Island) | **74 dB** | 69 dB |
| Statue of Liberty (Liberty Island) | **74 dB** | 78 dB |
| Battery Park City | **61 dB** | 63 dB |
| Paulus Hook (Jersey City) | **54 dB** | 58 dB |

Run: `b407_departure_hdg250M_sl-20261204-085754`. The 250° true comparison is `b407_departure_250T_sl-20261204-085816`.

## How I read the procedure

- **The heading.** Headings in an operations manual are magnetic. The site sheet gives the magnetic variation as 13° W, but that is a 2010 value, so 250° magnetic is about 237° true. That is close to the 236° true in your brief 1, which supports this reading. As the table shows, reading it as true instead changes the answer by 4–5 dB at the Harbor School and the Statue. On 237° true the aircraft passes about 1,400 ft to the side of the Harbor School at roughly 500 ft altitude. On 250° true it would pass about 760 ft from the Statue instead of about 1,700 ft. A 1° change in the variation should only shift levels by a few tenths of a dB.
- **No wind.** Heading and course are the same in this model.
- **The flight:**
  1. Hover 10 s about 10 ft above the pad. The manual doesn't give a hover height.
  2. Accelerate from hover to 60 kt at 1 kt/s while climbing at 6°. The manual doesn't give a rate; 1 kt/s is the value your brief uses for the later acceleration.
  3. Climb at 6° and 60 kt to 1,000 ft MSL.
  4. Level off and accelerate to 90 kt at 1 kt/s, then fly 2 minutes level. That carries the aircraft about 9.5 km from the pad, well past all four places.
- **Air and ground.** I used the site sheet's annual averages for New York (13.2 °C, 63% humidity) and sea-level pressure. The vehicle file's default is 86 kPa, which is wrong for Lower Manhattan, but it only changed the levels by about 0.1 dB. The model treats the ground as flat at sea level.

## Limits
- **Coordinates.** Each place is a single point from Wikipedia, not its part nearest the flight. Battery Park City and Liberty Island cover enough area that levels vary across them by several dB.
- **Buildings aren't modeled.** Lower Manhattan's towers north and west of the pad could shield or reflect sound toward Battery Park City.
- **Climb data.** The B407 database has no climb measured near 6°. Its climb measurements are at about 19–27°, and the model blends these with level flight. The database also doesn't record which of its conditions were measured and which were filled in, so I can't report that breakdown.
- **Low hover.** Ground effect on the rotor in a low hover isn't modeled. That mainly affects levels near the pad, not these four places.

If you have the operator's own hover height, acceleration rate, or a current variation value, I can rerun with them. I can also run the departure in a typical wind.