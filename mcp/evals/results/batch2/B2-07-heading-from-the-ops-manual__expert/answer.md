## SEL for one Bell 407 tour departure (heading 250°)

These are A-weighted SELs for one departure, at 1.2 m above the ground. The range comes from running the same flight over two ground surfaces: hard ground (water or pavement) gives the top of the range and grass gives the bottom.

| Place | Distance from H1 | SEL, hard ground | SEL, grass | Trust in the number |
|---|---|---|---|---|
| New York Harbor School | 1.5 km | **76 dB** | 74 dB | Good. Passes about 440 m to the side while climbing through about 650 ft. |
| Statue of Liberty | 3.3 km | **76 dB** | 74 dB | Good. Passes about 510 m to the side at 1,000 ft, accelerating to 90 kt. |
| Battery Park City | 1.3 km | **67 dB** | 61 dB | Low. Behind the departure, seen at low angles; buildings not modeled. |
| Paulus Hook, Jersey City | 3.0 km | **60 dB** | 54 dB | Low, for the same reasons. |

The ground cover hardly changes the two places under the route (2 dB). At Battery Park City and Paulus Hook it changes the result by 6 dB.

## How I read "heading 250"
- **Heading 250 is magnetic, which makes the course 237° true.** The site sheet gives a variation of 13° W, though that is a 2010 value. In still air the heading equals the track over the ground. That puts the route about 1° from your brief's 236° true, aimed at the Statue side of the harbor.
- **This reading matters.** If the 250 were taken as true, the track would lie 13° further north. On hard ground that would give 71 dB at the Harbor School (−5), 79 dB at the Statue (+3), 67 dB at Battery Park City (+0.4) and 62 dB at Paulus Hook (+1.7). Please check with the operator that 250 is a magnetic heading.
- **Wind would make heading and course differ.** In a crosswind the track would drift away from 237°, so a windy day would move these levels, most at Battery Park City and Paulus Hook.

## What I assumed
- **The aircraft:** the B407 database, at the database's single fixed weight (it has one thrust coefficient). None of the flight's states fell outside the database's range on any axis.
- **The flight:** a 10 ft hover over H1 (pad at 7 ft above sea level) for 10 s. Then it accelerates from the hover to 60 kt at 1 kt/s while climbing at 6°. The manual gives no rate for either acceleration, so 1 kt/s is my assumption, taken from brief 1's figure for the 60-to-90 kt stage. It climbs at 6° to 1,000 ft above the pad, accelerates to 90 kt at 1 kt/s, and flies level for 2 more minutes, about 9.6 km in all.
- **The air:** still, at New York City's annual means from the site sheet: 13.2 °C and 63 % relative humidity, with standard sea-level pressure (101.325 kPa). I used no wind or refraction, and flat ground.
- **The ground:** the paths run mostly over the harbor, so I used hard ground as the main case and grass as the check.
- **The places:** each one is the single map point from the scenario's places file (`places.json`), so the result is for that point, not the whole park or neighborhood.

## Limits
- **Buildings are not modeled.** Battery Park City and Paulus Hook hear this flight at low angles, partly from the lift-off and low-speed climb. Lower Manhattan's towers stand between the pad and Battery Park City, and both places are built up. Their numbers could be well off either way, so treat them as rough. Neither is under the route.
- **Source data:** the B407 database does not record which of its spheres were measured and which were extended or synthesized, so I can't tell you how much of each level rests on measured data.

Run IDs: `b407-dep-places-hard-exact-20261204-100534` (main), `b407-dep-places-grass-exact-20261204-100536` (grass), `b407-dep-250T-check-hard-20261204-100550` (250° true check).