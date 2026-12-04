The tour traffic as the briefs describe it gives about **0.075 km² inside DNL 65 dB** and about **2 km² inside DNL 55 dB**. Both are modeled B407 numbers, and the assumptions below decide them.

| Contour | Hard ground (water, pier, pavement): my main case | Grass (soft-ground bound) |
| --- | --- | --- |
| **DNL 65 dB** | **0.075 km²** (about 18 acres) | 0.051 km² |
| **DNL 55 dB** | **2.05 km²** (0.79 sq mi) | 1.28 km² |

Both contours close inside the grid; the highest level on its edge is 35 dB.

**Map:** the DNL footprint (hard ground) appears earlier in this conversation, with the 55 and 65 contours, the ground track and the named places. The contour polygons are in `runs/dnl_tours_today_hard_wide-20261204-101134/contours.geojson` (WGS84), so they can go onto a base map for the meeting.

## What the contours look like
- **65 dB** is a small patch about 150 m around pad H1, over the pier and the water next to it. The lift-off, hover and landing make it.
- **55 dB** is a narrow lobe about 3 km long running south-west from the pad toward the Statue side (about 1.74 km²). It passes just off Governors Island's north-west corner; my model puts the Harbor School at about DNL 53.5. Past that lobe, a thin strip about 0.3 km² runs under the shared 1,000-ft route. That strip only just reaches 55: the level under the route is 55.2–55.5. It disappears over grass or with a few percent fewer flights, and its length is set by where I chose to end the tracks, not by any real tour route. **I would present the 55 area as about 1.7–2 km² and say the strip under the route is marginal.**
- Brooklyn Bridge Park and the Promenade (about 43 dB) and Battery Park City (about 40) are well outside both contours.

## How I modeled it
- **Traffic:** 29,651 tours a year ÷ 365 = 81.2 tours on an average annual day (the FAA's DNL basis). Each tour is one departure and one return, all in daytime, so no night penalty applies. The Saturday cap and the Sunday ban don't change an annual average.
- **If "flights" counts each take-off and each landing separately**, traffic halves and every DNL drops 3 dB. The 65 area becomes about 0.026 km² and the 55 area about 0.8 km² (0.6 over grass), with no strip under the route. Please confirm which way the cap counts.
- **Flights:** Bell 407, departure and arrival flown as in briefs 1 and 2, each with a 10 s hover over H1. I assumed accelerations of 1 kt/s and a hover 10 ft above the pad. No flight condition went outside the B407 database's range.
- **Weather:** New York's annual mean, 13.2 °C and 63 % relative humidity, at standard pressure. No wind, flat ground, receivers 1.2 m up.

## Limits to mention at the meeting
- **Idling on the pad is not included**, so the contours near the pad are low by an amount I can't estimate. It is the brief's separate question and the database has no ground-idle condition.
- **The 65 contour depends on the hover**, and the B407's hover is only partly measured: directly under the aircraft and at 3–17° below the horizon its levels are interpolated.
- **Lower Manhattan's buildings are not modeled.** The contours sit over the water south of the pad, so this matters little for the areas, but more for Battery Park City.
- **The routes are the briefs' illustrative ones.** Departures and arrivals share one straight line on 236°/056°, which piles both onto the same strip. Real tracks spread out and turn up the Hudson.
- The two ground covers change the 55 area by about a third and the 65 area by about 30 %. Over the harbor, the hard-ground numbers are the more realistic of the two.