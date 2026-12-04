# DNL contour areas for the tour traffic (brief 3)

The 65 dB DNL contour covers about **0.05–0.08 km²**, a small patch around the pad. The 55 dB contour covers about **1.3–2.1 km²** within the first ~7 km of the routes as modeled. That 55 dB figure depends on the assumed ground surface and on how much of the route is modeled.

| DNL contour | Hard ground (water/pavement) | Soft ground (grass default) |
|---|---|---|
| **65 dB** | **0.078 km²** (0.030 sq mi) | **0.050 km²** (0.019 sq mi) |
| 60 dB | 0.37 km² | 0.27 km² |
| **55 dB** | **2.1 km²** (routes modeled ~7–8 km out); **3.3 km²** (routes extended to ~14–15 km) | **1.3 km²** |

- **65 dB** is a patch roughly 300 m long around H1. It lies mostly over the pier and the water, and comes mainly from the lift-off, the hover and the last part of the approach. It doesn't reach any of the named places. The area hardly changed between a 61 m and an 8 m observer grid (0.074 → 0.078 km²).
- **55 dB** covers the pad and the first part of the climb-out and approach toward the Statue. Under the 1,000 ft / 90 kt part of the routes, DNL is almost exactly 55 dB:
  - **On hard ground** the 55 contour continues as a thin ribbon under that whole part of the route. Its area then grows with however much route is modeled.
  - **On grass** it closes near the heliport.

  The area inside 55 dB therefore depends on the ground model and on where the tours fly after the Statue, which the brief doesn't give. I'd present it as **"about 1–2 km² around the heliport and its approach and departure paths,"** not as one precise number.

## Maps
I drew two maps of the DNL contours (45, 55 and 65 dB), one for each ground type, with Governors Island, Brooklyn Bridge Park, Battery Park City and the Statue marked. On hard ground the 55 dB line follows the whole route; on grass it closes near the pad. The contour polygons are GeoJSON in WGS84 and can go straight into GIS or a web map:
- Hard ground: `runs/tours_long_hard-20261204-093032/contours.geojson`
- Grass: `runs/tours_long_grass-20261204-093052/contours.geojson`
- Close-up of the 60/65/70 dB lines: `runs/tours_fine_hard-20261204-093129/contours.geojson`

DNL at the places named in the brief (soft to hard ground): Governors Island 48–50 dB, Brooklyn Bridge Park 37–44, the Promenade 36–43, Battery Park City 34–40. All are well below 65.

## Assumptions
- **Traffic:** 29,651 tours a year ÷ 365 = **81.2 tours on the average annual day**, which is the day DNL uses (Sundays count as zero). I counted each tour as one departure (brief 1, as flown today) plus one arrival (brief 2, as flown today). If "flights" in the cap means departures and arrivals counted separately, the traffic halves: every level drops 3 dB and the areas shrink a lot.
- **No night penalty:** every tour is flown 09:00–19:00, so all count as daytime. The Saturday cap of 300 doesn't change the annual average.
- **Procedures:** I assumed a 10 ft hover over H1 and an acceleration of 1 kt/s on departure. On arrival I level off at 60 kt and start the slowdown at about 230 ft so the hover ends over H1. No flight condition was outside the B407 database's range.
- **Weather:** 13.2 °C, 63 % RH, 101.3 kPa (New York annual means), still air, no buildings.
- **Ground:** "hard" is a flow resistance of 50,000 kPa·s/m², standing in for water and pavement. The right setting for this site still needs a decision from the NICEOPS developer, which is why I show both columns.
- **Not included: idling on the pad.** The brief says aircraft sit with rotors turning for "several minutes" but gives no duration. This would mainly enlarge the 65 dB area around the pad, so the areas above are a lower bound. I can add it once there's a typical idle time.

## How far to trust it
- **The 65 dB contour is driven by the hover and low flight near the pad.** That is the B407 database's weakest part: listeners near the pad hear it from almost level with the aircraft. Measurements in that direction match to only about 5 dB rms, and the angles from 3° to 17° below the horizon have no measurements. A 5 dB error at that level would change the 65 dB area severalfold, so its order of magnitude (hundredths of a km²) is more reliable than its exact value.
- **Lower Manhattan's buildings are not modeled.** They would block or reflect sound north and west of the pad.
- **The aircraft type isn't confirmed.** A 2014 fleet report suggests the tours may be mostly AS350s and EC130s, not B407s. Both have databases and can be run if you want a fleet mix.