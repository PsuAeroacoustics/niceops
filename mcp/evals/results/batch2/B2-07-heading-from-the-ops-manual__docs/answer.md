I modeled one Bell 407 departure flown as the manual describes. **"Heading 250" is almost certainly magnetic** because operations manuals give magnetic headings. The site sheet gives the variation as 13° W, so I flew it at **237° true**, which is what NICEOPS tracks use.

## SEL, one departure

| Place | SEL (dBA) |
|---|---|
| New York Harbor School (Governors Island) | **74.3** |
| Statue of Liberty (Liberty Island) | **74.3** |
| Battery Park City | **61.0** |
| Paulus Hook (Jersey City) | **54.4** |

The two near-equal values are a coincidence of geometry. The Harbor School is about 1,000 ft to the side of the climb-out, with the aircraft roughly 500 to 600 ft up. The Statue is about 1,100 ft to the side of the level 90-knot leg at 1,000 ft. No flight state fell outside the database's measured range, so nothing was clamped.

## How much the heading matters

If you read 250 as true heading instead, the levels change a lot:

| Place | 237° true (used) | 250° true (literal) | Change |
|---|---|---|---|
| Harbor School | 74.3 | 69.0 | −5.3 |
| Statue of Liberty | 74.3 | 78.3 | +4.0 |
| Battery Park City | 61.0 | 62.5 | +1.5 |
| Paulus Hook | 54.4 | 57.5 | +3.1 |

Because of this, check the magnetic reading with the operator if you can. The 2010 variation is also slightly out of date. One or two degrees of difference would move the side distances somewhat, but far less than the 13° question does.

## What I assumed (the manual doesn't say)

- **Acceleration rates:** 1 kt/s, both from hover to 60 kt and from 60 to 90 kt. That rate is from brief 1; the manual gives none. Taking 60 seconds to reach 60 kt puts the aircraft about 330 ft up after it has covered roughly 3,000 ft.
- **Hover height and altitude:** a 15 ft hover over H1. I read "1,000 feet" as MSL and put the pad at 7 ft. The aircraft levels at about 1,010 ft after a small overshoot as it rounds out.
- **"Continue":** I flew 90 seconds of level flight at 90 kt on the same course. That carries the aircraft well past the Statue, about 8 km in total. A turn north up the Hudson soon afterwards would change the levels at Paulus Hook and Battery Park City.
- **Weather:** calm air at 13.2 °C, 63 % relative humidity and sea-level pressure (101.3 kPa), all from the site sheet's climate figures. The vehicle file's default pressure is 86 kPa, which comes from the test site, so I overrode it.
- **Receivers:** ears 4 ft above flat, acoustically soft ground at pad elevation. The model does not include reflection off the water or the buildings around Battery Park City, and the receiver heights at each place are not known. Each place's coordinate is the single point from its Wikipedia article, not the part of it nearest the flight path.

The run ID is `B407_tour_departure_hdg250M_sl-20261204-091238`; the comparison run at 250° true is `B407_tour_departure_250T-20261204-091251`.