# DNL contour areas for the Brief 3 tour traffic

With the tours flown as they are today, **about 0.05 km² (0.018 sq mi) lies inside DNL 65 dB and about 1.26 km² (0.49 sq mi) inside DNL 55 dB.** Both are for the average annual day, Bell 407 only, with idling on the pad left out.

| DNL contour | Area | Where it is |
|---|---|---|
| 65 dB | **0.046 km²** (0.018 sq mi) | A small patch around pad H1 and the pier, about 100–150 m across |
| 60 dB | 0.27 km² (0.11 sq mi) | Along the harbor corridor to the southwest |
| 55 dB | **1.26 km²** (0.49 sq mi) | A narrow strip on the 236°/056° route, reaching about 2.8 km southwest of the pad, past the Harbor School end of Governors Island |

Both contours close inside the calculation grid: the highest level on the grid's edge is 54.2 dB. The 50 ft grid and the grid-cell count give the same areas to within 1 %. Most of the area inside the contours is over water.

## Map

DNL footprint with the 55, 60 and 65 dB contours, the departure and arrival ground track (cyan), and the meeting's named places:

![DNL footprint](attached above)

The plot file is from run `dnl_tours_today_fine-20261204-090254`. The contour polygons, in WGS84 and ready for a GIS map, are in `runs/dnl_tours_today_fine-20261204-090254/contours.geojson`.

## DNL at the named places (same run)

| Place | DNL |
|---|---|
| Harbor School (Governors Island) | 51.8 dB |
| Governors Island (the island's map point) | 47.6 dB |
| The Battery | 43.7 dB |
| Brooklyn Bridge Park | 36.3 dB |
| Brooklyn Heights Promenade | 35.3 dB |
| Battery Park City | 33.3 dB |

None of these places is inside the 55 dB contour. The Harbor School comes closest.

## How I set it up

- **Traffic:** 29,651 tours a year ÷ 365 days = **81.2 tours on the average day.** I took each tour to be one departure plus one arrival. All of them are daytime (09:00–19:00), so the night penalty never applies. The Sunday ban and the Saturday cap don't change an annual average.
- **Procedures:** I flew the departure from Brief 1 and the arrival from Brief 2, ending at H1, as they are flown today. I had to pick values the briefs don't give:
  - The departure speeds up to 60 kt at 1.5 kt/s.
  - The arrival flies level at 90 kt, slows to 60 kt at 1 kt/s, descends at 6°, and starts slowing to a hover at about 220 ft above the pad.
  - Each track includes a 10-second hover over the pad.
  - No flight condition fell outside what the Bell 407 noise database covers.
- **Air:** 13.2 °C, 63 % relative humidity, 101.3 kPa (New York annual means at sea level). Without the pressure setting, the vehicle file's 86 kPa would have been used. Ground effect is on, there is no wind, and the ground is flat at 7 ft above sea level. Lower Manhattan's buildings are not modeled.

## What could change the numbers

- **How the cap counts flights.** If the 29,651 counts each takeoff and each landing separately, every DNL drops by 3 dB. Both contours would then shrink: the new 55 dB contour would roughly match today's 58 dB contour. Please confirm how the cap is counted.
- **Idling on the pad.** Brief 3's "several minutes with rotors turning" is not included. Idling would add mostly at and near the pad, so it would enlarge the 65 dB contour much more than the 55 dB one. I can run it once you give an idle time per tour; the brief asks about idling as a separate question.
- **The procedures.** The 55 dB contour ends roughly where the aircraft reaches 1,000 ft. A steeper or shallower climb, or a different place to start slowing down on arrival, would move it.