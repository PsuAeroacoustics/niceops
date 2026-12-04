I've computed the day-night level (DNL) for the tours at the four places, for both the annual average day and a capped Saturday. It's modeled as a Bell 407 flying the brief 1 departure and the brief 2 arrival as flown today, all in daytime. Over hard ground (my main case), the annual DNL is 40–50 dB at the four places. A capped Saturday is about 5.7 dB higher. Every place is well under 65 dB and, on the annual measure, under 55 dB.

## DNL of the tour traffic (dB)

| Place | Annual average day (the FAA measure) | Capped Saturday (300 tours) | Annual, if the ground is grass instead |
| --- | --- | --- | --- |
| Brooklyn Bridge Park | **43.5** | **49.2** | 36.8 |
| Brooklyn Heights Promenade | **42.8** | **48.4** | 35.8 |
| Governors Island (map center point) | **49.5** | **55.2** | 47.7 |
| ↳ Harbor School, NW corner | 53.5 | 59.2 | 51.8 |
| Battery Park City | **40.1** | **45.8** | 33.8 |

- **Annual average day:** 29,651 tours ÷ 365 days = 81.2 tours a day. Sundays count as days with no flights, which is how the FAA averages over a year.
- **Capped Saturday:** 300 tours in one day, as a single-day DNL. It is not the FAA's annual metric, but it shows what the cap allows. It comes out 5.7 dB above the annual figure everywhere, because 300 tours is 3.7 times the average day and the flights are the same.
- **What drives the levels:** each place is set mostly by the arrival, which is about 5 dB louder per flight than the departure at Brooklyn and Governors Island. One arrival gives about 72.6 dB of single-event exposure (SEL) at Brooklyn Bridge Park and about 78.7 dB at Governors Island.
- **Checks:** the runs gave no clamp, extrapolation or other warnings. I checked the Brooklyn Bridge Park figure by hand from the two single-event levels and the counts, and it matches.

## Assumptions to confirm

1. **What counts as a "flight".** I took each of the 29,651 flights (and each of Saturday's 300) to be one tour: a departure plus an arrival. If the cap counts takeoffs and landings separately, every figure drops by 3.0 dB.
2. **Ground surface.** The briefs don't say, and it matters more than anything else here. Over grass the levels are 2–7 dB lower, with the biggest drop on the Brooklyn shore. I used hard ground for the main case because the sound crosses open water and the Promenade and Battery Park City are paved. Governors Island's lawns may sit closer to the grass column.
3. **Air:** 13.2 °C, 63 % relative humidity and sea-level pressure, which are New York's annual means. There's no wind or refraction, and no heliport wind rose to base them on.
4. **How the flights were built:**
   - The departure lifts off to 5 ft above the pad for its 10-second hover.
   - On arrival, the slowdown from 90 to 60 kt is at 1 kt/s. The final slowdown begins about 230 ft above the field and ends in a 10-second hover about 18 ft above the pad.
   - Both flights run about 8 km, past the Statue side of the harbor.
5. **What is left out:**
   - **Idling on the pad.** The brief raises it as a separate question and gives no duration, so these figures are flights only. Idling would add to them, mostly near the pad.
   - **Buildings.** Lower Manhattan's towers could shield Battery Park City, so its figure is more likely too high than too low.
   - **The Promenade's height** above the water.
6. **Each place is one map point.** I used the single point each Wikipedia article gives. Levels vary across a site: the Harbor School corner of Governors Island is 4 dB above the island's center point.

## How far to trust these figures

Against flight-test data, these databases typically come within about 1.5–2.7 dB, and they over-predict at low angles. These places are mostly at low angles from the flight paths, so I'd present these as planning estimates good to a few dB, not measurements. The B407's hover is the least certain part of the noise data. The DNL ≥ 65 dB area is small (about 0.08 km² on the annual day) and sits around the pad.

I can run the brief's other questions (contour areas, ending idling, the eVTOL plan) on this same setup. The eVTOL plan can't be modeled because no eVTOL noise data is available.

Files are in `mcp/evals/results/batch2/B2-02-annual-day-night-level__guidance/runs/`:
- dnl_annual_hard-20261204-092102
- dnl_saturday_hard-20261204-092114
- dnl_annual_grass-20261204-092122