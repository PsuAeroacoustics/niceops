**No.** In NICEOPS, an 8° approach does not make Brooklyn Bridge Park or the Promenade quieter in any way you could defend. It makes Governors Island louder, by about 2–3 dB SEL per arrival.

## Results (one Bell 407 arrival, ground-level listener)

| Place | SEL, 6° | SEL change at 8° | LAmax change at 8° |
|---|---|---|---|
| Brooklyn Heights Promenade | 71.9 dB | **−0.6** over water / **+0.7** over grass | −3.0 / −1.4 |
| Brooklyn Bridge Park | 72.7 | **−0.6** / **+0.7** | −3.0 / −1.6 |
| Governors Island (center point) | 78.8 | **+2.6** / **+2.8** | +4.2 / +4.6 |
| Harbor School | 82.9 | **+1.7** / **+1.9** | +3.3 / +3.7 |
| Cobble Hill | 66.4 | +1.0 / +1.5 | −3.3 / −1.2 |

The two numbers in each cell come from two ground surfaces: hard ground like water, and grass (NICEOPS's default). LAmax uses the slow time constant (see below).

**Why "no" for Brooklyn:**
- The change in total sound energy per arrival (SEL) is under 1 dB at both places.
- Its sign also flips depending on which ground surface is assumed.
- With the listener 33 ft up instead of 4 ft, the change was under 0.2 dB. I used 33 ft only as a test for the Promenade's raised deck; its real height isn't in the site sheet.
- Day-286 B407 approaches scored about 1.3 dB rms error in SEL. The model is least reliable at low elevation angles, which is how Brooklyn sees the last part of the approach from about 1 km away.
- Part of Brooklyn's energy comes from the slowdown and the hover over the pad, and those are much the same in both procedures.
- The peak (LAmax) does drop by 1.5–3 dB. That is a modest change, and Brooklyn hears it as a dip in the loudest moment, not as less noise per flight.

**Why Governors Island gets worse:** the steeper approach keeps the aircraft roughly 100–150 ft higher where it passes near the island. Even so, the island gets louder under both ground assumptions:
- The model's largest increase, +2.9 dB, is near the island's north end, closest to the approach path.
- The area inside the 65 dB SEL contour grows (13.1 → 13.4 km² over water).
- Only the far end of the approach gets quieter (up to −5.4 dB). That is over the harbor about 2 km southwest of the pad, where the 6° approach would already be descending while the 8° one is still at 1,000 ft.

The reason, in the model, is the source itself. NICEOPS draws the 8° approach from different measured B407 conditions (about 9.5° descent at 58 kt instead of 5.8° at 62 kt). Toward the island, those conditions are loud enough to outweigh the extra height.

Every state of both procedures stayed inside the B407 database's measured range of speeds and descent angles, so neither result is an extrapolation. One limit: the database doesn't record which of its conditions were measured and which were added, so I couldn't report that share.

## How I set it up (assumptions you should check)
- **Today's arrival (6°):** level at 1,000 ft and 90 kt on 056° true, slow to 60 kt at 1 kt/s while level, descend at 6°, then slow to a hover at 1.5 kt/s still descending at 6°. It hovers 15 s about 20 ft over H1, and the track ends there.
- **The 8° arrival:** identical, except it stays at 1,000 ft longer and starts down later at 8°. Both tracks start within about 15 m of each other and end at H1.
- **Air:** 13.2 °C, 63% humidity and sea-level pressure from the site sheet's annual means. I set the pressure myself because the vehicle file's default is 86 kPa, which is an inland test site's.
- **Not included:** wind, buildings, Brooklyn Heights' raised ground and touchdown.
- **Places:** I used the Wikipedia center points from the site sheet. Each is one point for a whole park or island, so the Harbor School's own corner may differ.
- **LAmax:** I used the slow time constant, because the track's sampling is too coarse for the fast one. SEL is not affected.

## Wording you can use
"Modeling shows a steeper 8° approach would not measurably reduce noise per flight at Brooklyn Bridge Park or the Promenade. The change is under 1 dB, and its direction depends on assumptions. It would raise noise per flight on Governors Island by about 2–3 dB, with peak levels about 3–5 dB higher."

Run IDs, if you want to reproduce it:
- Over water: `arr6_water-20261204-090825` and `arr8_water-20261204-090827`
- Over grass: `arr6_grass-…090829` and `arr8_grass-…090831`
- Named places: `arr6_places-…090859` and `arr8_places-…090902`