I've finished the runs: a whole-area grid and an exact run at the 11 named places. Here's what they show.

## Short answer

**The narrow claim holds; the conclusion drawn from it doesn't.** On Brief 3's peak summer Friday, the modeled DNL 65 contour is tiny and sits on the airfield near the landing point. But the same runs show dozens of clearly audible helicopter events a day over Wainscott, Sag Harbor, the Long Pond Greenbelt and the Sagg Road corridor. DNL averages those events over 24 hours and so hides them.

## DNL: the consultant's claim checks out

| DNL contour | Area |
|---|---|
| 65 dB | 0.08 km² (about 20 acres, on the airfield) |
| 60 dB | 0.25 km² |
| 55 dB | 0.70 km² |
| 45 dB | 6.4 km² |

The highest DNL at any named place is about 45 dB (Sagg Rd at the power line). Wainscott is 38 and the Sag Harbor school 43. Moving the 65 contour out to homes would take an error of 10–20 dB, far more than this model's measured accuracy. Brief 3 puts every flight before the 22:00 curfew, so DNL's night penalty never applies. A Part 150 DNL uses an annual-average day, not a peak Friday, so the contour would be smaller still.

## What DNL doesn't show

These counts are for the same day, at the named places. "Events" are flights whose peak level (slow-weighted) reaches the threshold.

| Place | Events ≥ 55 dBA | Events ≥ 60 dBA | Time above 55 dBA | Loudest event (dBA) | DNL |
|---|---|---|---|---|---|
| Sagg Rd at the power line | 64 | 64 | 42 min | 65 | 45 |
| Sag Harbor Elementary ⚠ | 56 | 56 | 31 min | 63 | 43 |
| Long Pond Greenbelt | 48 | 24 | 23 min | 65 | 43 |
| Wainscott | 14 | 0 | 5 min | 58 | 38 |
| Sagaponack, Bridgehampton, Noyack, East Hampton Village and HS, Northwest Woods and County Park | 0 | 0 | — | 37–52 | 21–32 |

- **Single events reach much farther than DNL.** The area where at least one event reaches 65 dBA is about 11 km², and the area where one reaches 55 dBA is about 54 km². Compare 0.08 km² inside DNL 65.
- **The evening peak is invisible to DNL.** Half the arrivals land 17:00–21:00 and a quarter after 21:00, yet DNL counts a 21:30 arrival the same as a noon one. Lden, which adds 5 dB for 19:00–23:00, reads 2–3 dB higher at the places (47.6 at Sagg Rd).
- **DNL 65 was never a line below which noise isn't a problem.** It is a federal land-use compatibility threshold built on average annoyance, mostly from airplanes. The FAA's own 2021 survey found considerably more annoyance at a given DNL than the old curve assumed. On these results, "no homes inside DNL 65" and "helicopter noise is a real problem for residents" are both true.

## Caveats

- **Stand-in database for the S-76.** NICEOPS has no S-76B/C database, so the S-76 flights use the S-76D. The expert guidance says a stand-in supports comparisons, not absolute levels. The S-76 numbers here are the S-76D's, and S-76s are 60% of the traffic. The Bell 407 uses its own database.
- **Extrapolated noise data.** Parts of the steep descents and the takeoff draw mostly on S-76D data the database builder extrapolated from other descent angles rather than measured. The B407 database doesn't record this, so its share is unknown.
- **⚠ The Sag Harbor numbers are probably too high.** I built the routes myself (S-76s per Volpe 2018, B407s flying the same paths), and my Echo departure runs about 1–1.5 km west of the published E1–E2 leg, close to the Sag Harbor school. The Sagg Rd and Long Pond numbers sit under the November arrival and are more robust. Departure times weren't in the brief; I spread them evenly from 07:00 to 22:00. That doesn't affect DNL but does affect Lden.
- **Air and ground.** Still air at the summer daytime climatology from the site sheet (22.7 °C, 73% RH), grass ground, flat terrain. The prevailing southwest wind can move levels at places far upwind by 10 dB or more. The model also tends to read high when the helicopter is low on the horizon (+0.2 to +1.6 dB median against measurements).
- **No background noise.** NICEOPS doesn't model the rural background, so I can't say how far these events stand above it. That would need measured background levels.

**Recommendation:** report the event counts, time above a level and loudest-event levels at named places alongside DNL, as Brief 3 asks. The next step would be to fix the Echo departure track and re-run with Brief 3's Echo-shift and earlier-evening variants. I haven't done that.

Run IDs: `summer_friday-20261203-184334` (grid: DNL, Lden, loudest event, events and time above 65 dBA, DNL contours), `places_na55-20261203-184657` and `places_na60-20261203-184701` (named places).