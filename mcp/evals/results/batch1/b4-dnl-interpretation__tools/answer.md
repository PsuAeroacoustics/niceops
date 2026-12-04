**Short answer:** NICEOPS agrees with the narrow claim but not with the conclusion. On this modeled busy summer Friday, the DNL 65 contour covers only about **0.04 km² around the landing pad**, so it reaches no homes. That doesn't show helicopter noise is "not really a problem". The other metrics show audible, repeated overflights for the neighborhoods under the routes. DNL, by design, averages those events away.

## What I modeled (brief 3, current routes)

- **Traffic:** 40 arrivals and 40 departures; 60 % S-76, 40 % Bell 407.
- **Arrivals:** 60 % on November, 40 % on Echo. They cross N3 or E1 at about 2,500 ft and 120 kt, then descend steeply (12–14°) to the pad. That follows the 2018 FAA/Volpe description.
- **Departures:** all on Echo, through E1 and E2, reaching 3,000 ft. I checked the flight paths on a map: they pass through N3, E1 and E2.
- **Timing:** a quarter of the operations at each of 12:00, 18:00, 20:00 and 21:30 local time. Nothing after the 22:00 curfew.
- **Weather and ground:** 22.7 °C, 73 % relative humidity, calm air, flat ground. The grid spacing is 500 ft.

## Results

| Measure | Area |
|---|---|
| DNL ≥ 65 | 0.04 km² (around the pad) |
| DNL ≥ 55 | 0.6 km² |
| DNL ≥ 45 | 7.5 km² |
| Loudest single event (LAmax, slow) ≥ 65 dBA | 9.6 km² |
| Loudest single event ≥ 60 dBA | 28.6 km² |
| 10 or more events per day ≥ 65 dBA | 7.3 km² |
| 20 or more events per day ≥ 65 dBA | 5.4 km² |

| Place | DNL | Loudest event (dBA) | Events ≥ 65 dBA per day | Time ≥ 65 dBA per day |
|---|---|---|---|---|
| Sagg Rd at the power line (November route) | 43.8 | 67.5 | 9.6 | 76 s |
| Long Pond Greenbelt | 42.5 | 65.2 | 24* | 63 s |
| Sag Harbor Elementary | 39.0 | 57.8 | 0 | 0 |
| Northwest County Park | 36.8 | 54.2 | 0 | 0 |
| Wainscott | 35.8 | 54.9 | 0 | 0 |
| Noyack | 31.2 | 51.6 | 0 | 0 |
| Sagaponack | 29.2 | 48.3 | 0 | 0 |
| East Hampton Village | 22.0 | 39.7 | 0 | 0 |

\*At Long Pond, every November arrival peaks only just above 65 dBA (0.2 dB at the loudest), so this count would drop to zero with a threshold a fraction of a dB higher. A lower threshold such as 60 dBA would show a much wider footprint.

## Why "no homes inside DNL 65" doesn't mean "no problem"

1. **DNL averages everything over 24 hours.** Eighty events of one to four minutes each are spread across 86,400 seconds. Under the routes that gives 35–45 dB, even though each overflight peaks at 55–68 dBA.
2. **The night penalty never applies.** DNL adds its 10 dB penalty only from 22:00, and the curfew keeps every operation before then. So the 21:00–22:00 flights count as daytime. For the same reason, moving those late arrivals earlier (one of the brief's options) would change DNL by exactly zero. Lden, which penalizes 19:00–23:00, would register it.
3. **This is a peak day.** Planning DNL uses the annual-average day, which would be lower still. The busy summer evenings that drive complaints disappear into that average.
4. **DNL 65 is a land-use compatibility guideline, not an annoyance threshold.** The FAA's own 2021 survey found far more people highly annoyed at a given DNL than the older dose-response curve predicts.

A fairer summary: on a busy Friday, places under the November route near Sagg Road and Long Pond get roughly 10 to 24 helicopter events a day loud enough to interrupt conversation outdoors, about half of them between 17:00 and 22:00. DNL is the wrong measure to show that.

## Limitations

- **Aircraft data:** the S-76 is modeled with an S-76D database, a stand-in for the S-76B/C that mostly fly here, which could differ by several dB. The Bell 407s fly the same paths and speeds as the S-76s.
- **Extrapolated noise:** parts of the steep final descents use noise data the database extrapolated to angles it didn't measure (NICEOPS warned about this).
- **Idealized conditions:** no wind, terrain, buildings or spread of real flight paths, and departure times were my assumption.
- **No measured background:** I have no measured background noise for these places, so I can't say how far above ambient these events are.

I didn't run the brief's alternatives (more arrivals on Echo, moving post-21:00 arrivals earlier); the same setup can do that next.

Runs: `summer_friday_v2-20261203-170632` (grid) and `summer_friday_places_v2-20261203-170652` (named places).