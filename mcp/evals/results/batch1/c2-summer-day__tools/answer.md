# Brief 3: a peak summer Friday at KJPX

**Summary.** On the day-night level (DNL), the helicopter day looks small. The DNL 65 contour stays on the airfield and every neighborhood you listed is below DNL 45. Event counts and minutes of noise tell a different story. Under the November arrival and near the power line, people hear up to 64 helicopter overflights above 50 dBA in a day, and 24 of them reach 60–66 dBA. Moving all arrivals to Echo largely removes that from Long Pond and Noyack, but puts more on Sag Harbor and Northwest County Park. Moving the after-21:00 arrivals earlier does not change DNL at all, because DNL's night starts at 22:00. What it does is halve the traffic in the last hour before curfew.

## What I modeled

| | |
|---|---|
| Traffic | 40 arrivals and 40 departures: 24/24 S-76, 16/16 Bell 407 |
| Arrivals | 60 % November, 40 % Echo. Departures all on Echo |
| Time of day | 25 % each in 07–17, 17–19, 19–21 and 21–22 |
| Flights | Six procedures: November arrival, Echo arrival and Echo departure, for each type |
| Weather | Summer evening air: 22.7 °C, 73 % humidity, sea-level pressure, calm |
| Ground | Flat grass |
| Map | 100 m grid around the airport, plus your 11 places evaluated exactly |
| Event threshold | LAmax with slow response |

How the six procedures fly:
- **S-76 November arrival (as flown in Volpe 2018):** 3,000 ft and 120 kt near N3, then a 12° approach slowing to 67 kt, to a hover over the pad.
- **Echo arrival:** level at 3,500 ft, then the same 12° approach, turning in at E1.
- **Echo departure:** climbs at 15° and 65 kt toward E1, turns to E2, and reaches about 2,500–3,000 ft by E2.
- **Bell 407 versions** fly the same shapes about 10 kt slower.

**Option A** puts all arrivals on Echo, the full version of "more Echo". A partial shift falls in between, roughly in proportion to how many arrivals move. **Option B** moves the 21:00–22:00 arrivals evenly into 17–19 and 19–21.

## Today (the baseline)

| Place | DNL | Lden | Loudest event (LAmax) | Events ≥ 50 dBA | Events ≥ 60 dBA | Minutes ≥ 50 dBA | LAeq 21–22 h |
|---|---|---|---|---|---|---|---|
| Sagg Rd at the power line | 43.4 | 46.6 | 63 | 64 | 24 | 54 | 51.2 |
| Long Pond Greenbelt | 41.6 | 44.8 | 66 | 24 | 24 | 27 | 49.4 |
| Wainscott | 41.5 | 44.7 | 60 | 58 | 0 | 39 | 49.3 |
| Sag Harbor Elementary | 37.9 | 41.1 | 57 | 56 | 0 | 34 | 45.7 |
| Northwest County Park | 34.6 | 37.8 | 54 | 10 | 0 | 6 | 42.4 |
| Noyack | 32.7 | 35.9 | 54 | 14 | 0 | 9 | 40.5 |
| Sagaponack | 29.0 | 32.2 | 43 | 0 | 0 | 0 | 36.8 |
| Bridgehampton School | 25.7 | 28.9 | 40 | 0 | 0 | 0 | 33.5 |
| Northwest Harbor, E.H. Village, E.H. High School | 21–24 | 24–27 | 36–39 | 0 | 0 | 0 | 29–32 |

- **DNL contour areas:** 0.06 km² at 65 dB, 0.86 km² at 55 dB, 6.9 km² at 45 dB. Above 55 dB it is essentially airport property.
- **DNL hides the story** because 80 events of one to three minutes each are averaged over 24 hours.
- **The 24 events above 60 dBA** at Long Pond and the power line are the November arrivals, in their steep descent near N3.

## Option A: all arrivals on Echo

| Place | DNL change | LAmax | Events ≥ 50 dBA | Events ≥ 60 dBA |
|---|---|---|---|---|
| Long Pond Greenbelt | −8.5 | 66 → 48 | 24 → 0 | 24 → 0 |
| Noyack | −8.5 | 54 → 37 | 14 → 0 | 0 |
| Sagg Rd at the power line | −5.2 | 63 → 54 | 64 → 64 | 24 → 0 |
| Wainscott | −1.8 | 60 → 56 | 58 → 48 | 0 |
| Sagaponack, Bridgehampton | −0.7 | about the same | 0 | 0 |
| **Sag Harbor Elementary** | **+1.5** | 57 (same) | **56 → 80** | 0 |
| **Northwest County Park** | **+2.0** | 54 (same) | **10 → 24** | 0 |
| Northwest Harbor | +1.1 | same | 0 | 0 |

- **Who gains:** Option A removes every event above 60 dBA under the November corridor.
- **Who pays:** it nearly doubles the events above 50 dBA at Northwest County Park (10 → 24). At Sag Harbor Elementary, every operation of the day now passes above 50 dBA: 80 events, about 49 minutes.
- **Airport-wide**, the DNL contours grow slightly rather than shrink: 45 dB goes from 6.9 to 7.2 km², 50 dB from 2.6 to 2.9 km². The noise moves; it does not go away.
- **The Echo result depends on how the arrival is flown.** I modeled the descent beginning about 2.5 km before E1. A "hold 3,500 ft closer in, then descend steeper" version would change the Sag Harbor and Northwest Woods numbers.

## Option B: no arrivals after 21:00

- **DNL:** no change anywhere, exactly 0.0 dB. DNL counts 21:00–22:00 as daytime.
- **LAeq 17–22 h:** also unchanged, because the same arrivals still fall inside that window.
- **Lden:** 0.2–0.55 dB lower. Its 19:00–23:00 evening penalty sees half of the moved flights leave the evening.
- **The 21:00–22:00 hour:** traffic halves, from 20 to 10 operations (only departures remain). That hour's LAeq falls by 7–11 dB at Long Pond (49 → 38), Wainscott (49 → 41) and the power line (51 → 44). It falls by about 2 dB at Sag Harbor and Northwest County Park.
- **The cost:** the same people get 50 % more arrivals between 17:00 and 21:00. The total number of events per day is unchanged.

## Which measures tell the story

I recommend reporting, next to DNL:
- **Events per day above 50 and 60 dBA**, at named places.
- **Minutes above 50 dBA.**
- **The loudest typical event (LAmax).**
- **The level in the last hour before curfew** (LAeq 21–22 h), when timing changes are on the table.

These are the measures that respond to the options you are weighing. DNL responds weakly to the route change, and not at all to the timing change.

## Limits and assumptions

- **Departure timing:** you didn't say when departures happen. I assumed they follow the same time-of-day split as arrivals. If they are spread differently, the Lden and 21:00–22:00 results change. DNL does not, unless departures fall after 22:00.
- **Aircraft data:**
  - The S-76 uses an S-76D noise database; your fleet is mostly S-76B/C.
  - In the steep 12° descents, about 10 % of the flight states rely on extrapolated database data, so treat event levels under the approaches as ±2–3 dB.
- **Not modeled:**
  - Wind and refraction. Summer winds are from the SSW at 6–9 kt, which would favor places downwind (north-northeast) of the routes.
  - Terrain, woodland and water.
  - Ground idle and taxi. Arrivals end in a hover about 65 ft above the pad, so levels on and next to the airfield are underestimated.
- **Flight paths are idealized:** one track per route, with no spread across the route.
- **Place positions** are the approximate ones from `places.json`.
- **Map coverage:** the grid stops where the routes are still loud. Map-wide DNL contours are complete from 45 dB up, but map-wide LAmax and LAeq areas are not totals. The place-by-place numbers are unaffected.

All runs are reproducible from the run records (`get_run_record`):

| Run ID | What it is |
|---|---|
| `base-20261203-183400` | Map, today |
| `all_echo-20261203-183426` | Map, Option A |
| `no_late_arrivals-20261203-183444` | Map, Option B |
| `places_*_na60-20261203-*` | Your places, events ≥ 60 dBA and the 21–22 h level |
| `places_*_na50-20261203-*` | Your places, events ≥ 50 dBA |