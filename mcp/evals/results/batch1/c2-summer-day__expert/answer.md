# Brief 3: a peak summer Friday at KJPX

## Answer up front

1. **DNL hardly registers this traffic.** Under these assumptions, 80 helicopter operations give a DNL of about 21–43 dB at your 11 places. The DNL 65 contour covers 0.06 km², all on the airfield, and DNL 55 covers 0.6 km². By DNL there's no problem to solve, which fits with the town finding it a poor measure here. The loudest single passes at Long Pond Greenbelt and Sagg Rd reach 64–65 dB, and those places hear about 24 such passes a day.
2. **Sending all arrivals via Echo moves the noise; it doesn't reduce it.** The area-wide DNL change is +0.06 dB. Long Pond, Noyack and Sagg Rd get much quieter (DNL −5 to −8 dB; loudest event −10 to −16 dB; their 24 daily events above 60 dB go to zero). Sag Harbor Elementary (+1.5 dB), Northwest County Park (+2.2 dB) and Northwest Harbor (+1.1 dB) get louder. At Sag Harbor Elementary the daily count of events above 50 dB rises from about 56 to 80, and at Northwest County Park from 16 to 40.
3. **Moving arrivals from after 21:00 into the evening changes DNL by exactly 0.0 dB.** DNL's night penalty starts at 22:00, so 21:00–22:00 counts as daytime. Lden falls only 0.3–0.6 dB. What the change does do is take 10 of the roughly 13 helicopter events out of the 21:00–22:00 hour, which lowers that hour's average level by 5–17 dB at the places. The cost is a busier evening peak: 30 arrivals between 17:00 and 21:00 instead of 20, about +1.8 dB in that window (arithmetic, not a model run).

## Measures to show alongside DNL

- **The loudest single event (LAmax)**: how loud one helicopter is.
- **Number of events above 60 dB and above 50 dB per day**: how often.
- **Minutes per day above 50 dB**: how long.
- **The average level in the 21:00–22:00 hour**: for the late-arrival question.

## Results at your places

Baseline day:

| Place | DNL | Lden | Loudest event | Events/day >60 dB | Events/day >50 dB | Min/day >50 dB | Avg level 21–22h |
|---|---|---|---|---|---|---|---|
| Sagg Rd at power line | 42.7 | 45.6 | 63.6 | 24 | ~76 | 47 | 49.9 |
| Long Pond Greenbelt | 40.9 | 44.0 | 64.8 | 24 | 24 | 24 | 48.4 |
| Wainscott | 38.4 | 41.0 | 56.0 | 0 | ~48 | 33 | 44.6 |
| Sag Harbor Elementary | 37.9 | 40.2 | 56.3 | 0 | ~56 | 37 | 43.0 |
| Northwest County Park | 34.9 | 37.3 | 53.7 | 0 | 16 | 9 | 40.6 |
| Noyack | 31.5 | 34.6 | 52.1 | 0 | ~14 | 7 | 39.1 |
| Sagaponack | 29.3 | 32.1 | 45.0 | 0 | 0 | 0 | 35.9 |
| Bridgehampton School | 25.9 | 28.7 | 42.8 | 0 | 0 | 0 | 32.8 |
| Northwest Harbor | 24.0 | 26.4 | 39.8 | 0 | 0 | 0 | 29.6 |
| East Hampton HS | 22.9 | 25.5 | 39.7 | 0 | 0 | 0 | 29.1 |
| East Hampton Village | 21.5 | 24.3 | 39.3 | 0 | 0 | 0 | 28.2 |

All levels are A-weighted, in dB. The loudest event uses slow time weighting. Event counts marked ~ are read off the grid at places near a contour edge, so treat them as approximate.

Changes from the baseline (negative means quieter):

| Place | All arrivals via Echo: DNL | All via Echo: loudest event | Late arrivals moved earlier: DNL / Lden / avg 21–22h |
|---|---|---|---|
| Long Pond Greenbelt | −7.8 | −15.6 | 0.0 / −0.6 / −16.3 |
| Noyack | −8.2 | −13.4 | 0.0 / −0.6 / −17.4 |
| Sagg Rd | −5.1 | −9.7 | 0.0 / −0.5 / −12.8 |
| Wainscott | −0.9 | −1.1 | 0.0 / −0.4 / −8.2 |
| Sagaponack | −0.7 | 0 | 0.0 / −0.4 / −9.3 |
| East Hampton Village / HS | −1.1 / −0.5 | −5.2 / −5.6 | 0.0 / −0.4 / −8 to −10 |
| Sag Harbor Elementary | **+1.5** | 0 | 0.0 / −0.3 / −5.1 |
| Northwest County Park | **+2.2** | 0 | 0.0 / −0.3 / −6.5 |
| Northwest Harbor | **+1.1** | 0 | 0.0 / −0.3 / −6.4 |

Area-wide, with all arrivals on Echo:
- The DNL 45 area grows from 6.0 to 7.3 km², because the noise moves onto the Echo corridor.
- The area that hears at least one event of 60 dB or more shrinks from 23 to 16 km², and at 50 dB from 72 to 53 km². These are counted inside the study area, and both routes run past its edges.

An in-between share on Echo (say 80 %) falls proportionally between the baseline and all-Echo results for energy and event counts.

## Assumptions to confirm

- **Departure times**: the brief doesn't give them. I spread the 40 departures evenly over 07:00–22:00, which puts 8 in 19:00–22:00 and 2.7 in 21:00–22:00.
- **Representative hours**: daytime arrivals at 12:00 and the evening peak at 18:00 and 20:00. "After 21:00" is 21:30, and every flight ends before 22:00. In the late-arrival change, half the moved arrivals go to 18:00 and half to 20:00.
- **Flight profiles**:
  - Both arrival routes reach 3,000 ft at 120 kt, then fly the 2018-observed steep final: 13°, slowing at 1 kt/s to 67 kt, then a gentle flare to a hover over the reference point.
  - The Echo arrival flies at 3,000 ft rather than the agreement's 3,500 ft, so that only the route differs between the two options.
  - Departures: a Category A takeoff toward 280°, climbing at 15° and 65 kt, right turns via E1 to E2, crossing E2 at about 3,000 ft.
  - Nothing exceeds the speed or deceleration operators flew in 2018, and nothing falls outside the noise databases' ranges.
- **Where the routes are cut off**: November starts at N2 and Echo arrivals at E2, so the N1–N2 and E3–E2 legs aren't modeled. Noyack's November exposure is therefore understated a little.
- **Weather and ground**: still air at summer daytime averages (22.7 °C, 73 % RH, from the site sheet), flat grass ground, no wind and no foliage shielding.
  - With the usual southwest wind, places upwind and low to the horizon can shift by several dB. A conclusion resting on Noyack or Sagaponack deserves a wind check.
  - Ground cover hardly moves comparisons between options, but it moves absolute levels by roughly −3 to +7 dB.

## How far to trust the numbers

- **The S-76 is modeled with the S-76D's noise data.** There is none for the S-76B/C/C+. The D has a quieter rotor, so the S-76 share of the levels is probably understated. Rely on the **changes between options**, and treat absolute levels as indicative. The B407 uses its own data, from the 2017 test aircraft.
- **Steep descents are extrapolated.** The S-76D data stops at about an 11° descent, so the 13° finals and the steep initial climb use extended data, and NICEOPS warns on about 10 % of those flight states. Both arrival routes fly the same profile, so this largely cancels in the route comparison. It mainly affects levels near the field and directly under the finals.
- **Moving the late arrivals changes only the clock**, so those results are arithmetic on identical flights and don't depend on the noise model.
- **These are model predictions**, not measurements and not flight procedures anyone has approved.

The runs to reproduce this are `v3_baseline-20261203-221427`, `v3_all_echo-20261203-221527`, `v3_no_late-20261203-221609`, and the 50 dB event-count runs `v3_na50_*`. The earlier `day_*` and `na60_*`/`na50_*` runs used a mis-positioned Echo arrival and are superseded.