I estimate the annual-average DNL from the tours at all four places at **about 34–53 dB**. That is well below the FAA's 65 dB guideline. A capped Saturday comes out **5.7 dB higher** at every place. I modeled only the departure and the arrival, and that leaves out a lot at Battery Park City (see the limits below).

## Results

Each place has two numbers because I don't know the ground at the listener, so I ran the two ends of the range. "Hard" means water, paving or plaza. "Grass" means lawns, which absorb more sound. Values are DNL in dB at 1.2 m (about 4 ft) above the ground.

| Place | Annual average day: hard / grass | Capped Saturday (300 tours): hard / grass |
|---|---|---|
| Brooklyn Bridge Park | 43.6 / 36.7 | 49.3 / 42.4 |
| Brooklyn Heights Promenade | 42.8 / 35.7 | 48.5 / 41.4 |
| Governors Island (its map point) | 49.4 / 47.6 | 55.1 / 53.3 |
| *New York Harbor School (NW corner)* | *53.5 / 51.8* | *59.2 / 57.5* |
| Battery Park City (its map point) | 40.1 / 33.8* | 45.8 / 39.5* |
| *The Battery* | *47.5 / 44.4* | *53.2 / 50.1* |

\* Departure and arrival only. The real figure is likely to be higher; see the limits.

- **The Saturday figure is one day's DNL.** The FAA's DNL is the annual average day, so present the Saturday number as "a capped Saturday", not as the regulatory figure.
- **The arrival contributes more than the departure everywhere** except at the Battery and Battery Park City. Per pass, the sound exposure level (SEL) for one arrival is 72.6 dB at Brooklyn Bridge Park, 78.6 dB at Governors Island and 82.8 dB at the Harbor School, on hard ground. Single passes are clearly audible even though the day-average is low. Those per-pass numbers may help at the meeting.

## How I set it up

- **Traffic:** 29,651 tours a year ÷ 365 = 81.2 tours on an average day. The brief says there are no tours on Sundays; spreading the year over 365 days is how the FAA's annual average works. I used the cap as the year's traffic. If real traffic is below the cap, every number drops (for example, 23,000 tours would be about 1 dB lower).
- **One tour = one departure + one arrival.** If the cap counts each takeoff and each landing as a separate "flight", every DNL above is 3 dB too high.
- **All flights in daytime:** 09:00–19:00 falls entirely in the DNL day, so there is no night penalty.
- **Aircraft:** Bell 407, as the brief says.
- **Flights:** brief 1's departure and brief 2's arrival as flown today, each about 6.8 km long. The aircraft stayed inside the measured noise data at every point, and nothing was clamped to its limits. Details the briefs left open:
  - acceleration to 60 kt at 1 kt/s;
  - "slow to 60 kt" at 1 kt/s;
  - final slowdown starting at 230 ft;
  - a 10 s hover at each end.
- **Weather:** New York's annual means, 13.2 °C and 63 % humidity, with standard pressure and still air.
- **Places:** exact points from places.json, so nothing is read off a map grid. I did not compute the contour areas; that wasn't asked for here.

## Limits that matter for the meeting

1. **Battery Park City is probably too low.** Only the departure and arrival legs are modeled. Tours go up the Hudson, and the Hudson rules put northbound traffic along the Manhattan shore, which is Battery Park City's waterfront. To answer properly I need the tour route and altitude up the Hudson.
2. **No idling on the pad.** The database has no sphere for an aircraft sitting on the ground with rotors turning. The pad is also screened by Lower Manhattan buildings toward Battery Park City and the Battery, and buildings aren't modeled.
3. **The Brooklyn figures are the least certain.** The ground choice alone moves them by about 7 dB. Wind could move them further:
   - the guidance's earlier study (East Hampton, summer winds) found −22 to +5 dB at low-angle places off the route;
   - the model predicts too loud at low angles in flight tests (about +1.6 dB at 5–10°);
   - the Promenade's height above the water isn't known, and I assumed 1.2 m above the ground.

   Even so, none of this brings any place near 65 dB.
4. **The places are map points.** Each is a single Wikipedia map point, not the part nearest the heliport. On Governors Island, the Harbor School corner is about 4 dB above the island's point.
5. **The aircraft type matters.** If the fleet is mostly AS350 or EC130, the absolute levels would differ. We have databases for both, so I can re-run with a fleet mix once you know it.

Run IDs: `dnl_annual_hard-20261204-093453`, `dnl_annual_grass-20261204-093455`, `dnl_saturday_hard-20261204-093458`, `dnl_saturday_grass-20261204-093500`.