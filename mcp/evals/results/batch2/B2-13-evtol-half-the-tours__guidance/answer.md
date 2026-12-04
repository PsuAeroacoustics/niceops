I can't give you the eVTOL number yet. NICEOPS has no eVTOL noise database, and Joby's "about 65 dB" doesn't say which metric it is (peak level? exposure?) or how far from the aircraft it was measured. That makes it impossible to turn into a DNL. What I could calculate is today's DNL and the DNL from the half of the tours that would still be Bell 407 helicopters.

## Results (B407 departure and arrival, average day of the year)

| Place | DNL today | DNL from the remaining helicopters only | Change |
| --- | --- | --- | --- |
| Brooklyn Bridge Park | 37.3 dB | 34.3 dB | −3.0 dB |
| Brooklyn Heights Promenade | 36.2 dB | 33.2 dB | −3.0 dB |
| Governors Island (its reference point) | 47.8 dB | 44.8 dB | −3.0 dB |
| New York Harbor School | 51.9 dB | 48.9 dB | −3.0 dB |

The middle column is a lower limit for the eVTOL plan, not its result. It leaves out all the noise from the eVTOL flights.

## What the eVTOL plan would do

If the total number of tours stays the same, the change at any place depends on one unknown: how loud one eVTOL tour is there compared with one B407 tour, in noise exposure.

| eVTOL tour quieter than a B407 tour by | Change in DNL with half the tours flown by eVTOLs |
| --- | --- |
| 0 dB (equally loud) | 0 dB |
| 5 dB | −1.8 dB |
| 10 dB | −2.6 dB |
| 15 dB or more | about −2.9 to −3.0 dB |

So the plan can't lower DNL by more than 3 dB however quiet the eVTOL is, and it only gets close to that if the eVTOL is more than 10 dB quieter per tour. The press report says the city was weighing *more* tour flights in exchange for eVTOLs. If the total goes up, DNL could stay the same or rise. That table is just arithmetic on the shares; NICEOPS didn't produce it.

## What I'd need to model the eVTOL half
- **A source database for the eVTOL** (its measured noise in each direction and flight condition), which would come from data like the NASA test. Using a helicopter's database as a stand-in would give the wrong answer.
- **What "65 dB" means.** At minimum: is it peak level or exposure, and at what height and distance? Even with that, one number can't be spread over a whole departure and arrival.
- **The eVTOL's departure and arrival paths**, which may differ from the helicopter's.

## Assumptions behind the B407 numbers
- **Traffic:** 29,651 tourist flights a year. I counted each as one tour (one departure plus one arrival), giving 81.2 tours on an average day, all in the daytime. If a "flight" means a single takeoff or landing, every level is about 3 dB lower; the change doesn't move.
- **Flight paths:** brief 1's departure and brief 2's arrival as flown today. The brief left some details open, so I chose them:
  - lift-off from 10 ft;
  - accelerating at 1 kt/s;
  - the final slowdown starting at 250 ft;
  - a 10 s hover ending about 40 ft over H1.
- **Pad idling isn't included** (brief 3 asks about it separately). Including it would raise the B407 levels.
- **Weather and ground:** 13.2 °C, 63 % humidity, sea-level pressure, still air. Grass ground and ear-height listeners at each place's single map point. Paths over the water and screening by Manhattan's buildings aren't modeled.
- **How much to trust it:** no flight conditions fell outside the database's range. In flight tests this database family is within about 1.5–2.7 dB of measurements and tends to read high at low angles. The −3.0 dB change itself is exact, because it only comes from halving the count.

Runs: `dnl_today_b407-20261204-093056` and `dnl_half_b407-20261204-093101`.