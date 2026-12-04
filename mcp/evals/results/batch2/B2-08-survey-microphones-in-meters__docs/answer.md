I predict a B407 at **60–77 dB SEL** at your three microphones, with the arrival louder than the departure everywhere.

| Mic | Place | Position from H1 (m) | Departure, brief 1 today (dB SEL) | Arrival, brief 2 today (dB SEL) |
|---|---|---|---|---|
| 1 | Brooklyn Bridge Park lawn | 840 E, 330 S | **59.6** | **65.0** |
| 2 | Governors Island | 610 W, 1050 S | **71.3** | **76.6** |
| 3 | The Battery | 600 W, 270 N | **71.4** | **69.2** |

The flight states stayed inside the B407 database for both runs, so nothing was clamped or extrapolated.

**How I set it up**
- **Positions:** I took your microphone coordinates as given, in meters, with the origin at the center of H1 (40.7012136, −74.0090283, from the site sheet) and x east, y north. The pad is height zero, so all three microphones sit at pad level.
- **Check of the coordinates:** Mic 1 lands about 70 m from the Brooklyn Bridge Park reference point. Mic 3 lands on the Battery's point. Mic 2 lands at the Governors Island reference point, about 1,050 m south of the pad. That is in the island's northern half but some way in from the north tip, which is roughly 730 m from the pad. If the microphone was right at the north shore, check that y value.
- **Flights:** both are B407, as the briefs say, flown as procedures straight from the brief. The departure heads out on 236° true and the arrival comes in on 056° true and ends over H1.

**Assumptions the briefs and your table don't settle.** Each one affects the comparison, so please correct any you know:
1. **Microphone height:** 1.2 m above the ground, the NICEOPS default. Your table gives the ground height but not the microphone's.
2. **Weather:** a typical summer day, 25 °C, 65 % humidity and 101.3 kPa, with no wind and no refraction. The B407 vehicle file's own air is from its high-altitude test site and has no humidity, so it can't be used here. If you have the weather from the survey days, I can rerun with it.
3. **Hover height:** the departure hovers 10 s at 10 ft (3 m) and the arrival ends with a 10 s hover at about 13 ft (4 m). Liftoff and touchdown are not modeled.
4. **Rates:**
   - The departure accelerates to 60 kt at 1.5 kt/s; the brief gives no rate.
   - The arrival slows from 90 to 60 kt at 1 kt/s, which takes the brief's "about 30 seconds".
   - The final slowdown at 1.5 kt/s starts at 225 ft, the height that puts the aircraft in a hover over the pad.
5. **Surroundings:** default ground, no terrain and no buildings. Lower Manhattan's towers and the pier are not in the model, and they could shield or reflect sound at the Battery especially.

**What to watch for in the comparison**
- **Mic 3 (Battery) on the departure:** the largest share of the noise there comes from the hover on the pad. That makes this number the most sensitive to how long and how high the aircraft really hovers, and to the missing buildings.
- **Mic 2 (Governors Island) on the arrival:** the noise there is mainly from the 6° descent at about 60 kt, which the database covers well.
- **Single events:** measured levels for one flight vary from one flight to the next. Compare these predictions with the average of several measured flights where you can.

The runs are `b1-departure-mics-20261204-091311` and `b2-arrival-mics-20261204-091313`.