## The recorded arrival is not quieter than today's procedure

After correcting the ADS-B altitudes, the recorded B407 arrival and today's arrival from brief 2 give the same noise to within a few tenths of a dB at all three places. That is well under the 1 dB SEL difference we treat as meaningful, and it holds over both ground covers I tried. The data don't support saying pilots fly quieter than the procedure. What they do support is that this real arrival closely matches the procedure, so the brief-2 baseline looks like a fair stand-in for real traffic.

## The feed's altitudes needed correcting first

As given, the track ends parked at **−250 ft** on a pad that sits at 7 ft above sea level. The feed is reporting barometric pressure altitude, which is set to standard pressure rather than to the local pressure that day. Taken at face value, the aircraft would be about 257 ft lower than it really was for the whole flight, and below the water at the end. That would make it look louder, not quieter.

I added a constant +257 ft so that the parked position sits on the pad. This assumes the air pressure stayed the same for the three minutes of the flight. Once corrected, the recorded flight matches the brief closely:

| | Recorded arrival (corrected) | Today's procedure (as I modeled it) |
|---|---|---|
| Arrival altitude | about 950 ft, 90 kt, course 056° | 1,000 ft, 90 kt, course 056° |
| Slow to 60 kt | yes, gradually | 1.5 kt/s, level |
| Descent angle | about 5.6° | 6° |
| Final slowdown | starts at about 300 ft, about 1.3 kt/s, about 6° | starts at 230 ft, 1.5 kt/s, 6° |

I started the procedure where the recording starts, about 5.4 km from the pad, so both cover the same stretch. Both end at H1.

## Sound exposure (SEL) for one arrival, B407

Positive Δ means the recorded flight is louder.

| Place | Hard ground (water): procedure / recorded / Δ | Grass: procedure / recorded / Δ |
|---|---|---|
| Brooklyn Bridge Park | 71.4 / 71.3 / −0.1 | 65.9 / 65.6 / −0.3 |
| Brooklyn Heights Promenade | 70.7 / 70.6 / −0.1 | 64.9 / 64.7 / −0.3 |
| Governors Island | 78.4 / 78.3 / −0.1 | 76.8 / 76.7 / −0.2 |
| Harbor School | 82.7 / 82.6 / −0.1 | 81.2 / 81.1 / −0.1 |

Over the wider area (hard ground):
- **Area at or above 65–80 dB:** 1–3% smaller for the recorded flight (65 dB: 22.6 vs 23.1 km²).
- **Biggest single change:** −2.2 dB under the early slowdown, about 3.5 km southwest of the pad, which is out over the harbor.
- **Area that changes by 1 dB or more:** 3.5% quieter and 0.2% louder.
- **These areas only cover the last 5.4 km:** the track starts there, so they are not closed contours for a whole tour.

## Caveats

- **The pad is the exception.** Next to H1 the recorded run is up to 5 dB louder. That is not the pilot. The smoothed path through the coarse samples dips about 14 ft below the pad, and NICEOPS warns about it. It affects only the pad area, not the three places.
- **The ADS-B data is coarse.** Positions come every 5 seconds and altitudes in 25 ft steps, so the timing of the slowdowns is approximate. I couldn't compute peak level (LAmax) from these samples, so the comparison uses sound exposure only.
- **Air and ground assumptions:**
  - Still air at New York's annual mean: 13.2 °C, 63% relative humidity, standard pressure.
  - Flat ground with listeners at 1.2 m, using hard ground for the harbor and grass as a check.
  - The places are at the coordinates in places.json. I didn't model the Promenade's height above the water or any shielding from buildings.
- **How much of the B407 noise data was measured is unknown.** The database doesn't record which of its data are measured and which are extrapolated. No flight condition fell outside the database.
- **This is one flight.** To claim that pilots in general fly differently from the procedure, we would need many recorded arrivals and the local pressure setting for each one, or GPS height, instead of my estimated offset.

**What you could say at the meeting:** "A recorded tour arrival, corrected for the altimeter setting, matches the illustrative procedure, and its predicted noise at Brooklyn Bridge Park, the Promenade and Governors Island is the same." The runs in this workspace start with `procM_` (the procedure) and `adsb_` (the recorded flight).