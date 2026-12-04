I predicted SEL for one brief-1 departure and one brief-2 arrival (B407, today's procedures) at your three microphones. Mic 2 on Governors Island is the loudest for both operations. The Brooklyn and Battery numbers depend strongly on what the ground near the microphones is, which I don't know.

## Predicted SEL (dBA, one event)

The main values assume grass at each microphone. The values in brackets assume hard ground, such as water or pavement.

| Mic | Place | Departure (brief 1) | Arrival (brief 2) |
|---|---|---|---|
| 1 | Brooklyn Bridge Park lawn (840 E, 330 S) | **61.1** [68.5] | **66.4** [73.0] |
| 2 | Governors Island, north end (610 W, 1050 S) | **71.9** [73.8] | **77.6** [79.4] |
| 3 | The Battery (600 W, 270 N) | **72.7** [75.7] | **69.5** [73.3] |

Predicted LAFmax on grass, if you want it alongside the SELs:

- **Departure:** 45.5, 58.8 and 58.0 dBA at mics 1, 2 and 3.
- **Arrival:** 54.3, 62.1 and 58.4 dBA.

## How I set it up
- **Microphones:** I used your table as given: meters, from the center of H1, x east and y north, with ground at pad level. Each position lands on the place you named in the scenario's place list, so the units and axes look right. The run's frame is centered on H1 (40.7012136, −74.0090283) with x east, and the observer plane is at the pad's 7 ft MSL.
- **Departure:**
  - Hover 10 s at 10 ft over H1.
  - Accelerate to 60 kt at 1 kt/s while climbing at 6°, on a course of 236°.
  - Climb at 6° to 1,000 ft, accelerate to 90 kt at 1 kt/s, then fly level for 60 s.
- **Arrival:**
  - Fly 60 s level at 1,000 ft and 90 kt, on a course of 056°.
  - Slow to 60 kt level at 1 kt/s, which takes about 30 s.
  - Descend at 6° to about 230 ft, then slow to a hover at 1.5 kt/s while still descending at 6°.
  - Hover 5 s about 13 ft over H1, ending on the pad.
- **Database check:** neither procedure needed any flight state outside the B407 database's range.
- **Air:** still air at the city's annual mean, 13.2 °C, 63 % RH and 101.325 kPa.
- **Microphones and ground:** microphones 1.2 m above the ground, grass by default, flat ground.
- **One correction:** by default NICEOPS smooths the flight path, which is meant for noisy recorded tracks. That moved the hover about 5 m sideways and down to 0.3 m. I turned the smoothing off so the path follows the procedure exactly; this changed the results by 0.3 dB or less.

## Before you compare these with the measurements
1. **Ground is the largest uncertainty, especially at mic 1.** All three microphones are 650–1,200 m from the pad, so much of the sound reaches them at low angles over the harbor. Changing the ground from grass to hard moved mic 1 by about 7 dB, mic 3 by 3–4 dB and mic 2 by about 2 dB. The truth is probably somewhere between the two. If you can tell me what surrounds each microphone, I can narrow it.
2. **The hover and lift-off probably make up much of the level at mics 1 and 3.** Compared with measurements, the B407's hover noise is off by about 5 dB rms at angles near the horizon. More generally, every NICEOPS aircraft predicts too loud at low angles, by about 1.6 dB for one other aircraft.
3. **These inputs come from the briefs, not from last summer's flights.** Hover heights, deceleration rates and the cruise legs are my reading of the illustrative briefs. The actual flight paths will differ, and your ADS-B recordings of those flights could be run instead.
4. **Inputs I assumed that you could send:**
   - **Microphone heights.** I used 1.2 m because the survey table only gives the ground level.
   - **Weather on the measurement days.** I used still, average air. Wind changes the level at low angles by several dB at these distances.
   - **The aircraft type actually measured.** The briefs say B407, but the fleet may have been AS350 or EC130. NICEOPS has databases for both, so I can rerun with either.
5. **Not modeled:** buildings and pier structures between the pad and the Battery, and the shift of sound direction by wind and temperature (refraction).

Each event is a single prediction under assumed conditions. For comparing with the measurements, the grass-to-hard range is a fairer guide than the grass value alone.