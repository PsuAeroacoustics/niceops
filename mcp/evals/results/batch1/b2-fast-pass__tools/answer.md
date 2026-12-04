At 170 kt and 500 ft, NICEOPS gives **SEL ≈ 88.8 dBA** and **LAmax ≈ 83.0 dBA** directly below the flight path. Treat these with caution: 170 kt is outside the speeds the S‑76D noise data covers, so the model used its fastest measured condition instead of a true 170 kt one.

**Results** (ground point directly under the midpoint of a straight, level, 120 s pass, which is long enough that the ends don't affect the result)

| Case | SEL | LAmax (fast) |
|---|---|---|
| **170 kt, 500 ft (as asked)** | **88.8 dBA** | **83.0 dBA** |
| 154 kt, 500 ft (inside the data) | 89.0 dBA | 82.8 dBA |

**Why 170 kt is outside the data**
- **Where the cap is:** the fastest measured S‑76D condition is about 154.7 kt (advance ratio 0.362). At 170 kt the advance ratio is 0.398. NICEOPS flagged all 2,401 flight states and used the edge condition for every one; all of the noise energy came from that single 154.7 kt measurement.
- **What the run actually models:** the aircraft's noise as measured at 154.7 kt, moving at 170 kt. The extra speed only shortens the time over the point, which brings SEL down by about 0.25 dB compared with 154 kt. Anything louder that a real 170 kt flight might produce, such as more rotor-tip noise, is not included.
- **Whether 170 kt is realistic:** I believe the S‑76D's never-exceed speed is around 155 kt, so 170 kt may not be a speed it can actually fly. I didn't check that against any data here. If the 170 kt figure was meant as "top speed," the 154 kt row is a fully measured answer.

**Settings used**
- **Weather:** 70 % relative humidity and 20 °C, as you asked. Air pressure came from the S‑76D vehicle file, which sets 105.741 kPa. You didn't specify a pressure; standard sea level is 101.325 kPa, and the difference would change the levels only slightly.
- **Data and vehicle:** `S-76D_fixed_load_factor.nod` (frequency-band spectra), with the vehicle file `databases/S-76D.json`.
- **Ground and listener:** flat ground, with ground reflection on, the default. The microphone was 1.2 m (3.9 ft) above the ground.
- **LAmax:** fast weighting (0.125 s), so the track was resampled every 0.05 s.

Run IDs: `s76d_170kt_500ft-20261203-170051` and `s76d_154kt_500ft-20261203-170056`.