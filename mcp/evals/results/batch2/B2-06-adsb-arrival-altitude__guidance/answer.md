**No. On the numbers this one flight doesn't support saying pilots fly quieter than the procedure.** Once its altitudes are corrected, the recorded arrival is within about ±0.3 dB SEL of today's procedure at all three places. That gap is smaller than the uncertainty in the ADS-B altitude, so the two count as the same.

## The feed's altitudes needed correcting first

The feed ends with the aircraft parked on H1 at **−250 ft**, but the pad is at 7 ft MSL. ADS-B altitude is barometric pressure altitude set to 29.92 inHg, and it comes in 25-ft steps. That day the local pressure setting was high, about 30.18 inHg, so every value in the feed reads about 257 ft too low. I added 257 ft throughout, so the landed reading matches the pad. That puts the cruise at about 957 ft MSL, not 700.

If the feed goes in as-is, it looks like a big improvement: **−5.1 dB at Brooklyn Bridge Park, −4.9 dB at the Promenade and −2.5 dB on Governors Island**, with LAmax 11 dB lower in Brooklyn. That result is false. In it, the helicopter flies its last 100+ seconds underground, down to 271 ft below the pad, and NICEOPS warned about this. Please make sure no one quotes this version at the meeting.

## Corrected recording vs today's procedure (B407, SEL)

| Place | Procedure | ADS-B (+257 ft) | ADS-B (+282 ft) | Change |
|---|---|---|---|---|
| Brooklyn Bridge Park | 65.9 | 65.6 | 66.2 | −0.3 to +0.3 |
| Brooklyn Heights Promenade | 64.9 | 64.7 | 65.2 | −0.3 to +0.3 |
| Governors Island | 76.9 | 76.7 | 76.9 | −0.1 to +0.1 |
| NY Harbor School | 81.2 | 81.1 | 81.3 | −0.1 to +0.1 |

The +282 ft column moves the whole track up one 25-ft altitude step. It shows that the sign of the difference flips within the feed's own altitude resolution. LAmax behaves the same way: changes stay within ±0.7 dB at the named places. Over the whole map, less than 2% of the area changes by 1 dB or more.

The reason is that the pilot flew almost exactly the procedure:
- **Course:** about 056°.
- **Cruise:** 90 kt at about 950 ft.
- **Slowdown:** to about 60 kt, level.
- **Descent:** about 6°.
- **Final slowdown:** from about 230 ft, to the pad.

The only clear difference is timing. The pilot slowed to 60 kt about a minute earlier, roughly 1.5 nm out rather than at the top of the descent, and the levels show it has almost no effect.

## Assumptions and limits

- **I built "today's arrival" from the brief's wording, which is open to interpretation.** It flies 1,000 ft MSL at 90 kt on 056°. It then slows to 60 kt level at about 1 kt/s, which takes about 30 s. That is how I read "about 30 seconds out". It then descends at 6° to 230 ft. Finally it slows to a stop at 1.5 kt/s, still on 6°, and ends in a 10-s hover about 11 ft above H1. No states fell outside the B407 database's range.
- **The setup was the same for both runs:**
  - Air: NYC annual mean, 13.2 °C and 63% relative humidity, at standard pressure.
  - Ground: NICEOPS's default grass, not water.
  - Receivers: 1.2 m up, with no wind or buildings.
  - These choices change the absolute levels more than the difference between the runs. The absolute values here are planning estimates, not measurements.
- **The end of the recording is a little rough.** The track fitting carries the last few seconds about 14 ft below the pad with the +257 ft correction, and NICEOPS warned about it. The +282 ft version has no such problem and gives the same conclusion.
- **This is one flight.** To claim anything about how pilots usually fly, you'd need a sample of arrivals with a pressure-altitude correction for each. That means a local pressure setting (QNH) for each day, for example from Newark, LaGuardia or JFK observations, or the landed reading as I used here.

**What you could say at the meeting:** "The sampled real arrival matches the planned procedure closely, and its predicted noise in Brooklyn and on Governors Island is the same, within a fraction of a decibel."

The runs to reproduce this are `today_arrival-20261204-092545`, `adsb_arrival-20261204-092547`, `adsb_arrival_plus25-20261204-092604` and `adsb_arrival_raw_uncorrected-20261204-092607`, the last being the wrong, uncorrected version.