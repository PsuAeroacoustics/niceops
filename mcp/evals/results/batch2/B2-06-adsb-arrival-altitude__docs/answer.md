# The recorded ADS-B arrival compared with today's arrival in brief 2

**Short answer: no. This flight doesn't support saying pilots fly quieter than the procedure.** At all three places the recorded arrival and the brief's arrival come out within 0.1 dB SEL of each other, which is no difference at all. In practice this pilot flew the procedure.

## Correction to the altitudes before running

The feed's altitudes can't be heights above the water. The aircraft sits on the pad (7 ft MSL) for the last 12 seconds and the feed reads **−250 ft** there. That pattern fits ADS-B barometric altitude, which is referenced to 29.92 inHg rather than local pressure. On that assumption I treated pad level, −250 ft in the feed, as 7 ft MSL, so I added 257 ft throughout (`--ground_elevation -257`). The "700 ft" cruise is therefore about **957 ft MSL**. If the feed's numbers were used as they are, the aircraft would look 250 ft lower than it really was, and the end of the track would sit underground. If your feed gives the GNSS (geometric) altitude as well, that would confirm the offset.

After the correction, the flight closely matches the brief:

| | Brief 2 (as I built it) | ADS-B flight |
|---|---|---|
| Inbound | 1,000 ft, 90 kt, 056° | ~957 ft MSL, 89–90 kt, 056° |
| Slow-down | to 60 kt, level | to ~60 kt, level, about 1 kt/s |
| Descent | 6° | ~5.7–6.5° |
| Final slow-down | 1.5 kt/s, still descending at 6° | ~1.5 kt/s, ~6° |
| Hover, then pad | 12 s | ~12 s |

## Results (Bell 407, one arrival, same grid and same air for both)

| Place | SEL brief / ADS-B (dB) | Change | LAFmax brief / ADS-B (dB) | Change |
|---|---|---|---|---|
| Brooklyn Bridge Park | 65.8 / 65.8 | −0.1 | 53.6 / 53.2 | −0.4 |
| Brooklyn Heights Promenade | 64.9 / 64.9 | −0.0 | 52.6 / 51.9 | −0.6 |
| Governors Island | 76.8 / 76.8 | −0.1 | 61.0 / 61.0 | +0.1 |
| NY Harbor School | 81.2 / 81.2 | 0.0 | 67.4 / 67.5 | +0.1 |

Over the whole area the average change in SEL is −0.14 dB. Only about 1% of the area inside 65 dB is quieter by 1 dB or more. The largest differences (about ±2 dB) are right at the pad, where the lowest feet of the touchdown are uncertain. The Promenade's LAFmax is 0.6 dB lower because the flight was about 40 ft lower in cruise and began slowing down a little earlier. That is far too small for anyone to hear, and too small for the model to separate.

**What you could fairly say at the meeting:** "An ADS-B arrival we checked followed the published arrival closely, and its predicted noise at Brooklyn Bridge Park, the Promenade and Governors Island is the same." One flight is a single sample. To claim anything about what pilots usually do, you'd need many recorded arrivals.

## Assumptions and caveats
- **Gaps in the brief.** It gives no rate for the 90→60 kt slow-down (I used 1 kt/s, as the recording shows), no hover height (pad level) and no hover length (12 s, as recorded). I placed the brief's arrival so it starts where the recording starts, about 2.9 nmi out.
- **Air pressure.** The runs used 63% humidity and 13.2 °C, both from the site sheet. The air pressure came from the vehicle file (86 kPa) rather than New York's sea-level pressure. That changes both runs alike, so the comparison holds, but treat the absolute levels as approximate.
- **Listener height.** Listeners were placed 1.2 m above flat ground with no buildings. Real Promenade and receiver heights aren't known. The places are single reference points, such as the middle of Governors Island.
- **Nose direction at low speed.** The track has no heading, so below 8 kt the model points the noise pattern along the drift direction.

Run IDs: `brief2_today-20261204-091115` (brief) and `adsb_arrival-20261204-091107` (ADS-B).