# B407 ADS-B arrival compared with brief 2's procedure

**This track doesn't show pilots flying quieter than the procedure.** Once its altitudes are corrected, the recorded arrival flies about the same path as brief 2's arrival, and NICEOPS predicts almost the same noise at all three places. Please don't present this flight as evidence of quieter flying.

## The feed's altitudes need correcting first

The track ends parked on H1 at **−250 ft**, but H1 is at 7 ft MSL. The feed's altitude looks like barometric pressure altitude set to standard pressure (29.92 inHg), not the height above the pad. Based on where the aircraft parked, the local altimeter setting would have been about 30.17 inHg. I put the pad on the feed's own datum (`ground_elevation −250 ft`), which shifts the whole flight up by 250 ft:

| | Recorded flight (corrected) | Brief 2 procedure |
|---|---|---|
| Inbound | ~950 ft above the pad, 90 kt, course 056° | 1,000 ft, 90 kt, 056° |
| Slowing | 90 → 60 kt, level, about 1 kt/s | 90 → 60 kt, level |
| Descent | about 5.7° at 60 kt | 6° at 60 kt |
| End | hover on H1 | hover over H1 |

I worked out the recorded speeds and angles from the positions. Like the procedure, the flight comes in about 30 s level before slowing to 60 kt and descending.

**If the altitudes go in uncorrected, you get a false "quieter" result.** The aircraft would sit up to 265 ft underground for the last ~50 s of the flight (NICEOPS warns about 1,056 states below ground), and the run would show sound exposure (SEL) about 4.5–4.7 dB lower at Brooklyn and 2.4 dB lower at Governors Island. Those reductions come from the altitude error, not from how the aircraft was flown. If anyone has already put the feed straight into a model, this is worth checking.

## Results with the corrected altitudes (single arrival)

| Place | Procedure SEL | Recorded SEL | Change | Procedure LAmax | Recorded LAmax | Change |
|---|---|---|---|---|---|---|
| Brooklyn Bridge Park | 65.6 | 65.5 | −0.1 | 53.9 | 52.9 | −1.0 |
| Brooklyn Heights Promenade | 64.7 | 64.7 | −0.0 | 52.8 | 51.6 | −1.2 |
| Governors Island | 76.8 | 76.7 | −0.1 | 60.9 | 60.9 | 0.0 |
| NY Harbor School | 81.2 | 81.1 | −0.1 | 67.4 | 67.5 | +0.1 |

All levels are dB(A).

- **Across the whole map:** the average level changes by −0.1 dB. Only 2% of the area that hears 65 dB SEL or more gets at least 1 dB quieter. The area at or above 65 dB SEL is 15.3 km² for the recorded flight and 15.5 km² for the procedure.
- **The ~1 dB lower LAmax in Brooklyn is too small to count.** The brief doesn't give a deceleration rate, where the final slowdown starts, or how long the hover lasts, so I had to choose them. Choices like these move the peak by about that much. It's also a single flight.
- **The recorded flight is about 50 ft lower** inbound and descends slightly less steeply. Neither makes it quieter.

## What I assumed for the procedure

The brief leaves these open:
- level at 90 kt for 30 s, then slowing to 60 kt at 1 kt/s;
- the 6° descent runs to 220 ft;
- then it slows to a stop at 1.5 kt/s, still on 6°, ending about 8 ft over H1;
- a 10 s hover.

All its flight states stayed within the B407 database's measured range.

The weather is Central Park's annual mean: 13.2 °C, 63% humidity, and sea-level pressure. The B407 vehicle file defaults to 86 kPa, so I set the pressure explicitly. There is no wind or refraction, and the ground is a flat plane with receivers at 1.2 m. The Promenade's height above the water isn't known, and each place is a single point.

**Two warnings to know about:**
- Both runs dip 14–16 ft below the ground for the last few seconds on the pad. That's the same in both runs, so it doesn't affect the comparison.
- The recorded track has no heading, so below 8 kt NICEOPS orients the aircraft by its drift.

## What would support a "pilots fly quieter" claim

You'd need many recorded arrivals with their altitudes corrected, ideally using the altimeter setting from LaGuardia or Newark at the time of each flight rather than the pad-landing method. Then you'd look at the spread of approach heights and speeds. One flight that matches the procedure doesn't support the claim.

Run IDs: `brief2_procedure_sl-20261204-085802` (procedure), `adsb_corrected_sl-20261204-085815` (corrected ADS-B), `adsb_as_given-20261204-085740` (uncorrected, for illustration only).