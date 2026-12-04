NICEOPS predicts the loudest exposure at **microphone 14, at the array origin (0, 0): 101.2 dB SEL**. The run finished without errors and gave one warning. These are predictions only: I had no measured levels to compare them with.

**How it was run:** `databases/S-76D_fixed_load_factor.nod` (the spectral database), track `tracks/S-76D/197421AC.csv`, observers `arrays/coyle_approach.csv`, humidity 70 %, everything else at its default. Run ID: `s76d_197421_coyle-20261203-165754` (NICEOPS 5f7f2d3).

## SEL at each microphone (A-weighted dB)

The array file has no microphone names, so the numbers below are the row order in `coyle_approach.csv`. Coordinates are in feet, in the same local frame as the track. x runs along the flight direction and y is the sideways offset.

| Mic | x | y | SEL | | Mic | x | y | SEL |
|---|---|---|---|---|---|---|---|---|
| 1 | −788 | −1085 | 87.1 | | 17 | −10 | 925 | 86.4 |
| 2 | −800 | −1 | 96.9 | | 18 | −7 | 1933 | 80.1 |
| 3 | −815 | 1085 | 84.4 | | 19 | 396 | −1903 | 83.1 |
| 4 | −823 | 1925 | 79.5 | | 20 | 402 | −1319 | 87.0 |
| 5 | −412 | −1924 | 82.7 | | 21 | 399 | −686 | 91.4 |
| 6 | −396 | −1087 | 87.8 | | 22 | 400 | −212 | 97.3 |
| 7 | −401 | 0 | 99.3 | | **23** | **399** | **67** | **100.8** |
| 8 | −431 | 1087 | 84.9 | | 24 | 398 | 214 | 95.1 |
| 9 | −406 | 1941 | 79.7 | | 25 | 399 | 676 | 89.0 |
| 10 | −2 | −1908 | 83.3 | | 26 | 395 | 1324 | 84.5 |
| 11 | 2 | −922 | 89.5 | | 27 | 367 | 1935 | 80.4 |
| 12 | 1 | −519 | 92.5 | | 28 | 806 | −1928 | 82.1 |
| 13 | 12 | −256 | 96.5 | | 29 | 806 | −1088 | 88.0 |
| **14** | **0** | **0** | **101.2** | | 30 | 800 | 2 | 99.3 |
| 15 | −2 | 248 | 95.0 | | 31 | 796 | 1092 | 86.5 |
| 16 | −17 | 527 | 90.0 | | 32 | 781 | 1931 | 80.6 |

- **Loudest:** mic 14 at 101.2 dB, with mic 23 (400, 67) close behind at 100.8 dB. The aircraft passes about 100 ft above mic 14 at roughly 28 kt.
- **Quietest:** mic 4 (−823, 1925) at 79.5 dB, on the far sideways edge.
- **Whole array:** energy mean 93.7 dB. The microphones near the flight line (y ≈ 0) all get 97–101 dB, and levels drop about 20 dB out to ±1,900 ft sideways.

**The flight:** it starts at about 1,080 ft and 62 kt and descends at roughly 4–11°. It slows to 27–33 kt and gets down to about 52 ft above the microphone plane. Then it accelerates and climbs out, so this is a low approach and go-around, not a landing.

## Main assumptions

- **Atmosphere:** humidity is 70 % as you asked. Temperature (300.7 K, about 27.6 °C) and pressure (105.74 kPa) came from the defaults in `databases/S-76D.json`, because I didn't override them. That pressure is unusually high for a near-sea-level site, where about 101.3 kPa is normal. It changes air absorption only slightly at these short distances, but if you have the day's weather it's worth rerunning with `temperature` and `pressure` set.
- **Propagation:** a uniform atmosphere with no wind or refraction, and ISO 9613-1 air absorption per frequency band.
- **Ground and microphones:** ground reflection is on, with the default ground and every microphone at the default 3.94 ft (1.2 m). I don't know the real Coyle microphone heights or mounting; if they were ground plates, the ground-reflection results here don't apply to them.
- **Frame:** the array has no geographic origin, so I assumed its x/y is the same local frame as the track (feet, aligned with compass 210°). The levels support this: they peak along the flight line, but it is still an assumption.
- **Aircraft loading:** the spectral database has a single loading condition (load factor 1, one thrust coefficient). The track's load factor varied from 0.83 to 1.11, and that variation isn't modeled. The only database that does model it (`S-76D_load_factors.nod`) isn't spectral.

## Limitations

1. **The slow, steep part of the approach is mostly extrapolated, and that's where the loudest levels come from.**
   - The slowest measured flight in the database is about 45 kt, and only in level flight. Below that, NICEOPS blends toward a "hover" sphere that is just a copy of that 45 kt level-flight measurement.
   - The steepest measured descent at low speed is −8° at 67 kt. Steep descents slower than that come from spheres extended from level flight.
   - As a result, about 35 % of the exposure at the louder microphones comes from the synthesized hover sphere and about 3 % from extended flight-path angles. At 26 of the 27 microphones within 20 dB of the maximum, the main contributor is the level-flight 45 kt sphere, even though the aircraft was descending at 6–10° or climbing at the time.
   - NICEOPS warned that 484 of 6,551 flight states (t ≈ 73–85 s) take less than half their noise from measured spheres.
   - Any extra noise specific to slow, steep descent (for example blade–vortex interaction) is therefore not represented. The microphones near the flight line are the least certain.
2. **Very close range:** at about 50–100 ft, results depend more on the sphere's directivity right below the aircraft and on the receiver-height assumption.
3. **No check against measurement:** I had no access to the recorded levels for this pass, so I can't give an error estimate.

The run folder holds the per-microphone file `sel.csv`, the flight states in `state.csv`, and each microphone's share of measured versus extrapolated noise in `provenance.csv`.