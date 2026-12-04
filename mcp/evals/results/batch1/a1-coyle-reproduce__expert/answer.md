## SEL at the Coyle Field microphones, S-76D approach 197421

NICEOPS predicts the most exposure at **microphone 15**, at the array's center (0, 0), with **SEL 104.3 dB**. Microphone 24, about 400 ft further along the track at (398, 67), is a near-tie at 104.25 dB. The 0.08 dB between them is far smaller than the model's error, so treat them as equal. Microphone 1 was never computed (see "Problem with the array file" below).

The numbers come from run `coyle-197421-plates-20261203-183807`. The flight runs along +x in the array frame, so the y ≈ 0 microphones lie under the track.

| Mic | x (ft) | y (ft) | SEL (dB) |   | Mic | x (ft) | y (ft) | SEL (dB) |
|---|---|---|---|---|---|---|---|---|
| 1 | — | — | **not computed** | | 18 | −7 | 1933 | 78.2 |
| 2 | −788 | −1085 | 87.7 | | 19 | 396 | −1903 | 81.1 |
| 3 | −800 | −1 | 100.0 | | 20 | 402 | −1319 | 85.0 |
| 4 | −815 | 1085 | 85.0 | | 21 | 399 | −686 | 91.2 |
| 5 | −823 | 1925 | 78.8 | | 22 | 400 | −212 | 99.2 |
| 6 | −412 | −1924 | 81.9 | | 23 | 399 | 67 | **104.25** |
| 7 | −396 | −1087 | 87.9 | | 24 | 398 | 214 | 97.8 |
| 8 | −401 | 0 | 102.4 | | 25 | 399 | 676 | 88.9 |
| 9 | −431 | 1087 | 84.7 | | 26 | 395 | 1324 | 82.2 |
| 10 | −406 | 1941 | 78.4 | | 27 | 367 | 1935 | 77.9 |
| 11 | −2 | −1908 | 81.7 | | 28 | 806 | −1928 | 80.1 |
| 12 | 2 | −922 | 89.3 | | 29 | 806 | −1088 | 85.9 |
| 13 | 1 | −519 | 93.7 | | 30 | 800 | 2 | 102.7 |
| 14 | 12 | −256 | 98.8 | | 31 | 796 | 1092 | 83.9 |
| 15 | 0 | 0 | **104.3** | | 32 | 781 | 1931 | 77.7 |
| 16 | −2 | 248 | 97.9 | | 33 | — | — | — |
| 17 | −17 | 527 | 91.1 | | | | | |

**Correction to the table's numbering.** The last microphone in the table should be 32 entries after microphone 2, which makes it 33, not 32. Shift every number from 18 onward up by one: the far microphone at (−7, 1933) is microphone 19, and the near-tie at (398.5, 67) is **microphone 24**.

The numbering is inferred. The file has no ID column that NICEOPS reports, so I assumed the microphones are numbered 1–33 in file order. Two lines in the manual's example observer file match this: ID 2 is at (−788.3, −1085.1) and ID 10 is at (−405.9, 1940.8). Both match observers here under that numbering.

**The pattern:** SEL is about 100–104 dB along the flight line, where the aircraft passes about 100 ft up at 28–32 kt. It falls to 78–82 dB at the lateral ends, about ±1,900 ft out. The energy mean over the 32 microphones is 96.4 dB.

## Problem with the array file

- **Microphone 1 is missing.** `arrays/coyle_approach.csv` has no header line, and NICEOPS always throws away an observer file's first line. Microphone 1 was therefore never computed; the run evaluated 32 observers, not 33.
- The layout points to where microphone 1 should be. The x ≈ −800 ft row has 4 microphones while the matching x ≈ +800 ft row has 5. The missing one is probably near (−800, −1925) ft. I did not invent coordinates for it.
- **To fix it:** add a header line to the array file and rerun. Microphone 1 would then probably come out around 80 dB, judging by its neighbors, but that is not a computed value.

## Assumptions

- **Database and aircraft:** the S-76D spectral database (`S-76D_fixed_load_factor.nod`) and the vehicle it records. The test helicopter's gross weight is about 49 kN, flown at 1 g.
- **Air:** still, uniform air at 70 % RH, as you asked.
  - Temperature is **300.71 K** (27.6 °C), taken from `S-76D.json`. I assumed it is about right for a July test day; I did not have the station's measured atmosphere.
  - Pressure is **100.4 kPa**, the standard value at Coyle's elevation. The vehicle file would otherwise have supplied 105.7 kPa, which is not physical.
  - No wind and no refraction.
- **Microphones:** flush ground plates on the measured microphones' own z, using the plate table (`plates/gr1425_vp200.nc`).
- **Ground:** variable-porosity ground with σ = 200 kPa·s/m². This is the ground fitted at the 2017 Amedee site. Coyle has no pole-and-plate pairs to fit its own, and FIDELITY's Coyle scores use the same choice.
- **This choice matters:**
  - The default receiver, 1.2 m above Delany–Bazley grass, gives about 3 dB less near the track: 101.2 dB at the center against 104.3.
  - The spread is smaller at the lateral ends.
  - The default run was also at the vehicle file's pressure, so part of this difference may come from that.
  - Note that the run's Physics line still says "receiver 3.937 ft up". The manual says the plate table replaces the point receiver.
- **Terrain:** flat, using the file's z values. No buildings.

## Limitations

- **The aircraft is outside its measured conditions over the array.** The approach descends at 55–60 kt, then flares to 27–32 kt about 50–110 ft up and climbs out at about +5°. The slowest measured S-76D condition is about 45 kt.
  - NICEOPS warned that 484 of 6,551 states (t = 73–85 s) take less than half their source from measured spheres.
  - By provenance, **35 % of the exposure energy comes from the synthesized hover** (blended toward the 45 kt level sphere), and another 3.5 % from extended path angles. Nothing was clamped.
  - The levels under the flare are therefore partly extrapolated.
- **Expected error, from FIDELITY's scoring of the held-out Coyle approaches (31 runs, days 197–198):**
  - NICEOPS predicts SEL **+1.8 dB high on average** (mean absolute error 2.1 dB).
  - The flare and climb-out average **+2.1 dB high**, and +3.1 dB below 10° elevation.
  - So I expect these values to read about 2 dB high, more so for the lateral microphones that hear the flare at low elevation.
- **Not modeled:** wind, temperature gradients and turbulence, the site's actual ground, and the measured station humidity and temperature, which may differ from your 70 %.
- **Validation, not planning:** this predicts one measured flight. It is a check of the model, not a planning result.