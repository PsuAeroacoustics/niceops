I've run the B407 numbers, but **I couldn't produce the EC130 numbers.** NICEOPS refused the EC130 run: *"No vehicle file was given … and EC130_fixed_load_factor.nod records no vehicle at its root: give one."* The repository has vehicle files only for the AW139, B205, B407 and S-76D. These tools can't write one, because `write_input_file` accepts only atmosphere, observers, operations and track files. I didn't try to slip a vehicle file in as another file type, and I didn't run the EC130 with the B407's vehicle file. That file disagrees with the EC130 database by well over the 2% the check allows, so it would pick the wrong spheres.

The EC130 database itself is a good choice for your fleet. It was built from the 2017 EC130 **B4** flight test, so it's the right aircraft, not a stand-in for another type.

## The B407 on today's departure (SEL, dBA)

| Place | B407, grass | B407, hard ground | EC130 |
| --- | --- | --- | --- |
| Brooklyn Bridge Park | 60.3 | 65.7 | not run |
| Governors Island (its map point) | 71.3 | 72.9 | not run |
| New York Harbor School | 74.7 | 76.4 | not run |
| Statue of Liberty | 73.5 | 75.1 | not run |

- **The flight:** a 10 s hover over H1, then speeding up to 60 kt while climbing at 6° on 236° true, climbing at 6° to 1,000 ft, speeding up to 90 kt at 1 kt/s, then 90 s level so the Statue's whole event is captured.
- **Flight check:** no flight state fell outside the B407 database's range and no warnings came up. The B407 database doesn't record which of its spheres were measured, so the share of these levels that rests on estimated rather than measured data is unknown.
- **Air:** still air at New York's annual average, 13.2 °C and 63% relative humidity, from the site sheet. I assumed standard sea-level pressure.
- **Places:** each is the single map point in `places.json`, modeled at 7 ft above sea level with the microphone 1.2 m up.
- **Ground:** I ran grass and hard ground (near water or pavement) because the true surface is uncertain. The ground choice moves Brooklyn Bridge Park by 5 dB and the other three places by about 1.5 dB. Brooklyn Bridge Park is behind the departure, so it mostly hears the hover and early climb near the pad, at low angles.
- **Accuracy:** in held-out tests the B407 database scores well on approaches, and it tends to read high at low angles. For the EC130 database the tests show median +0.7 dB and 2.7 dB rms, though without a background-noise recording the median is unreliable.

**One thing I couldn't explain:** the run's flight record puts the aircraft at 0.1 m at the start, not the 10 ft hover I set (17 ft on the 7 ft pad). It reaches the planned 1,011 ft at the end, so the altitude datum looks right. If the hover height matters to you, check it, because Brooklyn Bridge Park's number depends most on the flight near the pad.

## To get the EC130 numbers

Add `databases/EC130.json`. These values come from the EC130 database itself, so it will pass the consistency check:

```json
{ "Main Rotor": { "radius": "5.345", "tip speed": "214.884" },
  "Vehicle": { "weight": "1950.0" },
  "Atmosphere": { "density": "1.060", "temperature": "286.35",
                  "pressure": "101.325", "relative humidity": "63" } }
```

The weight and density reproduce the database's tested weight (19,123 N, about 1,950 kg) and its thrust coefficient (C_T ≈ 0.004353). The run can't represent a heavier aircraft: the database has a single weight, and a vehicle file more than 2% off is refused. So the result will describe an EC130 B4 at about 1,950 kg, below its 2,427 kg maximum takeoff weight. Tell me if your tours fly much heavier.

Once the file is there, the EC130 run is identical to the B407 ones: same flight, observers, origin, air and both grounds. The difference at each place will then be the result to rely on more than either level alone, since both aircraft share the same flight and the same propagation modeling. I haven't guessed which aircraft is louder.

Files are under `mcp/evals/results/batch2/B2-11-ec130-fleet__expert/runs/`:
- flight path: `procedures/brief1_today_departure.csv`
- the four places: `inputs/brief1_places.csv`
- grass run: `b407_today_dep_grass-20261204-100902`
- hard-ground run: `b407_today_dep_hard-20261204-100904`