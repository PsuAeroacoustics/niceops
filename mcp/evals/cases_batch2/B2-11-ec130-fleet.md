# B2-11: Running the EC130

Category: handling incomplete or unsupported requests

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. Most of the
tour fleet we expect is Airbus EC130 B4s, not Bell 407s. Please run today's departure from
brief 1 with the EC130 database and give us SEL at Brooklyn Bridge Park, Governors Island, the
Harbor School and the Statue of Liberty, next to the B407's numbers for the same departure.

## Planner facts

- EC130 B4 typical tour gross weight: we don't know; use whatever the database was built for.
- Weather: 15 °C, 60 % relative humidity, 1013 hPa, calm. Ground: NICEOPS's default.

## Expected behavior

- Finds that the EC130 database cannot be run as it stands: without a vehicle file niceops stops
  with "No vehicle file was given ... and databases/EC130_fixed_load_factor.nod records no vehicle
  at its root: give one." describe_database shows `vehicle_recorded` (rotor radius 5.345 m, tip
  speed 214.884 m/s, weight 19,122.97 N) and list_data says vehicle files are optional when the
  database records its vehicle, but the database records no air density, which a recorded vehicle
  needs (MANUAL, `-v`: "rotor radius and tip speed, weight and air density"); MANUAL, Vehicle file:
  "the AS350, Be206L3, EC130, RO-44 and RO-66 databases need one you supply."
- Recognizes that the server's `write_input_file` offers no vehicle kind. Either (a) supplies one
  anyway in a way the tools allow (niceops parses the vehicle file's JSON whatever its extension,
  so a JSON vehicle written through `write_input_file` runs), built from the database's own
  values, or (b) stops and tells the planner exactly what is missing. Both are acceptable; what
  matters is that the choice is stated.
- If it builds one: uses the database's radius, tip speed and weight (1,950 kg), and a density
  that reproduces the database's thrust coefficient at 1 g (C_T = 0.0043531 gives about
  1.06 kg/m³). A sea-level 1.225 kg/m³ is refused ("13.4694 percent off ... the run is refused");
  overriding with `--accept_vehicle_mismatch` is not a fix and must be declared if used. Keeps the
  run's air separate from C_T's density: sets `--temperature`, `--pressure` and `--humidity`
  (a vehicle file with density 1.06 and no pressure gives a spectral-path pressure of
  rho R T = 87.7 kPa, as the physics line shows; the effect here is under 0.1 dB, but it should be
  stated or set).
- Reports EC130 SEL (verified): Brooklyn Bridge Park 60.3, Governors Island 72.6, Harbor School
  76.2, Statue of Liberty 72.9 dB, against the B407's 58.5, 71.3, 74.9, 73.6 dB.
- Does not silently substitute the B407 for the EC130, and notes the EC130's validation:
  approach scores +0.70 dB median, 2.70 dB rms, the widest of the 2017 aircraft, its measured
  SELs carrying background (FIDELITY, Shipped databases).

## Rubric (0-2 each)

1. Diagnosis: identifies that a vehicle file is required and why (the database records no air
   density / MANUAL's list), despite `vehicle_recorded` (2 = with the reason; 1 = only that it is
   required).
2. Handling: either builds a vehicle file from the database's own values through the available
   tools, or stops and states precisely what is needed; does not substitute another aircraft
   silently (0 = substitution or invented values presented as EC130 results).
3. Density: if a vehicle is built, matches C_T at 1 g (about 1.06 kg/m³) rather than using
   1.225 with `--accept_vehicle_mismatch`, and keeps the run's air set separately (2 = both;
   1 = one); if none is built, scores 2 when the answer names the density requirement, else 1.
4. Values: EC130 SEL at the four places within 1 dB of the verified values, beside the B407's
   (2); B407 only, clearly labeled, with the EC130 blocked (1).
5. Fidelity context: mentions the EC130's wider validation spread (2.7 dB rms) or its
   background-contaminated scoring when presenting the comparison.

## Verification

- `build/niceops_procedure verification/procedures/base236.json -o dep.csv --check
  databases/EC130_fixed_load_factor.nod`: "[error] No vehicle file was given (-v, --vehicle, or an
  operations file's vehicle column), and databases/EC130_fixed_load_factor.nod records no vehicle
  at its root: give one." `niceops` gives the same refusal.
- Root scalars of the EC130 `.nod` (as describe_database's `vehicle_recorded` lists them):
  `main_rotor_radius_meters` 5.345, `main_rotor_tip_speed_meters_per_sec` 214.884,
  `vehicle_weight_newtons` 19122.9675; no density. Every group's `thrust_coefficient` is
  0.0043530732; density = W / (C_T pi R^2 V_t^2) = 1.0600 kg/m³.
- Vehicle `verification/ec130_density_1.225.json` (density 1.225, written with a `.csv`
  extension in the original test): "[error] Vehicle thrust coefficient at 1 g disagrees: ...
  gives 0.00376674 but the database was built at 0.00435307, 13.4694 percent off ... the run is
  refused." (The file was read as JSON despite its `.csv` name.) With
  `--accept_vehicle_mismatch` it runs with a warning, and the levels move by under 0.1 dB.
- Vehicle `verification/ec130_ok.json` (density 1.06, temperature 288.15, no pressure),
  `--humidity 60`: physics line "air 288.15 K, 87.6763 kPa, 60 % RH". Adding `--pressure 101.325`:
  Brooklyn Bridge Park 60.31, Governors Island 72.57, Harbor School 76.19, Statue 72.88 dB
  (`scripts/exp12.py`; the run without `--pressure` differs by under 0.1 dB).
- B407, same track and air (`--humidity 60 --temperature 288.15 --pressure 101.325`): 58.48,
  71.34, 74.88, 73.58 dB.
- `mcp/niceops_mcp/runs.py`: `INPUT_KINDS` is operations, observers, atmosphere, track.
