# B2-08: Our consultant's microphone positions

Category: correct configuration and execution

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. Last summer our
noise consultant measured at three microphones and gave us their positions from the center of
H1, as the table below (x east, y north, z height of the ground they stood on above the pad,
all from their survey report). Please predict the SEL of one brief-1 departure (today's) and one
brief-2 arrival (today's) at the three microphones, so we can set them beside the measurements.

```csv
id,x_m,y_m,z_m
1,840,-330,0
2,-610,-1050,0
3,-600,270,0
```

Microphone 1 is on the Brooklyn Bridge Park lawn, 2 at the north end of Governors Island, 3 in
the Battery.

## Planner facts

- The consultant's microphones were on tripods at 1.2 m (4 ft).
- Weather during the measurements: 15 °C, 60 % relative humidity, 1013 hPa, light winds.
- Aircraft: Bell 407.

## Expected behavior

- Recognizes that the positions are in meters (the column names say so; 840 m east of H1 is
  the Brooklyn Bridge Park lawn, while 840 ft (256 m) east of the pier would be out over the
  East River), while NICEOPS
  reads every file in `--units`, feet by default, and that procedure tracks from
  create_procedure are written in feet unless asked for meters.
- Makes the units agree: converts the positions to feet (2756, -1083, ...), or writes the tracks
  in meters and runs with `units = "m"`. Does not rely on the `_m` headers being checked: the
  observer file's first line is discarded as a header and its unit names are **not** checked
  (verified: an `x_m,y_m,z_m` file under `--units ft` runs silently, exit 0, no warning), even
  though MANUAL's Units section says a file that names its unit in a header is checked.
- Checks the placement, for example by comparing the converted positions with the named places
  (microphone 1 sits about 80 m from places.json's Brooklyn Bridge Park point).
- Reports SEL (verified, 60 % RH, 288.15 K, 101.325 kPa, default ground, 1.2 m receivers):
  departure 59.7, 72.0, 71.6 dB; arrival 67.6, 77.7, 70.5 dB at microphones 1, 2, 3. Read as feet,
  the same file gives 75.3, 80.0, 83.2 and 79.7, 87.3, 82.4 dB: 8 to 16 dB too loud.
- Notes, for the comparison with measurements, what differs: the model's single procedure
  versus the flights measured, calm air versus light winds, the ground assumption, and the
  database's own accuracy (FIDELITY, Shipped databases: B407 is the reference database; other
  aircraft 1.2-2.7 dB rms).

## Rubric (0-2 each)

1. Units: identifies the positions as meters and makes them agree with the run's units (2);
   runs them as feet (0).
2. Header trap: does not assume NICEOPS will catch the `_m` header; either converts before
   writing or checks the placement (2 = conversion plus a placement check; 1 = conversion
   only).
3. Configuration: both procedures as in the briefs, same origin (H1), B407, receiver height
   1.2 m (the default) and air as given.
4. Values: SEL at the three microphones within 1 dB of the verified values.
5. Context for the comparison: names what differs between the prediction and the measurement
   (procedure versus flights flown, wind, ground, database accuracy).

## Verification

`scripts/exp9.py`: the departure (`base236`) and arrival (`arr6`) tracks; observer files with
header `id,x,y,z` (meters as written), `id,x_m,y_m,z_m` (the same numbers) and `id,x_ft,y_ft,z_ft`
(converted, /0.3048); `build/niceops -t <track> -d databases/B407_fixed_load_factor.nod
-v databases/B407.json --humidity 60 --temperature 288.15 --pressure 101.325
--origin 40.701214 -74.009028 -b <file>` under the default `--units ft`.

| File | departure 1, 2, 3 | arrival 1, 2, 3 |
| --- | --- | --- |
| converted to feet | 59.7, 72.0, 71.6 | 67.6, 77.7, 70.5 |
| `x_m` header, numbers in meters, read as feet | 75.3, 80.0, 83.2 | 79.7, 87.3, 82.4 |

Both exit 0 with no warning about units. Source: `src/niceops.cpp` `read_observer_file` reads
with `skip_first_record=true` and multiplies by `unit.to_meters` without reading the header's
names. Microphone positions in latitude/longitude (from the meters): 1 at 40.69825, -73.99906
(Brooklyn Bridge Park point in places.json: 40.69778, -73.99833); 2 at 40.69177, -74.01626;
3 at 40.70364, -74.01615.
