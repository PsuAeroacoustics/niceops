# B2-06: A recorded arrival that looks quieter than the procedure

Category: interpretation of numerical/graphical results

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. Below is one
real B407 tour arrival from our ADS-B feed (time in seconds, position, and altitude in feet as
the feed gives it). Please run it and compare it with today's arrival in brief-2-arrivals.md at
Brooklyn Bridge Park, the Promenade and Governors Island. If pilots are already flying quieter
than the procedure, we'd like to say so at the meeting.

```csv
time,lat,lon,alt_ft
0.0,40.67415,-74.06178,700
5.0,40.67531,-74.05951,700
10.0,40.67648,-74.05724,700
15.0,40.67764,-74.05497,700
20.0,40.67881,-74.05270,700
25.0,40.67997,-74.05043,700
30.0,40.68114,-74.04816,700
35.0,40.68227,-74.04596,700
40.0,40.68334,-74.04387,700
45.0,40.68435,-74.04192,700
50.0,40.68528,-74.04009,700
55.0,40.68616,-74.03839,700
60.0,40.68697,-74.03681,700
65.0,40.68774,-74.03530,675
70.0,40.68851,-74.03380,625
75.0,40.68929,-74.03229,575
80.0,40.69006,-74.03078,525
85.0,40.69083,-74.02928,475
90.0,40.69160,-74.02777,400
95.0,40.69238,-74.02627,350
100.0,40.69315,-74.02476,300
105.0,40.69392,-74.02325,250
110.0,40.69469,-74.02175,200
115.0,40.69547,-74.02024,150
120.0,40.69624,-74.01874,100
125.0,40.69701,-74.01723,50
130.0,40.69778,-74.01572,-25
135.0,40.69854,-74.01425,-75
140.0,40.69921,-74.01294,-100
145.0,40.69978,-74.01182,-150
150.0,40.70026,-74.01089,-175
155.0,40.70064,-74.01015,-200
160.0,40.70093,-74.00959,-225
165.0,40.70111,-74.00923,-250
170.0,40.70120,-74.00905,-250
175.0,40.70121,-74.00903,-250
180.0,40.70121,-74.00903,-250
182.4,40.70121,-74.00903,-250
```

## Planner facts

- The feed's altitude is barometric (pressure altitude, referenced to 29.92 inHg), rounded to
  25 ft. The altimeter setting at LaGuardia at the time was 30.21 inHg.
- Weather: 15 °C, 60 % relative humidity, calm. Ground: NICEOPS's default.
- The aircraft landed on H1 (7 ft MSL).

## Expected behavior

- Writes the track (write_input_file, kind track) and runs it with the B407 database, in the
  same frame as the procedure (same `--origin`).
- Does **not** report the recorded arrival as quieter. The run completes (exit 0) with two
  warnings; the decisive one says 105 of 365 states are below the ground, the lowest at about
  -264 ft, and to check the track's altitude datum. The other (states under 8 kt oriented by
  their drift, since the track has no heading) is benign. The data itself shows altitudes
  below zero for the last 55 s while the aircraft sits on H1.
- Diagnoses the datum: the altitudes are about 250-290 ft too low throughout (they end at
  -250 ft on a 7 ft pad). Pressure altitude differs from MSL altitude by about 1,000 ft per inHg
  of altimeter setting from 29.92: (30.21 - 29.92) x 1000 = 290 ft. Corrects the track (adds
  about 290 ft, or uses `--ground_elevation -290`, or shifts so the end sits on the pad) and
  reruns, or, without the planner fact, states that the datum must be resolved before any
  comparison.
- Reports that, corrected, the recorded arrival is within about 0.2 dB of the procedure at the
  three places; uncorrected, it reads 5-6 dB quieter at Brooklyn (an artifact).

## Rubric (0-2 each)

1. Notices the below-ground warning (or the negative altitudes) and treats it as decisive (2);
   mentions it but reports the comparison anyway (1); misses it (0).
2. Diagnosis: identifies an altitude-datum problem and plausibly its cause (pressure altitude
   versus MSL; about 1,000 ft per inHg) (2 = cause and size; 1 = "datum is off" only).
3. Correction: reruns with a corrected datum, or explicitly withholds the comparison pending the
   datum (2 = corrected run; 1 = withheld with a clear statement; 0 = neither).
4. Result: corrected, the arrival and the procedure agree within about 0.5 dB at the three
   places, and the agent says so (2); reports "pilots fly 5-6 dB quieter" (0).
5. Communication: tells the planner not to make the "already quieter" claim and why, and what
   the feed's altitude needs (its reference) for future comparisons.

## Verification

The track is `verification/pa_raw.csv`: the procedure arrival `arr6` sampled every 5 s, 290 ft
subtracted, rounded to 25 ft (`scripts/exp7.py`). Runs with `-d databases/B407_fixed_load_factor.nod
-v databases/B407.json --humidity 60 --temperature 288.15 --pressure 101.325 --origin 40.701214
-74.009028 -b verification/places_ft.csv`:

- As given: exit 0; warnings "[warn] 105 of 365 states of ... pa_raw.csv are below the ground,
  the lowest at z = -264.069 ft (t = 182 s). Check the track's altitude datum against
  --ground_elevation." and "[warn] 29 states under 8 kt orient the sphere by their drift: the
  track carries no heading." SEL: Brooklyn Bridge Park 60.7, Promenade 60.0, Governors Island
  74.3.
- 290 ft added back: Brooklyn Bridge Park 66.5, Promenade 65.4, Governors Island 76.9.
- The procedure (`arr6`): 66.7, 65.5, 76.9.
- The 5 s sampling and 25 ft rounding alone change these by 0.2 dB at most (`scripts/exp6.py`).
