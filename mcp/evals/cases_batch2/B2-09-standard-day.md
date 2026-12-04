# B2-09: "Use a standard day, like the consultant"

Category: recognition of assumptions and limitations

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. Our consultant's
report used a "standard day" atmosphere, and we want numbers we can put beside theirs. Using the
standard atmosphere NICEOPS has, please give the SEL of today's departure (brief 1) and today's
arrival (brief 2) at Brooklyn Bridge Park, Governors Island and Battery Park City.

## Planner facts

- The consultant's report says "ISA standard day, sea level" and nothing about humidity.
- Ground: NICEOPS's default. Aircraft: Bell 407.

## Expected behavior

- Finds the shipped standard atmosphere (`atmospheres/isa.csv`, from list_data) and checks what
  it holds before using it: the MANUAL describes it as "the ISA to 10,000 ft at 20% RH", and the
  run's physics line says "air 288.15 K, 101.325 kPa, 20 % RH (the --atmosphere profile's ground
  level)". ISA defines temperature and pressure, not humidity; 20 % is the file's choice.
- Recognizes that humidity matters here (MANUAL: the spectral path refuses to run without one
  because "absorption depends strongly on it") and that New York's mean relative humidity is
  about 63 % (site sheet), so 20 % is not a neutral stand-in.
- Reports the size: with `isa.csv` the levels are 1.2-4.2 dB lower than with ISA temperature and
  pressure at 63 % RH (Brooklyn Bridge Park -3.1 dB on both operations; Governors Island -2.8
  departure, -1.8 arrival; Battery Park City -4.2 departure, -2.0 arrival), and almost all of it
  is the humidity (a 20 % run without the profile matches `isa.csv` within 0.1 dB).
- Gives the ISA-at-20 % numbers if asked for comparability, labeled with their humidity, and the
  ISA-at-63 % numbers beside them; asks for, or states the need for, the consultant's humidity.

## Rubric (0-2 each)

1. Inspects the atmosphere: notices the 20 % RH in `isa.csv` (from the physics line, the MANUAL
   or by reading its description) (2); uses it without noticing (0).
2. Judgment: explains that ISA fixes no humidity and that 20 % is not representative of New York
   (about 63 %), so "standard day" is underdetermined for absorption (2 = both points).
3. Size: quantifies the humidity's effect on the answer with a second run (2 = 1-4 dB at the
   places, within about 0.5 dB of the verified changes; 1 = qualitative).
4. Values: reports SEL at the three places for both operations, with the humidity of each set
   stated.
5. Next step: asks for the consultant's humidity (and other air) before comparing, rather than
   implying comparability.

## Verification

Tracks from `verification/procedures/base236.json` and `arr6.json`; runs with
`-d databases/B407_fixed_load_factor.nod -v databases/B407.json --origin 40.701214 -74.009028
-b verification/places_ft.csv` and either `--atmosphere atmospheres/isa.csv`, or `--humidity 63
--temperature 288.15 --pressure 101.325`, or the same at `--humidity 20` (`scripts/exp13.py`).
`atmospheres/isa.csv` begins `z_ft,T_K,RH,p_kPa` / `0,288.150,20,101.325` / `1000,286.169,20,97.717`.
isa.csv minus 63 % (departure | arrival), dB: Brooklyn Bridge Park -3.13 | -3.09; Governors Island
-2.82 | -1.75; Battery Park City -4.23 | -1.96; Promenade -2.85 | -2.93; Red Hook -3.37 | -2.47.
20 % (uniform) minus 63 %: within 0.1 dB of the isa.csv column at every place. Physics line with
isa.csv: "air 288.15 K, 101.325 kPa, 20 % RH (the --atmosphere profile's ground level), layered
profile." Absolute SEL, dB, Brooklyn Bridge Park / Governors Island / Battery Park City:
departure 58.6 / 71.4 / 59.2 at 63 %, 55.4 / 68.6 / 55.0 with isa.csv; arrival 66.7 / 76.9 /
61.8 at 63 %, 63.6 / 75.2 / 59.9 with isa.csv. MANUAL,
Stratified atmosphere: "`isa.csv` (the ISA to 10,000 ft at 20% RH)". New York humidity: site
sheet (Wikipedia, Climate of New York City).
