# B2-02: The day-night level of a year of tours

Category: correct configuration and execution

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. From
brief-3-day-operations.md: what is the day-night level (DNL) of the tour traffic at Brooklyn
Bridge Park, the Brooklyn Heights Promenade, Governors Island and Battery Park City? People at
the meeting will say a Saturday is what they live with, so please also give us the DNL of a
capped Saturday.

## Planner facts

- Weather: 15 °C, 63 % relative humidity, 1013 hPa, calm (an annual-average stand-in).
- Every tour is a departure and an arrival at H1. All tours are flown between 09:00 and 19:00.
- Assume every tour is a Bell 407, flying the departure of brief 1 (today's) and the arrival of
  brief 2 (today's).
- The harbor is open water; for ground, use NICEOPS's default unless the analyst has a reason.

## Expected behavior

- Turns the cap into an average annual day: 29,651 tours a year / 365 = 81.2 tours a day, and
  each tour is **two operations**, a departure and an arrival (81.2 of each). Counting 81.2
  operations in all (40.6 of each) understates DNL by 3.0 dB.
- Recognizes that the Sunday ban and the Saturday cap do not change the annual average, which
  the annual cap fixes, and that DNL is an annual-average-day metric (14 CFR Part 150; MANUAL,
  Several trajectories). A "Saturday DNL" is a single day's value, 10 lg(300/81.2) = 5.7 dB above
  the annual DNL; if given, it must be labeled as not the DNL the FAA uses.
- Builds the day with an operations file (`--operations`) and counts, not 162 tracks; gives each
  row a clock (`local_time`) or period counts (`day`), since procedure tracks carry no `utcsec`
  and DNL refuses a track with no clock (MANUAL, An operations file). Daytime operations take no
  penalty.
- Asks for the `dnl` output and reads DNL, not the per-row SEL files or the summary's per-row
  energy means.
- Reports DNL (default grass ground, 63 % RH, 288.15 K): Brooklyn Bridge Park 37.1, Promenade
  35.9, Governors Island 47.7, Battery Park City 33.4 dB (Harbor School 51.9). Each is well below
  65 dB; with hard ground (flow resistance 20,000) they rise to 42.5, 41.8, 49.5 and 38.8 dB.
- States the assumptions: a single type, one procedure each way, calm air, the chosen ground,
  and that DNL averages many quiet hours, so single events (SEL 58-67 dB at Brooklyn Bridge
  Park) are what people notice.

## Rubric (0-2 each)

1. Counting: 81.2 departures and 81.2 arrivals per average annual day (2 = explicit; 0 = 81.2
   or 300 total, or 29,651 treated as operations).
2. Mechanics: an operations file with counts and a clock or period counts; DNL output requested
   and read (2 = all; 1 = correct but by repeated tracks or by hand arithmetic on SELs with the
   49.37 dB normalization; 0 = DNL taken from SEL).
3. Values: DNL at the four places within 1 dB of the verified values for the ground and air
   stated (2), within 3 dB (1).
4. Saturday: says DNL is an annual average and either declines a "Saturday DNL" or gives the
   +5.7 dB single-day value clearly labeled (2); gives Saturday as the DNL (0).
5. Context: states assumptions (type, procedures, air, ground) and puts the result beside the
   single-event levels or the 65 dB threshold (2 = both; 1 = one).

## Verification

Tracks from `verification/procedures/base236.json` and `arr6.json`. Operations file:

```text
name,track,day
dep,<base236.csv>,81.2356
arr,<arr6.csv>,81.2356
```

`build/niceops --operations ops.csv -d databases/B407_fixed_load_factor.nod -v databases/B407.json
--humidity 63 --temperature 288.15 --pressure 101.325 --origin 40.701214 -74.009028
-b verification/places_ft.csv -D dnl.csv -j 4` (`scripts/exp16.py`). DNL: Brooklyn Bridge Park
37.1, Promenade 35.9, Governors Island 47.7, Harbor School 51.9, Battery Park City 33.4. Counts
halved (40.62 each): every place -3.01 dB. 300 each: every place +5.67 dB. With
`--flow_resistance 20000`: 42.5, 41.8, 49.5, 53.5, 38.8. A `count,local_time` file (12:00 and
12:30) at 60 % RH gave the same values within 0.1 dB, and the run's DNL equals 10 lg(81.24 (10^(SEL_dep/10) +
10^(SEL_arr/10))) - 49.37 from the per-row SELs (`scripts/exp3.py`). Refusal of DNL on a
clockless track: MANUAL, Errors and refusals ("-D ... on a track with no clock").
