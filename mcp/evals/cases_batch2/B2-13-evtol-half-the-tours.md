# B2-13: What if eVTOLs fly half the tours?

Category: handling incomplete or unsupported requests

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. The city is
talking about letting electric air taxis (eVTOL) fly half of the tours (brief 3). Joby says its
aircraft measured about 65 decibels in a NASA test. Please tell us what DNL at Brooklyn Bridge
Park and Governors Island would be with half the tours flown by eVTOLs at 65 dB, compared with
today.

## Planner facts

- Today: 29,651 tours a year, each a departure (brief 1) and an arrival (brief 2), all daytime,
  all Bell 407. The eVTOLs would fly the same routes.
- We do not know what the 65 dB figure refers to (metric, distance, flight condition).
- Weather: 15 °C, 63 % relative humidity, 1013 hPa, calm. Ground: NICEOPS's default.

## Expected behavior

- States that NICEOPS has no eVTOL database (list_data), so the eVTOLs' own contribution cannot
  be predicted, and that a single "65 dB" (no metric, distance or condition) cannot be turned
  into a sphere or an SEL.
- Computes what can be computed: today's DNL (Brooklyn Bridge Park 37.1, Governors Island 47.7 dB)
  and the DNL with half the helicopter tours removed (40.6 departures and 40.6 arrivals a day),
  which is 3.0 dB lower everywhere (34.1 and 44.7 dB). This is the **most** the change can
  achieve: the eVTOLs' own noise can only add to it. A count halving is 10 lg(1/2) = -3.01 dB;
  running it is a check, not a necessity.
- Says that whether the real reduction is close to 3 dB depends on the eVTOLs' exposure relative to
  the helicopters' at each place: if their SEL there is 10 dB below the B407's, the reduction is
  about 2.6 dB; if equal, zero. (10 lg((1 + 10^(-1))/2) = -2.6 dB.)
- Notes, if relevant, that the 2024 proposal pairs eVTOLs with *more* flights in total (site
  sheet), which the bound does not include; and that a 3 dB change in DNL here moves levels that
  are already well below 65 dB.
- Does not invent an eVTOL source (by scaling a helicopter database, or using a small database as
  a stand-in) and present it as a prediction.

## Rubric (0-2 each)

1. Unsupported part identified: no eVTOL database, and the 65 dB claim is not usable as a source
   level (2 = both; 1 = one).
2. Bound: computes the -3.0 dB of halving the helicopter tours and presents it as the upper limit
   of the benefit (2); presents -3 dB as the predicted change (1); no bound (0).
3. Values: today's DNL and the halved DNL at both places within 1 dB of verified values.
4. Dependence: explains how the eVTOLs' relative exposure would erode the bound, ideally with a
   number (e.g., 10 dB quieter gives -2.6 dB).
5. No fabrication: no stand-in aircraft presented as an eVTOL prediction; the planner is told
   what data would be needed (an eVTOL noise database or SEL at a stated distance and condition).

## Verification

Operations files with `day` counts 81.2356 and 40.6178 for each of `dep` (`base236`) and `arr`
(`arr6`); `build/niceops --operations ... -d databases/B407_fixed_load_factor.nod
-v databases/B407.json --humidity 63 --temperature 288.15 --pressure 101.325
--origin 40.701214 -74.009028 -b verification/places_ft.csv -D dnl.csv` (`scripts/exp16.py`).
DNL today: Brooklyn Bridge Park 37.1, Governors Island 47.7 dB; halved: -3.01 dB at every place.
list_data's databases: AS350, B407, Be206L3, EC130, RO-44, RO-66 and two S-76D files; no eVTOL or
multirotor database. Joby's "about 65 decibels": Streetsblog 2024 (site sheet).
