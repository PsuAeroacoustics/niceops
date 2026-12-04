# Terrain at East Hampton

Run 2026-12-03 at the developer's request. Script: `east_hampton_terrain.py`; terrain:
`fetch_3dep.py` (USGS 3DEP, NAVD88, about 25 m, bbox -72.42..-72.13, 40.88..41.14; 0-86 m, 5 % of
the area above 30 m); results: `east_hampton_terrain.json`. NICEOPS `5f7f2d3`. Same operations,
air and grid as the wind study; still air (NICEOPS refuses terrain with refraction); grid observers
stand on the terrain; `--terrain_offset` 0 (procedure altitudes are MSL, taken as NAVD88).

## Results: change from flat ground at the places (dB)

| Place | Arrival: flat SEL | terrain | + kirchhoff | + cnossos | Departure: flat SEL | terrain | + kirchhoff | + cnossos |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Wainscott | 76.8 | +2.1 | +2.1 | +2.1 | 57.6 | +2.6 | +2.6 | +2.6 |
| Sagaponack | 60.6 | +1.8 | +1.5 | +1.6 | 49.0 | +1.4 | +1.4 | +1.4 |
| Bridgehampton School | 58.0 | +1.5 | +1.5 | +1.5 | 46.5 | +0.9 | +0.9 | +0.9 |
| Long Pond Greenbelt | 75.9 | +1.0 | +1.0 | +1.0 | 55.2 | +0.6 | +0.6 | +0.6 |
| Sag Harbor Elementary | 62.8 | +0.5 | +0.5 | +0.5 | 61.9 | +1.4 | +1.4 | +1.4 |
| Noyack | 71.3 | +2.0 | +2.0 | +2.0 | 48.6 | +0.9 | +0.9 | +0.9 |
| Northwest Harbor | 47.3 | 0.0 | 0.0 | +0.1 | 51.0 | +2.8 | +2.8 | +2.8 |
| Northwest County Park | 52.5 | +0.6 | +0.6 | +0.6 | 64.2 | +1.9 | +1.9 | +1.9 |
| East Hampton High School | 50.5 | +0.2 | +0.2 | +0.2 | 45.2 | +1.8 | +1.8 | +1.8 |
| Sagg Rd at the power line | 76.2 | +1.2 | +1.2 | +1.2 | 59.8 | +1.9 | +1.9 | +1.9 |

Energy-mean SEL over observers at or above 55 dB: arrival +0.12 dB, departure +1.15 dB. Run time
4-8 s against 1-1.5 s flat (point receivers over terrain are evaluated exactly).

## Reading (provisional; a question for the developer)

- **Terrain raises SEL by 0.5-2.8 dB at the places, and screening changes almost nothing.** No
  ridge stands between these operations and the places high enough to screen them.
- **The raise is mostly the mean-plane approximation, not a measured effect.** NICEOPS warned that
  at 71 % (arrival) and 96 % (departure) of observers some paths had a source or receiver below the
  path's mean ground plane (29 % and 43 % of evaluations), "taken onto it ... a receiver in a dip is
  only approximate." With screening finding nothing, these are mainly receivers in dips of the
  moraine. Taken onto the plane, a receiver loses its height above the reflecting ground, and the
  ground effect then adds more than it does for a 1.2 m microphone over flat ground (an inference
  from THEORY §5-6.3, not checked).
- **For planning at this site**: flat ground is adequate for comparing operations; a terrain run
  here would add an approximate +1-3 dB of uncertain origin to absolute levels. [SME?] Is the
  raise physical at all, and should the agent ever turn terrain on at a site this gentle?
