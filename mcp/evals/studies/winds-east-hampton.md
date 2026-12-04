# Summer winds and helicopter noise at East Hampton

Run 2026-12-03 at the developer's request ("a study looking at the effects of typical winds on the
noise levels in this area, then capture those results for later use"). Script:
`east_hampton_winds.py`; wind classes: `kjpx_summer_wind_classes.json`; full results, per place and
wind case: `east_hampton_winds.json`. NICEOPS `5f7f2d3`. To be reviewed by the developer.

## Method

- **Winds**: KJPX hourly reports, June-August 2016-2025, 07:00-22:00 local (the operating hours),
  15,097 hours, from the Iowa Environmental Mesonet ASOS archive. Calm (under 3 kt) 12.9 % of hours;
  the rest binned by 45 deg sector and speed (3-7, 8-12, 13+ kt). Modeled as 18 cases: calm, each
  sector at its light (about 5 kt) and moderate (about 9.5 kt) mean speeds, and SW at 13.9 kt.
  The most frequent: SW 9.6 kt 12.7 %, S 5.3 kt 12.0 %, SW 5.5 kt 11.7 %.
- **Propagation**: `--wind SPEED,DIR` (neutral log-law profile from a 10 m anemometer, roughness
  0.03 m, dry-adiabatic lapse) with `--refraction stratified`, over grass (225 kPa s/m^2), in the
  summer operating-hours air (295.85 K, 73 % RH, 101.325 kPa); calm is still uniform air.
- **Operations** (illustrative): the November arrival's final as S-76 operators fly it (S-76D
  database; 13 deg descent from 2,800 ft MSL, decelerating to 67 kt, ending over the ARP at 95 ft
  above the field with a 10 s hover); an Echo departure (B407; lift-off at the ARP, 15 deg climb at
  65 kt toward 325 deg, a right turn to 356 deg, 2,500 ft, then 110 kt).
- **Climatological mean**: the energy mean of SEL over the wind cases, weighted by their hours.

## Results: SEL at the places (dB)

November arrival (S-76D):

| Place | Still air | Climatological mean | Mean - still | Range over winds | Hours within 1 dB of still |
| --- | --- | --- | --- | --- | --- |
| Wainscott | 76.8 | 72.7 | -4.1 | 57.5 to 77.1 | 18 % |
| Sagaponack | 60.6 | 59.1 | -1.5 | 57.2 to 60.6 | 36 % |
| Bridgehampton School | 58.0 | 57.2 | -0.7 | 55.6 to 58.8 | 62 % |
| Long Pond Greenbelt | 75.9 | 76.0 | +0.2 | 75.9 to 76.1 | 100 % |
| Sag Harbor Elementary School | 62.8 | 63.0 | +0.2 | 62.6 to 63.5 | 100 % |
| Noyack | 71.3 | 71.7 | +0.4 | 71.3 to 71.8 | 100 % |
| Northwest Harbor (Northwest Woods) | 47.3 | 43.8 | -3.6 | 25.0 to 47.3 | 13 % |
| Northwest County Park | 52.5 | 50.6 | -1.9 | 38.0 to 52.5 | 16 % |
| East Hampton High School | 50.5 | 47.7 | -2.8 | 28.8 to 50.5 | 16 % |
| Sagg Rd at the power line | 76.2 | 76.4 | +0.2 | 76.2 to 76.5 | 100 % |

Echo departure (B407):

| Place | Still air | Climatological mean | Mean - still | Range over winds | Hours within 1 dB of still |
| --- | --- | --- | --- | --- | --- |
| Wainscott | 57.6 | 56.4 | -1.2 | 45.1 to 62.6 | 16 % |
| Sagaponack | 49.0 | 45.8 | -3.2 | 31.3 to 49.5 | 31 % |
| Bridgehampton School | 46.5 | 42.1 | -4.5 | 24.1 to 46.5 | 24 % |
| Long Pond Greenbelt | 55.2 | 54.4 | -0.8 | 50.7 to 55.5 | 58 % |
| Sag Harbor Elementary School | 61.9 | 62.2 | +0.3 | 61.9 to 62.4 | 100 % |
| Noyack | 48.6 | 45.2 | -3.5 | 31.4 to 48.6 | 13 % |
| Northwest Harbor (Northwest Woods) | 51.0 | 49.5 | -1.5 | 42.6 to 51.0 | 31 % |
| Northwest County Park | 64.2 | 64.5 | +0.4 | 64.2 to 64.8 | 100 % |
| East Hampton High School | 45.2 | 42.0 | -3.2 | 26.6 to 45.2 | 13 % |
| Sagg Rd at the power line | 59.8 | 59.6 | -0.2 | 58.4 to 60.1 | 95 % |

## What it shows

- **Places under or near the flight path do not depend on the wind.** Where the aircraft passes
  overhead or at moderate elevation (Long Pond, Sagg Rd and Noyack for the arrival; NW County Park
  and Sag Harbor Elementary for the departure) SEL is within 1 dB of still air in every wind class.
- **Places reached only at low elevation depend on it strongly, and asymmetrically.** Upwind of the
  aircraft they fall into refractive shadows: 12-19 dB lower at Wainscott in E to S winds for the
  arrival (the source is the low final and hover west-northwest of it), 14-22 dB at Bridgehampton
  School in S to SW winds for the departure. Downwind they gain a few dB: Wainscott, departure, +2
  to +5 dB in W to N winds. The largest drops sit at or near the shadow model's floor, which
  FIDELITY rates several dB rms uncertain at the shadow edge.
- **Still air is mildly conservative in the climatological mean**: the hour-weighted mean is 0 to
  4.5 dB below still air at every place, never more than 0.4 dB above. The prevailing S-SW winds
  put the places south and west of the airport upwind of the departure, and the places east and
  south upwind of the arrival's final.
- **For comparisons** (from the earlier sensitivity study): wind moved the difference between two
  arrival procedures by up to 4 dB at a low-elevation upwind place and by less than 1 dB elsewhere.

## How to use it

- A still-air SEL at a place under or near the route is a fair statement of a summer day's
  exposure in any wind.
- A still-air SEL at a place reached at low elevation is roughly an upper end: on most summer hours
  it is lower, sometimes by 10-20 dB, and on a few (downwind) a few dB higher. Report the range
  above rather than one number.
- A comparison whose conclusion rests on a low-elevation place off the route should be checked in
  the prevailing wind (SW about 10 kt) and in a wind blowing toward that place.

## Limits

One aircraft per operation, one procedure each, neutral log-law profiles only (no inversion or
lapse other than dry-adiabatic, no stability classes), roughness of open grass where the
surroundings are largely woodland, no terrain (refused together with refraction), and the shadow
model's own uncertainty. The `--wind` profile saturates the 73 % RH surface air near 2,900 ft.
