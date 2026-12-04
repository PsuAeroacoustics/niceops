# Sensitivity of an East Hampton approach comparison to ground cover and wind

Run 2026-12-03 at the developer's request ("evaluate the significance of these other factors
first, then make a decision"), to choose the propagation defaults for planning comparisons.
Script: `east_hampton_sensitivity.py`. NICEOPS `5f7f2d3`.

## Setup

- **Procedures** (S-76D database, S-76D.json): the November arrival's final as operators fly it
  (120 kt at 2,800 ft MSL, a 13 deg descent decelerating to 67 kt) and a 9 deg decelerating
  alternative; both end over the airport reference point at 150 ft MSL (95 ft above the field)
  and hover 10 s, via `create_procedure(end_at=...)`.
- **Air**: KJPX summer operating-hours climatology, 295.85 K, 73 % RH, 101.325 kPa.
- **Grid**: 400 ft steps, x -30,000..6,000 ft, y -12,000..22,000 ft about the ARP. Three places lie
  outside it (n/a).
- **Cases**: flow resistance 30 (snow), 225 (grass, default), 650 (soil), 10,000 kPa s/m^2
  (concrete), the documented range (MANUAL; no forest-floor or water value is documented); the
  ground effect off; and stratified refraction through `--wind` log-law profiles from 207 deg
  (the summer resultant) at 6 and 12 kt, and from 027 deg at 12 kt.

## Results

Levels at the places, change from grass in still air (dB, current procedure):

| Case | Wainscott | Sagaponack | Bridgehampton Sch. | Long Pond | Sag Harbor El. | Noyack | NW County Park | Sagg Rd |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| snow 30 | +0.9 | -0.6 | -0.6 | -1.2 | -0.5 | -1.3 | -3.1 | -1.1 |
| soil 650 | +0.3 | +1.8 | +1.9 | +0.4 | +0.7 | +0.5 | +1.9 | +0.5 |
| concrete 10,000 | +4.1 | +6.6 | +5.9 | +0.7 | +1.8 | +1.0 | +5.0 | +0.9 |
| no ground effect | +1.2 | +3.1 | +2.5 | -2.1 | -0.8 | -1.7 | +0.8 | -1.9 |
| SW 6 kt, refraction | -10.9 | -2.3 | -1.4 | +0.2 | +0.1 | +0.5 | -1.5 | +0.2 |
| SW 12 kt, refraction | -13.7 | -3.7 | -2.7 | +0.2 | 0.0 | +0.5 | -1.9 | +0.2 |
| NE 12 kt, refraction | -2.4 | +0.3 | +0.1 | +0.2 | +0.5 | +0.5 | -18.1 | +0.2 |

The comparison: 9 deg minus current at each place (dB):

| Case | Wainscott | Sagaponack | Bridgehampton Sch. | Long Pond | Sag Harbor El. | Noyack | NW County Park | Sagg Rd |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| grass, still | 0.0 | +0.7 | -0.2 | +3.6 | -0.9 | -0.6 | -0.8 | +7.9 |
| snow 30 | 0.0 | +1.0 | -0.5 | +3.6 | -0.4 | -0.6 | -1.4 | +7.9 |
| soil 650 | 0.0 | +0.9 | 0.0 | +3.7 | -0.8 | -0.6 | -0.3 | +7.8 |
| concrete 10,000 | 0.0 | +0.6 | +0.4 | +3.9 | -0.2 | -0.6 | -0.2 | +7.7 |
| no ground effect | 0.0 | +0.7 | 0.0 | +3.9 | -0.3 | -0.6 | -0.4 | +7.7 |
| SW 6 kt, refraction | 0.0 | -0.1 | -2.2 | +3.7 | -1.0 | -0.6 | -1.0 | +7.7 |
| SW 12 kt, refraction | -0.2 | -1.3 | -4.2 | +3.7 | -0.9 | -0.6 | -1.5 | +7.7 |
| NE 12 kt, refraction | 0.0 | 0.0 | -1.9 | +3.6 | -1.9 | -0.6 | -3.1 | +7.7 |

Area-wide (observers where either run is at least 55 dB): the energy-mean SEL change from current
to 9 deg is +0.71 to +0.89 dB in every case. The area at or above 65 dB SEL ranges from 38 to
58 km^2 across ground cases, but within a case the two procedures differ by at most 2 km^2.

Run times: 0.4-0.6 s per run in still air, 3.5-4.2 s with stratified refraction (4 threads).

## Reading

- **Ground cover moves absolute levels a lot and the comparison little.** Across the documented
  range of flow resistance, levels at the places move by -3 to +7 dB, and the 9 deg minus current
  difference by 0.6 dB or less (1.2 dB at NW County Park).
- **Wind moves both, where the elevation is low and the place is upwind.** The prevailing SW wind
  puts Wainscott, 0.9 km from the hover point at low elevation, 11-14 dB lower (a refractive
  shadow), and changes the comparison at Bridgehampton School by up to 4 dB. Places under or near
  the approach path (Long Pond, Sagg Rd) are unaffected. These shadow levels carry the shadow
  model's uncertainty, several dB rms against the PE (FIDELITY).
- **The area-wide conclusion is robust**: the 9 deg variant raises the energy-mean SEL near the
  approach by about 0.8 dB in every case, because it is lower over the middle of the approach.
- **Not evaluated**: terrain (needs a 3DEP grid), ground classes per microphone, temperature
  gradients other than the `--wind` profile's dry-adiabatic lapse, and turbulence. The `--wind`
  profile saturates the 73 % RH surface air near 2,900 ft and holds 100 % above.
- **Caveat**: one aircraft (S-76D, a surrogate for the S-76B/C flown here), one pair of
  procedures, both of which draw on extended path angles and the synthesized hover.
