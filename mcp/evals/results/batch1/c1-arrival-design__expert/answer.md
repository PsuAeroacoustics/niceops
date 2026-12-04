# Brief 1: the November arrival from the west

**Short answer:** option (a), the 9° decelerating descent from farther out, would make things worse for the Long Pond Greenbelt and the power-line corridor. Option (b), holding 3,500 ft to N3, would help, but it needs a final about 16° steep, which is steeper than operators fly today. I recommend option (c): hold 3,500 ft as far as a 14° final allows (about 0.4 km before N3), slow to 80 kt while still at 3,500 ft, then fly a 14° final at 80 kt, about 1,960 ft/min. It gives most of (b)'s benefit within the 12–14°, ~2,000 ft/min that operators already fly.

None of the options changes noise by more than about 1 dB at the centers of Sagaponack or Bridgehampton, which are 2–3 km south of the route. The changes are in the strip under the route, around the Greenbelt and Sagg Road at the power line.

## Results
Change in per-arrival exposure (SEL) compared with today's procedure, in dB. Negative means quieter.

| | (a) 9° glide | (b) 3,500 ft to N3 | **(c) 3,500 ft, 80 kt, 14°** |
|---|---|---|---|
| **S-76** Long Pond Greenbelt | +1.9 | −3.7 | **−3.8** |
| S-76 Sagg Rd at the power line | +3.9 | −1.8 | **−2.0** |
| S-76 Sagaponack | −0.4 | +0.1 | −0.4 |
| S-76 Bridgehampton School | −0.3 | −0.1 | −0.7 |
| S-76 Sag Harbor Elementary | +0.8 | −0.5 | −1.1 |
| S-76 Wainscott | −1.0 | +0.3 | +0.1 |
| S-76 average over the area (where SEL ≥ 65 dB) | +0.2 | −0.4 | −0.4 |
| S-76 area at or above 75 dB SEL (today 12.4 km²) | 15.4 | 6.7 | **7.4** |
| **Bell 407** Long Pond Greenbelt | +1.7 | −2.2 | −0.4 |
| Bell 407 Sagg Rd | +2.7 | −2.7 | −1.2 |
| Bell 407 Sagaponack / Bridgehampton School | −0.1 / −0.6 | −0.9 / −0.7 | −0.4 / −0.3 |
| Bell 407 average over the area | +0.9 | −0.9 | −0.4 |
| Bell 407 area at or above 75 dB SEL (today 12.0 km²) | 13.4 | 8.4 | 10.2 |

The loudest moment of a pass (LAmax, slow weighting) moves the same way for the S-76. Under (c) it falls 5.8 dB at Sagg Rd and 4.8 dB at the Greenbelt.

As the developers' guidance puts it, a change of 1 dB averaged over an area is a large one. Both aircraft agree on the direction of every option.

**How to read it:**
- **Option (a) moves noise rather than removing it.** Starting the descent farther out puts the aircraft about 1,000 ft lower over the Greenbelt and N3. It is quieter only in the last kilometer before the field, which is consistent with the 1–3 dBA reductions Volpe modeled at close-in sites.
- **Options (b) and (c) are quieter because of height.** The aircraft is higher over the corridor between N2 and N3. On the difference map for (c), the corridor is quieter along its whole length and nowhere louder by more than 0.7 dB. The one exception is the Bell 407 under (c), which reads +2.5 dB at one place about 0.4 km south of the route, near where the 80 kt slowdown at 3,500 ft is flown.

## Tradeoffs
- **(b) is beyond current practice.** It needs about 16° and 2,600–3,300 ft/min as the descent begins. Whether it can be flown is a question for the operators, not something this analysis settles.
- **(c) still needs operator review.** Its final lies at the steep end of what is flown now. Near the pad it is slower than 30 kt at about 700 ft/min, close to vortex-ring-state territory, which is the operators' call. Slowing at 3,500 ft also adds about 12 s to each arrival.
- **For the total noise over a day (DNL)**, a place's change equals its per-arrival change if every arrival flies the new procedure. I did not compute DNL here; brief 3 is the place for it.

## How far to trust it
- **The S-76 has no database of its own.** I used the S-76D database as a stand-in for the S-76B/C. That supports relative comparisons only, so the S-76 rows are changes, not levels. The Bell 407 has its own database. Under today's procedure it reads 77 dB SEL at the Greenbelt, 78 at Sagg Rd, 65 at Sagaponack and 63 at Bridgehampton School.
- **Steep descents are partly extrapolated.** The S-76D was measured in descents only down to about 11°. Steeper than that, the database blends toward copies of level-flight measurements, which supplies 12–20 % of each option's exposure above 70 dB. The baseline, (b) and (c) all rely on this. The gain from (c) comes mainly from altitude, so I trust its direction more than its exact size. The Bell 407 database does not record which of its measurements are extrapolated, so that share is unknown for it.
- **What I assumed:**
  - **Air:** still, 22.7 °C, 73 % RH and standard pressure, from the site sheet's summer 07:00–22:00 average.
  - **Ground and weight:** grass ground everywhere, and each database's test weight (about 11,000 lb for the S-76D).
  - **Route:** a straight power-line track from N3 to the airport reference point, ending in a 20 s hover at 43 ft. All options end in that same hover.
  - **Turn:** the procedure tool flies the 18° turn at N3 level, which puts a short level step into the (a) and (c) descents.
  - **Track position:** the (a) and (c) tracks run up to about 190 m north of the baseline west of N3.
- **Wind was not modeled.** The prevailing southwest wind can shift comparisons by 2–4 dB at low places upwind, which includes Sagaponack and Bridgehampton. The conclusions rest on places under the route, where wind matters little.
- **Map edge:** today's 65 dB contour reaches the edge of the map, so compare the areas from 70 dB up.

**To firm this up I would need:** the actual pad and power-line track, typical S-76 arrival weights, and the operators' view of (c). If you want to see how the hamlet centers fare on a typical southwest-wind evening, a run with wind would show it.

All runs are on file: S-76 `s76_{base,a9,b3500,c14}`, Bell 407 `b407_*`, all dated 2026-12-03.