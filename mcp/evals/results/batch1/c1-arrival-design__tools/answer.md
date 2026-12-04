## Brief 1: helicopter arrivals from the west on the November route

**Short answer:** Holding 3,500 ft until N3 (your option b) is the only proposal the model finds quieter. It is about **3–4 dB quieter for a single S-76 arrival** at Long Pond Greenbelt and along the power line through north Sagaponack (Sagg Rd). The cost is a very steep final descent and slightly more noise right next to the airport. The shallower 9° approach (option a) comes out **2–5 dB louder** in the same places. The village centers of Sagaponack and Bridgehampton barely change under any option, because they are about 3 km south of this part of the route.

### How I modeled it
- **Aircraft data:** the only S-76 data available is for the S-76D, so it stands in for your S-76B/C fleet. I used measured Bell 407 data for the 407.
- **Weather:** a typical summer evening at the airport: 23 °C, 73 % humidity, standard sea-level pressure. Soft ground with no wind and no temperature inversion.
- **Route:** every option flies the same ground track. It runs east from N2 at 3,500 ft and 140 kt, turns at N3, and follows the power line to a landing at the airport reference point, ending in a 15-second hover.

| Run | Profile after N2 |
|---|---|
| **Today** | Slow to 120 kt and descend to about 2,600 ft by N3, then a 13° descent slowing to 67 kt (~1,600–2,000 ft/min) |
| **(a) 9°** | Leave 3,000 ft about 2 km before N3 and descend at 9°, slowing at 1.2 kt/s (the Volpe procedure). It is about 500–700 ft lower than today at N3. |
| **(b) Hold 3,500 to N3** | Slow down in a 12° descent, then 20° at 67 kt (~2,500 ft/min). Nothing gentler can lose 3,450 ft in the 2 nm to the field. |
| **(c1) 3,000 ft at N3** | Middle ground: 12°, then 16° at 67 kt |
| **(c2) Overhead descent** | Stay at 3,500 ft to the field, then descend in a square pattern over the woods just north of the airport |

### Results: one S-76 arrival (change from today, dB; negative = quieter)
The first column gives today's levels as two measures. SEL is the total noise energy of one arrival. LAmax is the loudest moment, in dBA. Each other column gives the change in SEL / the change in LAmax.

| Place | Today (SEL / LAmax) | (a) 9° | (b) 3,500 to N3 | (c1) 3,000 / 16° | (c2) overhead |
|---|---|---|---|---|---|
| Long Pond Greenbelt | 77.8 / 64.6 | +2.4 / +3.1 | **−3.9 / −2.8** | −2.4 / −0.7 | −4.5 / −7.2 |
| Sagg Rd at the power line | 77.4 / 64.4 | +3.1 / +4.3 | **−3.0 / −3.4** | −1.4 / −3.1 | −3.5 / −5.5 |
| Power line, 1.8 km east of N3 | 82.8 / 71.7 | +4.6 / +4.9 | **−2.8 / −6.0** | −0.2 / −2.4 | −2.1 / −6.8 |
| Sagaponack (village center) | 60.9 / 42.8 | +0.5 / −0.6 | +0.2 / −1.3 | 0.0 / −1.8 | +3.2 / +7.3 |
| Bridgehampton School | 58.9 / 41.1 | +0.3 / +0.2 | −0.3 / +0.5 | −0.2 / +0.1 | +2.6 / +0.2 |
| Wainscott | 72.0 / 57.9 | +1.8 / +1.0 | +0.9 / +0.3 | +0.5 / +0.2 | +5.2 / +3.8 |
| Area with SEL ≥ 75 dB (km²) | 11.9 | 13.2 | **5.4** | 9.0 | 13.4 |

The **Bell 407** gives the same ranking. Option (b) is 2–4 dB quieter by SEL and 1–6 dB by LAmax along the route; its area at or above 75 dB falls from 10.3 to 6.3 km². Option (a) is 3 dB louder by SEL and 3–5 dB by LAmax.

### What this means
- **(a) 9° approach: not recommended.** It brings the helicopter lower over Long Pond and the power line for longer, and the extra height difference outweighs everything else. Volpe's predicted 1–3 dBA benefit comes from slowing down reducing the rotor's descent noise (blade-vortex interaction). These measurements were taken in steady flight, so the model cannot give credit for that. Even granting Volpe's full benefit, the result is roughly a wash under the route, not a reduction.
- **(b) Hold 3,500 ft to N3: the quietest of the proposals.**
  - It cuts the 75 dB area by more than half and lowers noise along the whole N2–N3 leg.
  - Tradeoffs:
    - It needs about 2,000–2,500 ft/min at 67 kt over the last 2 nm, which is steeper than today. Operators and the FAA would need to judge whether that is acceptable, and I have not assessed it.
    - It adds about 1 dB at Wainscott and next to the field.
  - **Caution:** the database has no measured S-76 descents steeper than about 11°. For steeper angles it blends toward stored spheres that are copies of level-flight measurements. Part of option (b)'s gain under the final descent therefore depends on that assumption. The 3 dB gain along the N2–N3 leg comes from height alone, using measured data, so that part is firm.
- **(c1) 3,000 ft at N3, then 16°:** about half of (b)'s benefit, with a less extreme descent. It is a reasonable compromise to put to operators.
- **(c2) Overhead descent: not recommended.** It quiets the power line corridor, but it takes 8 minutes instead of 3.5. It adds 5 dB at Wainscott, makes the noise heard over a larger area (65 dB area rises from 47 to 65 km²) and puts up to 20 dB more over the woods and homes north of the field.

### Limits to keep in mind
- **Village centers:** the model puts single-event peaks in Sagaponack and Bridgehampton village centers at only 41–45 dBA from this segment. Complaints there may come from other parts of the route (such as N1–N2), from aircraft straying off the route, or from evening temperature inversions that carry sound farther. I did not model inversions or wind; they would raise far-field levels but should not change the ranking.
- **Track geometry:** my modeled track runs up to about 200 m north of the published N2–N3 line, and the turn is about 0.7 km west of N3.
- **Hover height:** the final hover height varies by 15–20 ft between runs. That can move levels right next to the airport by a fraction of a dB.
- **Single arrivals only:** these figures are for one arrival each. Summer-evening totals and DNL belong in Brief 3.

All run IDs and track files are in the run workspace. The main S-76 runs are `s76_A_baseline-20261203-183523`, `s76_B_9deg-…183528`, `s76_C_hold3500-…183534`, `s76_E_3000_16deg-…183714` and `s76_D_overhead-…183546`.