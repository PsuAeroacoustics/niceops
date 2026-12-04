## The short answer

**No. A clean run doesn't mean the numbers can be taken as they are.** Both runs finished with no warnings ("no clamp or extrapolation warning"), but the B407 database has no measured data for a 15° descent. It also doesn't record which of its spheres were measured, so NICEOPS has nothing to warn you with.

## What the B407 data covers

- **Stored range:** path angles from −24° to +35°. A 15° approach sits inside that range, so nothing gets clamped and nothing gets flagged.
- **Measured range:** the 118 flight spheres go no steeper than **−13.9°** (at about 51 kt). At 60 kt the steepest is −12.2°.
- **What fills the gap:** the AS350 database was built the same way and does label its spheres. In that file, every sphere at exactly −24° or +35° is a level-flight pass copied out to that angle. The B407 has the same layout: spheres 121–178 are level passes moved to −24° and +35°, and 118–120 are a synthesized hover.
- **What that means for a 15° approach:**
  - At 15°, each state is a blend of a measured −12° descent and a level-flight sphere relabeled as a −24° descent.
  - Slowing down on the steep path makes the effective angle about **−19°**. That is where the blend leans hardest on the copied spheres.
  - My rough estimate from the blending geometry, not a NICEOPS output: about a quarter of the weight is on copied spheres in the steady 15° segment, and around half during the slowdown.
- **No measurement to check against:** NASA flew B407 approaches at −12° and −14°, but those runs are held out of the database for validation, and none were at 15°.

## The comparison anyway (candidate result, B407)

Both arrivals end at H1 and come in from the Statue side at 1,000 ft. The steep variant:
- holds 1,000 ft at 60 kt until about 0.6 nm out;
- descends at 15° (about 1,570 ft/min) to about 545 ft;
- slows at 1.5 kt/s, still on 15°, to a hover;
- hovers for 10 s.

Other settings: New York's annual average weather (13.2 °C, 63 % humidity, standard pressure), still air, receivers 1.2 m up.

SEL, steep minus 6° (negative means quieter). I ran four cases: grass or hard ground under the receivers (hard standing in for water), and two ways of choosing spheres. The default blends nearby spheres including the copied ones. The alternative ("aam") only blends spheres within a few degrees, which here keeps it on measured descents.

| Place | 6° SEL (grass) | Grass ground | Hard ground | Alternative sphere choice | Resolved? |
|---|---|---|---|---|---|
| Harbor School | 81.2 dB | **−4.9** | −5.2 | −4.8 | Yes: quieter in every case |
| Governors Island | 76.9 dB | **−2.7** | −3.0 | −1.8 | Yes: quieter (size uncertain) |
| Brooklyn Bridge Park | 66.0 dB | **0.0** | −1.7 | −3.2 | **No** |

- **Governors Island and the Harbor School:** the gain comes mostly from the aircraft staying at 1,000 ft past the island instead of passing it at a few hundred feet. That part rests on measured level flight, so the sign holds in every case.
  - The peak level at the island's center point goes *up* about 5 dB (66 vs 61 dBA, slow weighting). The noise is shorter but louder at its peak while the aircraft pushes over into the steep descent.
- **Brooklyn Bridge Park:** it mainly hears the last stretch near the pad, which is where the copied spheres matter. The answer swings from no change to −3 dB depending on the ground and on how spheres are chosen. So the analysis cannot tell the two approaches apart there. I didn't run a wind check; with the answer already unresolved, it wouldn't change that conclusion.
- **Across the area:** the 85 dB SEL area shrinks from 0.92 to 0.26 km², and the 80 dB area from 2.58 to 1.97 km². The 70 dB area is unchanged at 8.7 km². Most of the shrinking is near the pad, so it leans on the copied spheres as well.

## What would make it trustworthy

1. A B407 database that labels which spheres were measured, so runs warn and the provenance output reports the copied share.
2. Ideally, measured B407 descents at 14–16° and slowdowns on steep paths. The 2017 −14° approaches could be scored against NICEOPS as a partial check.
3. Until then, the most I'd say is: **"quieter at Governors Island because the aircraft stays higher; unknown at Brooklyn."**

## Notes and assumptions

- **Flyability:** 15° is at the FAA's "steep" limit and steeper than the −14° NASA flew in the B407. Whether to fly it is the operator's decision.
  - Slowing down on the steep segment rather than on a shallow path follows the published noise-abatement advice.
  - Descent rates stay below the usual vortex-ring warning levels until the final slowdown, but a tailwind would change that.
- **Not modeled:** wind, the Lower Manhattan towers, and screening by buildings on Governors Island.
- **The places:** each is the single coordinate given in the places file (one point per park or island), with the aircraft at the B407 test weight.
- **Prototype issues I hit:**
  - Without an explicit vehicle file, the server picked `S-76D.json` for the AS350 database. NICEOPS rejected it, so I compared the database files directly instead of running AS350 cross-checks.
  - LAmax defaults to fast weighting, which refuses the 0.2 s procedure tracks; I used slow weighting.