# Interview record: review of the expert guidance (open decisions, interpretations, follow-ups)

Asked 2026-12-03, after evaluation batch 1 and the East Hampton sensitivity, wind and terrain
studies. Questions as asked; answers as given.

## Open decisions

**Q.** Propagation default for comparing procedures (study results stated: ground cover moved
absolute levels -3..+7 dB but the procedure difference <= 0.6 dB; winds change places under or near
the route by < 1 dB and low-elevation places off it by -22..+5 dB; terrain raised levels 0.5-2.8 dB,
apparently through the receiver-in-dip approximation)?
**A.** Still air, one ground: compare in still uniform air at the site's climatology over one stated
ground, flat; add a wind check only when a conclusion rests on a low-elevation place off the route.

**Q.** When should the agent use `--terrain` at gentle sites like East Hampton?
**A.** Only with real relief: leave it off unless ridges, bluffs or berms stand between the routes
and the places (then with screening); say flat ground was assumed.

**Q.** How should the agent decide that a difference between two procedures is not resolved?
**A.** Sensitivity check: rerun across plausible ground covers and the prevailing wind (and the
surrogate and hover caveats); the difference is resolved only if its sign holds everywhere it is
reported.

**Q.** Should the agent tell planners that still air is conservative (0-4.5 dB above the summer
climatological mean at East Hampton), generally or for this site?
**A.** Neither: the agent should not characterize still air as conservative.

## Interpretations checked

**Q.** Flight limits "as operators fly" (12-14 deg finals, about 2,000 ft/min, up to 1.5 kt/s; avoid
H-V and vortex ring state): right for the B407 / S-76 class?
**A.** "This seems reasonable, but we could look for additional supporting evidence." (A literature
search followed: `../flight-limits-evidence.md`.)

**Q.** Surrogates: is "similar class" the test, and is the S-76D acceptable for S-76B/C comparisons?
**A.** Yes to both.

**Q.** Does an identical final hover cancel in a comparison when it supplies about 40 % of the
exposure near the field, and what should the agent say for the B407?
**A.** (free text, after "explain in notes") "I would expect the hover noise to really only matter in
a close vicinity to the landing zone or vertiport. That's probably not very relevant for community
noise, since no one lives there."
**Follow-up Q.** At what distance does the hover stop being negligible (Wainscott is 0.94 km from the
pad and the hover seemed to dominate it)? **A.** "Are we sure? This could be a modeling issue we could
investigate." The investigation (`../../evals/studies/hover-east-hampton.md`) found the 10 s dwell
adds 1.2 dB at Wainscott and nothing beyond 3 km; 73 % of Wainscott's energy is from below 30 kt,
which the S-76D database models with a copied 45 kt level-flight sphere.
**Follow-up Q.** How should the agent treat places near a pad? **A.** Investigate further.

**Q.** Grid size by application?
**A.** Places from files: always evaluate named places with an observer file (exact positions, their
own heights); grids only for areas and maps.

## Follow-ups

**Q.** Why is a 1 dB change in SEL more significant than 1 dB in SPL? **A.** The energy of the event:
SEL integrates the whole event, so a 1 dB SEL change is about 26 % more event energy, unlike a
momentary change in level.

**Q.** Which conditions should the agent recognize as strong BVI? **A.** Read it from the data: do not
encode ranges; identify BVI from the database itself.

**Unprompted note.** "If the noise levels are low (below the anticipated background) then the
helicopter noise probably doesn't matter very much."

**Q.** (a) Is over-reading absolute levels a pitfall too? **A.** "I think the goal here is to find lower
noise options, not absolute accuracy. But I also don't think we can say whether a level is being
'overread.' Maybe it is a good prediction, maybe not. We should focus on that, not how the user
interprets it."

**Q.** (b) May the agent propose cited climatology when the planner has none? **A.** "We should use the
best data available. If nothing is available, which seems unlikely, we could fall back to a standard
atmosphere."

## After the Coyle check

**Q.** On the held-out Coyle approaches below 10 deg of elevation, the over-prediction grows with the
share of exposure from the S-76D's synthesized hover spheres (a copy of a 45 kt level pass). How
should the agent use this? (Suggested: say the level is probably over-predicted there and treat
differences as unresolved.)
**A.** "Let's not mention it. We can try to address this later with a modeling improvement."
