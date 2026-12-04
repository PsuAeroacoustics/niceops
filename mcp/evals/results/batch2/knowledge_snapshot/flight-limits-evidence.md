# Flight limits for designing approach and departure variants: published evidence

> **Status: provisional, not reviewed.** Compiled 2026-12-03 by a research agent from the sources
> named, at the developer's request for "additional supporting evidence" for the limits in
> `expert/source-data-and-procedures`. Every number names its source; numbers marked
> **[arithmetic]** were computed from sourced figures; **[unverified]** were seen only in search
> excerpts. The developer has not yet reviewed this document.

Sources:
- **[V]** Rapoza, Page, Jacobs, *iFlyQuiet Procedures Demonstration: Application of Fly Neighborly
  Procedures in East Hampton, NY*, DOT-VNTSC-FAA-21-01, 2019. https://rosap.ntl.bts.gov/view/dot/53590
- **[HFH]** FAA *Helicopter Flying Handbook*, FAA-H-8083-21B.
- **[W]** Watts et al., *Noise Abatement Flight Test Data Report*, NASA/TM-2019-220264 (the 2017 test).
- **[P]** Pascioni et al., "Medium-Sized Helicopter Noise Abatement Flight Test", VFS 76th Forum, 2020
  (the 2019 Coyle test).
- **[G17]** Greenwood, "Helicopter Flight Procedures for Community Noise Reduction", AHS 73rd Forum, 2017.
- **[S20]** Stephenson et al., "Development and Validation of Generic Maneuvering Flight Noise
  Abatement Guidance for Helicopters", VFS 76th Forum, 2020.
- **[J]** Johnson, *Model for Vortex Ring State Influence on Rotorcraft Flight Dynamics*, NASA/TP-2005-213477.
- **[AC]** FAA AC 150/5390-2D *Heliport Design*, 2023.

## Approach angle

- FAA definitions: normal approach 7-12 deg [HFH p. 9-19]; steep approach about 13-15 deg, mainly for
  obstacles or confined areas [HFH p. 10-5]; shallow 3-5 deg [HFH p. 10-6].
- East Hampton S-76 operators report 12-14 deg+ after N3, at about 2,000 fpm, near autorotation
  ("float"); shallower in tailwinds [V p. 19]. **Reported in interviews, not tracked.** Volpe's own
  recommendations from tracked S-76 flights were 7.5 deg (1,000 fpm at 100 kt) and 5.8 deg (650 fpm)
  [V pp. 45-46].
- Flown in NASA tests: 2017, steady descents 3-12 deg at 40-100 KIAS; B407 approaches at -12 deg
  (from 80 KIAS) and -14 deg (from 60 KIAS); AS350 and EC130 at -12 deg [W Tables 7, 17-19]. 2019,
  S-76D steady descents -3 to -12 deg at 60-100 KIAS; approaches -5, -6, -7.5 deg [P p. 2].
- Heliport approach surfaces are 8:1 (7.1 deg) obstacle-clearance surfaces, not flight paths [AC §2.12.2].
- Certification reference approach: 6 +/- 0.5 deg [14 CFR 36 App. H, H36.107].

## Descent rate

- 2,000 fpm: operator-reported S-76 practice at East Hampton, near idle power [V p. 19]; read as a
  practical upper bound. Volpe's modified procedures used about 2,000 and 1,400 fpm [V p. 21]; its
  Flight 24 recommendation 800-900 fpm [V p. 46].
- 2017 NASA decelerating approaches were mostly flown at 1,000 fpm, EC130 at 1,200 fpm [W pp. 77-81].

## Deceleration

- Lappos et al. (2000, cited by [V p. 35]) tested S-76 decelerations of 0.8-2.0 kt/s on 6 and 9 deg
  approaches; best 9 deg at 1.2 kt/s. **This is the source of the 1.2 kt/s figure, not Volpe's own
  test.**
- Volpe recommended a minimum of 1 kt/s, and on Flight 24 1.5-2 kt/s at 800-900 fpm [V pp. 45-46].
- 2017 NASA test flew 1, 1.5 and 2 kt/s at 1,000 fpm (B407, B206, R66; AS350 1 and 1.5); B407 at 1 and
  2 kt/s on 9 deg; B407 level decelerations at 2, 2.5 and 3 kt/s [W pp. 77-80].
- **Deceleration is not always quieter.** "Decelerations, even of moderate magnitudes of 0.1 g or less,
  can cause significant increases in A-weighted noise levels due to the onset of BVI" [G17 p. 7; S20];
  "every 0.1 g ... of longitudinal deceleration has the same effect as descending ... 6 deg more
  steeply" [P p. 4]; an S-76D approach decelerating on a -6 deg path had the largest 65 dBA SEL
  footprint, and a -5 deg approach with deceleration delayed to x = -2,000 ft the smallest [P].
  Implication: decelerate late, on a steep segment or level, not during a shallow descent or a turn.
- No published passenger-comfort limit in kt/s was found. Pitch change for steady deceleration is about
  atan(a/g): 4.5 deg at 1.5 kt/s **[arithmetic]**.

## Height-velocity diagram

- The H-V diagram gives the airspeed and height combinations from which an average pilot can land
  after an engine failure; the shaded areas "should be avoided"; it is advisory, not a restriction,
  and valid only within the flight manual's weight and density-altitude range [HFH pp. 7-2, 7-3].
- S-76 operators fly Category A takeoffs [V p. 19]; Volpe recommended a stable 45 kt segment
  consistent with a Category A approach [V p. 45].

## Vortex ring state

- FAA training threshold: descent above 300 fpm, 20-100 % power, airspeed below about 10 kt
  [HFH p. 10-5] or below effective translational lift [HFH p. 11-10]; tailwind steep approaches are
  conducive.
- NASA's fitted stability boundary: Vz/vh from -0.45 to -1.5, extending to Vx/vh = 0.95 [J Table 4].
  With hover induced velocities estimated at 33-40 ft/s for these types **[arithmetic, disk loadings
  not checked]**, onset is about 900-1,100 fpm below about 20 kt, and a straight still-air glide path
  would need to be steeper than about 25 deg to enter it: 12-14 deg finals are clear of VRS until the
  final slowdown or a tailwind.

## Not obtained

The HAI/VAI Fly Neighborly Guide and type help sheets (B407 sheet seen only in excerpt
**[unverified]**: "For noise abatement approaches at greater than 1200 fpm, decelerate as late and as
quickly as practical and safe"); Lappos et al. 2000; flight manual limitations for these types.
