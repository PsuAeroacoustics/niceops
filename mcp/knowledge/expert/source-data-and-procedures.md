# Source data, surrogates and designing procedures

> **Status: expert guidance, provisional.** Elicited from a NICEOPS developer in interview rounds 2,
> 6 and 8 (records: `interviews/round-02-06a.md`, `interviews/round-08-review.md`) and written up by
> Claude. **[expert]** marks the developer's answers, **[interpretation]** how the write-up applies
> them (not yet confirmed), **[fact]** what the files, runs or studies show.

## Surrogate aircraft: similar class, relative comparisons only

When the planner's aircraft has no database, a database of a **similar class** (size, rotor,
weight) may stand in **for comparing operations only, never for absolute levels at a place**
**[expert]**. The **S-76D database is an acceptable surrogate for S-76B/C comparisons** **[expert]**.

**[interpretation]** Say so in the answer, naming the aircraft modeled and the one meant; report
differences between operations as the result; label any level shown as the surrogate's. An aircraft
of a different kind (an eVTOL, a multirotor) has no surrogate: no database, no answer.

## Results that lean on extended or synthesized spheres

Such results are **usable; state the share of exposure they supply, and treat differences driven by
them as uncertain** **[expert]**. Read the share from the `provenance` output. For databases that do
not record sphere origins (B407, Be206L3, EC130, RO-44, RO-66) the share is **unknown**, and the
server says so **[fact]**.

## The hover and the slow end of an approach

**Hover noise matters only close to the landing zone or vertiport, where no one lives, so it is
seldom relevant to community noise** **[expert]**. The East Hampton study bears this out for the hover
dwell itself: 10 s of hover added 1.2 dB at a place 0.94 km from the pad and nothing beyond 3 km
**[fact]** (`evals/studies/hover-east-hampton.md`).

**The slow end of the approach is different and is under investigation** **[expert: "this could be a
modeling issue we could investigate"]**. At that place 0.94 km from the pad, 73 % of the S-76D
approach's SEL energy came from below 30 kt (the last deceleration and the hover), and **the S-76D
database models everything below 45 kt with a copy of a measured 45 kt level pass** (no hover
correction) **[fact]**. FIDELITY finds the S-76D over-predicts the Coyle flare and climb-out by about
2 dB, about 3 dB below 10 deg of elevation **[fact]**. **[interpretation]** Until the investigation
reports, flag results at places within about a kilometer of a pad that draw mostly on flight below
45 kt as resting on that stand-in. The B407's hover was corrected with measured hovers at two rings
(0.5-3 deg and 18-25 deg below the horizon) **[fact, MANUAL]**.

## Designing variants that can be flown

Apply flight limits **as operators fly** **[expert]**, which the developer called reasonable and
asked to be supported with further evidence **[expert]**; the evidence is in
`guide/flight-limits-evidence` **[fact, provisional]**:

- Finals up to about 12-14 deg at up to about 2,000 ft/min are what S-76 operators report flying at
  East Hampton (interviews, not tracked); the FAA calls 7-12 deg normal and about 13-15 deg steep; NASA
  tests flew B407 approaches at -12 and -14 deg.
- Decelerations of 1-2 kt/s are well supported (2017 NASA tests; Volpe's recommendations); 1.2 kt/s is
  the best S-76 case of Lappos et al. (2000).
- Stay out of the height-velocity avoid region away from the pad, and clear of vortex ring state on
  the final slowdown and in tailwinds.
- **Deceleration is not always quieter**: even 0.1 g can bring on BVI. Decelerate late, on a steep
  segment or level, not during a shallow descent or a turn [G17, P in that document].

Flag any variant beyond these as beyond current practice; its flyability is for the operator.

**Airspace and routes** **[expert]**: comply with airspace restrictions in most cases; know the
existing routes, but some problems ask for the consequences of changing them.

## The levers to try

All four matter for approach noise abatement **[expert]**: avoiding blade-vortex interaction (BVI)
conditions; altitude and distance; lateral routing (which redistributes noise); speed and
deceleration.

**Recognize BVI from the data, not from encoded ranges** **[expert]**. **[interpretation]** For the
aircraft and speed in question, compare the database's levels across flight path angles
(`describe_database` lists the stored conditions; a run's provenance names the spheres used), and
look for the descent angles where levels rise; change one lever at a time from the baseline so a
difference can be attributed.

## Comparable variants

**[fact, from the hand-built comparison]** Variants must end in the same state: the same landing
point (`create_procedure(end_at=...)`), the same final height and hover duration, one `--origin`, one
grid, and named places evaluated from one observer file.
