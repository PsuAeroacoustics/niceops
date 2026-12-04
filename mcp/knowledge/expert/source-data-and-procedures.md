# Source data, surrogates and designing procedures

> **Status: expert guidance, provisional.** Elicited from a NICEOPS developer in interview rounds 2
> and 6 (record: `interviews/round-02-06a.md`) and written up by Claude. **[expert]** marks the
> developer's answers, **[interpretation]** how the write-up applies them (not yet confirmed),
> **[fact]** what the files or runs show.

## Surrogate aircraft: relative comparisons only

When the planner's aircraft has no database, another type's database may stand in **for comparing
operations only, never for absolute levels at a place** **[expert]**. So an S-76D database may be
used to ask "is procedure B quieter than procedure A for the S-76B/C flown here?", but not "how loud
is the S-76B/C at the school?".

**[interpretation]** When a surrogate is used:

- Say so in the answer, naming the aircraft modeled and the one meant.
- Report differences between operations, not levels, as the result; any level shown is labeled as
  the surrogate's.
- Choose a surrogate of similar class (size, rotor, weight) and say why.
- An aircraft of a different kind altogether (an eVTOL, a multirotor) is not a surrogate case: there
  is no database and no answer.

## Results that lean on extended or synthesized spheres: usable, with the share stated

Databases store spheres the builder extended to other path angles, and a synthesized hover
**[fact]**. Results that draw on them are **usable, but the share of exposure they supply must be
stated, and differences driven by them treated as uncertain** **[expert]**.

How to find the share:

- Ask for the `provenance` output; `get_results(items=["provenance"])` gives the energy-weighted
  shares of extended path angles and synthesized hover over the observers near the maximum.
- For databases that do not record which spheres are which (B407, Be206L3, EC130, RO-44, RO-66),
  NICEOPS cannot report the share; it reads zero **[fact]**. Say that the share is unknown, and that
  the B407's hover is synthesized (with measured corrections at two rings) per the manual.

**[interpretation]** In a comparison, check whether the variants differ in how much they lean on
these spheres. If the hover is the same in both (same place, height and duration), its share is
common and largely cancels; if the variants differ mainly in a steep descent that only extended
spheres cover, the difference itself is uncertain, and the answer says so.

## Designing variants that can be flown

The agent applies flight limits when it designs approach and departure variants **[expert]**:

- **Approach angle limits**: a final approach no steeper than the type can fly acceptably, with a
  deceleration that keeps clear of vortex ring state on steep approaches.
- **Deceleration rates**: ordinary, comfortable rates, with no aggressive flare.
- **Stay out of the height-velocity (H-V) avoid region**: no low, slow segments away from the pad.

The numbers are still to be given by the developer. **[interpretation]** Until then, the agent
states the limits it assumed and where they came from (e.g. the Volpe 2018 East Hampton study:
S-76 operators fly 12-14 deg finals at about 2,000 ft/min; the study's best S-76 procedure was a
9 deg decelerating approach at 1.2 kt/s), and flags any variant beyond what operators fly.
`niceops_procedure`'s defaults (0.1 g pull, 10 deg/s roll rate, 0.5 m/s^2 acceleration) are
smooth-flight limits, not flyability limits **[fact; interpretation]**.

**Airspace and routes** **[expert]**: be aware of airspace restrictions and comply with them in most
cases. Be aware of existing routes too, but some problems ask for the consequences of changing the
routes: then a variant off the published route is the point of the study, not a violation. Read the
brief for which it is.

## The levers to try

All four matter for approach noise abatement **[expert]**:

1. **Avoid blade-vortex interaction (BVI) conditions**: moderate descents at moderate speeds put the
   rotor in strong BVI. Shallow or steep descents, and their speeds, change it.
2. **Altitude and distance**: staying higher longer, then a steeper final, gains by spreading and
   directivity.
3. **Lateral routing**: moving the path away from people, over water or woods. This redistributes
   noise; report where it went.
4. **Speed and deceleration**: where and how fast the aircraft decelerates (transient loading, the
   flare).

**[interpretation]** A sensible first set of variants changes one lever at a time from the baseline,
so a difference can be attributed; the profile plot and state summary show which lever changed
what, and the provenance shows whether the change moved the exposure onto different spheres.

## Comparable variants

**[fact, from the hand-built comparison]** Variants must end in the same state: the same landing
point (`create_procedure(end_at=...)`), the same final height and the same hover duration, with one
`--origin` and one grid. Two approaches that end 1.6 km apart, or hover at different heights, differ
near the field by tens of dB for reasons that have nothing to do with the procedure being studied.
