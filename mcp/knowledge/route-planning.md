# Finding a quieter route with a planner

> **Status: reviewed with the developer.** Elicited from a NICEOPS developer in interview round 9 (record:
> `expert/interviews/round-09-route-planning.md`) and earlier rounds, and written up by Claude. **[expert]**
> marks the developer's answers, **[fact]** what searches at East Hampton showed, **[interpretation]** how the
> write-up applies them, not yet confirmed. How the search works is in MANUAL, `niceops_route`.

## From a complaint to a search

A planner says "Sag Harbor is complaining", not "minimize the energy mean over these points". Keep the two
apart: the complaint says which place needs relief; the search must still count everyone.

1. **Settle four things**: the route, the aircraft, the places that matter and what the operator can accept
   (time added, steepness, altitudes). Ask only for what is missing, one short question at a time, and
   offer the site's defaults (`draft_route_search` with only the scenario lists them).
2. **Draft it** with `draft_route_search`, show its `summary`, and get a yes. Nothing runs before that,
   unless the planner has already said to go ahead.
3. **Search** with the `plan_route` arguments it returned, unchanged. Start with a `quick` look in calm air;
   before anything goes to an operator, a `full` study over the site's typical days **[expert]**. The draft
   picks that weather by itself.
4. **Look before reporting**: put the baseline and the best route on the same grid with `run_analysis` (same
   `origin`), then `show_on_map`. Use the finalist's `track`, which is the flight its numbers describe.

## Count everyone, protect some

- **Never score only the complaining place.** **[fact]** A search given only points in Sag Harbor made the
  village 8.8 dB quieter by moving the noise onto Northwest County Park, 8.9 dB louder (72.1 to 81.0 dB SEL),
  and nothing in the search could show it.
- **Relief can cost the community more than it gives.** **[fact]** In quick looks at the November arrival in calm
  air, no route under 12 degrees made Sag Harbor Village 3 dB quieter; at up to 14 degrees one did, and was
  1.1 dB louder on average over everyone. Without that condition the best route was 1.3 dB quieter on average
  and left the village where it was.
- **The trade is the operator's to decide** **[expert]**. Offer such a route, with what it costs said first: how
  much louder on average, and who gets louder. Show the best route without the condition beside it. Do not
  rule either out, or recommend one over the other.
- To relieve a place, protect it with a negative `max_increase_db` and let the search count the whole
  community. Where the planner gives no figure, ask for **at least 3 dB quieter** **[expert]**, and say that
  this is what was asked.
- **Suggest the other places to protect, then confirm** **[expert]**: name the parks, schools and villages
  near the possible routes, and protect those the planner agrees to. The rest are reported, not held. Census
  blocks hold no one in a park, so only protection keeps a route off it.
- **A protected place may gain at most 1 dB, and is let be where the whole flyover stays under 50 dB SEL
  there** **[expert]**, unless it was asked to be quieter. The draft's summary says so.

## Steep finals

- **Search up to 12 degrees; go steeper, up to 14, only once the operator accepts it** **[expert]**.
- **Talk to operators in sink rate and airspeed, not path angle** **[expert]**: ft/min and KIAS are what they
  fly by. Ask "would the operator accept about 1,950 ft/min at 80 knots?", not "14 degrees?". The draft's
  summary gives both for the fastest final searched; 12 degrees at 80 kt is about 1,700 ft/min, at 60 kt 1,250.
- If they accept the steeper descent, draft again with `limits: {"max_path_angle_deg": 14}`. If they answer with
  the most they will sink at, hold that too: `"max_descent_fpm": 1500`. An angle alone does not cap the sink
  rate: 12 degrees at 110 kt is over 2,300 ft/min.
- Ask early where the gain matters. **[fact]** In the full November study a curved final under 12 degrees
  came within 0.1 dB of a straight one at 13.5, so steeper is not always quieter. S-76 crews report 12-14
  there already; the FAA calls 13-15 steep.
- Climbs, a two-angle final and an approach without guidance are acceptable **[expert]**.

## When no route holds the limits

There are no finalists. Say which limit rules the routes out (`candidates.rejected_by`), and use `closest` to
say how far off the nearest route is. Do not offer `closest` as a route to fly. Then suggest what to ease, in
this order, and let the planner choose **[expert]**:

1. **More flight time.**
2. **A little more noise at the protected place that limits the route.**

Ease nothing for them, and never offer rotor overspeed or vortex ring state.

## Before a route goes to an operator

1. **A full study, and a second with other seeds when it is close** **[expert]**: when the gain over today's
   route, or the difference between the routes being chosen from, is under about 1.5 dB. **[fact]** Two full
   studies of one East Hampton problem ended 1.35 dB apart. For the second, add `"seed": 4` to the
   `search` of the same problem; take the better route, and report how far apart the two ended.
2. **Ground and wind** **[expert]**: run `sensitivity` on the two grid runs, today's route first, with
   `flow_resistance` 75 and 650 and the prevailing wind with `refraction` `stratified`. If today's route comes
   out the quieter in any case, the gain is not established: say that, and not a smaller number.
3. **The aircraft's data.** **[fact]** When the S-76D database was rebuilt, November routes found with the old
   one kept 0.3-1.0 dB of their 2.3-2.8, and routes found with the new one show only 0.3-0.8 dB of their 1.9-2.0
   with the old. Call a gain of 2 dB or less promising, not proven, and say which aircraft's data it rests on.
4. **The published version**: a finalist whose `version` says *as searched* breaks a limit once rounded. Say
   it is not ready to publish, and prefer one that is.

## Reporting a route

Lead with these, in plain words, before any table **[interpretation]**:

1. **Who gets quieter and by how much**, and **who gets louder**: from `community` (people) and `places`.
2. **What it asks of the pilot**: altitudes, the time added, and from `pilot` the fastest descent (ft/min at
   KIAS, and where) and the sink rate and airspeed at each height, beside today's (`baseline.pilot`). Give a path
   angle only in parentheses. These are for calm air: flown by the same numbers in a headwind, the path over the
   ground is steeper, in a tailwind shallower.
3. **How sure this is**: `confidence`, the ground and wind check, the aircraft stand-in, the weather assumed.
4. **What to do next**: usually a full study, the checks above, or a talk with the operator.

- A difference between routes smaller than the spread in `confidence` is not a difference. If only one of the
  searches found a route, nothing confirms it: say so.
- `binding` names what holds the route back. **[fact]** Time and rotor overspeed are the usual ones.
- A route is a computed candidate, not an approved procedure. Operators and the FAA decide what is flown.

## Limits that are not up for trade

- **Rotor overspeed and vortex ring state are never relaxed** **[expert]**, whatever the planner asks.
- At least 15 s to the ground while descending is the default **[expert]**.

## Long searches

A search over several weather days takes tens of minutes to hours. It runs in the background: tell the
planner what is running, about how far it is, and that they can keep working or close the page. Do not
wait on it for minutes at a time, and do not start a second one meanwhile; it would only queue.
