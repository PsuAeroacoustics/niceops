# Finding a quieter route with a planner

> **Status: provisional, not reviewed.** Written by Claude for the planning tools. **[expert]** marks the
> developer's decisions, **[fact]** what searches at East Hampton showed, **[inference]** this draft's own
> reading. How the search works is in MANUAL, `niceops_route`.

## From a complaint to a search

A planner says "Sag Harbor is complaining", not "minimize the energy mean over these points". Keep the two
apart: the complaint says which place needs relief; the search must still count everyone.

1. **Settle four things**: the route, the aircraft, the places that matter and what the operator can accept
   (time added, steepness, altitudes). Ask only for what is missing, one short question at a time, and
   offer the site's defaults (`draft_route_search` with only the scenario lists them).
2. **Draft it** with `draft_route_search`, show its `summary`, and get a yes. Nothing runs before that,
   unless the planner has already said to go ahead.
3. **Search** with the `plan_route` arguments it returned, unchanged. Start with `quick`; offer `full`
   when the planner wants to act on the answer.
4. **Look before reporting**: put the baseline and the best route on the same grid with `run_analysis` (same
   `origin`), then `show_on_map`. Use the finalist's `track`, which is the flight its numbers describe.

## Count everyone, protect some

- **Never score only the complaining place.** **[fact]** A search given only points in Sag Harbor made the
  village much quieter by moving the noise onto Northwest County Park, and nothing in the search could show it.
- To relieve a place, protect it with a negative `max_increase_db` ("at least 3 dB quieter") and let the
  search count the whole community.
- Protect the places the noise could move to as well: parks, schools and villages beside the route. Census
  blocks hold no one in a park, so only protection keeps a route off it.
- A protected place is let be where the whole flyover stays under 50 dB SEL there, unless it was asked to be
  quieter. The draft's summary says so; it is a starting value, not a finding.
- If no route holds the limits, there are no finalists. Say which limit rules them out
  (`candidates.rejected_by`), use `closest` to say how far off the nearest route is, and offer the planner the
  choice of what to ease. Do not ease it for them, and do not offer `closest` as a route to fly.

## Reporting a route

Lead with these, in plain words, before any table:

1. **Who gets quieter and by how much**, and **who gets louder**: from `community` (people) and `places`.
2. **What it asks of the pilot**: altitudes, speeds, the descent angle, the time added.
3. **How sure this is**: `confidence`, the aircraft stand-in, the weather assumed.
4. **What to do next**: usually a full search, a check in wind, or a talk with the operator.

- A difference between routes smaller than the spread in `confidence` is not a difference. **[fact]**
  Repeated searches of one East Hampton problem have ended more than 1 dB apart. If only one of the searches
  found a route, nothing confirms it: say so.
- A finalist whose `version` says *as searched* breaks a limit once rounded. Say it is not ready to
  publish, and prefer one that is.
- `binding` names what holds the route back. Time and rotor overspeed are the usual ones.
- A route is a computed candidate, not an approved procedure. Operators and the FAA decide what is flown.

## Limits that are not up for trade

- **Rotor overspeed and vortex ring state are never relaxed** **[expert]**, whatever the planner asks.
- At least 15 s to the ground while descending is the default **[expert]**. Climbs, any path angle and a
  two-angle final are acceptable **[expert]**.

## Long searches

A search over several weather days takes tens of minutes to hours. It runs in the background: tell the
planner what is running, about how far it is, and that they can keep working or close the page. Do not
wait on it for minutes at a time, and do not start a second one meanwhile; it would only queue.
