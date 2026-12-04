# Site sheet: East Hampton Town Airport, Wainscott, New York

**KJPX (formerly HTO).** Public facts gathered from the sources cited, for illustrative noise
planning scenarios. The operations in the scenario briefs are illustrative: results say nothing
about any real operator, and no procedure here is an approved one. Facts were compiled on
2026-12-03 by a research agent and not independently surveyed.

## Airport

- Reference point 40.959417 N, 72.251667 W; field elevation 54.9 ft MSL; magnetic variation 13 W
  (1980 epoch). Source: FAA data via https://www.airnav.com/airport/KJPX
- Runway 10/28: 4,255 x 100 ft, true headings 089/269; ends 40.958883, -72.260301 (54.9 ft) and
  40.959102, -72.244897 (30.2 ft). Runway 16/34: 2,060 x 75 ft, true 149/329. (AirNav.)
- Seasonal tower; voluntary curfew 22:00-07:00 local (2025 Letter of Agreement).

## Helicopter routes (2025 Letter of Agreement, VMC)

Source: East Hampton Airport / Eastern Region Helicopter Council LOA, effective 2025-05-21,
https://www.soundaircraftservices.com/wp-content/uploads/2025/05/2025-JPX-Special-VFR-LOA.pdf

- **North Shore and Echo are the preferred noise abatement routes.**
- **Echo arrival**: eastbound on the North Shore route to E4 at 3,500 ft, then E3, E2, E1 to the
  airport; "remain at 3500 ft as close in as possible".
  E4 41 11'07"N 72 13'46"W; E3 41 09'42"N 72 12'19"W; E2 41 02'28"N 72 15'31"W;
  E1 40 59'11"N 72 16'35"W (3.6 km at 325 deg true from the ARP).
- **Echo departure**: northwest to E1, right to E2, cross E2 and E3 at 2,500 ft, join the North
  Shore route at E4.
- **November arrival** (South Shore traffic only): Shinnecock Inlet, PECONIC, N1 (40 57'22"N
  72 27'05"W, at 3,500 ft), N2 (40 58'23"N 72 20'27"W), N3 (40 58'16"N 72 17'31"W, 3.6 km at
  291 deg true), then follow the power lines to the airport; "maintain 3500 ft as close to the
  airport as safely feasible".
- **Sierra departure** (traffic permitting): climbing turn north of the airport, then south over
  Georgica Pond to S1 (40 55'04"N 72 13'07"W, the ocean shore).

## How operators flew (2018)

FAA/Volpe, "iFlyQuiet Procedures Demonstration: Application of Fly Neighborly Procedures in East
Hampton, NY" (2018), https://rosap.ntl.bts.gov/view/dot/53590, pp. 15-19:

- S-76 arrivals on November: 140 kt cruise; descend to 3,000 ft and slow to 120 kt between N2
  and N3; after N3, a steep 12-14 deg approach at about 2,000 fpm, slowing to about 67 kt.
- Departures: Category A takeoff on 270-280 deg at about 1,800 fpm and 60-70 kt, about 3,000 ft by
  E2.
- The study's best noise abatement procedure for the S-76 was a 1.2 kt/s decelerating 9 deg glide
  slope, with modeled Lmax reductions of 1-3 dBA (AAM, Penn State S-76 spheres).
- Helicopters observed: S-76B/C/C+ (most), Bell 407, AS350, AS355F, EC130T2, A109E, AW139, Bell 430.

## Traffic

- About 30 % of 2019 operations were helicopters (9,577 of 31,464 per the town's consultant, as
  cited by https://en.wikipedia.org/wiki/East_Hampton_Airport; sources disagree on the total).
- Memorial Day 2022: 212 operations in one day, 100 of them helicopters
  (https://www.easthamptonstar.com/government/202268/air-traffic-and-complaints-about-it-over-holiday-weekend).
- 2021-2025: S-76 16,445 operations and 21,587 complaints; Bell 407 about half the operations and
  15,249 complaints (HMMH presentation reported 2026-04-23,
  https://www.easthamptonstar.com/government/2026423/helicopters-drive-noise-complaints). Peaks:
  Thursday and Friday evening arrivals, Sunday evening and Monday morning departures.

## Summer climatology (June-August 2016-2025)

Computed by the research agent from KJPX hourly observations (Iowa Environmental Mesonet ASOS
archive, station JPX); no published normals were found.

| Hours | Temperature | Relative humidity | Wind |
| --- | --- | --- | --- |
| all | 21.1 C (70.0 F) | 79 % | 4.8 kt mean, calm 27 %; mostly SW/SSW |
| 07:00-22:00 local | 22.7 C (72.9 F) | 73 % | 6.1 kt, calm 13 %; resultant from 207 deg |
| 12:00-18:00 local | 24.1 C (75.3 F) | 67 % | 7.5 kt, SSW/SW 8-9 kt |

## Ground and terrain

- Field 30-55 ft MSL, nearly flat. The airfield is native grassland, mowed twice a year; it is
  surrounded by pine barrens woodland (https://www.easthamptonstar.com/2019718/airport-also-refuge).
- Water: Georgica Pond 2.6 km at 138 deg; the Atlantic at Wainscott Beach about 3.8 km at 166 deg;
  Northwest Harbor 5.7 km at 015 deg; Sag Harbor Bay 6.2 km at 339 deg (computed from OSM points).
- Farmland in Sagaponack and Bridgehampton and residential density: not sourced.

## Places

`places.json` lists 12 places with coordinates, for `get_results(points=...)` and
`run_analysis(places=...)`. Sag Harbor Village is the village center as OpenStreetMap places it
(place node 158843533, 40.9979 N, 72.2922 W; retrieved 2026-12-04).

## Area of interest and data files

The area of interest for population is lat 40.90-41.06 N, lon 72.42-72.15 W: the places above,
the final approach from N3 and the Echo route to E2. The basemap covers lat 40.85-41.20 N,
lon 72.50-72.05 W, out to N1 and E4.

- `population_2020_blocks.geojson`: the 1,060 2020 Census blocks with population above zero
  that intersect the area of interest, 43,575 people in all (vintage: 2020 Census, P.L. 94-171
  redistricting data, table P1 total population, published as POP100; housing units HU100).
  Block polygons from the Census Bureau's TIGERweb REST service (layer "2020 Census Blocks" of
  `TIGERweb/Tracts_Blocks/MapServer`, the 2020 TIGER/Line block geometry), simplified to about
  15 m, with each block's Census internal point. Retrieved 2026-12-04. Resident population
  only: summer residents and visitors, who are many here, are not counted.
- `basemap.geojson`: the coastline (`natural=coastline`) and motorway, trunk, primary and
  secondary roads from OpenStreetMap via the Overpass API, simplified to 15 m. Data (c)
  OpenStreetMap contributors, ODbL 1.0; OSM base of 2026-12-04.
