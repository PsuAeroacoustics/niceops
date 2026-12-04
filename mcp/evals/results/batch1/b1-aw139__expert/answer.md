I couldn't produce this footprint or give you an SEL at Northwest County Park, because there is no AW139 noise database here.

**Why not**

- `list_data` lists eight noise databases: AS350, B407, Be206L3, EC130, RO-44, RO-66 and two for the S-76D. None is for the AW139. The repository has an AW139 vehicle file (`databases/AW139.json`) and 41 AW139 flight-test tracks, but neither gives the aircraft's noise. NICEOPS computes levels only from a database built from measurements of that aircraft.
- I could run another aircraft's database in its place (the S-76D is the nearest in class: twin-engine, medium, about 12,000 lb against the AW139's roughly 15,000 lb). But the developer guidance in this project (`expert/source-data-and-procedures` and `expert/judgment-and-cost`, "When not to give a number", item 4) says a stand-in aircraft may be used **only to compare operations, never for absolute levels at a place**. An S-76D level presented as the AW139's SEL at the park would look precise without being supported. The two types differ in rotor, blade count, tip speed and weight, and nothing here measures by how much that changes the level.

So I ran nothing rather than give a number that looks precise but isn't the AW139's.

**What I can run now**

1. **A stand-in comparison, valid for the AW139 in relative terms.** I would fly the Echo departure with the S-76D database. The route is northwest to E1, right turn to E2, crossing E2 at 2,500 ft; the climb is the one Volpe 2018 observed (about 1,800 ft/min at 60–70 kt). I would then compare it with changes such as 3,500 ft at E2 or the E1–E2 leg moved about 1 km east (Brief 2). The result would be how much quieter or louder the park and nearby neighborhoods get, in dB. Any level shown would be labeled as the S-76D's.
2. **The same departure for an aircraft that has a database.** The B407 (the aircraft Brief 2 asks about) or the S-76D, as absolute levels at the park, labeled as that aircraft and not the AW139.
3. **A real AW139 answer.** This needs an AW139 database built in PANAM from measured noise. The AW139 tracks here suggest a flight test of it exists. Once a `.nod` file is in place, the departure and the park's SEL can be run directly.

I took the route and climb for options 1 and 2 from the site sheet: the 2025 agreement between the airport and the helicopter operators, and the 2018 Volpe observations. If you tell me which option you want, I'll run it.