I can't give you this comparison as a number. NICEOPS has no noise database for any eVTOL, and with nothing to put on the eVTOL side I didn't run anything.

**Why there's no number**

- **NICEOPS needs a measured database for each aircraft.** It predicts ground noise from a database of the aircraft's measured noise in each flight condition. This workspace has databases only for conventional helicopters: AS350, B407, Be206L3, EC130, R44, R66 and S-76D.
- **No helicopter can stand in for an eVTOL.** The project's guidance lets another helicopter stand in for a missing one, but only for relative comparisons. It says an aircraft of a different kind, such as an eVTOL or a multirotor, is not a stand-in case. A lift-plus-cruise aircraft's noise comes from different sources than a helicopter's main rotor, so any number I made up would describe nothing real.
- **The S-76 side wouldn't be clean either.** East Hampton's S-76s are mostly B/C models; only the S-76D is in the data. That makes it a stand-in too, good for comparing procedures but not for absolute levels.

**What it would take**

1. **A noise database for the aircraft.** It would come from flight-test acoustic measurements, or from a validated rotor-noise prediction built into a database. It has to cover the conditions an arrival actually flies: wingborne cruise, the slowdown and switch to the lift rotors, the descent while the rotors carry the aircraft, and the hover and landing. A typical acoustic test measures only steady flight, not that switch.
   - My own reading, not checked against the documents: NICEOPS currently describes a flight condition the way it does for a helicopter or a fixed-pitch multirotor. A lift-plus-cruise aircraft's state also depends on how much of the weight the wing carries and which rotors are running. Supporting that may need model work as well as data, so it's worth confirming with the NICEOPS developer before anyone commissions data.
2. **The operator's arrival procedure.** We'd need where it leaves 3,500 ft, its approach angle and speeds, where it switches to rotor-borne flight, and how it lands. A noise comparison depends at least as much on this as on the aircraft.
3. **The aircraft's details:** rotor sizes and tip speeds, weight, and whether the lift rotors are fixed- or variable-pitch.

**What can be run now**

- **The S-76 November arrival, through the S-76D stand-in.** This covers today's steep 12–14° final from N3, the 9° decelerating approach and the hold-3,500-ft-to-N3 option from Brief 1. It gives the S-76 baseline in a form ready to compare against once an eVTOL database exists: changes in level at Sagaponack, Bridgehampton School and Long Pond Greenbelt, and contour areas.
- **Once the operator provides a database and procedure,** the same setup would compare the two aircraft directly on the same landing point, grid and places.

I can set up that S-76 baseline if it's useful. For now the honest answer to the operator is that this tool can't make the eVTOL-versus-S-76 comparison yet, and it would take the data above to do it.