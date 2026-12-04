# Interview record: rounds 0 and 1

The questions as asked (multiple choice, with free text), and the answers as given. Interviewer:
Claude (claude-fable-5-2, then claude-opus-5-5), 2026-12-03. Expert: a NICEOPS developer.

## Round 0 (while planning)

**Q.** When two candidate procedures are compared in NICEOPS with the same database, observers and
atmosphere, how large a difference in SEL at a point would you treat as a real difference between
the procedures? (Options: about 1 dB; about 3 dB; 5 dB or more; no single number.)

**A.** "It depends. 1 dB, on average, would be a large change in SEL. At a single point, it may
not be that important, since the sound may have simply been redirected somewhere nearby. However,
in general, a 1 dB change in SEL is much more significant than a 1 dB change in SPL."

**Q.** What should a noise abatement comparison be judged by, in your practice? (Multi-select.)

**A.** SEL contour areas; levels at named points; the difference map; the DNL of the operation set
(all four offered).

**Q.** Which mistakes do you most often see from people new to this kind of analysis, or would most
expect an LLM to make? (Multi-select.)

**A.** Being off the database unknowingly; unflyable or artificial tracks; the wrong model for the
question; and (added) "making acceptable tradeoffs between runtime and accuracy". Not chosen:
over-reading absolute levels.

**Q.** (Planning) Who is the user? **A.** An airport or heliport planner.
**Q.** Which scenarios? **A.** Heliport approach and departure; en-route overflight; a day's
operations. (Not chosen: complaint investigation.)
**Q.** Real or synthetic sites? **A.** Real sites, public data.
**Q.** Where do flight constraints come from? **A.** Interview the expert and encode it.
**Comment (unprompted):** the flight-test cases (Coyle Field and others) are primarily for model
validation and do not represent how most users will use the tool; keep them for validation, and
develop scenarios that help people design noise abatement operations for their own circumstances.

## Round 1: framing an analysis

**Q.** Which real site should the planning scenarios be built at? **A.** East Hampton Airport (HTO).

**Q.** My reading of the docs: for a planning comparison the defaults that run silently are grass
ground (225 kPa s/m^2), a 1.2 m microphone, ground effect on, still uniform air, no terrain;
humidity has no default. Which should the agent ask the planner about, rather than take and state?

**A.** Weather (temperature, humidity, wind); ground cover; terrain. (Not chosen: "none: take and
state".)

**Q.** Which humidity and temperature should the agent use when a planner gives none? (Options: ISA
+ 70 % RH; 14 CFR 36 reference; site climatology; ask the planner.)

**A.** Site climatology.

**Q.** Before running anything, what must the agent establish with the planner?

**A.** The decision the analysis supports; aircraft and loading; operating constraints; the places
that matter (all four offered).

## Follow-ups not yet asked

- Why a 1 dB change in SEL weighs more than 1 dB in SPL, and over what "on average" is taken (an
  area at or above a level? the population?).
- Over-reading absolute levels: was it left out because it matters less, or because it is
  understood?
- Site climatology when the planner has none: may the agent propose values from a cited source for
  the planner to confirm?
- Runtime against accuracy: which options and grid densities are worth their cost for which question.
