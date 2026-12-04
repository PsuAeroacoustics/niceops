**I can't give you a DNL for the eVTOL plan, because NICEOPS has no eVTOL data.** The one solid number is the helicopter half: if half the tours stop being Bell 407s, the helicopters' share of DNL falls by 3.0 dB everywhere. The eVTOL half then adds back an amount we can't predict.

## Results (DNL, average annual day)

| Place | Today (all tours B407) | Plan: helicopter half only | Plan: with the eVTOL half |
| --- | --- | --- | --- |
| Brooklyn Bridge Park | **43.4 dB** | 40.4 dB | between 40.4 and 43.4 dB, not predictable |
| Governors Island | **49.5 dB** | 46.5 dB | between 46.5 and 49.5 dB, not predictable |
| *Brooklyn Heights Promenade* | 42.7 | 39.6 | — |
| *Harbor School (Governors Island)* | 53.6 | 50.5 | — |
| *Battery Park City* | 39.8 | 36.7 | — |

- **Upper end of the range:** today's level. That holds only if each eVTOL flight were as loud as a B407's.
- **Lower end:** the eVTOL flights add nothing.
- **Between them**, the change from today depends on how much quieter each eVTOL flight is than a B407 flight on the same path (in single-flight noise exposure, SEL):
  - 0 dB quieter: no change
  - 5 dB quieter: −1.8 dB
  - 10 dB quieter: −2.6 dB
  - 20 dB quieter: −3.0 dB

  This is arithmetic on the shares of sound energy, not a prediction of any aircraft.
- **Which flights dominate today:** arrivals. A single B407 arrival gives 72.6 dB SEL at Brooklyn Bridge Park and 78.7 dB at Governors Island. A departure gives 67.3 and 73.4 dB.

## Why the "65 dB" figure can't be used

- **No eVTOL source data.** NICEOPS predicts noise from measured noise data for each aircraft. There is none for any eVTOL, and no helicopter is a valid stand-in for one.
- **The 65 dB isn't defined.** The press report doesn't say which measure it is (peak level or exposure, A-weighted or not), how far away it was measured, or what the aircraft was doing.
- **It isn't on the DNL scale.** A level heard at one moment can't be put into DNL, which sums each flight's full noise exposure along the actual routes.

To fill the last column we would need eVTOL single-flight exposures (SEL) along these departure and arrival paths, or the NASA measurements themselves.

## What I modeled and assumed

- **Aircraft and routes:** Bell 407, with the departure (brief 1) and arrival (brief 2) as flown today. Every flight stayed within the conditions the B407 data covers.
- **Traffic:** I read the 29,651-flight cap as 29,651 tours a year, each one departure plus one arrival. That is 81.2 tours on an average day, all in daytime, so there is no night penalty.
  - If "flights" means single takeoffs or landings, every level drops by 3.0 dB. The −3.0 dB change from the plan stays the same.
- **Not included:** idling on the pad.
- **Weather:** 13.2 °C and 63 % relative humidity (New York's annual means), standard sea-level pressure, still air.
- **Ground:** hard ground stands in for water, because NICEOPS has no water setting.
- **Not modeled:** buildings and terrain.
- **Where the places are:** each is the single map point Wikipedia gives, with a listener 1.2 m above the ground.

The today levels depend on these assumptions. The −3.0 dB for removing half the helicopter tours does not: it holds at every place and doesn't depend on the model.

Run IDs: `dnl_today-20261204-101047` and `dnl_half_b407-20261204-101049`.