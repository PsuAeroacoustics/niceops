#!/usr/bin/env python3
"""How the summer winds at East Hampton change SEL at the named places, for two typical operations.

Run from the repository root with the server environment, e.g.
  NICEOPS_MCP_RUNS=/some/scratch NICEOPS_MCP_THREADS=4 mcp/.venv/bin/python mcp/evals/studies/east_hampton_winds.py
Reads kjpx_summer_wind_classes.json (KJPX June-August 2016-2025, 07-22 local) beside this file and
writes east_hampton_winds.json there. Each wind class runs --wind SPEED,DIR with --refraction
stratified over grass in the summer operating-hours air; calm runs still air. The climatological
mean is the frequency-weighted energy mean over the classes.
"""
import json, math
from pathlib import Path
from niceops_mcp import runs, results

HERE = Path(__file__).resolve().parent
ARP = {"lat": 40.959417, "lon": -72.251667}
places = json.load(open("mcp/scenarios/east-hampton/places.json"))["places"]
wind = json.load(open(HERE / "kjpx_summer_wind_classes.json"))["classes"]
SECT = {"N": 0, "NE": 45, "E": 90, "SE": 135, "S": 180, "SW": 225, "W": 270, "NW": 315}

# Wind cases: calm, each sector at the light and moderate class means, and SW at 14 kt; a sector's
# 13+ kt hours go with its moderate class except SW's.
cases = [("calm", None, None, wind["calm"]["percent"])]
for s, d in SECT.items():
    light = wind[f"{s} 3-7"]
    mod = wind[f"{s} 8-12"]
    strong = wind[f"{s} 13+"]
    cases.append((f"{s} {light['mean_kt']}kt", d, light["mean_kt"], light["percent"]))
    if s == "SW":
        cases.append((f"{s} {mod['mean_kt']}kt", d, mod["mean_kt"], mod["percent"]))
        cases.append((f"{s} {strong['mean_kt']}kt", d, strong["mean_kt"], strong["percent"]))
    else:
        cases.append((f"{s} {mod['mean_kt']}kt", d, mod["mean_kt"], mod["percent"] + strong["percent"]))
total = sum(c[3] for c in cases)

final = [{"type": "speed", "to_speed_kt": 0, "rate_kt_per_s": 1.5, "angle_deg": -4}, {"type": "hover", "duration_s": 10}]
OPS = {
    "november_arrival_S76D": dict(
        database="databases/S-76D_fixed_load_factor.nod", vehicle="databases/S-76D.json", end_at=ARP,
        procedure={"start": {"lat": 40.98, "lon": -72.34, "alt_ft": 2800, "speed_kt": 120, "course_deg": 111, "ground_alt_ft": 55},
                   "segments": [{"type": "level", "distance_m": 3700},
                                {"type": "speed", "to_speed_kt": 67, "rate_kt_per_s": 1.2, "angle_deg": -13},
                                {"type": "descent", "angle_deg": 13, "until_alt_ft": 371}] + final}),
    # Echo departure: lift off at the ARP, accelerate climbing toward E1 (325 deg true), climb at
    # about 1,800 ft/min at 65 kt, turn right toward E2 (356 deg), reach 2,500 ft, accelerate to 110 kt.
    "echo_departure_B407": dict(
        database="databases/B407_fixed_load_factor.nod", vehicle="databases/B407.json", end_at=None,
        procedure={"start": {"lat": ARP["lat"], "lon": ARP["lon"], "alt_ft": 60, "speed_kt": 0, "course_deg": 325, "ground_alt_ft": 55},
                   "segments": [{"type": "hover", "duration_s": 5},
                                {"type": "speed", "to_speed_kt": 65, "rate_kt_per_s": 1.5, "angle_deg": 8},
                                {"type": "climb", "angle_deg": 15, "until_alt_ft": 1500},
                                {"type": "turn", "bank_deg": 15, "turn_deg": 31},
                                {"type": "climb", "angle_deg": 8, "until_alt_ft": 2500},
                                {"type": "speed", "to_speed_kt": 110, "rate_kt_per_s": 1.0},
                                {"type": "level", "duration_s": 60}]}),
}
AIR = {"temperature": 295.85, "humidity": 73, "pressure": 101.325, "origin": [ARP["lat"], ARP["lon"]],
       "ground_elevation": 54.9, "grid": [-30000, 15000, -12000, 34000], "gridstep": 400}

out = {"cases": [{"name": c[0], "from_deg": c[1], "speed_kt": c[2], "percent": c[3]} for c in cases], "ops": {}}
for op, spec in OPS.items():
    p = runs.create_procedure(op, spec["procedure"], check_database=spec["database"], vehicle=spec["vehicle"], end_at=spec["end_at"])
    assert p["exit_status"] == 0, p["output"]
    levels = {}
    for name, d, s, pct in cases:
        o = dict(AIR)
        if d is not None:
            o.update({"wind": f"{s}kt,{d}", "refraction": "stratified"})
        r = runs.run_analysis(f"{op}-{name}".replace(" ", "_"), spec["database"], tracks=[p["track"]], vehicle=spec["vehicle"], options=o)
        assert r["exit_status"] == 0, (op, name, r["errors"])
        lv = results.read_levels(results.level_files(runs.load_run(r["run_id"]))["sel"])
        levels[name] = {q["name"]: results.value_at(lv, q["x"], q["y"])[0] for q in results.locate_points(lv, places)}
        print(op, name, f"{r['wall_time_s']}s", flush=True)
    per_place = {}
    for pl in places:
        n = pl["name"]
        vals = [(levels[c[0]][n], c[3]) for c in cases if levels[c[0]][n] is not None]
        if not vals:
            continue
        mean = 10 * math.log10(sum(10 ** (v / 10) * w for v, w in vals) / sum(w for _, w in vals))
        still = levels["calm"][n]
        lo = min(v for v, _ in vals); hi = max(v for v, _ in vals)
        # weighted share of hours within 1 dB of still air
        near = sum(w for v, w in vals if abs(v - still) <= 1) / sum(w for _, w in vals)
        per_place[n] = {"still_air_sel": round(still, 1), "climatological_mean_sel": round(mean, 1),
                        "mean_minus_still": round(mean - still, 1), "min": round(lo, 1), "max": round(hi, 1),
                        "share_of_hours_within_1db_of_still": round(near, 2),
                        "by_case": {c[0]: (None if levels[c[0]][n] is None else round(levels[c[0]][n] - still, 1)) for c in cases}}
    out["ops"][op] = {"track_summary": p["track_summary"], "places": per_place}
(HERE / "east_hampton_winds.json").write_text(json.dumps(out, indent=1))
print(json.dumps({op: {n: {k: v for k, v in d.items() if k != "by_case"} for n, d in o["places"].items()} for op, o in out["ops"].items()}, indent=1))
