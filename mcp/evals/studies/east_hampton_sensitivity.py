#!/usr/bin/env python3
# Run from the repository root with the server environment:
#   NICEOPS_MCP_RUNS=/some/scratch mcp/.venv/bin/python mcp/evals/studies/east_hampton_sensitivity.py
# Writes east_hampton_sensitivity.json in the current directory and prints the tables of sensitivity-east-hampton.md.
"""East Hampton sensitivity study: how much do ground cover, wind/refraction move (a) levels at the
named places and (b) the difference between two approach procedures (current 13 deg vs 9 deg)."""
import json, itertools
from niceops_mcp import runs, results
ARP = {"lat": 40.959417, "lon": -72.251667}
places = json.load(open('mcp/scenarios/east-hampton/places.json'))['places']
final = [{"type": "speed", "to_speed_kt": 0, "rate_kt_per_s": 1.5, "angle_deg": -4}, {"type": "hover", "duration_s": 10}]
P = {"current": [{"type": "level", "distance_m": 3700}, {"type": "speed", "to_speed_kt": 67, "rate_kt_per_s": 1.2, "angle_deg": -13},
                 {"type": "descent", "angle_deg": 13, "until_alt_ft": 371}] + final,
     "nine": [{"type": "level", "distance_m": 2000}, {"type": "speed", "to_speed_kt": 67, "rate_kt_per_s": 1.2, "angle_deg": -9},
              {"type": "descent", "angle_deg": 9, "until_alt_ft": 340}] + final}
tracks = {}
for n, segs in P.items():
    p = {"start": {"lat": 40.98, "lon": -72.34, "alt_ft": 2800, "speed_kt": 120, "course_deg": 111, "ground_alt_ft": 55}, "segments": segs}
    r = runs.create_procedure(n, p, check_database="databases/S-76D_fixed_load_factor.nod", vehicle="databases/S-76D.json", end_at=ARP)
    assert r["exit_status"] == 0, r["output"]
    tracks[n] = r["track"]
    print(n, "ends", r["track_summary"]["end"])
base = {"pressure": 101.325, "origin": [ARP["lat"], ARP["lon"]], "ground_elevation": 54.9,
        "grid": [-30000, 6000, -12000, 22000], "gridstep": 400}
air = {"temperature": 295.85, "humidity": 73}
cases = {
    "grass225 still": {**air},
    "snow30 still": {**air, "flow_resistance": 30},
    "soil650 still": {**air, "flow_resistance": 650},
    "concrete10000 still": {**air, "flow_resistance": 10000},
    "no ground effect": {**air, "no-ground_effect": True},
    "grass225 SW6kt stratified": {**air, "wind": "6kt,207", "refraction": "stratified"},
    "grass225 SW12kt stratified": {**air, "wind": "12kt,207", "refraction": "stratified"},
    "grass225 NE12kt stratified": {**air, "wind": "12kt,27", "refraction": "stratified"},
}
ids, times = {}, {}
for c, opts in cases.items():
    for n in P:
        o = {**base, **opts}
        if "no-ground_effect" in o:
            o.pop("no-ground_effect"); o["ground_effect"] = False
        rr = runs.run_analysis(f"{n}-{c}".replace(" ", "_"), "databases/S-76D_fixed_load_factor.nod", tracks=[tracks[n]],
                               vehicle="databases/S-76D.json", options=o)
        if rr["exit_status"] != 0:
            print("FAILED", c, n, rr["errors"][:2]); continue
        ids[(c, n)] = rr["run_id"]; times[(c, n)] = rr["wall_time_s"]
        for w in rr["warnings"]:
            if "measured spheres" not in w: print("  warn", c, n, w[:200])
names = [p["name"] for p in places]
def pts(rid):
    lv = results.read_levels(results.level_files(runs.load_run(rid))["sel"])
    return {q["name"]: results.value_at(lv, q["x"], q["y"])[0] for q in results.locate_points(lv, places)}
table = {}
for c in cases:
    if (c, "current") in ids and (c, "nine") in ids:
        table[c] = {"current": pts(ids[(c, "current")]), "nine": pts(ids[(c, "nine")]),
                    "cmp": results.compare_runs(ids[(c, "current")], ids[(c, "nine")])["metrics"]["sel"],
                    "time_s": (times[(c, "current")], times[(c, "nine")])}
json.dump({"ids": {f"{k[0]}|{k[1]}": v for k, v in ids.items()}, "table": table}, open("east_hampton_sensitivity.json", "w"), indent=1, default=str)
ref = table["grass225 still"]
def f(x): return "  n/a" if x is None else f"{x:5.1f}"
print(f"\n{'case':28s} {'time':>9s} | " + " | ".join(f"{n[:12]:>12s}" for n in names))
for c, t in table.items():
    print(f"{c:28s} {t['time_s'][0]:4.1f}s    | " + " | ".join(
        f"{f(None if t['current'][n] is None or ref['current'][n] is None else t['current'][n]-ref['current'][n])}" + "      " for n in names))
print("\nDifference nine - current at each place (dB), per case:")
for c, t in table.items():
    print(f"{c:28s}            | " + " | ".join(f"{f(None if t['nine'][n] is None or t['current'][n] is None else t['nine'][n]-t['current'][n])}       " for n in names))
print("\nArea-wide: energy-mean change, share quieter/louder by >=1 dB, area>=65 dB current->nine (km2)")
for c, t in table.items():
    m = t["cmp"]; a = m["area_at_or_above_km2"]["65"]
    print(f"{c:28s} {m['energy_mean_db']['change']:+5.2f}  {m['share_of_region_quieter_by_1db_or_more']:.2f}/{m['share_of_region_louder_by_1db_or_more']:.2f}  {a['base']:.1f}->{a['alternative']:.1f}")
