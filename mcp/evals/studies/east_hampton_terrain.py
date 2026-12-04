#!/usr/bin/env python3
"""How East Hampton's terrain changes SEL at the named places, for the two typical operations of
east_hampton_winds.py, in still air (terrain and refraction cannot be combined in NICEOPS).

Run from the repository root:
  NICEOPS_MCP_RUNS=/scratch NICEOPS_MCP_THREADS=4 NICEOPS_MCP_DATA_ROOTS=/dir/with/dem \
      mcp/.venv/bin/python mcp/evals/studies/east_hampton_terrain.py /dir/with/dem/jpx_3dep.nc
The terrain file is a USGS 3DEP grid (NAVD88 m) as latitude, longitude, elevation(latitude,
longitude), made from the 3DEP ImageServer's exportImage for bbox -72.42,40.88,-72.13,41.14.
The procedures' altitudes are MSL (NAVD88), so --terrain_offset is 0.
"""
import json, sys
from pathlib import Path
from niceops_mcp import runs, results

HERE = Path(__file__).resolve().parent
dem = sys.argv[1]
ARP = {"lat": 40.959417, "lon": -72.251667}
places = json.load(open("mcp/scenarios/east-hampton/places.json"))["places"]
spec_src = (HERE / "east_hampton_winds.py").read_text()
ns: dict = {}
exec(spec_src[spec_src.index("final = "):spec_src.index("AIR = ")], {"ARP": ARP}, ns)  # the same two operations
OPS = ns["OPS"]
AIR = {"temperature": 295.85, "humidity": 73, "pressure": 101.325, "origin": [ARP["lat"], ARP["lon"]],
       "ground_elevation": 54.9, "grid": [-30000, 15000, -12000, 34000], "gridstep": 400}
CASES = {
    "flat": {},
    "terrain": {"terrain": dem},
    "terrain + kirchhoff": {"terrain": dem, "terrain_screening": "kirchhoff"},
    "terrain + cnossos": {"terrain": dem, "terrain_screening": "cnossos"},
}
out = {}
for op, spec in OPS.items():
    p = runs.create_procedure(op, spec["procedure"], end_at=spec["end_at"])
    assert p["exit_status"] == 0, p["output"]
    lv_by = {}
    for name, extra in CASES.items():
        r = runs.run_analysis(f"{op}-{name}".replace(" ", "_").replace("+", "plus"), spec["database"], tracks=[p["track"]],
                              vehicle=spec["vehicle"], options={**AIR, **extra})
        print(op, name, r["status"], r["wall_time_s"], [w[:160] for w in r["warnings"] if "measured spheres" not in w], r["errors"][:1], flush=True)
        if r["exit_status"] != 0:
            continue
        lv = results.read_levels(results.level_files(runs.load_run(r["run_id"]))["sel"])
        lv_by[name] = ({q["name"]: results.value_at(lv, q["x"], q["y"])[0] for q in results.locate_points(lv, places)}, r["run_id"])
    flat = lv_by["flat"][0]
    out[op] = {"flat_sel": {n: (None if v is None else round(v, 1)) for n, v in flat.items()},
               "change_from_flat": {c: {n: (None if v is None or flat[n] is None else round(v - flat[n], 1)) for n, v in lv_by[c][0].items()}
                                    for c in lv_by if c != "flat"},
               "runs": {c: lv_by[c][1] for c in lv_by}}
    if "terrain" in lv_by and "flat" in lv_by:
        out[op]["area_change"] = results.compare_runs(lv_by["flat"][1], lv_by["terrain"][1])["metrics"]["sel"].get("energy_mean_db")
(HERE / "east_hampton_terrain.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
