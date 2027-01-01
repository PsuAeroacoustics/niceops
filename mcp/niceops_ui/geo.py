"""Map layers and charts for the UI, read from a run's own output files (presentation only).

Positions go from a run's local x/y to latitude/longitude through the affine map fitted to that
run's --latlon companion (results._latlon_fit), so a rotated frame (--frame_bearing) lands right.
"""

from __future__ import annotations

import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.path import Path  # noqa: E402

from niceops_mcp import config, results, route_plan, runs  # noqa: E402
from niceops_mcp.frame import same_frame  # noqa: E402

FOOTPRINT_STEP_DB = 5.0
FOOTPRINT_FLOOR_DB = 55.0  # bands start here (or lower when the whole footprint is quiet)
DIFFERENCE_EDGES = [-100, -6, -3, -1, 1, 3, 6, 100]


class NoFrame(ValueError):
    pass


def _frame(lv: results.Levels):
    to_lonlat = results.local_to_lonlat(lv)
    if to_lonlat is None:
        raise NoFrame("this run has no geographic frame (no --origin and no WGS84 track), so it cannot be mapped")
    return to_lonlat


def _metric(record: dict, metric: str) -> results.Levels:
    files = results.level_files(record)
    if metric not in files:
        raise ValueError(f"run {record['run_id']} has no {metric!r} level file; it has {sorted(files)}")
    return results.read_levels(files[metric])


def _signed_area(ring: np.ndarray) -> float:
    x, y = ring[:, 0], ring[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def _nest_rings(rings: list[np.ndarray]) -> list[list[np.ndarray]]:
    """Closed rings as polygons, each [outer, hole, ...]: counterclockwise rings are outers, and a hole
    belongs to the smallest outer around it, since bands nest (a ring inside another ring's hole)."""
    outers = [r for r in rings if _signed_area(r) > 0]
    holes = [r for r in rings if _signed_area(r) <= 0]
    if not outers:  # orientation flipped: take the largest rings as outer
        outers, holes = holes, []
    polys = sorted(([r] for r in outers), key=lambda p: abs(_signed_area(p[0])))
    paths = [Path(p[0]) for p in polys]
    for h in holes:
        for p, path in zip(polys, paths):
            # Most of its vertices: rings may touch at one, which alone would decide nothing.
            if path.contains_points(h).mean() > 0.5:
                p.append(h)
                break
    return polys


def _bands_geojson(x, y, z, edges, to_lonlat, props) -> dict:
    """Filled contour bands of z on the (x, y) grid as GeoJSON MultiPolygons in WGS84."""
    fig, ax = plt.subplots()
    cs = ax.contourf(x, y, z, levels=edges)
    features = []
    for i, path in enumerate(cs.get_paths()):
        rings = [r for r in path.to_polygons() if len(r) >= 4]
        if not rings:
            continue
        coords = []
        for p in _nest_rings(rings):
            poly = []
            for ring in p:
                lon, lat = to_lonlat(ring[:, 0], ring[:, 1])
                poly.append([[round(float(a), 7), round(float(b), 7)] for a, b in zip(lon, lat)])
            coords.append(poly)
        features.append({"type": "Feature", "geometry": {"type": "MultiPolygon", "coordinates": coords},
                         "properties": {"low": edges[i], "high": edges[i + 1], **props}})
    plt.close(fig)
    return {"type": "FeatureCollection", "features": features}


def footprint(run_id: str, metric: str = "sel") -> dict:
    record = runs.load_run(run_id)
    lv = _metric(record, metric)
    if lv.kind != "grid":
        return scattered(run_id, metric)
    to_lonlat = _frame(lv)
    z = np.where(np.isfinite(lv.z), lv.z, np.nan)
    hi = math.ceil(np.nanmax(z) / FOOTPRINT_STEP_DB) * FOOTPRINT_STEP_DB
    lo = max(math.floor(np.nanmin(z) / FOOTPRINT_STEP_DB) * FOOTPRINT_STEP_DB,
             min(FOOTPRINT_FLOOR_DB, hi - 2 * FOOTPRINT_STEP_DB))
    edges = list(np.arange(lo, hi + FOOTPRINT_STEP_DB / 2, FOOTPRINT_STEP_DB))
    gj = _bands_geojson(lv.x, lv.y, z, edges, to_lonlat, {"metric": metric, "run_id": run_id})
    gj["meta"] = {"kind": "levels", "metric": metric, "edges": edges, "unit": "dB"}
    return gj


def scattered(run_id: str, metric: str = "sel") -> dict:
    record = runs.load_run(run_id)
    lv = _metric(record, metric)
    to_lonlat = _frame(lv)
    lon, lat = to_lonlat(lv.x, lv.y)
    feats = [{"type": "Feature", "geometry": {"type": "Point", "coordinates": [float(a), float(b)]},
              "properties": {"level_db": None if not math.isfinite(v) else round(float(v), 1), "metric": metric}}
             for a, b, v in zip(lon, lat, lv.z)]
    return {"type": "FeatureCollection", "features": feats, "meta": {"kind": "points", "metric": metric}}


def difference(base_id: str, alt_id: str, metric: str = "sel", floor_db: float = 55.0) -> dict:
    a, b = runs.load_run(base_id), runs.load_run(alt_id)
    if not same_frame(a, b):
        raise ValueError("the runs are in different frames; rerun with the same --origin and --frame_bearing")
    metric, other = results.paired_metric(a, b, metric)
    la, lb = _metric(a, metric), _metric(b, other)
    if la.kind != "grid" or la.z.shape != lb.z.shape or not np.allclose(la.x, lb.x) or not np.allclose(la.y, lb.y):
        raise ValueError("difference maps need both runs on the same grid")
    d = lb.z - la.z
    d = np.where(np.isfinite(d) & (np.maximum(la.z, lb.z) >= floor_db), d, np.nan)
    gj = _bands_geojson(la.x, la.y, d, DIFFERENCE_EDGES, _frame(la), {"metric": metric, "base": base_id, "alternative": alt_id})
    gj["meta"] = {"kind": "difference", "metric": metric, "alternative_metric": other, "edges": DIFFERENCE_EDGES,
                  "floor_db": floor_db}
    return gj


def track(run_id: str) -> dict:
    record = runs.load_run(run_id)
    files = results.level_files(record)
    lv = results.read_levels(next(iter(files.values())))
    to_lonlat = _frame(lv)
    run_dir = config.RUNS / run_id
    paths = [run_dir / "state.csv"] if (run_dir / "state.csv").exists() else sorted(run_dir.glob("*_state.csv"))
    feats = []
    k = 1 / results.FT if lv.unit == "ft" else 1.0
    for p in paths:
        s = np.genfromtxt(p, delimiter=",", names=True)
        step = max(1, len(s) // 600)
        s = s[::step]
        lon, lat = to_lonlat(s["x"] * k, s["y"] * k)
        feats.append({"type": "Feature", "geometry": {"type": "LineString",
                      "coordinates": [[round(float(a), 7), round(float(b), 7)] for a, b in zip(lon, lat)]},
                      "properties": {"run_id": run_id, "track": p.name}})
    return {"type": "FeatureCollection", "features": feats}


def profile(run_id: str) -> dict:
    run_dir = config.RUNS / run_id
    paths = [run_dir / "state.csv"] if (run_dir / "state.csv").exists() else sorted(run_dir.glob("*_state.csv"))
    out = []
    for p in paths:
        s = np.genfromtxt(p, delimiter=",", names=True)
        step = max(1, len(s) // 800)
        s = s[::step]
        speed = np.sqrt(s["vx"] ** 2 + s["vy"] ** 2 + s["vz"] ** 2) / 0.514444
        along = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(s["x"]), np.diff(s["y"])))]) / 1852.0  # state is metric
        r = lambda a, n=2: [round(float(v), n) for v in a]  # noqa: E731
        out.append({"name": p.stem, "t": r(s["t"], 1), "to_end_nm": r(along[-1] - along, 3),
                    "height_ft": r(s["z"] / results.FT, 0), "speed_kt": r(speed, 1),
                    "flight_path_angle_deg": r(s["fpa"]), "sink_rate_fpm": r(-s["vz"] / results.FT * 60, 0),
                    "load_factor": r(s["LF"], 3)})
    return {"run_id": run_id, "series": out}


def places(scenario: str) -> dict:
    import json
    p = config.DATA_DIRS["scenarios"] / scenario / "places.json"
    if not p.exists():
        return {"type": "FeatureCollection", "features": []}
    data = json.loads(p.read_text())
    feats = []
    arp = data.get("airport_reference_point")
    if arp:
        feats.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": [arp["lon"], arp["lat"]]},
                      "properties": {"name": arp.get("name", "airport"), "kind": "airport"}})
    for q in data.get("places", []):
        feats.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": [q["lon"], q["lat"]]},
                      "properties": {"name": q["name"], "kind": "place"}})
    return {"type": "FeatureCollection", "features": feats}


def procedure_of(run_id: str) -> dict | None:
    """The procedure a run's track was flown from, when it was one (for editing and rerunning)."""
    import json
    record = runs.load_run(run_id)
    tracks = record["request"].get("tracks") or []
    if len(tracks) != 1:
        return None
    t = runs.resolve_input(tracks[0])
    src = t.with_suffix(".json")
    if t.parent.name != "procedures" or not src.exists():
        return None
    return {"name": t.stem, "procedure": json.loads(src.read_text()), "request": record["request"]}


def route_search(run_id: str) -> dict:
    """A plan_route search's finalists and baseline as lines, with what each changes."""
    import csv
    import json
    d = config.RUNS / run_id / "route"
    report_path = d / "report.json"
    if not report_path.exists():
        raise runs.RunRequestError(f"No finished route search {run_id!r}")
    report = json.loads(report_path.read_text())

    def line(name: str) -> list[list[float]]:
        with (d / name).open() as f:
            rows = list(csv.DictReader(f))
        step = max(1, len(rows) // 600)
        keep = rows[::step] + ([rows[-1]] if (len(rows) - 1) % step else [])
        return [[round(float(r["lon"]), 7), round(float(r["lat"]), 7)] for r in keep]

    result = route_plan.load(run_id)
    by_rank = {f["rank"]: f for f in result["finalists"]}
    out = {"run_id": run_id, "metric": report.get("metric"), "finalists": [], "baseline": None,
           "confidence": result.get("confidence"), "setup": result.get("setup"), "name": result.get("name"),
           "outcome": result.get("outcome")}
    if (d / "baseline.csv").exists():
        b = report.get("baseline") or {}
        out["baseline"] = {"coordinates": line("baseline.csv"), "score": b.get("score"), "time_s": b.get("time_s")}
    for f in report.get("finalists", []):
        # The flight plan_route's result describes: the published one where it holds its limits.
        g = by_rank.get(f["rank"])
        track = d / g["track"].rsplit("/", 1)[-1] if g and g.get("track") else None
        if track is None or not track.exists():
            continue
        out["finalists"].append({"rank": f["rank"], "coordinates": line(track.name), "score": g.get("score"),
                                 "change_from_baseline": g.get("change_from_baseline"), "time_s": g.get("time_s"),
                                 "version": g.get("version"), "design": g.get("design"), "places": g.get("places"), "pilot": g.get("pilot"),
                                 "community": g.get("community"),
                                 "binding": g.get("binding") or [],
                                 "found_by": f.get("found_by")})
    # Where no route holds the limits, the nearest one is drawn as what it is.
    c = result.get("closest")
    if c and (d / "closest.csv").exists():
        out["closest"] = {"coordinates": line("closest.csv"), "score": c.get("score"), "time_s": c.get("time_s"),
                          "change_from_baseline": c.get("change_from_baseline"), "places": c.get("places"), "breaks": c.get("breaks")}
    return out
