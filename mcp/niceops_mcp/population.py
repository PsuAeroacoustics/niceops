"""People exposed: a population file (Census blocks as GeoJSON polygons, or CSV points) read against
a run's grid of levels.

Points are read at their own positions. Polygons are area-weighted: each block's population is
spread uniformly over its area and sampled on a lattice no coarser than half the grid step (at
least one sample per block; a block smaller than the lattice is read at its internal point). Every
sample's level is interpolated in energy from the four surrounding grid nodes, as get_results does
at named places. The population is assumed to be at home and outdoors at the receiver height of
the run; nothing here models where people are during the day.
"""

from __future__ import annotations

import csv
import io
import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from matplotlib.path import Path as MplPath

from . import frame, results, runs

M_PER_DEG_LAT = 111_320.0
MAX_SAMPLES_PER_BLOCK = 2000
_POP_KEYS = ("population", "pop", "pop100", "p1_001n", "people", "value")


@dataclass
class Units:
    """Population as samples: latitude, longitude, people per sample, and which unit each came from."""
    lat: np.ndarray
    lon: np.ndarray
    people: np.ndarray
    unit: np.ndarray        # index of the block or point each sample belongs to
    names: list[str]
    totals: np.ndarray      # people per block or point
    kind: str               # "points" or "polygons"
    method: str
    source_note: str | None = None


def _pop_value(props: dict, field: str | None) -> float:
    if field:
        if field not in props:
            raise ValueError(f"population field {field!r} is not in a feature's properties ({sorted(props)})")
        return float(props[field])
    lower = {k.lower(): k for k in props}
    for k in _POP_KEYS:
        if k in lower:
            return float(props[lower[k]])
    raise ValueError(f"no population field in a feature's properties ({sorted(props)}); name it with population_field")


def read_population(path: Path, population_field: str | None = None) -> dict:
    """Points or polygons with their populations, from GeoJSON or CSV (name, lat, lon, population)."""
    text = path.read_text()
    if text.lstrip().startswith("{"):
        d = json.loads(text)
        field = population_field or d.get("population_field")
        items = []
        for i, f in enumerate(d.get("features", [])):
            g, props = f.get("geometry") or {}, f.get("properties") or {}
            pop = _pop_value(props, field)
            if not math.isfinite(pop) or pop < 0:
                raise ValueError(f"feature {i + 1}: population {pop} is not a nonnegative number")
            name = str(props.get("name") or props.get("geoid") or props.get("GEOID") or f"feature {i + 1}")
            if g.get("type") == "Point":
                lon, lat = g["coordinates"][:2]
                items.append({"name": name, "population": pop, "lat": float(lat), "lon": float(lon)})
            elif g.get("type") in ("Polygon", "MultiPolygon"):
                polys = [g["coordinates"]] if g["type"] == "Polygon" else g["coordinates"]
                c = None
                if props.get("centroid_lat") is not None:
                    c = (float(props["centroid_lat"]), float(props["centroid_lon"]))
                elif props.get("INTPTLAT") is not None:
                    c = (float(props["INTPTLAT"]), float(props["INTPTLON"]))
                items.append({"name": name, "population": pop, "polygons": polys, "centroid": c})
            else:
                raise ValueError(f"feature {i + 1}: geometry {g.get('type')!r}; give Polygon, MultiPolygon or Point")
        if not items:
            raise ValueError(f"{path.name} holds no features")
        kinds = {"polygons" if "polygons" in q else "points" for q in items}
        if len(kinds) > 1:
            raise ValueError("give either polygons or points in one file, not both")
        return {"kind": kinds.pop(), "items": items, "note": d.get("note")}
    rows = list(csv.reader(io.StringIO(text)))
    rows = [r for r in rows if r and not r[0].lstrip().startswith("#")]
    if len(rows) < 2:
        raise ValueError(f"{path.name}: a CSV needs a header (name, lat, lon, population) and at least one row")
    head = [h.strip().lower() for h in rows[0]]
    try:
        ilat = head.index("lat") if "lat" in head else head.index("latitude")
        ilon = head.index("lon") if "lon" in head else head.index("longitude")
        pf = (population_field or "").lower()
        ipop = head.index(pf) if pf else next(head.index(k) for k in _POP_KEYS if k in head)
    except (ValueError, StopIteration):
        raise ValueError(f"{path.name}: the header must name lat, lon and population columns; it is {rows[0]}")
    iname = head.index("name") if "name" in head else None
    items = []
    for n, r in enumerate(rows[1:], start=2):
        try:
            lat, lon, pop = float(r[ilat]), float(r[ilon]), float(r[ipop])
        except (ValueError, IndexError):
            raise ValueError(f"{path.name} line {n}: lat, lon and population must be numbers: {r}")
        if not all(map(math.isfinite, (lat, lon, pop))) or pop < 0 or not (-90 <= lat <= 90):
            raise ValueError(f"{path.name} line {n}: bad value in {r}")
        items.append({"name": r[iname].strip() if iname is not None else f"point {n - 1}", "population": pop,
                      "lat": lat, "lon": lon})
    return {"kind": "points", "items": items, "note": None}


def vertex_mean(q: dict) -> tuple[float, float]:
    """A polygon item's position where the file gives no internal point: its outer vertices' mean."""
    v = np.vstack([np.asarray(p[0], dtype=float) for p in q["polygons"]])
    return float(v[:, 1].mean()), float(v[:, 0].mean())


def _ring_area_m2(ring: np.ndarray, lat0: float) -> float:
    x = ring[:, 0] * M_PER_DEG_LAT * math.cos(math.radians(lat0))
    y = ring[:, 1] * M_PER_DEG_LAT
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def sample(pop: dict, spacing_m: float) -> Units:
    """Population as weighted samples (see the module's note)."""
    lats, lons, people, unit, names, totals = [], [], [], [], [], []
    n_centroid = 0
    for k, q in enumerate(pop["items"]):
        names.append(q["name"])
        totals.append(q["population"])
        if "polygons" not in q:
            lats.append(np.array([q["lat"]])), lons.append(np.array([q["lon"]]))
            people.append(np.array([q["population"]])), unit.append(np.array([k]))
            continue
        polys = [[np.asarray(r, dtype=float) for r in p] for p in q["polygons"]]
        allpts = np.vstack([p[0] for p in polys])
        lon_lo, lat_lo = allpts.min(axis=0)
        lon_hi, lat_hi = allpts.max(axis=0)
        lat0 = 0.5 * (lat_lo + lat_hi)
        area = sum(_ring_area_m2(p[0], lat0) - sum(_ring_area_m2(h, lat0) for h in p[1:]) for p in polys)
        step = max(spacing_m, math.sqrt(max(area, 1.0) / MAX_SAMPLES_PER_BLOCK))
        dlat = step / M_PER_DEG_LAT
        dlon = dlat / max(math.cos(math.radians(lat0)), 1e-6)
        gx = np.arange(lon_lo + dlon / 2, lon_hi, dlon)
        gy = np.arange(lat_lo + dlat / 2, lat_hi, dlat)
        inside = np.zeros(0, dtype=bool)
        if gx.size and gy.size:
            X, Y = np.meshgrid(gx, gy)
            pts = np.column_stack([X.ravel(), Y.ravel()])
            inside = np.zeros(len(pts), dtype=bool)
            for p in polys:
                inn = MplPath(p[0]).contains_points(pts)
                for h in p[1:]:
                    inn &= ~MplPath(h).contains_points(pts)
                inside |= inn
        if inside.any():
            pin = pts[inside]
            lons.append(pin[:, 0]), lats.append(pin[:, 1])
            people.append(np.full(len(pin), q["population"] / len(pin)))
            unit.append(np.full(len(pin), k))
        else:  # a block smaller than the lattice: its internal point (or its vertices' mean)
            n_centroid += 1
            c = q.get("centroid") or (float(allpts[:, 1].mean()), float(allpts[:, 0].mean()))
            lats.append(np.array([c[0]])), lons.append(np.array([c[1]]))
            people.append(np.array([q["population"]])), unit.append(np.array([k]))
    if pop["kind"] == "points":
        method = "points: each read at its own position"
    else:
        method = (f"polygons, area-weighted: each block's population spread uniformly over its area and sampled "
                  f"every {spacing_m:.0f} m or finer (at most {MAX_SAMPLES_PER_BLOCK} samples a block); "
                  f"{n_centroid} blocks smaller than that were read at their internal point")
    cat = np.concatenate
    return Units(cat(lats), cat(lons), cat(people), cat(unit), names, np.array(totals, dtype=float), pop["kind"], method,
                 pop.get("note"))


def values_at(lv: results.Levels, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """results.value_at over arrays: energy-bilinear on the grid; NaN outside it or next to a node without a level."""
    out = np.full(x.shape, np.nan)
    ok = (x >= lv.x[0]) & (x <= lv.x[-1]) & (y >= lv.y[0]) & (y <= lv.y[-1])
    if not ok.any():
        return out
    xs, ys = x[ok], y[ok]
    ix = np.clip(np.searchsorted(lv.x, xs) - 1, 0, lv.x.size - 2)
    iy = np.clip(np.searchsorted(lv.y, ys) - 1, 0, lv.y.size - 2)
    tx = (xs - lv.x[ix]) / (lv.x[ix + 1] - lv.x[ix])
    ty = (ys - lv.y[iy]) / (lv.y[iy + 1] - lv.y[iy])
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        e = 10 ** (lv.z / 10)
        e = np.where(np.isfinite(lv.z), e, np.nan)  # -inf (no level) is no energy; NaN stays unknown
        e = np.where(np.isneginf(lv.z), 0.0, e)
        v = ((1 - ty) * ((1 - tx) * e[iy, ix] + tx * e[iy, ix + 1]) + ty * ((1 - tx) * e[iy + 1, ix] + tx * e[iy + 1, ix + 1]))
        out[ok] = np.where(np.isnan(v), np.nan, np.where(v > 0, 10 * np.log10(np.where(v > 0, v, 1.0)), -np.inf))
    return out


def _levels_for(run_id: str, metric: str, u: Units) -> tuple[np.ndarray, results.Levels, dict]:
    record = runs.load_run(run_id)
    files = results.level_files(record)
    if metric not in files:
        raise runs.RunRequestError(f"run {run_id} has no {metric!r} level file; it has {sorted(files)}")
    lv = results.read_levels(files[metric])
    if lv.kind != "grid":
        raise runs.RunRequestError(f"run {run_id} was evaluated at scattered observers: population exposure needs a grid")
    fr = frame.run_frame(record)
    if fr is None:
        raise runs.RunRequestError(f"run {run_id} has no geographic frame (--origin or a WGS84 track), so people "
                                   "given by latitude and longitude cannot be placed on its grid")
    origin, bearing, units = fr
    x, y = frame.to_local_array(u.lat, u.lon, origin, bearing, lv.unit)
    return values_at(lv, x, y), lv, record


def _edge_max(lv: results.Levels) -> float:
    edge = np.concatenate([lv.z[0], lv.z[-1], lv.z[:, 0], lv.z[:, -1]])
    edge = edge[np.isfinite(edge)]
    return float(edge.max()) if edge.size else -math.inf


def population_exposure(run_id: str, population_file: str, levels_db: list[float] | None = None, metric: str = "sel",
                        compare_run_id: str | None = None, change_thresholds_db: list[float] | None = None,
                        floor_db: float | None = None, population_field: str | None = None) -> dict:
    levels_db = sorted(levels_db or [55, 60, 65, 70, 75])
    path = runs.resolve_input(population_file)
    pop = read_population(path, population_field)
    record = runs.load_run(run_id)
    if compare_run_id is not None:
        alternative = runs.load_run(compare_run_id)
        metric, other = results.paired_metric(record, alternative, metric)
    files = results.level_files(record)
    if metric not in files:
        raise runs.RunRequestError(f"run {run_id} has no {metric!r} level file; it has {sorted(files)}")
    lv0 = results.read_levels(files[metric])
    step_m = float(np.median(np.diff(lv0.x))) * lv0.to_m if lv0.kind == "grid" else 50.0
    u = sample(pop, spacing_m=max(5.0, step_m / 2))
    z, lv, _ = _levels_for(run_id, metric, u)
    total = float(u.totals.sum())
    covered = np.isfinite(z) | np.isneginf(z)
    out = {
        "run_id": run_id, "metric": metric, "population_file": str(population_file),
        "population_source": u.source_note,
        "method": u.method,
        "units_in_file": {"kind": u.kind, "count": len(u.names)},
        "population_in_file": round(total),
        "population_on_grid": round(float(u.people[covered].sum())),
        "population_outside_grid": round(float(u.people[~covered].sum())),
        "people_at_or_above": {str(L): round(float(u.people[covered & (z >= L)].sum())) for L in levels_db},
        "note": ("people counted where the level at their position (interpolated in energy from the grid) is at or above "
                 "each level; people outside the grid are not counted at any level. Counts are rounded to whole people, "
                 "from population spread uniformly over each block."),
    }
    em = _edge_max(lv)
    low = [L for L in levels_db if em >= L]
    if low:
        out["warning"] = (f"the level reaches {em:.1f} dB on the grid's edge, so the counts at {low} dB are lower bounds: "
                          "people beyond the edge are not counted. Widen the grid (run_analysis grid_fit) until the lowest "
                          "level of interest closes inside it.")
    by_unit = np.bincount(u.unit, weights=np.where(covered, u.people * (10 ** (np.where(covered, z, -np.inf) / 10)), 0.0),
                          minlength=len(u.names))
    with np.errstate(divide="ignore", invalid="ignore"):
        unit_level = 10 * np.log10(by_unit / u.totals)
    order = np.argsort(-np.where(np.isfinite(unit_level), unit_level, -np.inf))[:5]
    out["most_exposed_units"] = [{"name": u.names[i], "population": round(float(u.totals[i])),
                                  "energy_mean_level_db": results._r(float(unit_level[i]))} for i in order if u.totals[i] > 0]
    if compare_run_id is None:
        return out

    zb, lvb, _ = _levels_for(compare_run_id, other, u)
    th = sorted(change_thresholds_db or [1, 3, 5])
    fl = floor_db if floor_db is not None else levels_db[0]
    both = covered & (np.isfinite(zb) | np.isneginf(zb))
    region = both & (np.maximum(z, zb) >= fl)
    with np.errstate(invalid="ignore"):
        d = np.where(region, zb - z, np.nan)
    out["comparison"] = {
        "alternative_run_id": compare_run_id, "alternative_metric": other,
        "difference_convention": "alternative minus base (this run), dB; negative = quieter",
        "region": f"people where either run is at or above {fl} dB at their position",
        "people_in_region": round(float(u.people[region].sum())),
        "people_at_or_above_alternative": {str(L): round(float(u.people[both & (zb >= L)].sum())) for L in levels_db},
        "people_quieter_by_at_least_db": {str(t): round(float(u.people[region & (d <= -t)].sum())) for t in th},
        "people_louder_by_at_least_db": {str(t): round(float(u.people[region & (d >= t)].sum())) for t in th},
        "people_within_1_db": round(float(u.people[region & (np.abs(d) < 1)].sum())),
    }
    if not frame.same_frame(record, alternative):
        out["comparison"]["note"] = ("the runs are in different frames; each person was placed in each run's own frame "
                                     "from their latitude and longitude, so the comparison still holds")
    return out
