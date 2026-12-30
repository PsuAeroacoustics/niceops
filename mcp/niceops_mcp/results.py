"""Reading a run's outputs: level files, contours, state, provenance and coverage; comparing runs.

Every number here is read from niceops's own output files. The only computation added is
bookkeeping: statistics over observers, areas counted from grid cells, interpolation of a grid at
named points, and differences between two runs on the same observers.
"""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import catalog, config, runs
from .frame import same_frame

FT = 0.3048


@dataclass
class Levels:
    kind: str                 # "grid" or "scattered"
    unit: str                 # "ft" or "m"
    x: np.ndarray             # grid: axis; scattered: per observer
    y: np.ndarray
    z: np.ndarray             # grid: (ny, nx); scattered: (n,)
    path: Path

    @property
    def to_m(self) -> float:
        return FT if self.unit == "ft" else 1.0

    def cell_area_m2(self) -> float:
        dx = float(np.median(np.diff(self.x))) * self.to_m
        dy = float(np.median(np.diff(self.y))) * self.to_m
        return abs(dx * dy)


def read_levels(path: Path) -> Levels:
    lines = path.read_text().splitlines()
    first = lines[0]
    if first.startswith("Line 1:"):
        unit = "ft" if "(ft)" in first else "m"
        x = np.array([float(v) for v in lines[1].split(",") if v.strip()])
        y = np.array([float(v) for v in lines[2].split(",") if v.strip()])
        z = np.array([[_num(v) for v in l.split(",") if v.strip()] for l in lines[3:] if l.strip()])
        return Levels("grid", unit, x, y, z, path)
    unit = "ft" if "(ft)" in first else "m"
    rows = np.array([[_num(v) for v in l.split(",")] for l in lines[1:] if l.strip()])
    return Levels("scattered", unit, rows[:, 0], rows[:, 1], rows[:, -1], path)


def _num(v: str) -> float:
    v = v.strip()
    if v in ("-inf", "inf", "nan", "-nan"):
        return float(v.replace("-nan", "nan"))
    return float(v)


def _energy_mean(v: np.ndarray) -> float:
    v = v[np.isfinite(v)]
    if v.size == 0:
        return float("nan")
    return float(10 * np.log10(np.mean(10 ** (v / 10))))


def _r(x, n=2):
    return None if x is None or (isinstance(x, float) and not math.isfinite(x)) else round(float(x), n)


def level_stats(lv: Levels, levels_db: list[float]) -> dict:
    z = lv.z
    finite = np.isfinite(z)
    out = {"observers": int(z.size), "observers_with_no_level": int((~finite).sum()),
           "max_db": _r(np.nanmax(np.where(finite, z, np.nan))) if finite.any() else None,
           "energy_mean_db": _r(_energy_mean(z.ravel()))}
    if finite.any():
        idx = np.nanargmax(np.where(finite, z, -np.inf))
        if lv.kind == "grid":
            iy, ix = np.unravel_index(idx, z.shape)
            out["max_at"] = {f"x_{lv.unit}": _r(lv.x[ix], 1), f"y_{lv.unit}": _r(lv.y[iy], 1)}
        else:
            out["max_at"] = {f"x_{lv.unit}": _r(lv.x[idx], 1), f"y_{lv.unit}": _r(lv.y[idx], 1)}
    if lv.kind == "grid":
        cell = lv.cell_area_m2()
        out["grid"] = {f"x_range_{lv.unit}": [_r(lv.x[0], 1), _r(lv.x[-1], 1)],
                       f"y_range_{lv.unit}": [_r(lv.y[0], 1), _r(lv.y[-1], 1)],
                       f"step_{lv.unit}": _r(float(np.median(np.diff(lv.x))), 2), "nx": int(lv.x.size), "ny": int(lv.y.size)}
        out["area_at_or_above_km2_by_cell_count"] = {str(L): _r((z >= L).sum() * cell / 1e6, 4) for L in levels_db}
        edge = np.concatenate([z[0, :], z[-1, :], z[:, 0], z[:, -1]])
        if np.isfinite(edge).any():
            out["max_level_on_grid_edge_db"] = _r(np.nanmax(np.where(np.isfinite(edge), edge, np.nan)))
            out["grid_edge_note"] = ("An area at or above a level that reaches the grid's edge is cut off by it: "
                                     "widen the grid until the lowest level of interest closes inside it.")
    return out


# --- local frame from the --latlon companion ---------------------------------------------------

def _latlon_fit(lv: Levels):
    """Affine map (lat, lon) -> (x, y) fitted to the run's own --latlon companion of a level file."""
    comp = lv.path.with_name(lv.path.stem + "_latlon.csv")
    if not comp.exists():
        return None
    data = np.loadtxt(comp, delimiter=",", skiprows=1)
    if lv.kind == "grid":
        X, Y = np.meshgrid(lv.x, lv.y)
        xs, ys = X.ravel(), Y.ravel()
    else:
        xs, ys = lv.x, lv.y
    if data.shape[0] != xs.size:
        return None
    A = np.column_stack([data[:, 0], data[:, 1], np.ones(xs.size)])
    cx, *_ = np.linalg.lstsq(A, xs, rcond=None)
    cy, *_ = np.linalg.lstsq(A, ys, rcond=None)
    resid = float(np.max(np.hypot(A @ cx - xs, A @ cy - ys)))
    return cx, cy, resid


def local_to_lonlat(lv: Levels):
    """A function (x, y) -> (lon, lat) in the run's frame, inverting the affine map fitted to its
    --latlon companion; None when the run has no geographic frame."""
    fit = _latlon_fit(lv)
    if fit is None:
        return None
    cx, cy, _ = fit
    M = np.array([[cx[0], cx[1]], [cy[0], cy[1]]])
    b = np.array([cx[2], cy[2]])
    Minv = np.linalg.inv(M)

    def to_lonlat(x, y):
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        ll = (np.column_stack([x.ravel(), y.ravel()]) - b) @ Minv.T
        return ll[:, 1].reshape(x.shape), ll[:, 0].reshape(x.shape)
    return to_lonlat


def locate_points(lv: Levels, points: list[dict]) -> list[dict]:
    fit = None
    out = []
    for p in points:
        q = {"name": p.get("name", "")}
        if "lat" in p and "lon" in p:
            fit = fit or _latlon_fit(lv)
            if fit is None:
                q["error"] = "this run has no geographic frame (--origin or a WGS84 track); give x and y"
                out.append(q)
                continue
            cx, cy, resid = fit
            v = np.array([p["lat"], p["lon"], 1.0])
            q["x"], q["y"] = float(v @ cx), float(v @ cy)
            q["frame_fit_residual"] = f"{resid:.2g} {lv.unit}"
        else:
            q["x"], q["y"] = float(p["x"]), float(p["y"])
        out.append(q)
    return out


def value_at(lv: Levels, x: float, y: float) -> tuple[float | None, str]:
    if lv.kind == "scattered":
        d = np.hypot(lv.x - x, lv.y - y)
        i = int(np.argmin(d))
        return float(lv.z[i]), f"nearest observer, {d[i]:.1f} {lv.unit} away"
    if not (lv.x[0] <= x <= lv.x[-1] and lv.y[0] <= y <= lv.y[-1]):
        return None, "outside the grid"
    ix = int(np.clip(np.searchsorted(lv.x, x) - 1, 0, lv.x.size - 2))
    iy = int(np.clip(np.searchsorted(lv.y, y) - 1, 0, lv.y.size - 2))
    tx = (x - lv.x[ix]) / (lv.x[ix + 1] - lv.x[ix])
    ty = (y - lv.y[iy]) / (lv.y[iy + 1] - lv.y[iy])
    c = lv.z[iy:iy + 2, ix:ix + 2]
    if not np.isfinite(c).all():
        return None, "no level at a neighboring grid node"
    e = 10 ** (c / 10)  # interpolate energy, not decibels
    val = (1 - ty) * ((1 - tx) * e[0, 0] + tx * e[0, 1]) + ty * ((1 - tx) * e[1, 0] + tx * e[1, 1])
    return float(10 * np.log10(val)), "interpolated (in energy) between the four surrounding grid nodes"


# --- per-run readers ---------------------------------------------------------------------------

def _out(record: dict, name: str) -> Path | None:
    p = record["outputs"].get(name)
    return (config.REPO / p) if p and (config.REPO / p).exists() else None


def level_files(record: dict) -> dict[str, Path]:
    found = {}
    for name in runs.LEVEL_OUTPUTS:
        p = _out(record, name)
        if p is not None and p.is_file():
            found[name] = p
    if "sel" not in found:  # several trajectories: one SEL file per track
        run_dir = config.RUNS / record["run_id"]
        for p in sorted(run_dir.glob("*_LAE.csv")) + sorted(run_dir.glob("*sel*.csv")):
            if not p.name.endswith("_latlon.csv"):
                found.setdefault(f"sel:{p.stem}", p)
    return found


def contours(record: dict) -> list[dict] | None:
    p = _out(record, "contours")
    if p is None:
        return None
    d = json.loads(p.read_text())
    return [{"metric": f["properties"]["metric"], "level_db": f["properties"]["level_db"],
             "area_km2": round(f["properties"]["area_km2"], 4), "area_sq_mi": round(f["properties"]["area_sq_mi"], 4)}
            for f in d["features"]]


def state_summary(record: dict, rows: int = 15) -> dict | None:
    run_dir = config.RUNS / record["run_id"]
    files = [p for p in [_out(record, "state")] if p] or sorted(run_dir.glob("*_state.csv"))
    if not files:
        return None
    out = {}
    for p in files:
        a = np.genfromtxt(p, delimiter=",", names=True)
        t = a["t"]
        speed = np.sqrt(a["vx"] ** 2 + a["vy"] ** 2 + a["vz"] ** 2)
        ground_speed = np.hypot(a["vx"], a["vy"])
        z = a["z"]
        fpa = a["fpa"]  # degrees (src/trajectory.cpp); fpa_e is the Q-SAM angle the database is read at
        s = {
            "note": "state files are metric whatever --units says; speeds in knots here; z is height above the observer plane",
            "states": int(t.size),
            "duration_s": _r(t[-1] - t[0], 1),
            "height_m_range": [_r(z.min(), 1), _r(z.max(), 1)],
            "height_ft_range": [_r(z.min() / FT, 0), _r(z.max() / FT, 0)],
            "speed_kt_range": [_r(speed.min() / catalog.KT, 1), _r(speed.max() / catalog.KT, 1)],
            "flight_path_angle_deg_range": [_r(np.nanmin(fpa), 2), _r(np.nanmax(fpa), 2)],
            "qsam_flight_path_angle_deg_range": [_r(np.nanmin(a["fpa_e"]), 2), _r(np.nanmax(a["fpa_e"]), 2)],
            "load_factor_range": [_r(np.nanmin(a["LF"]), 3), _r(np.nanmax(a["LF"]), 3)],
            "advance_ratio_range": [_r(np.nanmin(a["mu"]), 4), _r(np.nanmax(a["mu"]), 4)],
            "thrust_coefficient_range": [float(np.nanmin(a["CT"])), float(np.nanmax(a["CT"]))],
        }
        idx = np.unique(np.linspace(0, t.size - 1, rows).round().astype(int))
        s["samples"] = [{"t_s": _r(t[i], 1), "x_m": _r(a["x"][i], 0), "y_m": _r(a["y"][i], 0), "height_m": _r(z[i], 1),
                         "speed_kt": _r(speed[i] / catalog.KT, 1), "ground_speed_kt": _r(ground_speed[i] / catalog.KT, 1),
                         "flight_path_angle_deg": _r(fpa[i], 2), "load_factor": _r(a["LF"][i], 3)} for i in idx]
        out[p.name] = s
    return out


def provenance_summary(record: dict, floor_db: float | None = None) -> dict | None:
    p = _out(record, "provenance")
    if p is None:
        return None
    a = np.genfromtxt(p, delimiter=",", names=True)
    e = a["exposure_db"]
    ok = np.isfinite(e)
    if floor_db is None:
        floor_db = float(np.nanmax(e[ok]) - 20) if ok.any() else 0
    sel = ok & (e >= floor_db)
    w = 10 ** (e[sel] / 10)
    shares = {}
    for name in a.dtype.names:
        if name.startswith("share_"):
            shares[name] = _r(float(np.sum(w * a[name][sel]) / np.sum(w)), 4) if w.size else None
    tops = {}
    for i in np.flatnonzero(sel):
        k = int(a["top_sphere"][i])
        tops.setdefault(k, {"observers": 0, "mu": float(a["top_sphere_mu"][i]),
                            "flight_path_angle_deg": float(a["top_sphere_gamma"][i]),
                            "thrust_coefficient": float(a["top_sphere_ct"][i])})
        tops[k]["observers"] += 1
    top_list = sorted(({"sphere_index": k, **v} for k, v in tops.items()), key=lambda r: -r["observers"])[:8]
    # A database that does not record each sphere's origin reports zero extended/synthesized shares
    # whatever its spheres are: say "unknown" rather than pass on a zero that reads as "measured".
    unrecorded = []
    dbs = record["request"].get("database")
    for db in ([dbs] if isinstance(dbs, str) else (dbs or [])):
        try:
            s = catalog.database_summary(runs.resolve_input(db))
        except (runs.RunRequestError, OSError):
            continue
        if "not recorded" in (s.get("condition_origin_counts") or {}):
            unrecorded.append(s["path"])
    if unrecorded:
        for k in ("share_extended_flight_path_angle", "share_synthesized_hover"):
            if k in shares:
                shares[k] = ("unknown: " + ", ".join(unrecorded) + " does not record which spheres are measured, "
                             "extended or synthesized (NICEOPS writes 0); see describe_database and the documentation")
    return {"observers_included": int(sel.sum()), "included_where_exposure_db_at_or_above": _r(floor_db, 1),
            "energy_weighted_shares": shares,
            "most_common_top_spheres": top_list,
            "note": ("shares are of exposure energy, weighted over the included observers: clamped = the state lay "
                     "outside the database on that axis and took its edge; extended/synthesized only where the "
                     "database records condition_origin (else zero, whatever the spheres are)")}


def coverage_summary(record: dict) -> dict | None:
    p = _out(record, "coverage")
    if p is None:
        return None
    lv = read_levels(p)
    v = lv.z[np.isfinite(lv.z)]
    return {"unmeasured_share_mean": _r(float(v.mean()), 4) if v.size else None,
            "unmeasured_share_max": _r(float(v.max()), 4) if v.size else None,
            "note": "per observer, the energy-weighted share of its level from sphere cells the database did not measure"}


def get_results(run_id: str, items: list[str], levels_db: list[float] | None = None,
                points: list[dict] | None = None, floor_db: float | None = None) -> dict:
    record = runs.load_run(run_id)
    levels_db = levels_db or [55, 60, 65, 70, 75, 80, 85]
    out = {"run_id": run_id, "status": record["status"], "frame": record["frame"]}
    files = level_files(record)
    for item in items:
        if item == "record":
            out["record"] = {k: record[k] for k in ("physics", "warnings", "errors", "summary", "outputs", "wall_time_s", "request")}
        elif item == "levels":
            out["levels"] = {name: level_stats(read_levels(p), levels_db) for name, p in files.items()}
        elif item == "contours":
            out["contours"] = contours(record) or "no contour file: ask for the 'contours' output (needs a frame and the grid)"
        elif item == "points":
            if not points:
                out["points"] = "give points: [{name, lat, lon}] or [{name, x, y}] in the run's units"
                continue
            res = []
            for name, p in files.items():
                lv = read_levels(p)
                for q in locate_points(lv, points):
                    if "error" in q:
                        res.append({"metric": name, **q})
                        continue
                    v, how = value_at(lv, q["x"], q["y"])
                    res.append({"metric": name, "name": q["name"], f"x_{lv.unit}": _r(q["x"], 1), f"y_{lv.unit}": _r(q["y"], 1),
                                "level_db": _r(v), "how": how})
            out["points"] = res
        elif item == "state":
            out["state"] = state_summary(record) or "no state file"
        elif item == "provenance":
            out["provenance"] = provenance_summary(record, floor_db) or "no provenance file: ask for the 'provenance' output"
        elif item == "coverage":
            out["coverage"] = coverage_summary(record) or "no coverage file: ask for the 'coverage' output"
        elif item == "observers":
            res = {}
            for name, p in files.items():
                lv = read_levels(p)
                if lv.kind == "scattered":
                    res[name] = [{f"x_{lv.unit}": _r(x, 1), f"y_{lv.unit}": _r(y, 1), "level_db": _r(z)} for x, y, z in zip(lv.x, lv.y, lv.z)]
                else:
                    res[name] = "a grid: use levels, contours or points"
            out["observers"] = res
        else:
            out[item] = "unknown item; choose from record, levels, contours, points, state, provenance, coverage, observers"
    return out


# --- comparison ----------------------------------------------------------------------------------

def _track_of(name: str) -> str:
    """The track a level file's name (sel:<track>_LAE) stands for; any other name as it is."""
    return re.sub(r"^sel:(.*?)(_LAE)?$", r"\1", name)


def _pair_tracks(base, alt) -> dict[str, str]:
    """base's names against alt's: the same name, else the one left on either side that differs only in
    the -2, -3, ... a name used again gets, so a revised track meets the one it revises. A track's own name
    may end in a number too (runways dep-10 and dep-28): lo-3 revises lo only where lo and lo-2 are names
    here or files of the procedures folder, as runs._publish leaves none out."""
    base, alt = list(dict.fromkeys(base)), list(dict.fromkeys(alt))
    names_here = {_track_of(n) for n in (*base, *alt)}
    folder = config.RUNS / "procedures"

    def known(track: str) -> bool:
        return track in names_here or any((folder / (track + s)).is_file() for s in (".csv", ".json"))

    def revised(name: str) -> str:
        track = _track_of(name)
        m = re.fullmatch(r"(.+)-([2-9]|[1-9]\d+)", track)
        if m and known(m[1]) and all(known(f"{m[1]}-{i}") for i in range(2, int(m[2]))):
            return name.replace(track, m[1])
        return name

    pairs = {n: n for n in base if n in alt}
    left = [{}, {}]
    for side, names in zip(left, (base, alt)):
        for n in names:
            if n not in pairs:
                side.setdefault(revised(n), []).append(n)
    for stem, names in left[0].items():
        others = left[1].get(stem, [])
        if len(names) == len(others) == 1:
            pairs[names[0]] = others[0]
    return pairs


def _unpaired(base, alt, pairs: dict[str, str]) -> dict[str, list[str]]:
    """The names a pairing leaves out, by the run that has them; empty where there are none."""
    out = {"only_in_base": sorted(set(base) - set(pairs)), "only_in_alternative": sorted(set(alt) - set(pairs.values()))}
    return {k: v for k, v in out.items() if v}


def paired_metric(base: dict, alt: dict, metric: str) -> tuple[str, str]:
    """The level file named metric in one run (by either's name) and the one it meets in the other, as
    compare_runs pairs them."""
    fa, fb = level_files(base), level_files(alt)
    for m, n in _pair_tracks(fa, fb).items():
        if metric in (m, n):
            return m, n
    raise runs.RunRequestError(f"No {metric!r} level file that both runs have, or whose track one run revises: "
                               f"{base['run_id']} has {sorted(fa)}, {alt['run_id']} has {sorted(fb)}")


def _place_values(q: dict) -> dict[tuple[str | None, str], float]:
    """A place's levels by (track, quantity); the track is None for a level over the whole run."""
    out = {(None, k[:-3]): v for k, v in q.items() if k.endswith("_db") and v is not None}
    for t, levels in (q.get("by_track") or {}).items():
        out.update({(t, k[:-3]): v for k, v in levels.items() if v is not None})
    return out


def _compare_places(base: list[dict], alt: list[dict]) -> tuple[list[dict], dict[str, str], dict]:
    """The change at each place both runs name, the tracks paired, and what only one run has."""
    pa, pb = ({q["name"]: _place_values(q) for q in side} for side in (base, alt))
    ka, kb = (list(dict.fromkeys(k for values in side.values() for k in values)) for side in (pa, pb))
    tracks = _pair_tracks([t for t, _ in ka if t], [t for t, _ in kb if t])
    same = {(t, k): (tracks.get(t, t), k) for t, k in ka if (tracks.get(t, t), k) in kb}
    rows = []
    for name in (n for n in pa if n in pb):
        row = {"name": name}
        for (t, k), other in same.items():
            va, vb = pa[name].get((t, k)), pb[name].get(other)
            if va is not None and vb is not None:
                into = row if t is None else row.setdefault("by_track", {}).setdefault(t, {})
                into[k] = {"base": va, "alternative": vb, "change": _r(vb - va, 1)}
        rows.append(row)
    label = lambda keys: [k if t is None else f"{k} of {t}" for t, k in keys]  # noqa: E731
    left = {"places": _unpaired(pa, pb, {n: n for n in pa if n in pb}),
            "place_levels": _unpaired(label(ka), label(kb), dict(zip(label(same), label(same.values()))))}
    return rows, tracks, {k: v for k, v in left.items() if v}


def compare_runs(base_id: str, alt_id: str, levels_db: list[float] | None = None, points: list[dict] | None = None,
                 floor_db: float | None = None, metrics: list[str] | None = None) -> dict:
    a, b = runs.load_run(base_id), runs.load_run(alt_id)
    if not same_frame(a, b):
        raise runs.RunRequestError(
            "The two runs are in different frames, so the same x/y are different places on the ground: "
            f"base {a['frame']}, alternative {b['frame']}. Rerun with the same --origin and --frame_bearing.")
    fa, fb = level_files(a), level_files(b)
    pairs = _pair_tracks(fa, fb)
    left = _unpaired(fa, fb, pairs)
    if metrics:  # only what was asked for, by either run's name
        pairs = {m: n for m, n in pairs.items() if m in metrics or n in metrics}
        left = {k: asked for k, v in left.items() if (asked := [m for m in v if m in metrics])}
        neither = [m for m in metrics if m not in fa and m not in fb]
        left.update({"in_neither": neither} if neither else {})
    if not pairs:
        raise runs.RunRequestError(f"No level file in common: base has {sorted(fa)}, alternative has {sorted(fb)}")
    levels_db = levels_db or [55, 60, 65, 70, 75, 80, 85]
    out = {"base": base_id, "alternative": alt_id, "frame": a["frame"],
           "difference_convention": "alternative minus base, dB (negative = quieter)", "metrics": {}}
    not_compared = {"level_files": left} if left else {}
    warnings = []
    profiled = [bool({"wind", "atmosphere"} & set((r["request"].get("options") or {}))) for r in (a, b)]
    if profiled[0] != profiled[1]:
        warnings.append("one run has an atmospheric profile (--wind or --atmosphere) and the other uniform air. "
                        "--wind also lapses the temperature dry-adiabatically and carries the humidity up, which "
                        "refracts sound upward even in calm air, so this difference mixes the wind with the profile. "
                        "To isolate the wind, compare with the same profile at 0 kt.")
    for m, n in pairs.items():
        la, lb = read_levels(fa[m]), read_levels(fb[n])
        same = la.kind == lb.kind and la.x.shape == lb.x.shape and np.allclose(la.x, lb.x) and np.allclose(la.y, lb.y)
        if not same:
            out["metrics"][m] = "the runs' observers differ; compare on one grid or one observer file"
            continue
        fl = floor_db if floor_db is not None else min(levels_db)
        region = np.isfinite(la.z) & np.isfinite(lb.z) & (np.maximum(la.z, lb.z) >= fl)
        d = np.where(region, lb.z - la.z, np.nan)
        r = {"observers_in_region": int(region.sum()),
             "region": f"observers where either run is at or above {fl} dB"}
        if region.any():
            r["energy_mean_db"] = {"base": _r(_energy_mean(la.z[region])), "alternative": _r(_energy_mean(lb.z[region])),
                                   "change": _r(_energy_mean(lb.z[region]) - _energy_mean(la.z[region]))}
            r["mean_of_db_differences"] = _r(np.nanmean(d))
            r["share_of_region_quieter_by_1db_or_more"] = _r(float(np.nanmean(d <= -1)), 3)
            r["share_of_region_louder_by_1db_or_more"] = _r(float(np.nanmean(d >= 1)), 3)
            for label, fn in (("largest_decrease", np.nanargmin), ("largest_increase", np.nanargmax)):
                i = fn(d)
                if la.kind == "grid":
                    iy, ix = np.unravel_index(i, d.shape)
                    xx, yy = la.x[ix], la.y[iy]
                else:
                    xx, yy = la.x[i], la.y[i]
                r[label] = {"db": _r(d.ravel()[i]), f"x_{la.unit}": _r(xx, 1), f"y_{la.unit}": _r(yy, 1)}
        if la.kind == "grid":
            cell = la.cell_area_m2()
            r["area_at_or_above_km2"] = {str(L): {"base": _r((la.z >= L).sum() * cell / 1e6, 4),
                                                   "alternative": _r((lb.z >= L).sum() * cell / 1e6, 4)} for L in levels_db}
            r["area_note"] = "counted from grid cells; the contours output gives the interpolated areas"
            edge_a = np.concatenate([la.z[0], la.z[-1], la.z[:, 0], la.z[:, -1]])
            edge_b = np.concatenate([lb.z[0], lb.z[-1], lb.z[:, 0], lb.z[:, -1]])
            r["max_level_on_grid_edge_db"] = {"base": _r(np.nanmax(edge_a)), "alternative": _r(np.nanmax(edge_b))}
        if points:
            pts = []
            for q in locate_points(la, points):
                if "error" in q:
                    pts.append(q)
                    continue
                va, how = value_at(la, q["x"], q["y"])
                vb, _ = value_at(lb, q["x"], q["y"])
                pts.append({"name": q["name"], "base_db": _r(va), "alternative_db": _r(vb),
                            "change_db": _r(vb - va) if va is not None and vb is not None else None, "how": how})
            r["points"] = pts
        out["metrics"][m] = r
    pa, pb = (a.get("places") or {}).get("levels"), (b.get("places") or {}).get("levels")
    tracks = {}
    if pa and pb:
        rows, tracks, missing = _compare_places(pa, pb)
        out["places"] = {"levels": rows, "note": "each place evaluated at its own position in both runs"}
        not_compared.update(missing)
    errors = {side: e for side, r in (("base", a), ("alternative", b)) if (e := (r.get("places") or {}).get("error"))}
    if errors:
        out.setdefault("places", {"levels": []})["errors"] = errors
    renamed = {m: n for m, n in {**pairs, **tracks}.items() if m != n}
    if renamed:
        out["paired"] = [{"base": m, "alternative": n} for m, n in renamed.items()]
        out["paired_note"] = ("a track whose name the other's extends by the number a reused name gets (lo, lo-2) is taken as "
                              "its revision, and compared under the base's name")
    if not_compared:
        out["not_compared"] = not_compared
        warnings.append("not compared, because one run lacks them: " + "; ".join(
            f"{what.replace('_', ' ')} {side.replace('_', ' ')}: {', '.join(names)}"
            for what, sides in not_compared.items() for side, names in sides.items()))
    if warnings:
        out["warning"] = " ".join(w[0].upper() + w[1:].rstrip(".") + "." for w in warnings)
    ca, cb = contours(a), contours(b)
    if ca and cb:
        bl = {(c["metric"], c["level_db"]): c["area_km2"] for c in ca}
        out["contour_areas_km2"] = [{"metric": c["metric"], "level_db": c["level_db"], "base": bl.get((c["metric"], c["level_db"])),
                                     "alternative": c["area_km2"]} for c in cb]
    return out
