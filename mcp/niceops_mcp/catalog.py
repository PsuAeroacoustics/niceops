"""What data the server can run: databases, vehicles, tracks, atmospheres, arrays, scenarios.

Database summaries are read from the .nod headers and group scalars only; sphere levels never
leave the machine through this module.
"""

from __future__ import annotations

import functools
import json
from pathlib import Path

import netCDF4
import numpy as np

from . import config

KT = 0.514444  # m/s per knot


def rel(path: Path) -> str:
    """A path as the agent should pass it back: relative to the repo when it is inside it."""
    path = Path(path).resolve()
    try:
        return str(path.relative_to(config.REPO))
    except ValueError:
        return str(path)


def _attr(obj, name, default=None):
    return obj.getncattr(name) if name in obj.ncattrs() else default


@functools.lru_cache(maxsize=32)
def _database_summary(path_str: str, mtime: float) -> dict:
    path = Path(path_str)
    with netCDF4.Dataset(path) as d:
        root_attrs = {k: str(d.getncattr(k)) for k in d.ncattrs()}
        scalars = {}
        for k, v in d.variables.items():
            if v.ndim == 0:
                val = v[...].item()
                scalars[k] = float(val) if isinstance(val, (int, float, np.number)) else val
        tip = scalars.get("main_rotor_tip_speed_meters_per_sec")
        spectral = "frequency" in d.variables
        freqs = d["frequency"][:].tolist() if spectral else None
        conditions = []
        multirotor = False
        for name, g in d.groups.items():
            if "advance_ratio" not in g.variables:
                multirotor = True
                continue
            mu = float(g["advance_ratio"][...].ravel()[0])
            row = {
                "group": name,
                "advance_ratio": round(mu, 5),
                "flight_path_angle_deg": round(float(g["flight_path_angle"][...].ravel()[0]), 3),
                "thrust_coefficient": float(g["thrust_coefficient"][...].ravel()[0]),
            }
            if tip:
                row["approx_speed_kt"] = round(mu * tip / KT, 1)
            origin = _attr(g, "condition_origin")
            if origin is None and "condition_origin" in g.variables:
                origin = str(g["condition_origin"][...])
            row["condition_origin"] = origin or "not recorded"
            source = _attr(g, "source_sphere")
            if source:
                row["source_sphere"] = str(source)
            conditions.append(row)
    summary = {
        "path": rel(path),
        "size_mb": round(path.stat().st_size / 1e6, 1),
        "spectral": spectral,
        "frequency_bands_hz": [freqs[0], freqs[-1], len(freqs)] if freqs else None,
        "spheres": len(conditions),
        "root_attributes": root_attrs,
        "vehicle_recorded": {k: v for k, v in scalars.items() if k not in ("same_grid", "shared_grid_and_frequency")},
    }
    if multirotor:
        summary["note"] = "multirotor or format 2 database: conditions are not advance ratio/path angle/C_T"
    if conditions:
        a = np.array([[c["advance_ratio"], c["flight_path_angle_deg"], c["thrust_coefficient"]] for c in conditions])
        ranges = {
            "advance_ratio": [float(a[:, 0].min()), float(a[:, 0].max())],
            "flight_path_angle_deg": [float(a[:, 1].min()), float(a[:, 1].max())],
            "thrust_coefficient": [float(a[:, 2].min()), float(a[:, 2].max())],
        }
        if tip:
            ranges["approx_speed_kt"] = [round(r * tip / KT, 1) for r in ranges["advance_ratio"]]
        summary["condition_ranges"] = ranges
        origins: dict[str, int] = {}
        for c in conditions:
            origins[c["condition_origin"]] = origins.get(c["condition_origin"], 0) + 1
        summary["condition_origin_counts"] = origins
        summary["hover_spheres"] = int((a[:, 0] == 0).sum())
    summary["_conditions"] = conditions
    return summary


def database_summary(path: Path, with_conditions: bool = False) -> dict:
    s = dict(_database_summary(str(path.resolve()), path.stat().st_mtime))
    conditions = s.pop("_conditions")
    if with_conditions:
        s["conditions"] = conditions
        s["notes"] = [
            "approx_speed_kt is advance_ratio x tip speed: an approximation that ignores the "
            "tip-path plane's tilt and the database's speed reference (root attribute speed_reference).",
            "condition_origin 'not recorded' means the database does not say which spheres were "
            "measured; NICEOPS then counts every sphere as measured.",
        ]
    return s


def list_data() -> dict:
    out: dict = {}
    dbs = sorted(config.DATA_DIRS["databases"].glob("*.nod"))
    out["databases"] = []
    for p in dbs:
        s = database_summary(p)
        out["databases"].append({
            "path": s["path"],
            "spectral": s["spectral"],
            "spheres": s["spheres"],
            "condition_ranges": s.get("condition_ranges"),
            "condition_origin_counts": s.get("condition_origin_counts"),
            "speed_reference": s["root_attributes"].get("speed_reference"),
            "flight_path_angle_reference": s["root_attributes"].get("flight_path_angle_reference", "geometric"),
        })
    out["vehicles"] = [rel(p) for p in sorted(config.DATA_DIRS["databases"].glob("*.json"))]
    tracks = {}
    for d in sorted(p for p in config.DATA_DIRS["tracks"].iterdir() if p.is_dir()):
        files = sorted(d.glob("*.csv"))
        tracks[d.name] = {"count": len(files), "examples": [rel(f) for f in files[:3]]}
    out["tracks"] = tracks
    out["atmospheres"] = [rel(p) for p in sorted(config.DATA_DIRS["atmospheres"].glob("*.csv"))]
    out["observer_arrays"] = [rel(p) for p in sorted(config.DATA_DIRS["arrays"].glob("*.csv"))]
    out["plate_tables"] = [rel(p) for p in sorted(config.DATA_DIRS["plates"].glob("*.nc"))]
    scen = config.DATA_DIRS["scenarios"]
    out["scenarios"] = sorted(p.name for p in scen.iterdir() if p.is_dir()) if scen.exists() else []
    out["notes"] = [
        "A database is the aircraft's measured noise: an aircraft without one cannot be run.",
        "Every run needs a vehicle file: without one niceops uses the demo S-76D.json. Databases without a shipped vehicle file need one written (write_input_file kind vehicle) from their vehicle_recorded values.",
        "Shipped AC-format tracks (tracks/) are flight-test records in feet with x/y along compass 210 deg.",
    ]
    return out


def read_vehicle(path: Path) -> dict:
    return json.loads(path.read_text())
