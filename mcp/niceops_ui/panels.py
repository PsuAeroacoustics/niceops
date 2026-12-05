"""The UI's weather, aircraft-limits, GIS-layer and fix panels (presentation only).

Each reads what a run used -- its request, its vehicle file, its database, its procedure and its
output files -- and, for the flight check, runs `niceops_procedure --track ... --flight_check` on the
run's own track. Nothing here changes a run.
"""

from __future__ import annotations

import base64
import io
import json
import math
import re
import subprocess

import numpy as np

from niceops_mcp import catalog, config, runs

from . import geo

KT = 0.514444
FT = 0.3048
G = 9.80665


# ---------- helpers ----------
def _options(record: dict) -> dict:
    return dict(record["request"].get("options") or {})


def _one(v):
    """An option given once, or once per trajectory: its first value."""
    return v[0] if isinstance(v, list) and v else v


def _vehicle_path(record: dict):
    v = record["request"].get("vehicle")
    if isinstance(v, list):
        v = v[0] if v else None
    return runs.resolve_input(v) if v else None


def _vehicle(record: dict) -> dict | None:
    p = _vehicle_path(record)
    if p is None or not p.exists():
        return None
    return json.loads(p.read_text())


def _num(d: dict, *keys):
    for k in keys:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    try:
        return float(d)
    except (TypeError, ValueError):
        return None


def _site_section(scenario: str | None, *titles: str) -> str | None:
    """The markdown of the first section of the scenario's site sheet whose heading contains one of `titles`."""
    if not scenario:
        return None
    p = config.DATA_DIRS["scenarios"] / scenario / "site.md"
    if not p.exists():
        return None
    text = p.read_text()
    parts = re.split(r"(?m)^## ", text)
    for part in parts[1:]:
        head = part.splitlines()[0]
        if any(t.lower() in head.lower() for t in titles):
            return "## " + part.strip()
    return None


def _wind(text) -> tuple[float, float, float] | None:
    """--wind SPEED,DIRECTION[,HEIGHT] as (m/s, degrees from, height m)."""
    if not text:
        return None
    parts = str(text).split(",")
    m = re.fullmatch(r"\s*([0-9.]+)\s*(kt|mps|mph)\s*", parts[0])
    if not m:
        return None
    speed = float(m.group(1)) * {"kt": KT, "mps": 1.0, "mph": 0.44704}[m.group(2)]
    height = float(parts[2]) if len(parts) > 2 else 10.0
    return speed, float(parts[1]), height


# ---------- weather ----------
def weather(run_id: str, scenario: str | None = None) -> dict:
    """The air a run was computed in: surface conditions, the wind, the profile with height (read from the
    run's --atmosphere file, or built from --wind by NICEOPS's own rule: the neutral log law over
    --roughness_length up to --surface_layer_depth and held above, the temperature dry-adiabatic), the
    ground, and the site sheet's climatology."""
    record = runs.load_run(run_id)
    o = _options(record)
    veh = _vehicle(record) or {}
    units_ft = (o.get("units") or "ft") != "m"
    L = FT if units_ft else 1.0
    T = _one(o.get("temperature")) or _num(veh, "Atmosphere", "temperature")
    rh = _one(o.get("humidity")) or _num(veh, "Atmosphere", "humidity")
    p = _one(o.get("pressure")) or _num(veh, "Atmosphere", "pressure")
    surface = {"temperature_K": T, "temperature_C": None if T is None else round(float(T) - 273.15, 1),
               "humidity_percent": rh, "pressure_kPa": p,
               "source": "run options" if o.get("temperature") is not None else "vehicle file"}
    wind = _wind(_one(o.get("wind")))
    out = {"run_id": run_id, "surface": surface, "wind": None, "profile": None, "ground": None, "notes": []}
    atm = _one(o.get("atmosphere"))
    if atm:
        try:
            a = np.genfromtxt(runs.resolve_input(atm), delimiter=",", names=True)
            cols = a.dtype.names
            z = a["z"] if "z" in cols else a[cols[0]]
            prof = {"height_m": [round(float(v), 1) for v in z]}
            if "T_K" in cols:
                prof["temperature_C"] = [round(float(v) - 273.15, 2) for v in a["T_K"]]
            if "u_mps" in cols and "v_mps" in cols:
                prof["wind_kt"] = [round(float(math.hypot(u, v)) / KT, 1) for u, v in zip(a["u_mps"], a["v_mps"])]
            out["profile"] = prof
            out["notes"].append(f"Stratified atmosphere from {atm}.")
        except Exception as e:  # noqa: BLE001 -- shown, not raised
            out["notes"].append(f"Could not read the atmosphere file {atm}: {e}")
    elif wind:
        speed, frm, href = wind
        z0 = float(_one(o.get("roughness_length")) or (0.03 / L)) * L
        depth = float(_one(o.get("surface_layer_depth")) or (200.0 / L)) * L
        href = href * L if len(str(_one(o.get("wind"))).split(",")) > 2 else 10.0
        z = np.unique(np.concatenate([np.geomspace(1.0, 600.0, 40), [href, depth]]))
        u = speed * np.log(np.minimum(z, depth) / z0) / math.log(href / z0)
        t = (float(T) if T else 288.15) - 0.0098 * z
        out["profile"] = {"height_m": [round(float(v), 1) for v in z], "wind_kt": [round(float(v) / KT, 1) for v in u],
                          "temperature_C": [round(float(v) - 273.15, 2) for v in t]}
        out["notes"].append("Profile rebuilt here by NICEOPS's --wind rule (log law, dry-adiabatic temperature); "
                            "--write_atmosphere gives NICEOPS's own.")
    if wind:
        out["wind"] = {"speed_kt": round(wind[0] / KT, 1), "from_deg": wind[1], "height_m": wind[2] * (L if units_ft else 1.0)
                       if len(str(_one(o.get("wind"))).split(",")) > 2 else 10.0,
                       "stability": o.get("stability") or "neutral",
                       "refraction": o.get("refraction") or "none"}
    else:
        out["notes"].append("Calm air: no --wind or wind columns, so the sound travels in straight lines.")
    out["ground"] = {"ground_effect": o.get("ground_effect", o.get("no-ground_effect") is not True),
                     "flow_resistance_kPa_s_m2": o.get("flow_resistance", 225),
                     "roughness": o.get("roughness", 0), "terrain": o.get("terrain"),
                     "ground_elevation": o.get("ground_elevation", 0), "units": "ft" if units_ft else "m"}
    out["climatology"] = _site_section(scenario, "climatology", "weather")
    return out


# ---------- aircraft limits ----------
_CHECK_LINE = re.compile(r"^Flight check in (.+):$")


def _flight_check(record: dict) -> dict | None:
    tracks = record["request"].get("tracks") or []
    vp = _vehicle_path(record)
    if len(tracks) != 1 or vp is None:
        return None
    t = runs.resolve_input(tracks[0])
    if runs._first_position(t) is None:  # not a WGS84 track
        return None
    argv = [str(config.REPO / "build" / "niceops_procedure"), "--track", str(t), "--flight_check", "--vehicle", str(vp)]
    w = _one(_options(record).get("wind"))
    if w:
        argv += ["--check_wind", str(w)]
    try:
        proc = subprocess.run(argv, cwd=config.REPO, capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired) as e:
        return {"error": str(e)}
    lines = [re.sub(r"^\S+ \[\w+\] ", "", l) for l in (proc.stdout + proc.stderr).splitlines() if l.strip()]
    cases, cur = [], None
    for l in lines:
        m = _CHECK_LINE.match(l)
        if m:
            cur = {"wind": m.group(1), "lines": []}
            cases.append(cur)
        elif cur is not None and l.startswith("  "):
            cur["lines"].append(l.strip())
    refused = [l for l in lines if "fails the flight check" in l and "Stopping" not in l]
    return {"cases": cases, "refused": refused, "exit_status": proc.returncode,
            "warnings": [l for c in cases for l in c["lines"] if "WARNING" in l]}


def limits(run_id: str) -> dict:
    """What bounds the aircraft and the noise model for a run: the vehicle file's rotor, mass and performance
    keys, the database's stored flight conditions (the noise model's envelope), the states the run clamped,
    and the flight check of the run's own track."""
    record = runs.load_run(run_id)
    veh = _vehicle(record)
    out = {"run_id": run_id, "vehicle_file": record["request"].get("vehicle"), "vehicle": None, "database": None,
           "source_envelope": record.get("source_envelope"), "flight_check": None,
           "guidance": "mcp/knowledge/flight-limits-evidence.md"}
    if veh:
        R, tip, m = _num(veh, "Main Rotor", "radius"), _num(veh, "Main Rotor", "tip speed"), _num(veh, "Vehicle", "weight")
        rho = _num(veh, "Atmosphere", "density") or 1.225
        vh = math.sqrt(m * G / (2 * rho * math.pi * R * R)) if R and m else None
        out["vehicle"] = {
            "mass_kg": m, "main_rotor_radius_m": R, "tip_speed_mps": tip,
            "rotor_rpm": round(tip / R * 60 / (2 * math.pi)) if R and tip else None,
            "solidity": _num(veh, "Main Rotor", "solidity"), "rotor_inertia_kg_m2": _num(veh, "Main Rotor", "inertia"),
            "power_off_rotor_limit_percent": _num(veh, "Main Rotor", "maximum rotor speed"),
            "takeoff_power_kW": _num(veh, "Vehicle", "takeoff power"), "drag_area_m2": _num(veh, "Vehicle", "drag"),
            "density_kg_m3": rho, "disc_loading_N_m2": round(m * G / (math.pi * R * R), 1) if R and m else None,
            "hover_induced_velocity_mps": round(vh, 2) if vh else None,
            # Johnson's vortex-ring boundary in vertical descent: sink from 0.45 v_h to 1.5 v_h
            "vortex_ring_sink_fpm": [round(0.45 * vh / FT * 60), round(1.5 * vh / FT * 60)] if vh else None}
    db = record["request"].get("database")
    if isinstance(db, list):
        db = db[0] if db else None
    if db:
        try:
            s = catalog.database_summary(runs.resolve_input(db), with_conditions=True)
            out["database"] = {"path": db, "ranges": s.get("condition_ranges"), "spheres": s.get("spheres"),
                               "origin_counts": s.get("condition_origin_counts"),
                               "conditions": [{"mu": c["advance_ratio"], "fpa": c["flight_path_angle_deg"],
                                               "kt": c["approx_speed_kt"], "origin": c["condition_origin"]}
                                              for c in s.get("conditions", [])]}
        except Exception as e:  # noqa: BLE001
            out["database"] = {"path": db, "error": str(e)}
    out["flight_check"] = _flight_check(record)
    return out


# ---------- GIS layers ----------
def layers(scenario: str | None, run_id: str | None = None) -> dict:
    """The site's GIS data the UI can draw, and which a run actually used."""
    out = {"population": None, "terrain": None, "ground": None, "notes": []}
    if scenario:
        d = config.DATA_DIRS["scenarios"] / scenario
        pop = sorted(d.glob("population*.geojson"))
        if pop:
            out["population"] = {"file": pop[0].name}
        out["ground"] = _site_section(scenario, "ground", "terrain")
    if run_id:
        o = _options(runs.load_run(run_id))
        if o.get("terrain"):
            out["terrain"] = {"file": o["terrain"], "used_by_run": True}
        out["ground_model"] = {"ground_effect": o.get("no-ground_effect") is not True,
                               "flow_resistance_kPa_s_m2": o.get("flow_resistance", 225),
                               "ground_classes": o.get("ground_classes")}
    return out


def population(scenario: str) -> dict:
    d = config.DATA_DIRS["scenarios"] / scenario
    pop = sorted(d.glob("population*.geojson"))
    if not pop:
        raise FileNotFoundError(f"scenario {scenario} has no population layer")
    data = json.loads(pop[0].read_text())
    field = data.get("population_field", "population")
    for f in data["features"]:
        p = f["properties"]
        a = p.get("land_area_m2") or 0
        p["density_per_km2"] = round(p.get(field, 0) / (a / 1e6), 1) if a else None
    return data


def terrain_image(run_id: str) -> dict:
    """The run's --terrain grid as a shaded-relief PNG over its latitude/longitude bounds."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LightSource
    from netCDF4 import Dataset

    o = _options(runs.load_run(run_id))
    if not o.get("terrain"):
        raise FileNotFoundError("this run used no --terrain grid")
    path = runs.resolve_input(o["terrain"])
    with Dataset(path) as nc:
        lat = np.array(nc.variables["latitude"][:])
        lon = np.array(nc.variables["longitude"][:])
        z = np.array(nc.variables["elevation"][:], dtype=float)
    step = max(1, max(z.shape) // 1200)
    lat, lon, z = lat[::step], lon[::step], z[::step, ::step]
    if lat[0] < lat[-1]:
        lat, z = lat[::-1], z[::-1]
    ls = LightSource(azdeg=315, altdeg=45)
    rgb = ls.shade(z, cmap=plt.get_cmap("gist_earth"), blend_mode="soft", vert_exag=3)
    buf = io.BytesIO()
    plt.imsave(buf, rgb, format="png")
    return {"png": base64.b64encode(buf.getvalue()).decode(), "bounds": [[float(lat.min()), float(lon.min())],
            [float(lat.max()), float(lon.max())]], "min_m": float(np.nanmin(z)), "max_m": float(np.nanmax(z)),
            "file": o["terrain"]}


# ---------- fixes ----------
def _distance_m(lat1, lon1, lat2, lon2):
    k = math.pi / 180
    x = (lon2 - lon1) * k * math.cos(0.5 * (lat1 + lat2) * k)
    return 6371000.0 * math.hypot(x, (lat2 - lat1) * k)


def fixes(run_id: str) -> dict:
    """The procedure's fixes (direct_to, track_to and arc_to legs) with their altitude targets, and how close the
    run's track passed each."""
    p = geo.procedure_of(run_id)
    if p is None:
        return {"fixes": [], "start": None}
    proc = p["procedure"]
    pts = []
    try:
        tr = geo.track(run_id)
        pts = [c for f in tr["features"] for c in f["geometry"]["coordinates"]]
    except Exception:  # noqa: BLE001
        pts = []
    out = []
    for i, s in enumerate(proc.get("segments", []), 1):
        if s.get("type") in ("direct_to", "track_to", "arc_to"):
            alt = next(((float(v), k.split("_")[-1]) for k, v in s.items() if k.startswith("alt_")), None)
            miss = min((_distance_m(s["lat"], s["lon"], b, a) for a, b in pts), default=None)
            out.append({"segment": i, "type": s["type"], "lat": s["lat"], "lon": s["lon"],
                        "alt": alt[0] if alt else None, "alt_unit": alt[1] if alt else None,
                        "passed_m": None if miss is None else round(miss, 1)})
    st = proc.get("start", {})
    return {"fixes": out, "start": {"lat": st.get("lat"), "lon": st.get("lon")} if st else None}
