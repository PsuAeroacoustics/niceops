"""Figures of a run or a comparison, as PNG bytes. Levels use a cropped inferno map (dark purple =
quiet, yellow = loud; never a light-blue ramp); differences a diverging map centered on zero (blue =
quieter). A run with a geographic frame is drawn in latitude and longitude over a basemap: map tiles
when contextily is installed and online, else the scenarios' own coastline, roads and places
(scenarios/<name>/basemap.geojson, places.json), which work offline."""

from __future__ import annotations

import io
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap, TwoSlopeNorm  # noqa: E402

from . import config, results, runs  # noqa: E402
from .frame import same_frame  # noqa: E402

_INFERNO = ListedColormap(plt.get_cmap("inferno")(np.linspace(0.12, 0.98, 256)))


def _track_xy(record: dict, unit: str):
    run_dir = config.RUNS / record["run_id"]
    files = [run_dir / "state.csv"] if (run_dir / "state.csv").exists() else sorted(run_dir.glob("*_state.csv"))
    out = []
    for p in files:
        a = np.genfromtxt(p, delimiter=",", names=True)
        k = 1 / results.FT if unit == "ft" else 1.0
        out.append((a["x"] * k, a["y"] * k, a["z"] * k, a))
    return out


def _png(fig) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return buf.getvalue()


def _points(ax, lv, points):
    if not points:
        return
    for q in results.locate_points(lv, points):
        if "error" in q:
            continue
        ax.plot(q["x"], q["y"], "o", ms=6, mfc="white", mec="black")
        ax.annotate(q["name"], (q["x"], q["y"]), xytext=(4, 4), textcoords="offset points", fontsize=8,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", alpha=0.7, lw=0))


def _metric_file(record, metric):
    files = results.level_files(record)
    if metric not in files:
        raise runs.RunRequestError(f"run {record['run_id']} has no {metric!r} level file; it has {sorted(files)}")
    return results.read_levels(files[metric])


# --- the map: latitude/longitude axes over a basemap ----------------------------------------------

BASEMAPS = ("auto", "tiles", "data", "none")


def _scenario_layers(extent):
    """The basemap.geojson and places.json of every scenario whose basemap overlaps the extent
    (lon0, lon1, lat0, lat1)."""
    import json
    root = config.DATA_DIRS["scenarios"]
    found = []
    for d in sorted(p for p in root.iterdir() if p.is_dir()) if root.exists() else []:
        bm = d / "basemap.geojson"
        if not bm.exists():
            continue
        data = json.loads(bm.read_text())
        b = data.get("bbox")
        if b and (b[2] < extent[0] or b[0] > extent[1] or b[3] < extent[2] or b[1] > extent[3]):
            continue
        places = json.loads((d / "places.json").read_text()) if (d / "places.json").exists() else {}
        found.append((d.name, data, places))
    return found


def _draw_basemap(ax, extent, mode: str, label_places: bool) -> str:
    """Draw tiles or the scenarios' coastline, roads and places; returns the attribution line."""
    if mode == "none":
        return ""
    if mode in ("auto", "tiles"):
        try:
            import contextily as cx  # optional: not a dependency, and it needs the network
            cx.add_basemap(ax, crs="EPSG:4326", source=cx.providers.OpenStreetMap.Mapnik, attribution=False, zorder=0)
            return "Basemap tiles (c) OpenStreetMap contributors"
        except Exception as e:  # not installed, or offline: fall back to the scenarios' data
            if mode == "tiles":
                log_note = f"tiles unavailable ({type(e).__name__}); "
            else:
                log_note = ""
    else:
        log_note = ""
    layers = _scenario_layers(extent)
    if not layers:
        return log_note + "no basemap data for this area (scenarios/<name>/basemap.geojson)"
    for _, data, places in layers:
        for f in data["features"]:
            xy = np.asarray(f["geometry"]["coordinates"])
            if f["properties"].get("kind") == "coastline":
                ax.plot(xy[:, 0], xy[:, 1], color="0.15", lw=0.9, zorder=3)
            else:
                major = f["properties"].get("class") in ("motorway", "trunk", "primary")
                ax.plot(xy[:, 0], xy[:, 1], color="0.35", lw=0.6 if major else 0.35, alpha=0.8, zorder=3)
        if label_places:
            items = list(places.get("places", []))
            arp = places.get("airport_reference_point")
            if arp:
                ax.plot(arp["lon"], arp["lat"], marker="+", color="0.1", ms=8, mew=1.2, zorder=5)
            for q in items:
                if extent[0] <= q["lon"] <= extent[1] and extent[2] <= q["lat"] <= extent[3]:
                    ax.plot(q["lon"], q["lat"], "o", ms=3, color="0.2", zorder=5)
                    ax.annotate(q["name"], (q["lon"], q["lat"]), xytext=(3, 2), textcoords="offset points", fontsize=6,
                                color="0.1", zorder=5)
    return log_note + "Coastline and roads (c) OpenStreetMap contributors, ODbL"


def _scale_bar(ax, extent):
    lat0 = 0.5 * (extent[2] + extent[3])
    km_per_deg = 111.32 * math.cos(math.radians(lat0))
    width_km = (extent[1] - extent[0]) * km_per_deg
    bar = next(v for v in (0.5, 1, 2, 5, 10, 20, 50, 100) if v >= width_km / 6) if width_km > 0 else 1
    x0 = extent[0] + 0.05 * (extent[1] - extent[0])
    y0 = extent[2] + 0.05 * (extent[3] - extent[2])
    ax.plot([x0, x0 + bar / km_per_deg], [y0, y0], color="black", lw=3, solid_capstyle="butt", zorder=6)
    ax.annotate(f"{bar:g} km", (x0, y0), xytext=(0, 4), textcoords="offset points", fontsize=7, zorder=6,
                bbox=dict(boxstyle="round,pad=0.1", fc="white", alpha=0.7, lw=0))


def _geo_axes(ax, extent, attribution):
    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_aspect(1 / math.cos(math.radians(0.5 * (extent[2] + extent[3]))))
    ax.set_xlabel("longitude, deg")
    ax.set_ylabel("latitude, deg")
    ax.ticklabel_format(useOffset=False, style="plain")
    ax.tick_params(labelsize=7)
    _scale_bar(ax, extent)
    if attribution:
        ax.annotate(attribution, (1, 0), xycoords="axes fraction", xytext=(-2, 2), textcoords="offset points",
                    ha="right", va="bottom", fontsize=5.5, color="0.2",
                    bbox=dict(boxstyle="round,pad=0.1", fc="white", alpha=0.6, lw=0))


def _geo_points(ax, lv, to_ll, points):
    if not points:
        return
    for q in points:
        if "lat" in q and "lon" in q:
            lon, lat = float(q["lon"]), float(q["lat"])
        elif "x" in q and "y" in q:
            lon, lat = (float(v) for v in to_ll(np.array([q["x"]]), np.array([q["y"]])))
        else:
            continue
        ax.plot(lon, lat, "o", ms=6, mfc="white", mec="black", zorder=7)
        ax.annotate(q.get("name", ""), (lon, lat), xytext=(4, 4), textcoords="offset points", fontsize=8, zorder=7,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", alpha=0.7, lw=0))


def footprint(run_id: str, metric: str = "sel", levels_db=None, points=None, vmin=None, vmax=None,
              basemap: str = "auto") -> bytes:
    if basemap not in BASEMAPS:
        raise runs.RunRequestError(f"basemap is one of {', '.join(BASEMAPS)}")
    record = runs.load_run(run_id)
    lv = _metric_file(record, metric)
    levels_db = levels_db or [60, 65, 70, 75, 80, 85]
    to_ll = results.local_to_lonlat(lv)
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    geo = to_ll is not None
    if lv.kind == "grid":
        z = np.where(np.isfinite(lv.z), lv.z, np.nan)
        lo = vmin if vmin is not None else max(np.nanmin(z), np.nanmax(z) - 40)
        hi = vmax if vmax is not None else np.nanmax(z)
        if geo:
            X, Y = np.meshgrid(lv.x, lv.y)
            gx, gy = to_ll(X, Y)
            zm = np.ma.masked_less(np.ma.masked_invalid(z), lo)  # quiet ground shows the basemap
            m = ax.pcolormesh(gx, gy, zm, cmap=_INFERNO, vmin=lo, vmax=hi, shading="auto", alpha=0.85, zorder=1)
        else:
            gx, gy = lv.x, lv.y
            m = ax.pcolormesh(gx, gy, z, cmap=_INFERNO, vmin=lo, vmax=hi, shading="nearest")
        cl = [L for L in levels_db if lo <= L <= hi]
        if cl:
            cs = ax.contour(gx, gy, z, levels=cl, colors="white", linewidths=0.7, zorder=4)
            ax.clabel(cs, fmt="%g", fontsize=7)
    else:
        sx, sy = (to_ll(lv.x, lv.y) if geo else (lv.x, lv.y))
        m = ax.scatter(sx, sy, c=lv.z, cmap=_INFERNO, s=40, edgecolors="k", linewidths=0.3, zorder=4)
    for x, y, _, _ in _track_xy(record, lv.unit):
        tx, ty = to_ll(x, y) if geo else (x, y)
        ax.plot(tx, ty, color="cyan", lw=1.2, label="ground track", zorder=6)
        ax.plot(tx[0], ty[0], ">", color="cyan", zorder=6)
    fig.colorbar(m, ax=ax, label=f"{metric.upper()}, dB", shrink=0.8)
    if geo:
        if lv.kind == "grid":
            extent = (float(np.min(gx)), float(np.max(gx)), float(np.min(gy)), float(np.max(gy)))
        else:
            extent = _pad_extent(sx, sy)
        attribution = _draw_basemap(ax, extent, basemap, label_places=not points)
        _geo_points(ax, lv, to_ll, points)
        _geo_axes(ax, extent, attribution)
    else:
        _points(ax, lv, points)
        ax.set_xlabel(f"x, {lv.unit}")
        ax.set_ylabel(f"y, {lv.unit}")
        ax.set_aspect("equal")
    ax.set_title(f"{record['name']}: {metric.upper()}", fontsize=10)
    return _png(fig)


def _pad_extent(x, y, frac=0.1):
    x0, x1, y0, y1 = float(np.min(x)), float(np.max(x)), float(np.min(y)), float(np.max(y))
    px, py = max((x1 - x0) * frac, 0.005), max((y1 - y0) * frac, 0.005)
    return x0 - px, x1 + px, y0 - py, y1 + py


def difference(base_id: str, alt_id: str, metric: str = "sel", floor_db: float = 55, points=None, limit_db=None,
               basemap: str = "auto") -> bytes:
    if basemap not in BASEMAPS:
        raise runs.RunRequestError(f"basemap is one of {', '.join(BASEMAPS)}")
    a, b = runs.load_run(base_id), runs.load_run(alt_id)
    if not same_frame(a, b):
        raise runs.RunRequestError("the runs are in different frames; rerun with the same --origin and --frame_bearing")
    metric, other = results.paired_metric(a, b, metric)
    la, lb = _metric_file(a, metric), _metric_file(b, other)
    if la.kind != "grid" or la.z.shape != lb.z.shape or not np.allclose(la.x, lb.x) or not np.allclose(la.y, lb.y):
        raise runs.RunRequestError("difference maps need both runs on the same grid")
    d = lb.z - la.z
    d = np.where(np.isfinite(d) & (np.maximum(la.z, lb.z) >= floor_db), d, np.nan)
    lim = limit_db or max(1.0, float(np.nanpercentile(np.abs(d), 99))) if np.isfinite(d).any() else 1.0
    to_ll = results.local_to_lonlat(la)
    geo = to_ll is not None
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    if geo:
        X, Y = np.meshgrid(la.x, la.y)
        gx, gy = to_ll(X, Y)
        m = ax.pcolormesh(gx, gy, np.ma.masked_invalid(d), cmap="RdBu_r", norm=TwoSlopeNorm(0, -lim, lim), shading="auto",
                          alpha=0.85, zorder=1)
    else:
        m = ax.pcolormesh(la.x, la.y, d, cmap="RdBu_r", norm=TwoSlopeNorm(0, -lim, lim), shading="nearest")
    for rec, color, label in ((a, "0.3", "base"), (b, "black", "alternative")):
        for x, y, _, _ in _track_xy(rec, la.unit):
            tx, ty = to_ll(x, y) if geo else (x, y)
            ax.plot(tx, ty, color=color, lw=1.1, ls="--" if label == "base" else "-", label=label, zorder=6)
    if geo:
        extent = (float(np.min(gx)), float(np.max(gx)), float(np.min(gy)), float(np.max(gy)))
        attribution = _draw_basemap(ax, extent, basemap, label_places=not points)
        _geo_points(ax, la, to_ll, points)
        _geo_axes(ax, extent, attribution)
    else:
        _points(ax, la, points)
        ax.set_xlabel(f"x, {la.unit}")
        ax.set_ylabel(f"y, {la.unit}")
        ax.set_aspect("equal")
    ax.legend(loc="upper right", fontsize=8)
    fig.colorbar(m, ax=ax, label=f"{metric.upper()} change, dB (alternative - base)", shrink=0.8)
    paired = f"\n{other} minus {metric}" if other != metric else ""
    ax.set_title(f"{b['name']} minus {a['name']} (where either is at least {floor_db:g} dB){paired}", fontsize=10)
    return _png(fig)


def profile(run_ids: list[str]) -> bytes:
    fig, axes = plt.subplots(4, 1, figsize=(7, 8), sharex=True)
    for rid in run_ids:
        rec = runs.load_run(rid)
        for x, y, z, a in _track_xy(rec, "m"):
            t = a["t"]
            speed = np.sqrt(a["vx"] ** 2 + a["vy"] ** 2 + a["vz"] ** 2) / 0.514444
            axes[0].plot(t, z / results.FT, label=rec["name"])
            axes[1].plot(t, speed)
            axes[2].plot(t, a["fpa"])
            axes[3].plot(t, a["LF"])
    for ax, lab in zip(axes, ["height, ft", "airspeed (calm), kt", "flight path angle, deg", "load factor, g"]):
        ax.set_ylabel(lab)
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=8)
    axes[-1].set_xlabel("time, s")
    return _png(fig)
