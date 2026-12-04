"""Figures of a run or a comparison, as PNG bytes. Levels use a cropped inferno map (dark = quiet,
yellow = loud); differences a diverging map centered on zero (blue = quieter)."""

from __future__ import annotations

import io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap, TwoSlopeNorm  # noqa: E402

from . import config, results, runs  # noqa: E402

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


def footprint(run_id: str, metric: str = "sel", levels_db=None, points=None, vmin=None, vmax=None) -> bytes:
    record = runs.load_run(run_id)
    lv = _metric_file(record, metric)
    levels_db = levels_db or [60, 65, 70, 75, 80, 85]
    fig, ax = plt.subplots(figsize=(7, 6))
    if lv.kind == "grid":
        z = np.where(np.isfinite(lv.z), lv.z, np.nan)
        lo = vmin if vmin is not None else max(np.nanmin(z), np.nanmax(z) - 40)
        hi = vmax if vmax is not None else np.nanmax(z)
        m = ax.pcolormesh(lv.x, lv.y, z, cmap=_INFERNO, vmin=lo, vmax=hi, shading="nearest")
        cs = ax.contour(lv.x, lv.y, z, levels=[L for L in levels_db if lo <= L <= hi], colors="white", linewidths=0.7)
        ax.clabel(cs, fmt="%g", fontsize=7)
    else:
        m = ax.scatter(lv.x, lv.y, c=lv.z, cmap=_INFERNO, s=40, edgecolors="k", linewidths=0.3)
    for x, y, _, _ in _track_xy(record, lv.unit):
        ax.plot(x, y, color="cyan", lw=1.2, label="ground track")
        ax.plot(x[0], y[0], ">", color="cyan")
    _points(ax, lv, points)
    fig.colorbar(m, ax=ax, label=f"{metric.upper()}, dB")
    ax.set_xlabel(f"x, {lv.unit}")
    ax.set_ylabel(f"y, {lv.unit}")
    ax.set_aspect("equal")
    ax.set_title(f"{record['name']}: {metric.upper()}", fontsize=10)
    return _png(fig)


def difference(base_id: str, alt_id: str, metric: str = "sel", floor_db: float = 55, points=None, limit_db=None) -> bytes:
    a, b = runs.load_run(base_id), runs.load_run(alt_id)
    if a["frame"] != b["frame"]:
        raise runs.RunRequestError("the runs are in different frames; rerun with the same --origin and --frame_bearing")
    la, lb = _metric_file(a, metric), _metric_file(b, metric)
    if la.kind != "grid" or la.z.shape != lb.z.shape or not np.allclose(la.x, lb.x) or not np.allclose(la.y, lb.y):
        raise runs.RunRequestError("difference maps need both runs on the same grid")
    d = lb.z - la.z
    d = np.where(np.isfinite(d) & (np.maximum(la.z, lb.z) >= floor_db), d, np.nan)
    lim = limit_db or max(1.0, float(np.nanpercentile(np.abs(d), 99))) if np.isfinite(d).any() else 1.0
    fig, ax = plt.subplots(figsize=(7, 6))
    m = ax.pcolormesh(la.x, la.y, d, cmap="RdBu_r", norm=TwoSlopeNorm(0, -lim, lim), shading="nearest")
    for rec, color, label in ((a, "0.3", "base"), (b, "black", "alternative")):
        for x, y, _, _ in _track_xy(rec, la.unit):
            ax.plot(x, y, color=color, lw=1.1, ls="--" if label == "base" else "-", label=label)
    _points(ax, la, points)
    ax.legend(loc="upper right", fontsize=8)
    fig.colorbar(m, ax=ax, label=f"{metric.upper()} change, dB (alternative - base)")
    ax.set_xlabel(f"x, {la.unit}")
    ax.set_ylabel(f"y, {la.unit}")
    ax.set_aspect("equal")
    ax.set_title(f"{b['name']} minus {a['name']} (where either is at least {floor_db:g} dB)", fontsize=10)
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
