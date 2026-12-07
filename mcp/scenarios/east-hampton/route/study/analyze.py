"""Brief 1 combined study: tables (summary_tables.md) and the noise-against-time figure (front.png)
from the three runs' reports.  Run from this folder: python analyze.py"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).parent
VARIANTS = [("A-straight", "A: straight final"), ("B-late", "B: straight, late descent"),
            ("C-curved-late", "C: curved final right, late descent")]


PREVIOUS = "one-angle-unlimited"  # the runs before the two-angle final and the 15 s time to the ground


def load(v, folder=None):
    p = HERE / "runs" / (folder or "") / v / "report.json"
    return json.loads(p.read_text()) if p.exists() else None


def main():
    out = []
    reports = {v: load(v) for v, _ in VARIANTS}
    base = next(r["baseline"] for r in reports.values() if r)
    out.append(f"Baseline (Volpe-style): {base['score']['energy_mean_db']:.2f} dB people-weighted SEL, "
               f"{base['score']['max_db']:.2f} dB max, {base['time_s']:.0f} s\n")
    out.append("| Variant | Best route, dB | Change, dB | Max, dB | Time added, s | Seeds' best (spread) | Run |")
    out.append("| --- | --- | --- | --- | --- | --- | --- |")
    for v, name in VARIANTS:
        r = reports[v]
        if r is None or not r.get("finalists"):
            out.append(f"| {name} | none | | | | | |")
            continue
        f = r["finalists"][0]
        seeds = r["search"].get("seeds", [])
        bests = ", ".join("-" if s["best_objective"] is None else f"{s['best_objective']:.2f}" for s in seeds)
        spread = r["search"].get("seed_spread_db")
        out.append(f"| {name} | {f['score']['energy_mean_db']:.2f} | {f['change_from_baseline']['energy_mean_db']:+.2f} | "
                   f"{f['score']['max_db']:.2f} | {f['change_from_baseline']['time_s']:+.0f} | {bests} "
                   f"({spread:.2f}) | {r['seconds'] / 60:.0f} min |")
    out.append("")
    out.append(f"Against the previous runs ({PREVIOUS}: one-angle final, no time to the ground):\n")
    out.append("| Variant | Previous best, dB | Now, dB | Change, dB | Previous published | Now published |")
    out.append("| --- | --- | --- | --- | --- | --- |")
    for v, name in VARIANTS:
        r, q = reports[v], load(v, PREVIOUS)
        if not (r and r.get("finalists") and q and q.get("finalists")):
            continue
        a, b = q["finalists"][0], r["finalists"][0]

        def pub(f):
            p = f.get("published") or {}
            return f"{p['score']['energy_mean_db']:.2f}" if p.get("score") and p.get("feasible") else "-"
        out.append(f"| {name} | {a['score']['energy_mean_db']:.2f} | {b['score']['energy_mean_db']:.2f} | "
                   f"{b['score']['energy_mean_db'] - a['score']['energy_mean_db']:+.2f} | {pub(a)} | {pub(b)} |")
    out.append("")
    for v, name in VARIANTS:
        r = reports[v]
        if r is None or not r.get("finalists"):
            continue
        f = r["finalists"][0]
        out.append(f"### {name}\n")
        out.append("By day: " + "; ".join(f"{d['day']} {d['score']['energy_mean_db']:.2f} dB "
                                           f"({d['change_from_baseline_db']:+.2f})" for d in f["by_day"]))
        out.append("")
        out.append("Binding: " + ", ".join(f"{b['name']} ({b['margin']:.3f})" for b in f["binding"]))
        out.append("")
        if f.get("relaxations"):
            out.append("| Relaxed | Objective change, dB | Time change, s |")
            out.append("| --- | --- | --- |")
            for x in f["relaxations"]:
                t = "" if x.get("time_change_s") is None else f"{x['time_change_s']:+.0f}"
                out.append(f"| {x['relax']} | {x['objective_change']:+.2f} | {t} |")
            out.append("")
        d = f["design"]
        out.append(f"Design: approach {d['approach_angle_deg']:.1f} deg at {d['approach_speed_kt']:.0f} kt, final "
                   f"{d['final_nm']:.2f} nm, intercept fix {d['intercept_fix']['alt_ft']:.0f} ft at "
                   f"{d['intercept_fix']['speed_kt']:.0f} kt; fixes "
                   + ", ".join(f"{x['alt_ft']:.0f} ft {x['speed_kt']:.0f} kt" for x in d["fixes"]))
        if d.get("angle_change"):
            out.append(f"Then {d['braking_angle_deg']:.1f} deg from {d['angle_change']['height_ft']:.0f} ft, "
                       f"{d['angle_change']['distance_nm']:.2f} nm out")
        if f.get("published"):
            p = f["published"]
            out.append(f"\nPublished (rounded): feasible {p['feasible']}"
                       + (f", {p['score']['energy_mean_db']:.2f} dB" if p.get("score") else ""))
        out.append("")
    (HERE / "summary_tables.md").write_text("\n".join(out) + "\n")

    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    for (v, name), color in zip(VARIANTS, ["#1b4f72", "#b9770e", "#7d3c98"]):
        r = reports[v]
        if r is None or not r.get("pareto"):
            continue
        pts = sorted((p["added_time_s"], p["score"]["energy_mean_db"]) for p in r["pareto"])
        # The lower envelope: each point quieter than every quicker one.
        env, low = [], float("inf")
        for t, s in pts:
            if s < low:
                env.append((t, s))
                low = s
        ax.plot([t for t, _ in env], [s for _, s in env], "o-", color=color, label=name, ms=4)
    ax.axhline(base["score"]["energy_mean_db"], color="0.4", ls="--", lw=1)
    ax.text(0.01, base["score"]["energy_mean_db"] + 0.05, "baseline", color="0.4", transform=ax.get_yaxis_transform())
    ax.set_xlabel("Time added over the baseline, s")
    ax.set_ylabel("People-weighted SEL, dBA (3 days)")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(HERE / "front.png", dpi=150)
    print((HERE / "summary_tables.md").read_text())


if __name__ == "__main__":
    main()
