"""Does a conclusion survive the inputs nobody knows well? Rerun runs with variations of their options
and report, case by case, the change between them at named places and in the areas at or above
levels, and whether its sign holds in every case.

Every case reruns niceops with the run's own request (flight, database, vehicle, grid, outputs) and
the variation's options laid over its options; nothing is scaled or estimated.
"""

from __future__ import annotations

import math

import numpy as np

from . import frame, population, results, runs

MAX_RERUNS = 24
LEVEL_TOLERANCE_DB = 0.1   # changes smaller than this are "no change" when judging a sign


def _label(variation: dict) -> str:
    return "; ".join(f"{k}={'(removed)' if v is None else v}" for k, v in variation.items()) or "as run"


def _merged(options: dict, variation: dict) -> dict:
    out = dict(options or {})
    for k, v in variation.items():
        # A variation's key replaces the option and its --no- form alike.
        bare = k[3:] if k.startswith("no-") else k
        out.pop(bare, None)
        out.pop("no-" + bare, None)
        if v is not None:
            out[k] = v
    return out


def _case_values(record: dict, metric: str, places: list[dict] | None, levels_db: list[float]) -> dict:
    files = results.level_files(record)
    chosen = files.get(metric)
    if chosen is None:
        raise runs.RunRequestError(f"run {record['run_id']} has no {metric!r} level file; it has {sorted(files)}")
    lv = results.read_levels(chosen)
    if lv.kind != "grid":
        raise runs.RunRequestError(f"run {record['run_id']} was evaluated at scattered observers: sensitivity needs grid runs")
    out = {"areas_km2": {str(L): float((lv.z >= L).sum() * lv.cell_area_m2() / 1e6) for L in levels_db},
           "cell_km2": lv.cell_area_m2() / 1e6}
    edge = np.concatenate([lv.z[0], lv.z[-1], lv.z[:, 0], lv.z[:, -1]])
    edge = edge[np.isfinite(edge)]
    out["edge_max_db"] = float(edge.max()) if edge.size else -math.inf
    if places:
        fr = frame.run_frame(record)
        if fr is None:
            raise runs.RunRequestError(f"run {record['run_id']} has no geographic frame, so places by latitude and "
                                       "longitude cannot be placed on it")
        origin, bearing, _ = fr
        lat = np.array([q["lat"] for q in places])
        lon = np.array([q["lon"] for q in places])
        x, y = frame.to_local_array(lat, lon, origin, bearing, lv.unit)
        z = population.values_at(lv, x, y)
        out["places"] = {q["name"]: (float(v) if np.isfinite(v) else None) for q, v in zip(places, z)}
    return out


def _verdict(changes: dict[str, float | None], tol: float) -> dict:
    vals = [v for v in changes.values() if v is not None]
    out = {"by_case": {k: (None if v is None else round(v, 3 if tol < 0.05 else 2)) for k, v in changes.items()}}
    if not vals:
        out.update(sign_holds=False, verdict="no level in any case (outside the grid, or no level there)")
        return out
    out["min"], out["max"] = round(min(vals), 3), round(max(vals), 3)
    if len(vals) < len(changes):
        out.update(sign_holds=False, verdict="missing in some cases (see by_case)")
    elif all(v <= -tol for v in vals):
        out.update(sign_holds=True, verdict="decrease in every case")
    elif all(v >= tol for v in vals):
        out.update(sign_holds=True, verdict="increase in every case")
    elif all(abs(v) < tol for v in vals):
        out.update(sign_holds=True, verdict=f"no change (within {tol:g}) in every case")
    else:
        out.update(sign_holds=False, verdict="the sign changes between cases")
    return out


def sensitivity(run_ids: list[str], variations: list[dict], points=None, levels_db: list[float] | None = None,
                metric: str = "sel", progress=None) -> dict:
    if not run_ids:
        raise runs.RunRequestError("give at least one run")
    if not variations or not all(isinstance(v, dict) and v for v in variations):
        raise runs.RunRequestError("give variations as a list of non-empty objects of niceops options, "
                                   "e.g. [{\"flow_resistance\": 650}, {\"wind\": \"6kt,207\", \"refraction\": \"stratified\"}]")
    n = len(run_ids) * len(variations)
    if n > MAX_RERUNS:
        raise runs.RunRequestError(f"{len(run_ids)} runs x {len(variations)} variations = {n} reruns, over the cap of "
                                   f"{MAX_RERUNS}: fewer runs or variations")
    levels_db = sorted(levels_db or [55, 60, 65, 70])
    places = runs._resolve_places(points) if points is not None else None
    originals = [runs.load_run(r) for r in run_ids]
    for r in originals:
        if r.get("exit_status") not in (0, 1):
            raise runs.RunRequestError(f"run {r['run_id']} did not complete ({r['status']}); it cannot be varied")
        if r["request"].get("observers") is not None:
            raise runs.RunRequestError(f"run {r['run_id']} used an observer file: sensitivity needs grid runs "
                                       "(give named places in points)")
    # Each run's own name for the level file: a revised track's (lo, lo-2) differs from the base's.
    pairs = [results.paired_metric(originals[0], r, metric) for r in originals[1:]]
    metrics = [pairs[0][0] if pairs else metric] + [alt for _, alt in pairs]
    grids = {str((r["request"].get("options") or {}).get("grid")) + str((r["request"].get("options") or {}).get("gridstep"))
             for r in originals}
    expected = sum(float(r.get("wall_time_s") or 0) for r in originals) * len(variations)

    cases = [{"case": "as run", "variation": {}, "run_ids": run_ids,
              "values": [_case_values(r, m, places, levels_db) for r, m in zip(originals, metrics)]}]
    done = 0
    for var in variations:
        label = _label(var)
        case = {"case": label, "variation": var, "run_ids": [], "values": [], "errors": []}
        for r, own_metric in zip(originals, metrics):
            req = r["request"]
            def prog(f, m, _done=done):
                if progress:
                    progress((_done + f) / n, f"rerun {_done + 1} of {n} ({label}): {m}")
            new = runs.run_analysis(f"{r['name']}~{label}"[:60], req.get("database"), req.get("tracks"),
                                    req.get("operations"), req.get("vehicle"), None, _merged(req.get("options"), var),
                                    [o for o in (req.get("outputs") or []) if o not in runs.ALWAYS], r.get("threads"),
                                    None, progress=prog)
            done += 1
            case["run_ids"].append(new["run_id"])
            if new["exit_status"] not in (0, 1):
                case["errors"].append({"run_id": new["run_id"], "status": new["status"], "errors": new["errors"][:3]})
                case["values"].append(None)
            else:
                case["values"].append(_case_values(new, own_metric, places, levels_db))
        if not case["errors"]:
            del case["errors"]
        cases.append(case)

    names = [r["name"] for r in originals]
    out = {"metric": metric, "levels_db": levels_db, "reruns": n, "expected_wall_time_s_from_originals": round(expected, 1),
           "cases": [{k: v for k, v in c.items() if k != "values"} for c in cases]}
    if len(grids) > 1:
        out["warning"] = "the runs are on different grids: their areas are comparable, their cells are not"
    labels = [c["case"] for c in cases]

    def table(i_base, i_alt):
        rows = {"places": [], "areas_km2": []}
        for name in (q["name"] for q in (places or [])):
            ch = {}
            for c in cases:
                a, b = c["values"][i_base], c["values"][i_alt]
                va = a and a["places"].get(name)
                vb = b and b["places"].get(name)
                ch[c["case"]] = (vb - va) if (va is not None and vb is not None) else None
            rows["places"].append({"name": name, "change_db": _verdict(ch, LEVEL_TOLERANCE_DB)})
        for L in levels_db:
            ch, edge = {}, False
            for c in cases:
                a, b = c["values"][i_base], c["values"][i_alt]
                ch[c["case"]] = (b["areas_km2"][str(L)] - a["areas_km2"][str(L)]) if (a and b) else None
                edge |= any(v and v["edge_max_db"] >= L for v in (a, b))
            tol = max((c["values"][i_base]["cell_km2"] for c in cases if c["values"][i_base]), default=0.0) * 1.5
            row = {"level_db": L, "change": _verdict(ch, tol)}
            if edge:
                row["warning"] = "this level reaches the grid's edge in at least one case: its areas are lower bounds"
            rows["areas_km2"].append(row)
        return rows

    if len(originals) == 1:
        out["convention"] = "one run: each case's value minus the as-run value"
        base = cases[0]["values"][0]
        res = {"places": [], "areas_km2": []}
        for name in (q["name"] for q in (places or [])):
            ch = {}
            for c in cases[1:]:
                v = c["values"][0]
                ch[c["case"]] = (v["places"][name] - base["places"][name]) if (v and v["places"].get(name) is not None
                                                                            and base["places"].get(name) is not None) else None
            res["places"].append({"name": name, "as_run_db": results._r(base["places"].get(name)),
                                  "change_db": _verdict(ch, LEVEL_TOLERANCE_DB)})
        for L in levels_db:
            ch = {c["case"]: (c["values"][0]["areas_km2"][str(L)] - base["areas_km2"][str(L)]) if c["values"][0] else None
                  for c in cases[1:]}
            res["areas_km2"].append({"level_db": L, "as_run": round(base["areas_km2"][str(L)], 4),
                                     "change": _verdict(ch, base["cell_km2"] * 1.5)})
        out["result"] = res
    else:
        out["convention"] = ("alternative minus base in each case (the first run is the base); places in dB, areas in km2 "
                             "counted from grid cells; sign_holds: the change has one sign in every case (changes under "
                             f"{LEVEL_TOLERANCE_DB} dB, or under 1.5 grid cells of area, count as no change)")
        out["comparisons"] = [{"base": names[0], "alternative": names[i], **table(0, i)} for i in range(1, len(originals))]
    out["levels_by_case"] = [{"case": labels[k], "runs": [None if v is None else {
        "places_db": {nm: results._r(x) for nm, x in (v.get("places") or {}).items()},
        "areas_km2": {L: round(a, 4) for L, a in v["areas_km2"].items()}} for v in c["values"]]}
        for k, c in enumerate(cases)]
    return out
