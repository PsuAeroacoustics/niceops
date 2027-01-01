"""A route search from a planner's choices: which route, which aircraft, whom to protect, how much time.

A scenario's planner.json holds what the site offers (routes with today's flight as the baseline, aircraft,
weather, limits). draft() turns choices into plan_route's arguments and says in plain words what will be
searched, for the planner to confirm; nothing is run here.
"""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path

from . import catalog, config
from .route_plan import DEFAULT_MAX_INCREASE_DB, DEPTHS, _listed, _number, _plain, _protected, scenario_places, sink_fpm
from .runs import RunRequestError

# A sound exposure level under which a protected place is let be, however much louder it gets. A starting value,
# not a finding. It does not apply to a place asked to be quieter, or to one that gives its own.
IGNORE_BELOW_DB = 50.0
# The steepest descent searched unasked; up to _OPERATORS_DEG, which S-76 crews report flying, only where the
# operator accepts it (knowledge/route-planning.md).
_UNASKED_DEG, _OPERATORS_DEG = 12, 14
# The limits a planner may set, each with what it may be (niceops_route's own spans). None drops the site's limit.
_STEEPEST_DEG = 28
_LIMITS = {"max_added_time_s": (0, math.inf), "max_path_angle_deg": (1, _STEEPEST_DEG), "min_height_ft": (0, math.inf), "bank_deg": (1, 59),
           "max_descent_fpm": (1, math.inf), "min_time_to_ground_s": (0, math.inf), "overspeed_margin": (0, 0.99),
           "late_descent": bool, "monotone": bool, "areas": list}


def _limits(site_limits: dict, given: dict | None) -> dict:
    given = {} if given is None else given
    if not isinstance(given, dict):
        raise RunRequestError("limits must be a JSON object, e.g. {\"max_added_time_s\": 60}")
    for k, v in given.items():
        if k not in _LIMITS:
            raise RunRequestError(f"unknown limit {k!r}; the limits are {', '.join(sorted(_LIMITS))}")
        kind = _LIMITS[k]
        if v is None:
            continue
        if isinstance(kind, tuple):
            _number(v, f"limit {k}", *kind)
        elif not isinstance(v, kind):
            raise RunRequestError(f"limit {k} must be {'true or false' if kind is bool else 'a list of areas'}, not {v!r}")
    if "bank_deg" in given and given["bank_deg"] is None:
        raise RunRequestError("limit bank_deg: a turn needs a bank limit; give a larger one, up to 59")
    out = {**site_limits, **given}
    if "min_time_to_ground_s" in given and given["min_time_to_ground_s"] is None:
        out["min_time_to_ground_s"] = 0  # left out, niceops_route would hold its 15 s
    return {k: v for k, v in out.items() if v is not None}


def site(scenario: str) -> dict:
    d = config.DATA_DIRS["scenarios"] / scenario
    if Path(scenario).name != scenario or not (d / "planner.json").exists():
        have = sorted(p.parent.name for p in config.DATA_DIRS["scenarios"].glob("*/planner.json"))
        raise RunRequestError(f"Scenario {scenario!r} has no guided route setup (planner.json); these do: {', '.join(have) or 'none'}. "
                              "Write the problem for plan_route directly instead.")
    return json.loads((d / "planner.json").read_text())


def choices(scenario: str) -> dict:
    s = site(scenario)
    return {
        "scenario": scenario, "site_name": s["site_name"],
        "routes": [{k: r[k] for k in ("id", "label", "today")} for r in s["routes"]],
        "aircraft": [{k: a[k] for k in ("id", "label", "note") if k in a} for a in s["aircraft"]],
        "weather": [{k: w[k] for k in ("id", "label")} for w in s["weather"]],
        "places": [p["name"] for p in scenario_places(scenario)],
        "limits": s["limits"], "depths": list(DEPTHS),
        "defaults": {"max_increase_db": DEFAULT_MAX_INCREASE_DB, "ignore_below_db": IGNORE_BELOW_DB, "depth": "quick",
                     "weather": {d: _weather(s, d) for d in DEPTHS}},
    }


def _weather(s: dict, depth: str) -> str:
    """The weather searched where the planner names none: a quick look in calm air, a full study in the site's days."""
    return s.get("weather_by_depth", {}).get(depth, s["weather"][0]["id"])


def _pick(items: list[dict], wanted: str, what: str) -> dict:
    for i in items:
        if wanted in (i["id"], i["label"]):
            return i
    raise RunRequestError(f"no {what} {wanted!r}; choose from " + ", ".join(i["id"] for i in items))


def _capped(procedure: dict, kt: float) -> dict:
    """The procedure with no speed over kt (another aircraft's flight at this one's speeds)."""
    p = copy.deepcopy(procedure)
    p["start"]["speed_kt"] = min(p["start"]["speed_kt"], kt)
    for s in p["segments"]:
        if "to_speed_kt" in s:
            s["to_speed_kt"] = min(s["to_speed_kt"], kt)
    # A change to the speed it already has is no segment.
    out, v = [], p["start"]["speed_kt"]
    for s in p["segments"]:
        if s["type"] == "speed" and s["to_speed_kt"] == v:
            continue
        v = s.get("to_speed_kt", v)
        out.append(s)
    p["segments"] = out
    return p


def draft(scenario: str, route: str, aircraft: str, protect: list | None = None, limits: dict | None = None,
          weather: str | None = None, depth: str = "quick", max_increase_db: float | None = None) -> dict:
    s = site(scenario)
    r, a = _pick(s["routes"], route, "route"), _pick(s["aircraft"], aircraft, "aircraft")
    if depth not in DEPTHS:
        raise RunRequestError(f"depth is one of {', '.join(DEPTHS)}")
    w = _pick(s["weather"], weather or _weather(s, depth), "weather")
    limits = _limits(s["limits"], limits)

    problem = copy.deepcopy(r["problem"])
    problem["limits"] = limits
    problem["metric"] = {"kind": "energy_mean", "level": "sel"}
    top = limits.get("max_path_angle_deg", _STEEPEST_DEG)
    for k in ("approach_angle_deg", "lower_approach_angle_deg"):  # searched up to the limit, whichever way it moved
        if k in problem["ranges"]:
            problem["ranges"][k] = [min(problem["ranges"][k][0], top), top]
    each = DEFAULT_MAX_INCREASE_DB if max_increase_db is None else _number(max_increase_db, "max_increase_db")
    held = _protected([{"max_increase_db": each, **({"name": q} if isinstance(q, str) else q)} if isinstance(q, (str, dict)) else q
                       for q in _listed(protect)], scenario_places(scenario))
    for q in held:
        if q["max_increase_db"] >= 0:
            q.setdefault("ignore_below_db", IGNORE_BELOW_DB)
    baseline = config.DATA_DIRS["scenarios"] / scenario / r["baseline"]
    cap, slowed = a.get("max_speed_kt"), ""
    if cap is not None:
        problem["start"]["speed_kt"] = min(problem["start"]["speed_kt"], cap)
        problem["ranges"]["speed_kt"] = [min(v, cap) for v in problem["ranges"]["speed_kt"]]
        today = json.loads(baseline.read_text())
        flown = _capped(today, cap)
        if flown != today:
            slowed = (f" Here the {a['label']} flies that same path no faster than {cap:g} kt, the fastest it has noise "
                      "data for.")
        folder = config.RUNS / "procedures"
        folder.mkdir(parents=True, exist_ok=True)
        baseline = folder / f"baseline_{scenario}_{r['id']}_{a['id']}.json"
        baseline.write_text(json.dumps(flown, indent=2))
    problem["baseline"] = catalog.rel(baseline)
    if "days" in w:
        problem["weather"] = {"robust": "mean", "days": w["days"]}

    fast = problem["ranges"]["approach_speed_kt"][1]  # the sink rates said are at the fastest final searched
    lines = [
        f"{r['label']} at {s['site_name']}, flown by {_a(a['label'])}.",
        f"Compared with today's flight. {r['today']}{slowed}",
        "Looks for the route with the least noise over everyone who lives in the area, not only the places you name.",
        ("Holds these places to a limit against today: " + "; ".join(f"{q['name']} ({_allowed(q)})" for q in held)
         + ". The site's other named places are reported, not held.") if held else
        "No place is protected, so noise may move onto any of them.",
        _limits_line(limits, fast),
        *_unusual(limits, fast),
        f"Weather: {w['label'].lower()}.",
        "A quick look: two independent searches, for a first idea." if depth == "quick" else
        "A full study: three independent searches and what each limit costs. Allow an hour or more with several weather days.",
    ]
    if a.get("note"):
        lines.append(a["note"])
    options = {**w["options"], "ground_elevation": s["ground_elevation_ft"]}
    return {"summary": lines, "nothing_run": True,
            "plan_route": {"name": _plain(f"{r['id']}-{a['id']}"), "problem": problem, "database": a["database"], "vehicle": a["vehicle"],
                           "options": options, "scenario": scenario, "protect": held, "depth": depth}}


def _a(name: str) -> str:
    return ("an " if name[0] in "AEIOU" else "a ") + name


def _allowed(q: dict) -> str:
    db, floor = q["max_increase_db"], q.get("ignore_below_db")
    held = f"at most {db:g} dB louder" if db > 0 else "no louder" if db == 0 else f"at least {-db:g} dB quieter"
    # Said in the summary, since a rise there breaks no limit.
    return held + (f", or any change that leaves the whole flyover under {floor:g} dB SEL" if floor is not None else "")


def _sink(angle: float, kt: float) -> str:
    return f"{angle:g} degrees (about {50 * round(sink_fpm(kt, angle) / 50):,} ft/min at {kt:g} kt)"


def _limits_line(limits: dict, fast: float) -> str:
    says = {"max_added_time_s": "at most {:g} s longer than today",
            "max_path_angle_deg": "no descent steeper than {}",
            "min_height_ft": "at least {:g} ft above the ground until the final approach",
            "max_descent_fpm": "no faster descent than {:g} ft/min",
            "bank_deg": "turns banked no more than {:g} degrees"}
    parts = [text.format(_sink(limits[k], fast) if k == "max_path_angle_deg" else limits[k]) for k, text in says.items() if k in limits]
    for area in limits.get("areas") or []:
        name = area.get("name", "an area") if isinstance(area, dict) else "an area"
        parts.append(f"the area rules for {name}")
    return ("Limits: " + "; ".join([*parts, "and the rotor overspeed and vortex ring state checks, which are never relaxed"])
            + ".")


def _unusual(limits: dict, fast: float) -> list[str]:
    """The settings that change how a route may be flown, each in a sentence."""
    out = []
    top = limits.get("max_path_angle_deg", _STEEPEST_DEG)
    if top > _UNASKED_DEG:
        out.append(f"That allows descents steeper than {_UNASKED_DEG} degrees, which the operator must accept first.")
    elif top == _UNASKED_DEG:
        out.append(f"Steeper descents, up to {_sink(_OPERATORS_DEG, fast)}, can be searched if the operator accepts them.")
    if limits.get("late_descent"):
        out.append("The route may stay high and descend late, after its last turn point.")
    if limits.get("monotone"):
        out.append("The route may not climb or speed up again once it has come down or slowed.")
    t = limits.get("min_time_to_ground_s")
    if t is not None and t != 15:
        out.append("The usual 15 s to the ground while descending is switched off." if t == 0 else
                   f"While descending, at least {t:g} s to the ground (the usual is 15 s).")
    if limits.get("overspeed_margin"):
        out.append(f"Keeps an extra {100 * limits['overspeed_margin']:g} % in reserve to the rotor's overspeed limit.")
    return out
