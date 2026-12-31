"""Planner tools: people exposed, the basemap, sensitivity reruns, grid sizing, and run-time estimates
and progress. Every run here is a 30 s B407 level pass over KJPX on a coarse grid."""

import asyncio
import json
import math

import numpy as np
import pytest

from niceops_mcp import config, frame, plots, population, results, runs, sensitivity

ARP = (40.959417, -72.251667)
COMMON = dict(database="databases/B407_fixed_load_factor.nod", vehicle="databases/B407.json")
GRID = {"humidity": 70, "grid": [-8000, 8000, -8000, 8000], "gridstep": 800, "origin": list(ARP)}
EH = config.DATA_DIRS["scenarios"] / "east-hampton"


def _pass(name, alt_ft):
    proc = {"start": {"lat": ARP[0], "lon": ARP[1] + 0.02, "alt_ft": alt_ft, "speed_kt": 100, "course_deg": 270},
            "segments": [{"type": "level", "duration_s": 30}]}
    return runs.create_procedure(name, proc)["track"]


@pytest.fixture(scope="module")
def pair():
    lo = runs.run_analysis("pass-500", tracks=[_pass("pass-500", 500)], options=GRID, **COMMON)
    hi = runs.run_analysis("pass-1500", tracks=[_pass("pass-1500", 1500)], options=GRID, **COMMON)
    assert lo["exit_status"] == 0 and hi["exit_status"] == 0
    return lo, hi


# --- population exposure ------------------------------------------------------------------------

def test_vectorized_projection_and_interpolation_match_the_scalar_ones(pair):
    lat, lon = np.array([40.95, 41.01, 40.97]), np.array([-72.30, -72.20, -72.2517])
    x, y = frame.to_local_array(lat, lon, ARP, 210.0, "ft")
    for i in range(3):
        sx, sy = frame.to_local(lat[i], lon[i], ARP, 210.0, "ft")
        assert x[i] == pytest.approx(sx, abs=1e-6) and y[i] == pytest.approx(sy, abs=1e-6)
    lv = results.read_levels(config.REPO / pair[0]["outputs"]["sel"])
    px, py = np.array([123.0, -4567.0, 7000.0, 9000.0]), np.array([-50.0, 3333.0, -7100.0, 0.0])
    v = population.values_at(lv, px, py)
    for i in range(3):
        assert v[i] == pytest.approx(results.value_at(lv, px[i], py[i])[0], abs=1e-9)
    assert np.isnan(v[3])  # outside the grid


def test_population_points_and_comparison(pair):
    lo, hi = pair
    csv = "name,lat,lon,population\nunder the track,40.9594,-72.2420,100\nWainscott,40.9525,-72.2453,50\nfar away,41.2,-72.0,1000\n"
    path = runs.write_input_file("population", "test-points", csv)["path"]
    r = population.population_exposure(lo["run_id"], path, [50, 60, 70, 80], compare_run_id=hi["run_id"])
    assert r["population_in_file"] == 1150 and r["population_outside_grid"] == 1000 and r["population_on_grid"] == 150
    counts = [r["people_at_or_above"][k] for k in ("50", "60", "70", "80")]
    assert counts == sorted(counts, reverse=True) and counts[0] == 150 and 0 < counts[-1] <= 100
    assert r["method"].startswith("points")
    c = r["comparison"]
    # Climbing to 1500 ft makes the 100 people under the track quieter by 3 dB or more.
    assert c["people_quieter_by_at_least_db"]["3"] >= 100
    assert c["people_quieter_by_at_least_db"]["1"] >= c["people_quieter_by_at_least_db"]["5"]
    with pytest.raises(runs.RunRequestError, match="population file was not written"):
        runs.write_input_file("population", "bad", "name,lat,lon\na,1,2\n")


def test_population_polygons_are_area_weighted(pair):
    lo = pair[0]
    # One square block straddling the grid's west edge: half its people are on the grid.
    x0 = -8000 * 0.3048
    lat_c = ARP[0]
    dlon = 1000 / (111320 * math.cos(math.radians(lat_c)))
    lon_edge = ARP[1] + x0 / (111320 * math.cos(math.radians(lat_c)))
    ring = [[lon_edge - dlon, lat_c - 0.004], [lon_edge + dlon, lat_c - 0.004], [lon_edge + dlon, lat_c + 0.004],
            [lon_edge - dlon, lat_c + 0.004], [lon_edge - dlon, lat_c - 0.004]]
    gj = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "edge block", "POP100": 1000}, "geometry": {"type": "Polygon", "coordinates": [ring]}}]}
    path = runs.write_input_file("population", "test-block", json.dumps(gj))["path"]
    assert path.endswith(".geojson")
    r = population.population_exposure(lo["run_id"], path, [0])
    assert r["population_on_grid"] == pytest.approx(500, abs=30)
    assert "area-weighted" in r["method"]


def test_east_hampton_census_blocks(pair):
    r = population.population_exposure(pair[0]["run_id"], str(EH / "population_2020_blocks.geojson"), [55, 65])
    assert r["population_in_file"] == 43575 and r["units_in_file"]["count"] == 1060
    assert 0 < r["people_at_or_above"]["65"] <= r["people_at_or_above"]["55"] <= r["population_on_grid"]
    assert "lower bounds" in r.get("warning", "")  # this small grid cuts the 55 dB contour


def test_sag_harbor_village_is_a_place():
    places = json.loads((EH / "places.json").read_text())["places"]
    q = next(p for p in places if p["name"] == "Sag Harbor Village")
    assert abs(q["lat"] - 40.998) < 0.01 and abs(q["lon"] + 72.292) < 0.01


# --- basemap ------------------------------------------------------------------------------------

def test_footprint_on_latitude_longitude_with_basemap(pair, monkeypatch):
    lo, hi = pair
    lv = results.read_levels(config.REPO / lo["outputs"]["sel"])
    to_ll = results.local_to_lonlat(lv)
    lon, lat = to_ll(np.array([0.0]), np.array([0.0]))
    assert lat[0] == pytest.approx(ARP[0], abs=1e-5) and lon[0] == pytest.approx(ARP[1], abs=1e-5)  # the affine fit, within 1 m
    layers = plots._scenario_layers((-72.3, -72.2, 40.93, 40.99))
    assert [name for name, _, _ in layers] == ["east-hampton"]
    assert {f["properties"]["kind"] for f in layers[0][1]["features"]} == {"coastline", "road"}
    drawn = {}
    real = plots._draw_basemap

    def spy(ax, extent, mode, label_places):
        drawn["attribution"] = real(ax, extent, mode, label_places)
        drawn["xlabel"] = ax.get_xlabel()
        return drawn["attribution"]
    monkeypatch.setattr(plots, "_draw_basemap", spy)
    png = plots.footprint(lo["run_id"], basemap="data")
    assert png[:8] == b"\x89PNG\r\n\x1a\n"
    assert "OpenStreetMap" in drawn["attribution"]
    assert plots.difference(lo["run_id"], hi["run_id"], basemap="none")[:4] == b"\x89PNG"
    with pytest.raises(runs.RunRequestError, match="basemap is one of"):
        plots.footprint(lo["run_id"], basemap="satellite")


# --- sensitivity --------------------------------------------------------------------------------

def test_sensitivity_reports_each_case_and_whether_the_sign_holds(pair):
    lo, hi = pair
    places = [{"name": "under the track", "lat": 40.9594, "lon": -72.2420}, {"name": "far", "lat": 41.3, "lon": -72.0}]
    s = sensitivity.sensitivity([lo["run_id"], hi["run_id"]], [{"flow_resistance": 650}, {"flow_resistance": 75}],
                                points=places, levels_db=[60, 70])
    assert [c["case"] for c in s["cases"]] == ["as run", "flow_resistance=650", "flow_resistance=75"]
    assert all(len(c["run_ids"]) == 2 for c in s["cases"])
    rerun = runs.load_run(s["cases"][1]["run_ids"][0])
    assert rerun["request"]["options"]["flow_resistance"] == 650 and rerun["request"]["options"]["grid"] == GRID["grid"]
    cmp = s["comparisons"][0]
    under = cmp["places"][0]["change_db"]
    assert under["sign_holds"] and under["verdict"] == "decrease in every case" and under["max"] < -1
    assert cmp["places"][1]["change_db"]["sign_holds"] is False  # outside the grid
    assert {r["level_db"] for r in cmp["areas_km2"]} == {60, 70}
    one = sensitivity.sensitivity([lo["run_id"]], [{"flow_resistance": 75}], points=places[:1], levels_db=[70])
    assert "as_run_db" in one["result"]["places"][0]
    with pytest.raises(runs.RunRequestError, match="over the cap"):
        sensitivity.sensitivity([lo["run_id"]] * 5, [{"flow_resistance": v} for v in range(5)])
    assert sensitivity._merged({"no-ground_effect": True, "humidity": 70}, {"ground_effect": True, "humidity": None}) == \
        {"ground_effect": True}


# --- grid sizing --------------------------------------------------------------------------------

def test_grid_fit_grows_until_the_contour_closes():
    track = _pass("fit-pass", 500)
    r = runs.run_analysis("fit", tracks=[track], options={"humidity": 70, "gridstep": 800, "origin": list(ARP)},
                          grid_fit={"contour_db": 65, "margin_ft": 1000}, **COMMON)
    g = r["grid_fit"]
    assert r["exit_status"] == 0 and g["closed"] and len(g["rounds"]) >= 2
    assert g["rounds"][0]["touching_sides"] and g["rounds"][-1]["touching_sides"] == {}
    assert r["request"]["options"]["grid"] == g["grid"]
    lv = results.read_levels(config.REPO / r["outputs"]["sel"])
    assert results.level_stats(lv, [65])["max_level_on_grid_edge_db"] < 65
    # superseded rounds are removed; only the final run and no probe remain
    first = g["rounds"][0]["run_id"].split(" ")[0]
    assert not (config.RUNS / first).exists() or first == r["run_id"]  # two rounds in one second share an id
    capped = runs.run_analysis("fit-capped", tracks=[track], options={"humidity": 70, "gridstep": 800, "origin": list(ARP)},
                               grid_fit={"contour_db": 40, "margin_ft": 1000, "max_rounds": 2, "max_observers": 400}, **COMMON)
    assert capped["grid_fit"]["closed"] is False and "lower bounds" in capped["grid_fit"]["meaning"]
    with pytest.raises(runs.RunRequestError, match="needs contour_db"):
        runs.run_analysis("x", tracks=[track], options={"origin": list(ARP)}, grid_fit={"margin_ft": 10}, **COMMON)


# --- run time: estimate and progress ------------------------------------------------------------

def test_estimate_before_running_and_progress_while_running():
    track = _pass("est-pass", 800)
    before = set(p.name for p in config.RUNS.iterdir())
    e = runs.run_analysis("est", tracks=[track], options=GRID, estimate_only=True, **COMMON)
    assert e["estimate_only"] and e["estimate"]["observers"] == 400 and e["estimate"]["seconds"] > 0
    assert e["estimate"]["trajectory_states"] > 100
    assert set(p.name for p in config.RUNS.iterdir()) == before  # nothing ran
    seen = []
    r = runs.run_analysis("est", tracks=[track], options=GRID, progress=lambda f, m: seen.append((f, m)), **COMMON)
    assert r["estimate"]["seconds"] and r["cost"]["evaluations_nominal"] == 400 * r["cost"]["trajectory_states"]
    assert seen and seen[-1] == (1.0, "finished") and all(0 <= f <= 1 for f, _ in seen)
    assert json.loads((config.RUNS / r["run_id"] / "progress.json").read_text())["fraction"] == 1.0
    big = runs.run_analysis("est", tracks=[track], options={**GRID, "gridstep": 1}, estimate_only=True, **COMMON)
    assert big["estimate"]["observers"] == 16000 ** 2


def test_server_relays_progress_notifications():
    """The async run_analysis tool runs in a worker thread and sends MCP progress notifications."""
    from niceops_ui.bridge import NiceopsBridge

    track = _pass("mcp-pass", 800)

    async def go():
        got = []

        async def on_progress(progress, total, message):
            got.append((progress, total, message))
        async with NiceopsBridge(knowledge="tools", runs_dir=str(config.RUNS)) as bridge:
            names = {t.name for t in bridge.tools}
            assert {"population_exposure", "sensitivity"} <= names
            out = await bridge.call("run_analysis", {"name": "mcp", "tracks": [track], "options": GRID, **COMMON}, on_progress)
            est = await bridge.call("run_analysis", {"name": "mcp", "tracks": [track], "options": GRID, "estimate_only": True,
                                                     **COMMON})
        return got, out, est

    got, out, est = asyncio.run(go())
    assert not out.is_error and out.data()["exit_status"] == 0
    assert est.data().get("estimate_only"), est.text[:600]
    assert got and got[-1][0] == 1.0 and got[-1][2] == "finished"


# --- route planning -----------------------------------------------------------------------------

def test_plan_route_returns_finalists_whose_tracks_run_and_the_ui_draws_them():
    from niceops_mcp import route_plan
    problem = json.loads((config.REPO / "tests" / "data" / "route_problem.json").read_text())
    config.RUNS.mkdir(parents=True, exist_ok=True)
    points = config.RUNS / "route_points.csv"
    points.write_text((config.REPO / "tests" / "data" / "route_points.csv").read_text())
    problem["observers"] = str(points)
    problem["search"] = {"method": "mads", "seed": 1, "evaluations": 24, "workers": 2, "finalists": 2,
                         "separation_m": 100, "polish": 0, "sensitivity": 0}
    calls = []
    # The tool's refusals come back verbatim: the spectral path needs a humidity.
    refused = route_plan.plan_route("route-no-humidity", problem, threads=2, **COMMON)
    assert refused["exit_status"] == 2 and any("Relative humidity is not set" in l for l in refused["output"])
    out = route_plan.plan_route("route-test", problem, options={"humidity": 70}, threads=2,
                                progress=lambda f, m: calls.append(f), **COMMON)
    assert out["exit_status"] == 0, out
    assert out["finalists"] and out["finalists"][0]["rank"] == 1
    f = out["finalists"][0]
    name = "route_1_published.csv" if f["version"].startswith("published") else "route_1.csv"
    assert f["track"].endswith(name) and "binding" in f
    assert (config.REPO / f["track"]).exists() or (config.RUNS / out["run_id"] / "route" / name).exists()
    hist = route_plan.route_history(out["run_id"])
    assert hist["rows"] and hist["rows"][-1]["evaluation"] >= 24
    from niceops_ui import geo
    drawn = geo.route_search(out["run_id"])
    assert drawn["finalists"][0]["rank"] == 1 and len(drawn["finalists"][0]["coordinates"]) > 10
    # The server owns the tracks and the outputs.
    with pytest.raises(runs.RunRequestError, match="sets this itself"):
        route_plan.plan_route("route-bad", problem, options={"observer": "x.csv"}, **COMMON)
