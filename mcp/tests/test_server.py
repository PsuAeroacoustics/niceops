"""The MCP layer against NICEOPS itself: the demo case through the server equals the golden, refusals
come back verbatim, inputs are confined, and comparisons refuse runs in different frames."""

import shutil
import subprocess

import numpy as np
import pytest

from niceops_mcp import config, knowledge, results, runs

DEMO = dict(database="databases/S-76D_load_factors.nod", tracks=["tracks/S-76D/197421AC.csv"],
            vehicle="databases/S-76D.json", options={"spectral": False, "ground_effect": False})


def test_demo_case_equals_golden():
    rec = runs.run_analysis("demo", **DEMO)
    assert rec["exit_status"] == 0
    sel = config.REPO / rec["outputs"]["sel"]
    # The golden flies the database's own vehicle; the server needs a file, which rounds it (0.004 dB).
    out = subprocess.run([str(config.BUILD / "golden_compare"), str(config.REPO / "golden/197421_LAE.csv"), str(sel), "0.01"],
                         capture_output=True, text=True)
    assert out.returncode == 0, out.stdout + out.stderr
    assert rec["physics"] and rec["physics"][0].startswith("Physics: broadband")
    assert (config.RUNS / rec["run_id"] / "manifest.json").exists()


def test_refusal_is_returned_verbatim():
    rec = runs.run_analysis("no-humidity", database="databases/B407_fixed_load_factor.nod",
                            tracks=["tracks/S-76D/197421AC.csv"], vehicle="databases/B407.json")
    assert rec["exit_status"] == 1
    assert any("Relative humidity is not set" in e for e in rec["errors"])


def test_demo_defaults_are_not_reachable():
    with pytest.raises(runs.RunRequestError, match="demo track"):
        runs.run_analysis("x", database="databases/B407_fixed_load_factor.nod")
    with pytest.raises(runs.RunRequestError, match="Give the database"):
        runs.run_analysis("x", database=None, tracks=["tracks/S-76D/197421AC.csv"])


def test_inputs_are_confined():
    with pytest.raises(runs.RunRequestError, match="outside the directories"):
        runs.run_analysis("x", database="/etc/hosts", tracks=["tracks/S-76D/197421AC.csv"],
                          vehicle="databases/S-76D.json")
    with pytest.raises(runs.RunRequestError, match="set by the server"):
        runs.run_analysis("x", **{**DEMO, "options": {"o": "/tmp/elsewhere.csv"}})


def _procedure(lat):
    return {"start": {"lat": lat, "lon": -77.85, "alt_ft": 1000, "speed_kt": 100, "course_deg": 0},
            "segments": [{"type": "level", "duration_s": 20}]}


def test_procedure_and_frame_checks():
    a = runs.create_procedure("p-a", _procedure(40.8), check_database="databases/B407_fixed_load_factor.nod",
                              vehicle="databases/B407.json")
    b = runs.create_procedure("p-b", _procedure(40.79))
    assert a["exit_status"] == 0 and "track" in a
    assert any("Envelope of" in line for line in a["output"])
    common = dict(database="databases/B407_fixed_load_factor.nod", vehicle="databases/B407.json",
                  options={"humidity": 70, "gridstep": 400})
    ra = runs.run_analysis("a", tracks=[a["track"]], **common)
    rb = runs.run_analysis("b", tracks=[b["track"]], **common)
    assert ra["exit_status"] == 0 and rb["exit_status"] == 0
    with pytest.raises(runs.RunRequestError, match="different frames"):
        results.compare_runs(ra["run_id"], rb["run_id"])
    same = dict(common, options={**common["options"], "origin": [40.8, -77.85]})
    ra2 = runs.run_analysis("a2", tracks=[a["track"]], **same)
    rb2 = runs.run_analysis("b2", tracks=[b["track"]], **same)
    cmp = results.compare_runs(ra2["run_id"], rb2["run_id"], points=[{"name": "origin", "lat": 40.8, "lon": -77.85}])
    sel = cmp["metrics"]["sel"]
    assert sel["observers_in_region"] > 0
    assert sel["points"][0]["change_db"] is not None


def test_points_interpolate_in_energy():
    lv = results.Levels("grid", "m", np.array([0.0, 1.0]), np.array([0.0, 1.0]), np.array([[60.0, 70.0], [60.0, 70.0]]),
                        config.REPO)
    v, _ = results.value_at(lv, 0.5, 0.5)
    assert v == pytest.approx(10 * np.log10((1e6 + 1e7) / 2))


def test_knowledge_tiers():
    docs = knowledge.available()
    assert ("MANUAL" in docs) == (config.TIER >= 1)
    if config.TIER >= 1:
        sec = knowledge.read_knowledge("MANUAL", "Errors and refusals")
        assert "Refused" in sec["text"]


# Fixes from evaluation batch 1: each guards a failure an agent made because the server hid or
# misstated something NICEOPS knew.

def test_headerless_observer_file_is_flagged():
    rec = runs.run_analysis("coyle", database="databases/S-76D_fixed_load_factor.nod", tracks=["tracks/S-76D/197421AC.csv"],
                            vehicle="databases/S-76D.json", observers="arrays/coyle_approach.csv", options={"humidity": 70})
    assert rec["observers"]["evaluated"] == 32
    assert "not evaluated" in rec["observers"]["warning"]
    assert any("measured spheres" in w for w in rec["source_envelope"])


def test_rejected_command_line_is_explained():
    rec = runs.run_analysis("bad", **{**DEMO, "options": {**DEMO["options"], "contour_levels": [65, 60]}})
    assert rec["exit_status"] >= 100
    assert "rejected" in rec["status"]
    assert any("not expected" in e for e in rec["errors"])


def test_unrecorded_origin_is_unknown_not_zero():
    # Every shipped database records its origins; this older one does not.
    config.RUNS.mkdir(parents=True, exist_ok=True)
    old = config.RUNS / "legacy_S-76D.nod"
    shutil.copyfile(config.REPO / "tests/data/legacy_S-76D.nod", old)
    rec = runs.run_analysis("prov", database=str(old), tracks=["tracks/S-76D/197421AC.csv"],
                            vehicle="databases/S-76D.json", options={"humidity": 70, "gridstep": 4000}, outputs=["provenance"])
    shares = results.get_results(rec["run_id"], ["provenance"])["provenance"]["energy_weighted_shares"]
    assert str(shares["share_synthesized_hover"]).startswith("unknown")


def test_vehicle_is_required():
    # Without -v niceops would fly the demo's S-76D.json against any database (found by held-out case B2-11).
    with pytest.raises(runs.RunRequestError, match="Give a vehicle file"):
        runs.run_analysis("x", database="databases/EC130_fixed_load_factor.nod", tracks=["tracks/S-76D/197421AC.csv"])
    out = runs.write_input_file("vehicle", "test_vehicle", '{"Main Rotor": {"radius": "5.345"}}')
    assert out["path"].endswith(".json")


# From the first planner session: places by name beside the grid, LAmax's time step, flight conditions.

def test_places_run_beside_the_grid_in_niceops_frame():
    from niceops_mcp import frame
    proc = runs.create_procedure("places-proc", _procedure(40.8))
    assert proc["track_summary"]["flight_conditions"]["max_sink_rate_fpm"] == 0
    places = [{"name": "north", "lat": 40.81, "lon": -77.85}, {"name": "east", "lat": 40.805, "lon": -77.84}]
    rec = runs.run_analysis("places", database="databases/B407_fixed_load_factor.nod", tracks=[proc["track"]],
                            vehicle="databases/B407.json", options={"humidity": 70, "gridstep": 400, "origin": [40.8, -77.85]},
                            outputs=["lamax"], places=places)
    assert rec["exit_status"] == 0
    assert any("--step 0.0625" in n for n in rec["server_notes"])
    levels = rec["places"]["levels"]
    assert [q["name"] for q in levels] == ["north", "east"] and all(q["sel_db"] and q["lamax_db"] for q in levels)
    # the server's projection is niceops's: its --latlon companion inverts the places' x/y to their lat/lon
    comp = (config.RUNS / rec["run_id"] / "places" / "sel_latlon.csv").read_text().splitlines()[1:]
    for q, line in zip(places, comp):
        lat, lon = (float(v) for v in line.split(",")[:2])
        assert lat == pytest.approx(q["lat"], abs=1e-7) and lon == pytest.approx(q["lon"], abs=1e-7)
    x, y = frame.to_local(40.81, -77.85, (40.8, -77.85))
    assert x == pytest.approx(0, abs=1e-6) and y == pytest.approx(3640, rel=0.01)
    with pytest.raises(runs.RunRequestError, match="not both"):
        runs.run_analysis("x", database="databases/B407_fixed_load_factor.nod", tracks=[proc["track"]],
                          vehicle="databases/B407.json", observers="arrays/coyle_approach.csv", places=places)


def test_flight_check_refuses_the_vortex_ring_state():
    import json
    steep = json.loads((runs.config.REPO / "tests/data/procedure_vortex_ring.json").read_text())
    r = runs.create_procedure("vrs", steep, vehicle="databases/B407.json")
    assert r["exit_status"] != 0 and r.get("refused") and "track" not in r
    assert any("vortex ring state" in line for line in r["output"])
    ok = runs.create_procedure("level", _procedure(40.8), vehicle="databases/B407.json")
    assert ok["exit_status"] == 0 and any(line.startswith("Flight check in calm air") for line in ok["output"])
    off = runs.create_procedure("vrs-off", steep, vehicle="databases/B407.json", flight_check=False)
    assert off["exit_status"] == 0 and "track" in off
    with pytest.raises(runs.RunRequestError, match="needs a vehicle"):
        runs.create_procedure("x", steep, flight_check=True)
