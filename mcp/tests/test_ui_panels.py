"""The UI's weather, aircraft-limits, site-data and fix panels, on one real run: a B407 flown with a
direct_to fix through a 15 kt wind, on a coarse grid at KJPX."""

import pytest

from niceops_mcp import runs
from niceops_ui import panels

ARP = (40.959417, -72.251667)
FIX = (40.965, -72.26)


@pytest.fixture(scope="module")
def run():
    proc = {"start": {"lat": ARP[0] - 0.02, "lon": ARP[1] + 0.03, "alt_ft": 1500, "speed_kt": 90, "course_deg": 300},
            "segments": [{"type": "level", "duration_s": 10},
                         {"type": "direct_to", "lat": FIX[0], "lon": FIX[1], "alt_ft": 1000}]}
    track = runs.create_procedure("panel-fix", proc, vehicle="databases/B407.json", wind="15kt,270")
    assert track["exit_status"] == 0, track["output"]
    assert any("In a 15 kt wind from 270 deg" in line for line in track["output"])
    r = runs.run_analysis("panel-fix", database="databases/B407_fixed_load_factor.nod", vehicle="databases/B407.json",
                          tracks=[track["track"]], options={"humidity": 70, "grid": [-6000, 6000, -6000, 6000],
                                                            "gridstep": 1500, "origin": list(ARP), "wind": "15kt,270"})
    assert r["exit_status"] == 0
    return r["run_id"]


def test_weather_reads_the_runs_air_and_rebuilds_the_wind_profile(run):
    w = panels.weather(run, "east-hampton")
    assert w["wind"]["speed_kt"] == 15.0 and w["wind"]["from_deg"] == 270.0
    prof = w["profile"]
    k10 = prof["height_m"].index(10.0)
    assert prof["wind_kt"][k10] == pytest.approx(15.0, abs=0.05)  # the anemometer height carries the given wind
    assert prof["wind_kt"][-1] == prof["wind_kt"][prof["height_m"].index(200.0)]  # held above the surface layer
    assert w["surface"]["humidity_percent"] == 70
    assert "climatology" in (w["climatology"] or "").lower()


def test_limits_give_the_vehicle_envelope_and_flight_check(run):
    lim = panels.limits(run)
    assert lim["vehicle"]["power_off_rotor_limit_percent"] == 107.0
    assert lim["vehicle"]["vortex_ring_sink_fpm"][0] < lim["vehicle"]["vortex_ring_sink_fpm"][1]
    assert lim["database"]["spheres"] > 100 and lim["database"]["conditions"]
    winds = [c["wind"] for c in lim["flight_check"]["cases"]]
    assert winds[0] == "calm air" and any("15 kt wind from 270" in w for w in winds)


def test_fixes_report_how_close_the_track_passed(run):
    f = panels.fixes(run)["fixes"]
    assert len(f) == 1 and f[0]["type"] == "direct_to" and f[0]["alt"] == 1000.0
    assert f[0]["passed_m"] < 60.0  # the track's states are thinned for drawing, so not to the meter


def test_site_layers_and_population_density():
    lay = panels.layers("east-hampton")
    assert lay["population"] and "terrain" in (lay["ground"] or "").lower()
    pop = panels.population("east-hampton")
    dens = [f["properties"]["density_per_km2"] for f in pop["features"] if f["properties"]["density_per_km2"]]
    assert len(dens) > 100 and min(dens) > 0
