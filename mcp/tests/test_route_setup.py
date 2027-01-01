"""Route planning as a planner meets it: the community scored, places protected, one flight described and
mapped, and long work in the background."""

import asyncio
import csv
import fcntl
import json
import math
import os
import re
import signal
import subprocess
import sys
import time

import pytest

from niceops_mcp import config, jobs, route_plan, route_setup, runs

EH = "east-hampton"
TINY = {"evaluations": 24, "seeds": 1, "workers": 2, "finalists": 1, "polish": 0, "cluster_points": 40}


def test_the_whole_community_is_scored_unless_the_problem_says_otherwise():
    p, about, rows = route_plan.complete_problem({"limits": {}}, EH, None, "quick")
    assert len(rows) == 1060 and sum(r[3] for r in rows) == 43575 and "observers" not in p
    assert "43,575 people" in about["scored_on"] and p["search"]["seeds"] == 2
    # Points of the planner's own are used, and the result says what the search could not see.
    p, about, rows = route_plan.complete_problem({"observers": "x.csv", "search": {"seeds": 1}}, EH, None, "quick")
    assert rows is None and p["observers"] == "x.csv" and "cannot see" in about["note"] and p["search"]["seeds"] == 1
    with pytest.raises(runs.RunRequestError, match="whole community"):
        route_plan.complete_problem({}, None, None, None)


def test_protected_places_by_name_and_every_other_place_reported():
    p, about, _ = route_plan.complete_problem({"baseline": "b.json"}, EH,
                                              ["sag harbor", {"name": "Noyack", "max_increase_db": -2}], None)
    held = {q["name"]: q["max_increase_db"] for q in p["limits"]["protect"]}
    assert about["protected"] == ["Sag Harbor Village", "Sag Harbor Elementary School", "Noyack"]
    assert held["Sag Harbor Village"] == 1.0 and held["Noyack"] == -2
    others = [q["name"] for q in p["places"]]  # reported, not limited
    assert len(held) == 3 and len(others) == 9 and "Northwest County Park" in others and not set(others) & set(held)
    # A place asked for twice is held to the stricter, whichever came first; one of the planner's own by a site
    # place's name takes its place.
    for asked in (["Noyack", {"name": "noyack", "max_increase_db": -3}], [{"name": "Noyack", "max_increase_db": -3}, "Noyack"]):
        q = route_plan.complete_problem({"baseline": "b.json"}, EH, asked, None)[0]["limits"]["protect"]
        assert [e["max_increase_db"] for e in q] == [-3]
    p = route_plan.complete_problem({"baseline": "b.json"}, EH, [{"name": "NOYACK", "lat": 41.0, "lon": -72.3}], None)[0]
    assert len(p["places"]) == 11 and "Noyack" not in [q["name"] for q in p["places"]]
    for bad in ([{"name": "Noyack", "max_increase_db": None}], [{"name": "Noyack", "max_increase_db": "1"}], [7], "Noyack"):
        with pytest.raises(runs.RunRequestError, match="protect"):
            route_plan.complete_problem({"baseline": "b.json"}, EH, bad, None)
    with pytest.raises(runs.RunRequestError, match="no place named 'Montauk'"):
        route_plan.complete_problem({"baseline": "b.json"}, EH, ["Montauk"], None)
    with pytest.raises(runs.RunRequestError, match="against a baseline"):
        route_plan.complete_problem({}, EH, ["Noyack"], None)


def test_places_of_the_planners_own_are_told_apart():
    at = [{"lat": 40.97, "lon": -72.3}, {"lat": 40.98, "lon": -72.2}]
    p = route_plan.complete_problem({"baseline": "b.json", "places": [{"lat": 41.1, "lon": -72.1}]}, EH, at, None)[0]
    assert [q["name"] for q in p["limits"]["protect"]] == ["protected place 1", "protected place 2"]
    assert p["places"][0]["name"] == "place 1"
    with pytest.raises(runs.RunRequestError, match="two places are named 'home'"):
        route_plan.complete_problem({"baseline": "b.json"}, EH, [{"name": "home", **q} for q in at], None)
    for bad in ([{"name": "x"}], "x", [{"lat": "a", "lon": 1}]):
        with pytest.raises(runs.RunRequestError, match="problem.places"):
            route_plan.complete_problem({"places": bad}, EH, None, None)


def test_a_draft_says_in_words_what_it_will_search():
    c = route_setup.choices(EH)
    assert {r["id"] for r in c["routes"]} == {"november", "echo"} and "Noyack" in c["places"]
    d = route_setup.draft(EH, "november", "b407", ["Noyack"], {"max_path_angle_deg": 9})
    text = " ".join(d["summary"])
    assert "Bell 407" in text and "Noyack (at most 1 dB louder, or any" in text and "steeper than 9 degrees" in text
    p = d["plan_route"]["problem"]
    assert p["ranges"]["approach_angle_deg"] == [3, 9] and p["start"]["speed_kt"] == 130
    # Today's flight is flown at speeds the B407 has data for.
    base = json.loads(runs.resolve_input(p["baseline"]).read_text())
    assert base["start"]["speed_kt"] == 130 and max(s.get("to_speed_kt", 0) for s in base["segments"]) <= 130
    assert "no faster than 130 kt" in text and "under 50 dB SEL" in text
    with pytest.raises(runs.RunRequestError, match="unknown limit"):
        route_setup.draft(EH, "november", "b407", limits={"max_noise": 3})


def test_a_draft_names_every_limit_and_drops_the_floor_for_a_place_to_be_quieter():
    d = route_setup.draft(EH, "november", "s76", [{"name": "Noyack", "max_increase_db": -3}, "Wainscott"],
                          {"max_path_angle_deg": 16, "max_added_time_s": None, "min_time_to_ground_s": 0, "monotone": True,
                           "overspeed_margin": 0.1, "areas": [{"name": "the park", "polygon": [], "no_overflight": True}]})
    text = " ".join(d["summary"])
    held = {q["name"]: q for q in d["plan_route"]["protect"]}
    assert "ignore_below_db" not in held["Noyack"] and held["Wainscott"]["ignore_below_db"] == 50
    assert "Noyack (at least 3 dB quieter);" in text and "no faster than" not in text
    for said in ("steeper than 16", "banked no more than 20", "the park", "descend late", "may not climb", "is switched off", "extra 10 %"):
        assert said in text, said
    assert "longer than today" not in text and "max_added_time_s" not in d["plan_route"]["problem"]["limits"]
    assert d["plan_route"]["problem"]["ranges"]["approach_angle_deg"] == [3, 16]  # searched up to the limit it was raised to
    # A limit dropped is dropped from the search as well, and one niceops_route has no "none" for is refused.
    p = route_setup.draft(EH, "november", "s76", limits={"max_path_angle_deg": None, "min_time_to_ground_s": None})
    assert p["plan_route"]["problem"]["ranges"]["approach_angle_deg"] == [3, 28] and "is switched off" in " ".join(p["summary"])
    assert p["plan_route"]["problem"]["limits"]["min_time_to_ground_s"] == 0
    before = {f: f.stat().st_mtime_ns for f in config.RUNS.glob("procedures/*")}
    with pytest.raises(runs.RunRequestError, match="Montauk"):
        route_setup.draft(EH, "echo", "ec130", ["Montauk"])
    assert {f: f.stat().st_mtime_ns for f in config.RUNS.glob("procedures/*")} == before  # a refusal writes nothing
    for bad in ({"bank_deg": None}, {"bank_deg": 60}, {"max_path_angle_deg": 30}, {"max_added_time_s": -5}, {"max_path_angle_deg": "9"}, {"late_descent": 1}, {"overspeed_margin": -0.1}, {"bank_deg": True}):
        with pytest.raises(runs.RunRequestError, match="limit"):
            route_setup.draft(EH, "november", "s76", limits=bad)


def test_a_draft_searches_steep_only_with_the_operator_and_the_weather_its_depth_needs():
    assert route_setup.choices(EH)["defaults"]["weather"] == {"quick": "calm", "full": "summer"}
    quick, full = (route_setup.draft(EH, "november", "s76", depth=d) for d in ("quick", "full"))
    assert "weather" not in quick["plan_route"]["problem"] and len(full["plan_route"]["problem"]["weather"]["days"]) == 3
    assert "weather" not in route_setup.draft(EH, "november", "s76", depth="full", weather="calm")["plan_route"]["problem"]
    # niceops refuses an option given twice: what a day sets, the search's own options leave out.
    for day in full["plan_route"]["problem"]["weather"]["days"]:
        assert {"--temperature", "--humidity"} <= set(day["niceops"])
        assert not {f"--{k}" for k in full["plan_route"]["options"]} & set(day["niceops"])
    p = quick["plan_route"]["problem"]
    assert p["limits"]["max_path_angle_deg"] == 12 and p["ranges"]["lower_approach_angle_deg"] == [3, 12]
    assert "can be searched if the operator accepts them" in " ".join(quick["summary"])
    steep = " ".join(route_setup.draft(EH, "november", "s76", limits={"max_path_angle_deg": 14})["summary"])
    assert "the operator must accept first" in steep and "can be searched if" not in steep
    assert "operator" not in " ".join(route_setup.draft(EH, "november", "s76", limits={"max_path_angle_deg": 9})["summary"])


def test_a_flight_is_told_in_sink_rate_and_indicated_airspeed(tmp_path):
    """12 degrees at 80 kt along the path, then slowing: the numbers a pilot briefs, not the angle."""
    d = tmp_path / "route"
    d.mkdir()
    (tmp_path / "problem.json").write_text(json.dumps({"landing": {"alt_ft": 50}}))
    (tmp_path / "route_run.json").write_text(json.dumps({"request": {"options": {"temperature": 288.15}}}))
    def row(t, height, kt):
        v = kt * 6076.115 / 3600
        return [t, 41, -72, 50 + height, v * math.cos(math.radians(12)), 0, -v * math.sin(math.radians(12)), 90]
    for name, unit, k in (("ft.csv", "alt_ft", 1.0), ("m.csv", "alt_m", 0.3048)):
        rows = [row(0, 2500, 80), row(1, 1000, 80), row(2, 500, 60), row(3, 200, 30), row(4, 100, 20)]
        with (d / name).open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["time", "lat", "lon", unit, "vE", "vN", "vUp", "heading"])
            w.writerows([*r[:3], r[3] * k, r[4] * k, 0, r[6] * k, r[7]] for r in rows)
        p = route_plan.pilot_view(d / name, d)
        assert p["fastest_descent"]["sink_fpm"] == 1680
        at = {g["height_ft"]: g for g in p["at_heights"]}
        # The last moment at or above each height; in air of one temperature, as a run has it, true 80 kt reads
        # 78.5 at 1,050 ft and 76.4 at 2,550.
        assert at[1000]["kias"] == 78 and at[2000]["kias"] == 76 and at[500]["sink_fpm"] == 1260
        assert at[200]["kias"] is None and at[200]["ground_speed_kt"] == 29
    assert route_plan.pilot_view(d / "none.csv", d) is None
    # Over weather days the air is the first day's: 30 K warmer is thinner, and the same flight reads slower.
    (tmp_path / "route_run.json").write_text(json.dumps({"request": {"options": {}}}))
    (tmp_path / "problem.json").write_text(json.dumps({"landing": {"alt_ft": 50}, "weather": {"days": [
        {"niceops": ["--temperature", "318.15"]}]}}))
    assert route_plan.pilot_view(d / "ft.csv", d)["at_heights"][2]["kias"] == 75
    text = " ".join(route_setup.draft(EH, "november", "s76")["summary"])
    assert "12 degrees (about 1,700 ft/min at 80 kt)" in text and "14 degrees (about 1,950 ft/min at 80 kt)" in text


@pytest.mark.parametrize("route,aircraft", [(r, a) for r in ("november", "echo") for a in ("s76", "b407", "as350", "ec130")])
def test_todays_flight_ends_at_the_landing_site_within_the_limits(route, aircraft, tmp_path):
    """What every route is compared with is itself a flight to the site, for every aircraft offered."""
    a = route_setup.draft(EH, route, aircraft)["plan_route"]
    site = a["problem"]["landing"]
    track = tmp_path / "b.csv"
    out = subprocess.run([str(config.niceops_binary("niceops_procedure")), str(runs.resolve_input(a["problem"]["baseline"])),
                          "-o", str(track), "--vehicle", str(config.REPO / a["vehicle"]), "--flight_check", "--check_wind",
                          a["problem"]["check_winds"][0]], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode == 0 and "WARNING, reaches" not in out.stdout + out.stderr, out.stdout + out.stderr
    rows = list(csv.DictReader(track.open()))
    lat, lon = float(rows[-1]["lat"]), float(rows[-1]["lon"])
    miss = math.hypot((lat - site["lat"]) * 111132, (lon - site["lon"]) * 111320 * math.cos(math.radians(lat)))
    assert miss < 50, f"ends {miss:.0f} m from the site"


def _fake_report(tmp_path, monkeypatch, report, code, problem=None):
    build = tmp_path / "build"
    build.mkdir(exist_ok=True)
    script = build / "niceops_route"
    script.write_text(f"""#!{sys.executable}
import pathlib, sys
out = pathlib.Path(sys.argv[sys.argv.index("-o") + 1])
out.mkdir(parents=True)
(out / "history.csv").write_text("evaluation,seconds,restart,phase,key,feasible,objective,energy_mean_db,best_objective\\n")
(out / "report.json").write_text({json.dumps(json.dumps(report))})
print("WARNING: No route holds the limits")
sys.exit({code})
""")
    script.chmod(0o755)
    monkeypatch.setattr(config, "BUILD", build)
    return route_plan.plan_route("fake", problem or {}, "databases/B407_fixed_load_factor.nod", "databases/B407.json", scenario=EH)


def test_a_search_without_a_route_says_why(tmp_path, monkeypatch):
    place = {"name": "Noyack", "protected": True, "baseline_db": 60.0, "level_db": 63.04, "change_db": 3.04, "limit_db": 61.0}
    unheard = {"name": "Wainscott", "protected": False, "baseline_db": None, "level_db": None, "change_db": None}
    out = _fake_report(tmp_path, monkeypatch, {
        "finalists": [], "candidates": {"evaluated": 9, "rejected_by": {"noise at Noyack": 9}}, "search": {},
        "closest": {"procedure": "closest.json", "track": "closest.csv", "time_s": 200, "places": [place, unheard],
                    "margins": [{"name": "noise at Noyack", "margin": -2.04, "scale": 3}]}}, 1)
    assert out["exit_status"] == 1 and out["finalists"] == [] and "protected places" in out["outcome"]
    assert out["candidates"]["rejected_by"] == {"noise at Noyack": 9} and out["closest"]["breaks"] == ["noise at Noyack"]
    assert [q["route_db"] for q in out["closest"]["places"]] == [63.0, None] and out["output"]
    assert route_plan.load(out["run_id"])["outcome"] == out["outcome"]
    assert json.loads((config.RUNS / out["run_id"] / "route_run.json").read_text())["status"] == "no route"


def test_a_finalist_is_the_published_flight_throughout(tmp_path, monkeypatch):
    flight = lambda n: {"score": {"energy_mean_db": n}, "distance_nm": n, "time_s": n, "speed_changes": n, "power": n,  # noqa: E731
                        "source_coverage": n, "binding": [{"name": f"limit {n}"}], "design": n, "track": f"{n}.csv"}
    seeds = [{"seed": 1, "best_objective": 60}, {"seed": 2, "best_objective": None}]
    out = _fake_report(tmp_path, monkeypatch, {
        "baseline": {"track": "baseline.csv", "procedure": str(tmp_path / "b.json"), "margins": []},
        "search": {"seeds": seeds, "seeds_feasible": 1},
        "finalists": [{"rank": 1, "found_by": "search", "warnings": ["the searched route's"], "relaxations": [{"relax": "x"}],
                       **flight(1), "published": {"feasible": True, **flight(2)}}]}, 0)
    f = out["finalists"][0]
    assert all(f[k] == 2 for k in ("distance_nm", "time_s", "speed_changes", "power", "source_coverage", "design"))
    assert f["binding"] == ["limit 2"] and f["track"].endswith("/2.csv") and "warnings" not in f
    assert f["search_around_it"]["relaxations"] and out["baseline"]["track"].endswith("route/baseline.csv")
    assert out["confidence"].startswith("only 1 of 2") and out["outcome"] == "found 1 route that holds every limit"
    # Its own warnings come with it, from among those the report keeps with the searched route.
    said = "Route 1 as published: 5 of 9 states are outside the source database's range"
    out = _fake_report(tmp_path, monkeypatch, {
        "metric": {"kind": "above"}, "search": {"seeds": seeds, "seeds_feasible": 2, "seed_spread_db": 1234.0},
        "finalists": [{"rank": 1, "warnings": ["Route 1: 2 of 9 states", said], **flight(1),
                       "published": {"feasible": True, **flight(2)}}]}, 0, {"search": {"workers": 500}})
    assert out["finalists"][0]["warnings"] == [said]
    assert "1,234 of the points' weight" in out["confidence"] and " dB" not in out["confidence"]
    problem = json.loads((config.RUNS / out["run_id"] / "problem.json").read_text())
    assert problem["search"]["workers"] == config.MAX_THREADS


def test_a_missing_program_leaves_no_run_folder(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "BUILD", tmp_path)
    before = set(config.RUNS.iterdir()) if config.RUNS.exists() else set()
    with pytest.raises(FileNotFoundError, match="build NICEOPS first"):
        route_plan.plan_route("none", {}, "databases/B407_fixed_load_factor.nod", "databases/B407.json", scenario=EH)
    assert (set(config.RUNS.iterdir()) if config.RUNS.exists() else set()) == before


@pytest.mark.parametrize("route", ["november", "echo"])
def test_a_drafted_search_describes_and_maps_one_flight(route):
    args = route_setup.draft(EH, route, "s76", ["Noyack"])["plan_route"]
    args["problem"]["search"] = {**TINY, "evaluations": 96}
    job = jobs.start("plan_route", args["name"], args)
    s = jobs.wait(job, 600)  # a loaded machine takes a while to start one
    assert s["status"] == "finished", s
    out = s["result"]
    assert out["exit_status"] == 0 and out["finalists"], out
    f = out["finalists"][0]
    names = {q["name"]: q for q in f["places"]}
    assert len(names) == 12 and names["Noyack"]["limit_db"] is not None and names["Wainscott"]["limit_db"] is None
    assert names["Noyack"]["route_db"] <= names["Noyack"]["limit_db"] + 0.05
    assert f["community"]["total"] == 43575
    published = f["version"].startswith("published")
    assert f["track"].endswith("_published.csv") == published
    # The levels said to be the route's are its track's: run it, and read the place.
    run = runs.run_analysis("check", args["database"], [f["track"]], vehicle=args["vehicle"],
                            options={**args["options"], "grid": [-1000, 1000, -1000, 1000], "gridstep": 1000,
                                     "origin": [args["problem"]["landing"]["lat"], args["problem"]["landing"]["lon"]]}, places=EH)
    got = {q["name"]: q["sel_db"] for q in run["places"]["levels"]}
    assert got["Noyack"] == pytest.approx(names["Noyack"]["route_db"], abs=0.1)
    # The map draws the same flight.
    from niceops_ui import geo
    drawn = geo.route_search(out["run_id"])["finalists"][0]
    assert drawn["time_s"] == f["time_s"] and drawn["places"] == f["places"] and drawn["binding"] == f["binding"]
    assert runs.resolve_input(out["baseline"]["track"]).exists()
    assert out["baseline"]["pilot"]["at_heights"] and drawn["pilot"] == f["pilot"]
    assert f["pilot"]["fastest_descent"]["sink_fpm"] > 500


def test_a_job_outlives_its_caller_and_can_be_stopped():
    args = route_setup.draft(EH, "november", "s76", depth="full")["plan_route"]
    out = jobs.run("plan_route", "long", args, wait_s=0.2)
    assert out["status"] == "running" and "background" in out["note"]
    jobs._PROCESSES.pop(out["job_id"])  # as another server would find it
    until = time.time() + 180
    scored = re.compile("[1-9][0-9]* candidates")  # not the 0 it counts while the baseline is scored
    while time.time() < until and not scored.match(jobs.state(out["job_id"]).get("message", "")):
        time.sleep(0.2)
    s = jobs.state(out["job_id"])
    assert s["status"] == "running" and scored.match(s["message"]), s
    run_id = s["run_id"]  # while it runs, for its convergence
    assert route_plan.route_history(run_id)["status"] == "running"
    # A second search waits its turn rather than taking the machine too.
    second = jobs.start("plan_route", "second", args)
    until = time.time() + 180
    while time.time() < until and "waiting" not in jobs.state(second).get("message", ""):
        time.sleep(0.1)
    assert "waiting for another route search" in jobs.state(second)["message"]
    assert jobs.cancel(second)["status"] == "cancelled"
    assert jobs.cancel(out["job_id"])["status"] == "cancelled"
    assert route_plan.route_history(run_id)["status"] == "cancelled"
    left = subprocess.run(["pgrep", "-f", str(config.RUNS) + ".*problem.json"], capture_output=True, text=True).stdout
    assert not left.strip(), "niceops_route outlived its cancelled job"
    assert out["job_id"] in {j["job_id"] for j in jobs.jobs()}


def test_a_refusal_in_a_job_is_the_callers_refusal():
    # At once, though another search has the turn: here this process holds its lock.
    folder = config.RUNS / "jobs"
    folder.mkdir(parents=True, exist_ok=True)
    held = (folder / "exclusive.lock").open("w")
    fcntl.flock(held, fcntl.LOCK_EX)
    with pytest.raises(runs.RunRequestError, match="whole community"):
        jobs.run("plan_route", "bad", {"name": "bad", "problem": {}, "database": "databases/B407_fixed_load_factor.nod",
                                       "vehicle": "databases/B407.json"}, wait_s=180)
    held.close()
    with pytest.raises(runs.RunRequestError, match="No job"):
        jobs.state("../jobs")


@pytest.fixture(autouse=True)
def _no_job_left_running():
    """A test that fails while its search runs would keep every later one waiting for its turn."""
    before = set((config.RUNS / "jobs").glob("*/"))
    yield
    for d in set((config.RUNS / "jobs").glob("*/")) - before:
        if not (d / "result.json").exists() and (d / "job.json").exists() and jobs._read(d / "job.json").get("pid") != os.getpid():
            try:
                jobs.cancel(d.name)
            except runs.RunRequestError:
                pass  # just starting: it has no process on record


def _job(tmp_name, **job):
    d = config.RUNS / "jobs" / tmp_name
    d.mkdir(parents=True)
    jobs._write(d / "job.json", {"job_id": tmp_name, "function": "plan_route", "name": tmp_name, "created": time.time(), **job})
    return tmp_name


def test_a_job_is_not_dead_while_it_starts_nor_alive_once_it_has_ended():
    assert jobs.state(_job("starting"))["status"] == "running"
    assert jobs.state(_job("never-started", created=time.time() - 60))["status"] == "failed"
    # One that has ended but whose server has not asked stays listed as a process: it is not running, and stopping
    # it is no error.
    p = subprocess.Popen(["sleep", "30"], start_new_session=True)
    job = {"pid": p.pid, "pid_started": jobs._started(p.pid)}
    assert job["pid_started"] and jobs._alive(job)
    os.kill(p.pid, signal.SIGKILL)
    until = time.time() + 5
    while jobs._alive(job) and time.time() < until:
        time.sleep(0.05)
    assert not jobs._alive(job)
    jobs._signal(job, signal.SIGTERM)
    assert jobs.cancel(_job("ended", **job))["status"] == "failed"
    p.wait()


def test_a_job_runs_the_servers_code_with_the_servers_settings(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "BUILD", tmp_path / "elsewhere")
    monkeypatch.setattr(config, "EXTRA_ROOTS", [tmp_path])
    env = jobs._environment()
    assert float(env["NICEOPS_MCP_TIMEOUT"]) == config.JOB_TIMEOUT_S  # a job may take longer than a call
    assert env["NICEOPS_MCP_BUILD"] == str(tmp_path / "elsewhere") and env["NICEOPS_MCP_DATA_ROOTS"] == str(tmp_path)
    assert (jobs.CODE_DIR / "niceops_mcp" / "jobs.py").samefile(jobs.__file__)
    with pytest.raises(runs.RunRequestError, match="elsewhere"):  # the job looked where it was told
        jobs.run("run_analysis", "env", {"name": "env", "database": "databases/B407_fixed_load_factor.nod",
                                         "vehicle": "databases/B407.json", "tracks": ["tracks/S-76D/197421AC.csv"]}, wait_s=180)


def test_a_job_is_the_same_one_in_another_time_zone(monkeypatch):
    before = jobs._started(os.getpid())
    monkeypatch.setenv("TZ", "Asia/Tokyo")
    assert before and jobs._started(os.getpid()) == before


def test_nothing_outlives_a_runner_that_was_killed():
    # The runner leads the group and niceops is in it; both stand in here as shells.
    p = subprocess.Popen(["sh", "-c", "sleep 60 & echo $!; wait"], start_new_session=True, stdout=subprocess.PIPE, text=True)
    child = int(p.stdout.readline())
    name = _job("orphan", pid=p.pid, pid_started=jobs._started(p.pid))
    os.kill(p.pid, signal.SIGKILL)
    p.wait()
    assert jobs._started(child) and jobs.state(name)["status"] == "failed"
    until = time.time() + 10
    while jobs._started(child) and time.time() < until:
        time.sleep(0.05)
    assert not jobs._started(child)


def test_a_running_job_stays_listed_and_a_refused_run_says_so():
    first = _job("first", pid=os.getpid(), pid_started=jobs._started(os.getpid()), created=1.0)
    done = {"status": "finished", "ended": 3.0, "result": {"run_id": "r", "status": "refused", "exit_status": 2, "errors": ["no humidity"]}}
    for i in range(4):
        jobs._write(config.RUNS / "jobs" / _job(f"later-{i}", function="run_analysis", created=time.time() + i) / "result.json", done)
    listed = {j["job_id"]: j for j in jobs.jobs(limit=2)}
    assert listed[first]["status"] == "running" and listed["later-3"]["outcome"] == "refused: no humidity"
    assert "later-0" not in listed
    jobs._write(config.RUNS / "jobs" / first / "result.json", {"status": "cancelled", "ended": 2.0})


def test_a_first_run_among_buildings_goes_to_the_background(monkeypatch):
    from niceops_mcp import server
    monkeypatch.setattr(jobs, "run", lambda function, name, kwargs, wait_s, progress=None: {"job": function})
    monkeypatch.setattr(runs, "run_analysis", lambda **kw: {"estimate": runs.estimate_run_time(
        {"grid": [0, 1000, 0, 1000], "gridstep": 100, "buildings": "x", "trajectoryfile": [str(config.REPO / "tracks/S-76D/197421AC.csv")]}, 2)})
    out = asyncio.run(server.run_analysis(name="n", database="d", options={"buildings": "x"}))
    assert out == {"job": "run_analysis"}


def test_an_evaluation_session_leaves_no_job_behind(tmp_path):
    sys.path.insert(0, str(config.MCP_DIR / "evals"))
    import run_evals
    d = tmp_path / "jobs" / "left"
    d.mkdir(parents=True)
    p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)", str(d)], start_new_session=True)
    (d / "job.json").write_text(json.dumps({"pid": p.pid}))
    other = tmp_path / "jobs" / "another-program"  # whose process number has passed on
    other.mkdir()
    (other / "job.json").write_text(json.dumps({"pid": os.getpid()}))
    assert run_evals.stop_jobs(tmp_path) == 1 and p.wait(10) == -signal.SIGTERM


def test_other_jobs_take_turns(tmp_path):
    (tmp_path / "jobs" / "a").mkdir(parents=True)
    said = []
    held = [jobs._turn(tmp_path / "jobs" / "a", "run_analysis", lambda f, m: said.append(m)) for _ in range(jobs.OTHERS)]
    assert not said

    def release(_, message):
        said.append(message)
        held.pop().close()
    jobs._turn(tmp_path / "jobs" / "a", "sensitivity", release).close()
    assert said == ["waiting for other runs to end"]


def test_the_tools_offer_the_draft_and_the_jobs():
    from niceops_ui.bridge import NiceopsBridge

    async def go():
        async with NiceopsBridge(knowledge="tools", runs_dir=str(config.RUNS)) as b:
            assert {"draft_route_search", "job_status", "cancel_job"} <= {t.name for t in b.tools}
            offered = (await b.call("draft_route_search", {"scenario": EH})).data()
            refused = await b.call("draft_route_search", {"scenario": "downtown-manhattan-heliport"})
            return offered, refused, (await b.call("job_status", {})).data()

    offered, refused, listed = asyncio.run(go())
    assert offered["routes"] and refused.is_error and "east-hampton" in refused.text and "jobs" in listed
