"""What the server confines and keeps: no request writes or reads outside its folders whatever the
spelling of an option, the files earlier runs refer to are never replaced, a route search's history
can be read while it grows, and the levels at places come back for several tracks or say why not."""

import json
import stat
import sys
import threading

import pytest

from niceops_mcp import config, frame, options, plots, population, results, route_plan, runs, sensitivity

COMMON = dict(database="databases/B407_fixed_load_factor.nod", vehicle="databases/B407.json")
ARP = (40.8, -77.85)


def _procedure(lat=ARP[0], alt=1000):
    return {"start": {"lat": lat, "lon": ARP[1], "alt_ft": alt, "speed_kt": 100, "course_deg": 0},
            "segments": [{"type": "level", "duration_s": 10}]}


# --- options --------------------------------------------------------------------------------------

def test_options_with_a_negated_form_are_listed():
    e = options.list_options(names=["ground_effect"])["options"][0]
    assert e["negation"] == ["no-ground_effect"] and e["type"] == ""
    assert options.find("qsam")["type"] == "" and options.find("qsam")["aliases"] == ["-q"]
    assert options.find("no-spectral")["name"] == "spectral" and options.find("Spectral") is None


# Text options that name neither a file to read nor one to write.
NOT_FILES = {"loglevel", "contour_metric", "units", "lamax_weighting", "blend", "load_factor_correction", "wind", "stability",
             "refraction", "shadow_model", "cramped_ground", "nose", "speed_reference", "condition_density", "rotor_azimuth",
             "sync_group", "tone_coherence", "tone_near_field", "tone_blend", "tone_interpolation", "tone_ground",
             "impedance_model", "turbulence_model", "plate_mic_azimuth", "relief_scattering", "ray_coherence",
             "terrain_screening"}


def test_every_text_option_is_known_as_an_input_an_output_or_neither():
    """A new niceops option that names a file must be put in PATH_OPTIONS or _SERVER_OWNED."""
    text = {e["name"] for e in options._parse() if e["type"].startswith("TEXT")}
    assert text - runs.PATH_OPTIONS - runs._SERVER_OWNED == NOT_FILES


@pytest.mark.parametrize("given", [
    {"contour_file={p}": "x"}, {"--contour_file={p}": True},   # the value inside the key
    {"spectral": "-o{p}"}, {"humidity": [70, "-o", "{p}"]}, {"humidity": [70, "--contour_file={p}"]},
    {"nose": "-m{p}"}, {"humidity": "-inf"},                   # -i nf: a history prefix
    {"o": "{p}"}, {"-m": "{p}"}, {" --config ": "{p}"},
    {"humidity": True}, {"humidity": []},                      # would take the next option as its value
])
def test_run_analysis_refuses_an_option_smuggled_in(given, tmp_path):
    p = str(tmp_path / "out")
    fill = lambda v: [fill(x) for x in v] if isinstance(v, list) else v.format(p=p) if isinstance(v, str) else v  # noqa: E731
    with pytest.raises(runs.RunRequestError):
        runs.run_analysis("smuggle", tracks=["tracks/S-76D/197421AC.csv"], estimate_only=True,
                          options={fill(k): fill(v) for k, v in given.items()}, **COMMON)
    assert not list(tmp_path.iterdir())


def test_run_analysis_resolves_every_path_in_a_list():
    with pytest.raises(runs.RunRequestError, match="outside the directories"):
        runs.run_analysis("x", tracks=["tracks/S-76D/197421AC.csv"], options={"facade_relief": ("/etc/hosts",)}, **COMMON)
    assert runs._argv_for("grid", [-10, -2.5, "-3", 1e-7]) == ["--grid", "-10", "-2.5", "-3", "1e-07"]


def test_check_options_cannot_set_the_procedures_output(tmp_path):
    for given in ({"output": str(tmp_path / "t.csv")}, {"o": str(tmp_path / "t.csv")}, {"track": "/etc/hosts"},
                  {"max_load_factor": f"-o{tmp_path}/t.csv"}, {"nonesuch": 1}):
        with pytest.raises(runs.RunRequestError):
            runs.create_procedure("sneak", _procedure(), check_database=COMMON["database"], vehicle=COMMON["vehicle"],
                                  check_options=given)
    assert not list(tmp_path.iterdir())
    ok = runs.create_procedure("checked", _procedure(), check_database=COMMON["database"], vehicle=COMMON["vehicle"],
                               check_options={"max_load_factor": 1.5, "qsam": False})
    assert ok["exit_status"] == 0, ok


def test_operations_file_may_not_name_an_output_or_a_file_outside(tmp_path):
    out = tmp_path / "stolen.csv"
    text = f"track,Output (csv)\ntracks/S-76D/197421AC.csv,{out}\n"
    with pytest.raises(runs.RunRequestError, match="output"):
        runs.write_input_file("operations", "ops-out", text)
    # Written as another kind of file, it is checked where it is used.
    disguised = runs.write_input_file("track", "ops-out", text)["path"]
    with pytest.raises(runs.RunRequestError, match="output"):
        runs.run_analysis("x", None, operations=disguised)
    outside = runs.write_input_file("track", "ops-outside", "track\n/etc/hosts\n")["path"]
    with pytest.raises(runs.RunRequestError, match="outside the directories"):
        runs.run_analysis("x", None, operations=outside)
    assert not out.exists()


def test_run_ids_and_scenario_names_stay_in_their_folders(tmp_path):
    (tmp_path / "run.json").write_text("{}")
    (tmp_path / "places.json").write_text('{"places": [{"name": "a", "lat": 1, "lon": 2}]}')
    for bad in (str(tmp_path), "../x", "..", ""):
        for read in (runs.load_run, runs.run_progress, route_plan.route_history):
            with pytest.raises(runs.RunRequestError, match="not a run id"):
                read(bad)
    with pytest.raises(runs.RunRequestError, match="outside the directories"):
        runs._resolve_places(str(tmp_path))


# --- plan_route -----------------------------------------------------------------------------------

FAKE_ROUTE = """#!{python}
import json, pathlib, sys, time
out = pathlib.Path(sys.argv[sys.argv.index("-o") + 1])
out.mkdir(parents=True)
(out / "argv.json").write_text(json.dumps(sys.argv[1:]))
mode = json.loads(pathlib.Path(sys.argv[1]).read_text())["mode"]
if mode == "none":
    time.sleep(60)
with (out / "history.csv").open("w") as h:
    h.write("evaluation,seconds,restart,phase,key,feasible,objective,energy_mean_db,best_objective\\n")
    for i in range(1, 11):
        h.write(f"{{i}},{{i / 2}},1,search,60,1,60,60,{{70 - i}}\\n")
    if mode == "cut":
        h.write("11,5.5,1,sea")
        h.flush()
        time.sleep(60)
(out / "report.json").write_text(json.dumps({{"finalists": []}}))
"""


@pytest.fixture
def fake_route(tmp_path, monkeypatch):
    build = tmp_path / "build"
    build.mkdir()
    for name in ("niceops", "niceops_procedure"):
        (build / name).symlink_to(config.BUILD / name)
    script = build / "niceops_route"
    script.write_text(FAKE_ROUTE.format(python=sys.executable))
    script.chmod(script.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setattr(config, "BUILD", build)
    return tmp_path


def _points():
    return runs.write_input_file("observers", "route-points", "name,lat,lon,weight\na,40.8,-77.85,1\n")["path"]


def _plan(problem=None, **kw):
    return route_plan.plan_route("fake/../../route", {"mode": "done", "observers": _points(), **(problem or {})}, **{**COMMON, **kw})


def _route_argv(out):
    return json.loads((config.RUNS / out["run_id"] / "route" / "argv.json").read_text())


BAD_ARGUMENTS = [["--contour_file", "{p}"], ["--contour_file={p}"], ["-m", "{p}"], ["-m{p}"], ["-qm{p}"], ["-q", "-S{p}"],
                 ["--state", "{p}"], ["--dnlfile={p}"], ["-l{p}"], ["--config", "{p}"], ["--config={p}"],
                 ["--write_atmosphere", "{p}"], ["--humidity", "70", "-o", "{p}"], ["--export_sphere", "{p}"],
                 ["-j", "64"], ["--threads=64"], ["-t", "x.csv"], ["-d", "x.nod"], ["--origin", "1", "2"],
                 ["--Contour_File", "{p}"], ["--contour-file", "{p}"], ["--nonesuch"], ["stray"], ["--"], ["-"], ["--wind"],
                 ["--tunneling", "x"], ["--tunneling=false"], ["--spectral=-o{p}"], ["--wind=-o{p}"], [70],
                 ["--atmosphere", "/etc/hosts"], ["--atmosphere=/etc/hosts"], ["--facade_relief", "/etc/hosts"],
                 ["--buildings", "/etc/hosts"], ["--roofs", "/etc/hosts"], ["--rotor_history", "/etc/hosts"]]


@pytest.mark.parametrize("args", BAD_ARGUMENTS, ids=lambda a: " ".join(map(str, a)))
def test_weather_day_arguments_are_confined(fake_route, args):
    _points()
    before = set(config.RUNS.iterdir())
    p = str(fake_route / "out")
    day = [a.format(p=p) if isinstance(a, str) else a for a in args]
    with pytest.raises(runs.RunRequestError, match="weather day 2"):
        _plan({"weather": {"days": [{"name": "calm", "niceops": ["--humidity", "70"]}, {"name": "bad", "niceops": day}]}})
    assert set(config.RUNS.iterdir()) == before  # refused before a run folder is made


@pytest.mark.parametrize("given", [
    {name: "/tmp/niceops-mcp-test-out"} for name in ("contour_file", "metricfile", "state", "dnlfile", "logfile", "config", "m",
                                                     "--raster_file", "nonesuch", "contour_file=/tmp/x")
] + [{"buildings": "/etc/hosts"}, {"facade_relief": ["/etc/hosts"]}, {"atmosphere": ["/etc/hosts"]},
     {"spectral": "-o/tmp/x"}, {"humidity": [70, "-o", "/tmp/x"]}, {"humidity": True}], ids=str)
def test_plan_route_options_are_confined(fake_route, given):
    with pytest.raises(runs.RunRequestError):
        _plan(options=given)


def test_plan_route_passes_what_it_checked(fake_route):
    points = _points()
    atmosphere = sorted((config.REPO / "atmospheres").glob("*.csv"))[0]
    rel = str(atmosphere.relative_to(config.REPO))
    out = _plan({"observers": points, "weather": {"days": [
        {"name": "a", "niceops": [f"--atmosphere={rel}", "-q", "-s0.5", "--ground_effect=false"]},
        {"name": "b", "niceops": ["--wind", "6kt,207", "--ground_elevation", "-5"]}]}},
        options={"humidity": 70, "spectral": True, "no-qsam": True, "terrain_offset": -2.5})
    assert out["exit_status"] == 0, out
    argv = _route_argv(out)
    assert argv[argv.index("--") + 1:][-6:] == ["--humidity", "70", "--spectral", "--no-qsam", "--terrain_offset", "-2.5"]
    problem = json.loads(open(argv[0]).read())
    assert problem["observers"] == str(runs.resolve_input(points))
    assert problem["weather"]["days"][0]["niceops"] == ["--atmosphere", str(atmosphere.resolve()), "--qsam", "--step", "0.5",
                                                        "--no-ground_effect"]
    assert problem["weather"]["days"][1]["niceops"] == ["--wind", "6kt,207", "--ground_elevation", "-5"]
    assert (config.RUNS / out["run_id"]).parent == config.RUNS and "/" not in out["run_id"]  # the name cannot leave it


@pytest.mark.parametrize("problem", [{"observers": "/etc/hosts"}, {"observers": ["/etc/hosts"]}, {"baseline": {"path": "/etc/hosts"}},
                                     {"baseline": "/etc/hosts"}, {"weather": {"days": [{"niceops": "--contour_file /tmp/x"}]}}],
                         ids=str)
def test_plan_route_problem_files_are_confined(fake_route, problem):
    with pytest.raises(runs.RunRequestError):
        _plan(problem)


def test_route_progress_and_history_of_a_search_cut_short(fake_route, monkeypatch):
    monkeypatch.setattr(config, "TIMEOUT_S", 50.0)
    seen = []

    def progress(fraction, message):
        seen.append((fraction, message))
        if message.startswith("10 "):
            config.TIMEOUT_S = 0.0  # stop it here, however slowly it started
    out = route_plan.plan_route("cut", {"mode": "cut", "observers": _points(), "search": {"evaluations": 20, "polish": 0, "sensitivity": 0}}, progress=progress, **COMMON)
    assert out["exit_status"] is None and "timeout" in out["error"] and out["candidates_scored"] == 10
    assert (0.5, "10 candidates scored (search)") in [(f, m.split(";")[0]) for f, m in seen]  # the cut row is not counted
    h = route_plan.route_history(out["run_id"])
    assert [r["evaluation"] for r in h["rows"]] == list(range(1, 11)) and h["status"] == "timed out"
    assert h["rows"][-1]["best_objective"] == "60"


def test_route_history_says_why_there_is_none(fake_route, monkeypatch):
    with pytest.raises(runs.RunRequestError, match="No route search 'nonesuch'"):
        route_plan.route_history("nonesuch")
    monkeypatch.setattr(config, "TIMEOUT_S", 0.0)
    out = route_plan.plan_route("none", {"mode": "none", "observers": _points()}, **COMMON)
    with pytest.raises(runs.RunRequestError, match="timed out.*scored no candidate"):
        route_plan.route_history(out["run_id"])


def test_route_budget_counts_seeds_and_polishes():
    assert route_plan._budget({"search": {"evaluations": 100, "seeds": 3, "finalists": 2, "polish": 50}}) == 500
    assert route_plan._budget({}) == 3 * 40 * 16 + 4 * 100 + 100
    s = {"evaluations": 24, "finalists": 1, "polish": 10, "sensitivity": 30}
    assert route_plan._budget({"search": s}) == 64
    assert route_plan._budget({"search": {**s, "pareto_added_time_s": [60, 120]}}) == 64 + 2 * 60
    assert route_plan._budget({"search": "x"}) is None


# --- files runs refer to --------------------------------------------------------------------------

def test_a_procedure_name_used_again_keeps_the_first_ones_files():
    a = runs.create_procedure("reused", _procedure(40.8))
    kept = {k: runs.resolve_input(a[k]).read_bytes() for k in ("track", "procedure_file")}
    b = runs.create_procedure("reused", _procedure(40.7))
    assert b["track"] != a["track"] and "was taken" in b["note"]
    assert {k: runs.resolve_input(a[k]).read_bytes() for k in kept} == kept
    assert json.loads(runs.resolve_input(b["procedure_file"]).read_text())["start"]["lat"] == 40.7
    # The UI finds a track's procedure beside it, and the output names the files where they are.
    assert runs.resolve_input(b["track"]).with_suffix(".json") == runs.resolve_input(b["procedure_file"])
    assert any(str(runs.resolve_input(b["track"])) in line for line in b["output"])
    assert runs.create_procedure("reused", _procedure(40.8))["track"] == a["track"]  # the same flight, the same files


def test_a_refused_procedure_writes_nothing():
    a = runs.create_procedure("refused-edit", _procedure())
    before = {p: p.read_bytes() for p in (config.RUNS / "procedures").iterdir()}
    bad = _procedure()
    bad["segments"].append({"type": "descent", "angle_deg": 6, "until_alt_ft": -5000})
    for kw in ({}, {"end_at": {"lat": 40.8, "lon": -77.85}}):
        r = runs.create_procedure("refused-edit", bad, **kw)
        assert r["exit_status"] != 0 and "track" not in r and "procedure_file" not in r
        assert not any(".procedure-" in line for line in r["output"])
    with pytest.raises(runs.RunRequestError):
        runs.create_procedure("refused-edit", _procedure(41), flight_check=True)
    assert {p: p.read_bytes() for p in (config.RUNS / "procedures").iterdir()} == before
    assert runs.resolve_input(a["track"]).exists() and not list(config.RUNS.glob(".procedure-*"))


def _at_once(n, fn):
    out, gate = [None] * n, threading.Barrier(n)

    def go(i):
        gate.wait()
        out[i] = fn(i)
    pool = [threading.Thread(target=go, args=(i,)) for i in range(n)]
    [t.start() for t in pool]
    [t.join() for t in pool]
    return out


def test_procedures_and_runs_made_at_once_do_not_share_files():
    made = _at_once(4, lambda i: runs.create_procedure("at-once", _procedure(40 + i / 10)))
    assert len({m["track"] for m in made}) == 4
    for i, m in enumerate(made):
        assert json.loads(runs.resolve_input(m["procedure_file"]).read_text())["start"]["lat"] == 40 + i / 10
        assert runs._first_position(runs.resolve_input(m["track"]))[0] == pytest.approx(40 + i / 10, abs=1e-6)
    ids = _at_once(16, lambda i: runs._new_run_dir("at-once")[0])
    assert len(set(ids)) == 16


def test_an_input_file_name_used_again_keeps_the_first_file():
    a = runs.write_input_file("population", "again", "name,lat,lon,population\na,41,-72,10\n")["path"]
    b = runs.write_input_file("population", "again", "name,lat,lon,population\na,41,-72,20\n")
    with pytest.raises(runs.RunRequestError, match="was not written"):
        runs.write_input_file("population", "again", "name,lat,lon\na,41,-72\n")
    assert b["path"] != a and any("was taken" in n for n in b["notes"])
    assert runs.resolve_input(a).read_text().endswith(",10\n") and runs.resolve_input(b["path"]).read_text().endswith(",20\n")


# --- places with several tracks -------------------------------------------------------------------

PLACES = [{"name": "north", "lat": 40.81, "lon": -77.85}, {"name": "east", "lat": 40.805, "lon": -77.84}]
GRID = {"humidity": 70, "grid": [-4000, 4000, -4000, 4000], "gridstep": 2000, "origin": list(ARP)}


@pytest.fixture(scope="module")
def tracks():
    return [runs.create_procedure(n, _procedure(alt=a))["track"] for n, a in (("place-low", 500), ("place-high", 2000))]


def test_places_with_several_tracks_give_levels_per_track(tracks):
    both = runs.run_analysis("two", tracks=tracks, options=GRID, places=PLACES, outputs=["csel", "lamax", "epnl"], **COMMON)
    assert both["exit_status"] == 0, both["errors"]
    assert "error" not in both["places"]
    for name, track in zip(("place-low", "place-high"), tracks):
        alone = runs.run_analysis("one", tracks=[track], options=GRID, places=PLACES, **COMMON)
        assert "error" not in alone["places"]
        for q, one in zip(both["places"]["levels"], alone["places"]["levels"]):
            assert set(q["by_track"]) == {"place-low", "place-high"} and "sel_db" not in q and q["lamax_db"]
            assert q["by_track"][name]["sel_db"] == pytest.approx(one["sel_db"], abs=0.15)  # LAmax sets a finer --step
            assert q["by_track"][name]["csel_db"]
            assert set(one) == {"name", "lat", "lon", "sel_db"}  # one track: the plain shape
    assert any(abs(q["by_track"]["place-low"]["sel_db"] - q["by_track"]["place-high"]["sel_db"]) > 1 for q in both["places"]["levels"])
    # The places pass writes its EPNL beside its own levels, not over the grid's.
    folder = config.RUNS / both["run_id"]
    assert len((folder / "place-low_EPNL.csv").read_text().splitlines()) > len(PLACES) + 1
    assert len((folder / "places" / "place-low_EPNL.csv").read_text().splitlines()) == len(PLACES) + 1
    listed = next(r for r in runs.list_runs() if r["run_id"] == both["run_id"])
    assert listed["has_places"] and listed["has_grid"]  # the page maps it
    change = results.compare_runs(both["run_id"], both["run_id"])["places"]["levels"][0]
    assert change["by_track"]["place-low"]["sel"]["change"] == 0 and change["lamax"]["change"] == 0


def _two_track_run(low, high, **kw):
    r = runs.run_analysis("cmp", tracks=[low, high], options=GRID, places=PLACES, **{**COMMON, **kw})
    assert r["exit_status"] == 0, r["errors"]
    return r["run_id"]


def test_comparing_runs_meets_a_track_revised_under_its_own_name(tracks):
    revised = runs.create_procedure("place-low", _procedure(alt=3000))["track"]
    assert revised.endswith("place-low-2.csv")
    base, alt = _two_track_run(*tracks), _two_track_run(revised, tracks[1])
    c = results.compare_runs(base, alt)
    assert c["metrics"]["sel:place-low_LAE"]["energy_mean_db"]["change"] < -3
    assert c["metrics"]["sel:place-high_LAE"]["energy_mean_db"]["change"] == 0
    for q in c["places"]["levels"]:
        assert q["by_track"]["place-low"]["sel"]["change"] < 0 and q["by_track"]["place-high"]["sel"]["change"] == 0
    assert {"base": "sel:place-low_LAE", "alternative": "sel:place-low-2_LAE"} in c["paired"]
    assert {"base": "place-low", "alternative": "place-low-2"} in c["paired"]
    assert "not_compared" not in c and "warning" not in c
    for asked in ("sel:place-low_LAE", "sel:place-low-2_LAE"):  # by either run's name
        assert list(results.compare_runs(base, alt, metrics=[asked])["metrics"]) == ["sel:place-low_LAE"]
    plain = results.compare_runs(base, base)
    assert not {"paired", "not_compared", "warning"} & set(plain)


def test_differences_and_population_meet_a_revised_track_as_a_comparison_does(tracks):
    pytest.importorskip("fastapi")
    from niceops_ui import geo
    revised = runs.create_procedure("place-low", _procedure(alt=3000))["track"]
    base, alt = _two_track_run(*tracks), _two_track_run(revised, tracks[1])
    people = runs.write_input_file("population", "pair", "name,lat,lon,population\na,40.805,-77.85,10\n")["path"]
    m = "sel:place-low_LAE"
    for asked in (m, "sel:place-low-2_LAE"):  # by either run's name
        gj = geo.difference(base, alt, asked, floor_db=0)
        assert gj["meta"]["metric"] == m and gj["meta"]["alternative_metric"] == "sel:place-low-2_LAE"
        assert min(f["properties"]["low"] for f in gj["features"]) < -3
        assert plots.difference(base, alt, asked, floor_db=0, basemap="none")[:4] == b"\x89PNG"
        p = population.population_exposure(base, people, [0], asked, compare_run_id=alt)
        assert p["metric"] == m and p["comparison"]["alternative_metric"] == "sel:place-low-2_LAE"
        assert p["comparison"]["people_quieter_by_at_least_db"]["1"] == 10
    # Two tracks that could each be the other's revision are not guessed at.
    a, b = _two_track_run("procedures/place-low.csv", tracks[1]), _two_track_run(
        revised, runs.create_procedure("place-low", _procedure(alt=2500))["track"])
    for refused in (lambda: geo.difference(a, b, m), lambda: plots.difference(a, b, m),
                    lambda: population.population_exposure(a, people, metric=m, compare_run_id=b)):
        with pytest.raises(runs.RunRequestError, match="place-low-3_LAE"):
            refused()


def test_sensitivity_reruns_each_run_with_its_own_flight(tracks):
    revised = runs.create_procedure("place-low", _procedure(alt=3000))["track"]
    base, alt = _two_track_run(*tracks), _two_track_run(revised, tracks[1])
    out = sensitivity.sensitivity([base, alt], [{"flow_resistance": 650}], metric="sel:place-low_LAE",
                                  points=[{"name": "p", "lat": ARP[0], "lon": ARP[1]}])
    change = out["comparisons"][0]["places"][0]["change_db"]
    assert len(change["by_case"]) == 2 and all(v < -3 for v in change["by_case"].values())


def test_frames_are_compared_by_their_values():
    def run(**kw):
        return {"frame": {"units": "ft", "origin": [40.8, -77.85], "origin_source": "--origin",
                          "frame_bearing_deg": "none: +x east, +y north", **kw}}
    assert frame.same_frame(run(), run(origin_source="first position of the first track"))
    for other in ({"units": "m"}, {"origin": [40.8, -77.86]}, {"frame_bearing_deg": 210}, {"origin": None}):
        assert not frame.same_frame(run(), run(**other))
    assert not frame.same_frame(run(origin=None), run(origin=None, units="m"))


def test_comparing_runs_says_what_only_one_has(tracks):
    other = runs.create_procedure("place-other", _procedure(alt=3000))["track"]
    base, alt = _two_track_run(*tracks), _two_track_run(other, tracks[1], outputs=["lamax"])
    c = results.compare_runs(base, alt)
    assert list(c["metrics"]) == ["sel:place-high_LAE"] and "paired" not in c
    assert c["not_compared"] == {
        "level_files": {"only_in_base": ["sel:place-low_LAE"], "only_in_alternative": ["lamax", "sel:place-other_LAE"]},
        "place_levels": {"only_in_base": ["sel of place-low"], "only_in_alternative": ["lamax", "sel of place-other"]}}
    assert "sel:place-low_LAE" in c["warning"] and "place-other" in c["warning"]
    asked = results.compare_runs(base, alt, metrics=["sel:place-high_LAE", "dnl"])
    assert asked["not_compared"]["level_files"] == {"in_neither": ["dnl"]}


def test_tracks_pair_only_where_there_is_one_choice():
    pair = results._pair_tracks
    assert pair(["lo", "hi"], ["hi", "lo-2"]) == {"hi": "hi", "lo": "lo-2"}
    assert pair(["lo", "lo-2"], ["lo", "lo-3"]) == {"lo": "lo", "lo-2": "lo-3"}
    assert pair(["lo", "hi"], ["lo-2", "lo-3"]) == {}
    assert pair(["sel", "lamax"], ["sel:lo_LAE", "lamax"]) == {"lamax": "lamax"}


def test_tracks_whose_own_names_end_in_a_number_are_not_revisions(monkeypatch, tmp_path):
    monkeypatch.setattr(config, "RUNS", tmp_path)
    pair, folder = results._pair_tracks, tmp_path / "procedures"
    for base, alt in (("dep-10", "dep-28"), ("approach-6", "approach-9"), ("dep-1", "dep-2"), ("dep", "dep-28"), ("dep", "dep-02")):
        assert pair([base], [alt]) == {} and pair([f"sel:{base}_LAE"], [f"sel:{alt}_LAE"]) == {}
    assert pair(["dep-10"], ["dep-10-2"]) == {"dep-10": "dep-10-2"}  # a runway's track, revised
    assert pair(["lo-2"], ["lo-3"]) == {}
    runs._publish(folder, "lo", {".csv": b"1"})
    runs._publish(folder, "lo", {".csv": b"2"})
    assert pair(["sel:lo-2_LAE"], ["sel:lo-3_LAE"]) == {"sel:lo-2_LAE": "sel:lo-3_LAE"}
    runs._publish(folder, "dep", {".csv": b"1"})  # a dep that dep-10 and dep-28 still do not come from
    assert pair(["dep-10"], ["dep-28"]) == {}


def test_two_runways_tracks_are_not_subtracted(tracks):
    pytest.importorskip("fastapi")
    from niceops_ui import geo
    ten, twenty_eight = (runs.create_procedure(n, _procedure(alt=a))["track"] for n, a in (("dep-10", 500), ("dep-28", 2000)))
    a, b = _two_track_run(ten, tracks[1]), _two_track_run(twenty_eight, tracks[1])
    c = results.compare_runs(a, b)
    assert list(c["metrics"]) == ["sel:place-high_LAE"] and "paired" not in c and "dep-28" in c["warning"]
    people = runs.write_input_file("population", "runways", "name,lat,lon,population\na,40.805,-77.85,10\n")["path"]
    m = "sel:dep-10_LAE"
    for refused in (lambda: geo.difference(a, b, m), lambda: plots.difference(a, b, m),
                    lambda: population.population_exposure(a, people, metric=m, compare_run_id=b)):
        with pytest.raises(runs.RunRequestError, match="dep-28_LAE"):
            refused()


def test_places_of_an_operations_file_are_named_by_operation(tracks):
    ops = runs.write_input_file("operations", "place-ops", "name,track,database,vehicle\n" + "".join(
        f"{n},{t},{COMMON['database']},{COMMON['vehicle']}\n" for n, t in zip(("am", ""), tracks)))["path"]
    r = runs.run_analysis("ops", None, operations=ops, options=GRID, places=PLACES)
    assert r["exit_status"] == 0, r["errors"]
    assert set(r["places"]["levels"][0]["by_track"]) == {"am", "place-high"} and "error" not in r["places"]


def test_a_missing_place_level_file_is_an_error(tracks, monkeypatch):
    monkeypatch.setitem(runs._PER_TRACK, "sel", "_other.csv")
    r = runs.run_analysis("two", tracks=tracks, options=GRID, places=PLACES, **COMMON)
    assert "place-low_other.csv" in r["places"]["error"] and "levels" not in r["places"]
    assert not next(q for q in runs.list_runs() if q["run_id"] == r["run_id"])["has_places"]
    # A record from before, whose places came back without levels.
    assert not runs.has_place_levels({"places": {"levels": [{"name": "a", "lat": 1, "lon": 2}]}})
