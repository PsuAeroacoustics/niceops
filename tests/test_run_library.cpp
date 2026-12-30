// The niceops program run through the library (niceops.hpp): the front end's run is the
// library's, and a run driven in process scores a trajectory as the -t loop does.

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "niceops.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

std::string slurp(const std::string& path)
{
    std::ifstream in(path, std::ios::binary);
    std::ostringstream text;
    text << in.rdbuf();
    return text.str();
}

// The last column of each row after the header.
std::vector<double> last_column(const std::string& path)
{
    std::ifstream in(path);
    std::string line;
    std::getline(in, line);
    std::vector<double> values;
    while (std::getline(in, line))
        if (!line.empty())
            values.push_back(std::stod(line.substr(line.rfind(',') + 1)));
    return values;
}

int run_with(std::vector<std::string> args, const RunHooks* hooks)
{
    args.insert(args.begin(), "niceops");
    std::vector<char*> argv;
    for (auto& a : args)
        argv.push_back(a.data());
    return run_main(static_cast<int>(argv.size()), argv.data(), hooks);
}

// The demo track at the Coyle approach array: one row per observer in the level file.
const std::vector<std::string> coarse_demo = {"--no-spectral", "--no-ground_effect", "-b", "arrays/coyle_approach.csv",
        "-L", "warn"};

} // namespace

TEST_CASE("a run driven in process scores the -t track as the run does", "[run_library]")
{
    auto plain = coarse_demo;
    for (const char* a : {"-o", "integrated/run_library_plain.csv", "--lamax_file", "integrated/run_library_plain_lamax.csv"})
        plain.emplace_back(a);
    REQUIRE(run_with(plain, nullptr) == 0);

    auto driven = coarse_demo;
    for (const char* a : {"-o", "integrated/run_library_driven.csv", "--lamax_file", "integrated/run_library_driven_lamax.csv"})
        driven.emplace_back(a);
    std::vector<TrajectoryLevels> scored;
    std::size_t observers = 0;
    RunHooks hooks;
    hooks.drive = [&](TrajectoryEvaluator& evaluator) {
        observers = evaluator.observer_count();
        // Twice: each evaluation starts its totals afresh.
        scored.push_back(evaluator.evaluate("tracks/S-76D/197421AC.csv"));
        scored.push_back(evaluator.evaluate("tracks/S-76D/197421AC.csv"));
        return 0;
    };
    REQUIRE(run_with(driven, &hooks) == 0);

    // The evaluator writes the -o file as the run does, byte for byte.
    REQUIRE(slurp("integrated/run_library_driven.csv") == slurp("integrated/run_library_plain.csv"));
    const auto sel = last_column("integrated/run_library_plain.csv");
    const auto lamax = last_column("integrated/run_library_plain_lamax.csv");
    REQUIRE(scored.size() == 2);
    REQUIRE(sel.size() == observers);
    for (const auto& s : scored)
    {
        REQUIRE(s.sel.size() == observers);
        REQUIRE(s.lamax.size() == observers);
        for (std::size_t i = 0; i < observers; i++)
        {
            // Held to the files' rounding.
            REQUIRE(std::fabs(s.sel[i] - sel[i]) <= 1e-9 * std::fabs(sel[i]) + 1e-9);
            REQUIRE(std::fabs(s.lamax[i] - lamax[i]) <= 1e-9 * std::fabs(lamax[i]) + 1e-9);
        }
    }
    REQUIRE(scored[0].sel == scored[1].sel);
    REQUIRE(scored[0].lamax == scored[1].lamax);
}

TEST_CASE("a run driven in process takes one -t", "[run_library]")
{
    auto args = coarse_demo;
    for (const char* a : {"-t", "tracks/S-76D/197421AC.csv", "-t", "tracks/S-76D/197421AC.csv", "-o",
                 "integrated/run_library_two_a.csv", "-o", "integrated/run_library_two_b.csv"})
        args.emplace_back(a);
    RunHooks hooks;
    bool called = false;
    hooks.drive = [&](TrajectoryEvaluator&) {
        called = true;
        return 0;
    };
    REQUIRE(run_with(args, &hooks) == 2);
    REQUIRE_FALSE(called);
    // The same run without the hook is a plain two-trajectory run.
    REQUIRE(run_with(args, nullptr) == 0);
}

TEST_CASE("a run driven in process keeps what its trajectories share, to the bit", "[run_library]")
{
    // The spectral path with the ground effect: the ground tables, the packed spectra and the peak
    // search's bounds are kept between trajectories (RunCache).  Each trajectory scored after the
    // other, from its file or its text, is the trajectory scored first, bit for bit, and the first
    // is a plain run's.  Windowed (the bounds kept) and marched (--lamax_file: every state, so the
    // far ones read the ground table a short track built, and it must have grown).
    for (const bool marched : {false, true})
    {
        std::vector<std::string> spectral = {"-d", "databases/S-76D_fixed_load_factor.nod", "-v",
                "databases/S-76D.json", "--humidity", "73", "-b", "arrays/coyle_approach.csv", "-L", "warn"};
        const std::string tag = marched ? "marched" : "windowed";
        const std::vector<std::string> tracks = {"tracks/S-76D/197421AC.csv", "tracks/S-76D/197401AC.csv"};
        std::vector<std::vector<double>> plain;
        for (std::size_t k = 0; k < tracks.size(); k++)
        {
            auto args = spectral;
            const std::string out = "integrated/run_library_kept_" + tag + std::to_string(k) + ".csv";
            for (const std::string& a : {std::string("-t"), tracks[k], std::string("-o"), out})
                args.push_back(a);
            if (marched)
                args.insert(args.end(), {"--lamax_file", "integrated/run_library_kept_plain_lamax" + std::to_string(k) + ".csv"});
            REQUIRE(run_with(args, nullptr) == 0);
            plain.push_back(last_column(out));
        }

        auto driven = spectral;
        for (const std::string& a : {std::string("-t"), tracks[0], std::string("-o"),
                     "integrated/run_library_kept_driven_" + tag + ".csv"})
            driven.push_back(a);
        if (marched)
            driven.insert(driven.end(), {"--lamax_file", "integrated/run_library_kept_driven_lamax.csv"});
        // Each track scored first in a run of its own: what it builds for itself, which the plain
        // run's file holds to its rounding.
        std::vector<std::vector<double>> fresh;
        for (std::size_t k = 0; k < tracks.size(); k++)
        {
            RunHooks once;
            once.drive = [&](TrajectoryEvaluator& evaluator) {
                fresh.push_back(evaluator.evaluate(tracks[k]).sel);
                return 0;
            };
            REQUIRE(run_with(driven, &once) == 0);
        }
        std::vector<std::vector<TrajectoryLevels>> scored(tracks.size());
        RunHooks hooks;
        hooks.drive = [&](TrajectoryEvaluator& evaluator) {
            // First the track's last 40 rows, nearer the array, so the ground table is built short
            // and must grow for the whole tracks.
            std::istringstream whole(slurp(tracks[0]));
            std::vector<std::string> lines;
            for (std::string line; std::getline(whole, line);)
                lines.push_back(line);
            REQUIRE(lines.size() > 100);
            std::string tail = lines.front() + "\n";
            for (std::size_t i = lines.size() - 40; i < lines.size(); i++)
                tail += lines[i] + "\n";
            evaluator.evaluate_text("integrated/run_library_kept_tail.csv", tail);
            for (int round = 0; round < 2; round++)
                for (std::size_t k = 0; k < tracks.size(); k++)
                {
                    scored[k].push_back(evaluator.evaluate(tracks[k]));
                    scored[k].push_back(evaluator.evaluate_text(tracks[k], slurp(tracks[k])));
                }
            return 0;
        };
        REQUIRE(run_with(driven, &hooks) == 0);
        for (std::size_t k = 0; k < tracks.size(); k++)
        {
            REQUIRE(scored[k].size() == 4);
            const auto& first = fresh[k];
            REQUIRE(first.size() == plain[k].size());
            for (std::size_t i = 0; i < first.size(); i++)
                REQUIRE(std::fabs(first[i] - plain[k][i]) <= 1e-9 * std::fabs(plain[k][i]) + 1e-9);
            for (const auto& s : scored[k])
                REQUIRE(s.sel == first);
        }
        REQUIRE(fresh[0] != fresh[1]);
    }
}

TEST_CASE("trajectories of one run on one database are each its own run's, to the byte", "[run_library]")
{
    // A run over several -t keeps the ground tables, packed spectra and bounds of a database that
    // more than one names (RunCache).  Three airs over four trajectories, two of them in the same
    // one, so what is kept is used and a table must not serve another's sound speed.
    const std::vector<std::string> base = {"-d", "databases/B407_fixed_load_factor.nod", "-v", "databases/B407.json",
            "-b", "arrays/coyle_approach.csv", "-L", "warn"};
    const std::vector<std::string> tracks = {"tracks/S-76D/197421AC.csv", "tracks/S-76D/197401AC.csv",
            "tracks/S-76D/197405AC.csv", "tracks/S-76D/197421AC.csv"};
    const std::vector<std::string> temperature = {"288", "303", "288", "273"};
    auto together = base;
    for (std::size_t k = 0; k < tracks.size(); k++)
        for (const std::string& a : {std::string("-t"), tracks[k], std::string("-o"),
                     "integrated/run_library_together_" + std::to_string(k) + ".csv"})
            together.push_back(a);
    together.insert(together.end(), {"--humidity", "20", "--temperature"});
    together.insert(together.end(), temperature.begin(), temperature.end());
    REQUIRE(run_with(together, nullptr) == 0);
    for (std::size_t k = 0; k < tracks.size(); k++)
    {
        auto one = base;
        const std::string out = "integrated/run_library_alone_" + std::to_string(k) + ".csv";
        for (const std::string& a : {std::string("-t"), tracks[k], std::string("-o"), out, std::string("--humidity"),
                     std::string("20"), std::string("--temperature"), temperature[k]})
            one.push_back(a);
        REQUIRE(run_with(one, nullptr) == 0);
        const auto alone = slurp(out);
        REQUIRE(alone.size() > 100);
        CHECK(slurp("integrated/run_library_together_" + std::to_string(k) + ".csv") == alone);
    }
}

TEST_CASE("a ground table is rebuilt for a trajectory that reaches farther", "[run_library]")
{
    // A short hold beside the microphones, then a flight that passes most of a mile from them: read
    // from the hold's table, the flight would take its ground at the table's farthest node.
    std::filesystem::create_directories("integrated");
    const std::string hold = "integrated/run_library_near_hold.csv", points = "integrated/run_library_beside.csv";
    std::ofstream(hold) << "duration,x,y,z,heading\n2,-4000,5000,100,210\n";
    std::ofstream(points) << "id,x,y,z\n1,-4000,5000,0\n2,-4200,4900,0\n";
    const auto run = [&](const std::string& name, const std::vector<std::string>& tracks) {
        std::vector<std::string> args = {"-d", "databases/B407_fixed_load_factor.nod", "-v", "databases/B407.json",
                "-b", points, "--humidity", "70", "-L", "error"};
        for (std::size_t k = 0; k < tracks.size(); k++)
            for (const std::string& a : {std::string("-t"), tracks[k], std::string("-o"),
                         "integrated/run_library_" + name + std::to_string(k) + ".csv"})
                args.push_back(a);
        REQUIRE(run_with(args, nullptr) == 0);
    };
    const std::string flight = "tracks/S-76D/197421AC.csv";
    run("near_then_far", {hold, flight});
    run("far_alone", {flight});
    const auto alone = slurp("integrated/run_library_far_alone0.csv");
    REQUIRE(alone.size() > 40);
    CHECK(slurp("integrated/run_library_near_then_far1.csv") == alone);
}

TEST_CASE("a track is below the ground where it is below its observers'", "[run_library]")
{
    // The ground is at each observer's z, so a district 200 ft under the datum has a flight 100 ft
    // under it well over the ground, and one 200 ft over it has a flight at 100 ft underground.
    std::filesystem::create_directories("integrated");
    const auto warned = [](int hold_z, int observer_z) {
        const std::string hold = "integrated/run_library_hold.csv", points = "integrated/run_library_ground.csv";
        std::ofstream(hold) << "duration,x,y,z,heading\n1,0,0," << hold_z << ",210\n";
        std::ofstream(points) << "id,x,y,z\n1,300,0," << observer_z << "\n";
        std::ostringstream said;
        std::streambuf* const before = std::cerr.rdbuf(said.rdbuf());
        const int status = run_with({"-d", "databases/B407_fixed_load_factor.nod", "-v", "databases/B407.json", "-t", hold,
                "-b", points, "-o", "integrated/run_library_hold_LAE.csv", "--no-spectral", "--no-ground_effect", "-L",
                "warn"}, nullptr);
        std::cerr.rdbuf(before);
        REQUIRE(status == 0);
        return said.str().find("below the ground") != std::string::npos;
    };
    CHECK_FALSE(warned(100, 0));
    CHECK(warned(-100, 0));
    CHECK_FALSE(warned(-100, -200));
    CHECK(warned(100, 200));
}

TEST_CASE("a refracted run is continuous through a touchdown", "[run_library]")
{
    // A state at its observer's ground lost the ground term of the curved ray, up to 12.6 dB downwind.
    std::filesystem::create_directories("integrated");
    const std::string hold = "integrated/run_library_touchdown.csv", points = "integrated/run_library_downwind.csv",
                      out = "integrated/run_library_touchdown_LAE.csv";
    const auto levels = [&](const char* model, double hold_z, double observer_z) {
        std::ofstream(hold) << "duration,x,y,z,heading\n1,0,0," << hold_z << ",90\n";
        std::ofstream(points) << "id,x,y,z\n1,500,0," << observer_z << "\n2,3000,0," << observer_z << "\n3,-500,0,"
                              << observer_z << "\n";
        REQUIRE(run_with({"-d", "databases/B407_fixed_load_factor.nod", "-v", "databases/B407.json", "-t", hold, "-b",
                        points, "--atmosphere", "atmospheres/example_windy.csv", "--refraction", model, "-o", out, "-L",
                        "warn"}, nullptr) == 0);
        return last_column(out);
    };
    for (const char* model : {"linear", "stratified"})
    {
        const auto over = levels(model, 0.01, 0.0);
        for (const auto& [hold_z, observer_z] : {std::pair {0.0, 0.0}, std::pair {-1.0, 0.0}, std::pair {30.0, 30.0},
                     std::pair {30.0, 31.0}})
        {
            const auto on = levels(model, hold_z, observer_z);
            REQUIRE(on.size() == over.size());
            for (std::size_t i = 0; i < on.size(); i++)
            {
                INFO(model << ", hold at " << hold_z << " ft over " << observer_z << " ft, microphone " << i + 1);
                CHECK(std::fabs(on[i] - over[i]) < 0.3);
            }
        }
    }
}

TEST_CASE("an observer file's units are read as every other header's are", "[run_library]")
{
    // The words of a label are one list for every reader (util/unit_label.hpp); this one had its own,
    // to which thousands of feet, nautical miles as "nm" and "MSL m" were no units.
    std::filesystem::create_directories("integrated");
    const std::string points = "integrated/run_library_units.csv";
    const auto status = [&](const char* header, const char* units) {
        std::ofstream(points) << header << "\n1,0,0,0\n2,100,100,0\n";
        return run_with({"--no-spectral", "--no-ground_effect", "-b", points, "--units", units, "-o",
                "integrated/run_library_units_LAE.csv", "-L", "fatal"}, nullptr);
    };
    for (const char* refused : {"id,x_m,y_m,z_m", "id,x_kft,y_kft,z", "id,x_nm,y_nm,z", "id,x (m),y (m),z (MSL m)"})
    {
        INFO(refused);
        CHECK(status(refused, "ft") == 2);
    }
    for (const char* read : {"id,x,y,z", "id,x_ft,y_ft,z_ft", "id,x (feet),y (feet),z (ft AGL)", "id,x_pos,y_pos,z_msl"})
    {
        INFO(read);
        CHECK(status(read, "ft") == 0);
    }
}

TEST_CASE("a time weighting on a track that is coarse in part is warned of", "[run_library]")
{
    // The refusal goes by the mean interval, which the finely sampled part of a track brings down.
    std::filesystem::create_directories("integrated");
    std::ifstream demo("tracks/S-76D/197421AC.csv");
    const std::string thinned = "integrated/run_library_coarse_part.csv";
    {
        std::ofstream out(thinned);
        std::string line;
        for (int row = 0; std::getline(demo, line); row++)
            if (row < 3000 || row % 25 == 0) // 0.02 s, then 0.5 s
                out << line << "\n";
    }
    const auto warned = [&](const std::string& track, const char* weighting) {
        std::ostringstream said;
        std::streambuf* const before = std::cerr.rdbuf(said.rdbuf());
        const int status = run_with({"--no-spectral", "--no-ground_effect", "-b", "arrays/coyle_approach.csv", "-t",
                track, "--lamax_file", "integrated/run_library_coarse_lamax.csv", "--lamax_weighting", weighting, "-o",
                "integrated/run_library_coarse.csv", "-L", "warn"}, nullptr);
        std::cerr.rdbuf(before);
        REQUIRE(status == 0);
        return said.str().find("is sampled more coarsely than every") != std::string::npos;
    };
    CHECK(warned(thinned, "fast"));
    CHECK_FALSE(warned(thinned, "slow"));
    CHECK_FALSE(warned("tracks/S-76D/197421AC.csv", "fast"));
}
