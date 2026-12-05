// The niceops program run through the library (niceops.hpp): the front end's run is the
// library's, and a run driven in process scores a trajectory as the -t loop does.

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <fstream>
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
