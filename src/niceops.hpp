#pragma once

// The niceops program as a library call.  The niceops executable is a front end
// (src/niceops_main.cpp) whose main() only calls run_main(), so a run made through
// the library is the run the executable makes, byte for byte.
//
// A tool that needs many trajectories scored against one setup (niceops_route) runs
// the program in process with a RunHooks::drive: the command line is parsed, checked
// and loaded once (database, observers, atmosphere), and the driver is handed an
// evaluator in place of the -t loop.

#include <cstddef>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace niceops {

// How a trajectory's states sat in the source database, over all of them: what the run's own warnings
// about clamped and unmeasured source conditions are given from.
struct SourceCoverage
{
    std::size_t states = 0;
    // States outside the database's range on any axis (their source is the range's edge), and by axis.
    std::size_t clamped = 0, advance_ratio_clamped = 0, flight_path_angle_clamped = 0, thrust_coefficient_clamped = 0;
    std::size_t load_factor_held = 0; // at --max_load_factor
    // States that take less than half their source from measured spheres, and the mean share of it from
    // spheres the database extended to other flight path angles or synthesized as a hover (0 where the
    // database records no origins).
    std::size_t mostly_unmeasured = 0;
    double unmeasured_share = 0.0;
};

// One trajectory's levels at the run's observers, in their order: the SEL, dBA as the
// run computes it, and the LAmax when the command line asks for one (--lamax_file),
// else empty.
struct TrajectoryLevels
{
    std::vector<double> sel;
    std::vector<double> lamax;
    SourceCoverage coverage;
};

// Scores trajectory files as the run's one -t would be scored: the same database,
// observers, options and outputs (each call writes the -o file again).  Throws what
// would have skipped that trajectory.
class TrajectoryEvaluator
{
public:
    // The track's name and, where given, its text (read in place of the file, and no -o written).
    using Function = std::function<TrajectoryLevels(const std::string& track, const std::string* text, bool announce)>;
    TrajectoryEvaluator(std::size_t observers, Function function)
        : observers_(observers), function_(std::move(function)) {}
    // `announce` prints the run's "Physics:" line for this trajectory, as a plain run does for each;
    // quiet by default, so a tool may evaluate from several threads (each through its own run).
    TrajectoryLevels evaluate(const std::string& track, bool announce = false) const
    {
        return function_(track, nullptr, announce);
    }
    // The same for a track given as the text its file would hold, `track` naming it (its extension
    // picks the format): no file is read, and the -o file is not written, only returned.  The
    // levels are the file's to the bit.
    TrajectoryLevels evaluate_text(const std::string& track, const std::string& text, bool announce = false) const
    {
        return function_(track, &text, announce);
    }
    std::size_t observer_count() const { return observers_; }

private:
    std::size_t observers_;
    Function function_;
};

struct RunHooks
{
    // Called once the run is set up, in place of the trajectory loop; its return is the
    // run's exit status.  The run must give exactly one -t (the evaluator replaces its
    // file) and no --operations.
    std::function<int(TrajectoryEvaluator&)> drive;
};

// The whole program: parses the command line, runs, writes the --manifest, and
// returns the exit status (0, 1 when a trajectory was skipped, 2 when the run
// stopped).  An exception that condemns the run is reported here, not thrown.
int run_main(int argc, char* argv[], const RunHooks* hooks = nullptr);

// Everything after the command line is parsed; throws what condemns the run.
int run(int argc, char* argv[], const RunHooks* hooks = nullptr);

} // namespace niceops
