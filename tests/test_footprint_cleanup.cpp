// Footprints as maps give them -- neighbors a centimeter apart, vertices a
// centimeter out of line, buildings given twice -- read into one solid.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "building_input.hpp"
#include "buildings.hpp"
#include "plan_grid.hpp"
#include "point_paths.hpp"
#include "util/logger.hpp"

using namespace niceops; // NOLINT

namespace {

using Points = std::vector<std::pair<double, double>>;

struct House
{
    Points points;
    double top;
};

std::string write_file(const std::string& name, const std::string& text)
{
    const auto path = (std::filesystem::temp_directory_path() / name).string();
    std::ofstream(path) << text;
    return path;
}

BuildingInput read(const std::vector<House>& houses)
{
    std::string text = "building,x,y,top\n";
    char row[128];
    for (std::size_t b = 0; b < houses.size(); b++)
        for (const auto& [x, y] : houses[b].points)
        {
            std::snprintf(row, sizeof row, "%zu,%.9f,%.9f,%.9f\n", b + 1, x, y, houses[b].top);
            text += row;
        }
    BuildingInputOptions options;
    options.units = "m";
    options.to_meters = 1.0;
    return read_buildings(write_file("niceops_footprint_cleanup.csv", text), options);
}

House box(double x0, double x1, double y0, double y1, double top)
{
    return {{{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}, top};
}

// The point-source field's band levels, every wall and the floor reflecting 0.9.
std::vector<double> levels(const std::vector<Footprint>& footprints, const Vec3& source, const Vec3& microphone)
{
    const std::vector<double> bands {63.0, 125.0, 250.0, 500.0};
    const Buildings city(footprints);
    PointPathOptions options;
    options.profile_pe = false;
    const PointSourceField field(city, source, microphone, options);
    std::vector<double> out(bands.size());
    field.band_levels(std::vector<double>(city.facades().size() * bands.size(), 0.9), 0.9, bands, 340.0, out.data());
    return out;
}

double largest_difference(const std::vector<double>& a, const std::vector<double>& b)
{
    double most = 0.0;
    for (std::size_t i = 0; i < a.size(); i++)
        most = std::max(most, std::abs(a[i] - b[i]));
    return most;
}

std::size_t vertices(const BuildingInput& in)
{
    std::size_t n = 0;
    for (const Footprint& f : in.footprints)
        n += f.x.size();
    return n;
}

} // namespace

// Three houses that touch at a T-junction and one apart, a vertex in the middle
// of every side, each vertex of each house rounded on its own, as a map's are:
// the walls the houses share came a few millimeters apart or over each other,
// and sound ran between them and diffracted at every vertex.
TEST_CASE("a map's rounding leaves a terrace one solid", "[building_input][solid]")
{
    const std::vector<House> exact {box(0, 6, 0, 8, 9), box(6, 11, 0, 8, 9), box(0, 11, 8, 15.5, 9),
            box(18, 26, 1, 13, 7)};
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> off(-0.006, 0.006);
    const std::vector<Footprint> straight = read(exact).footprints;
    for (int k = 0; k < 6; k++)
    {
        std::vector<House> rounded = exact;
        for (House& house : rounded)
        {
            Points points;
            for (std::size_t i = 0; i < 4; i++)
            {
                const auto [ax, ay] = house.points[i];
                const auto [bx, by] = house.points[(i + 1) % 4];
                points.emplace_back(ax + off(rng), ay + off(rng));
                points.emplace_back(0.5 * (ax + bx) + off(rng), 0.5 * (ay + by) + off(rng));
            }
            house.points = points;
        }
        const BuildingInput in = read(rounded);
        INFO("rounding " << k);
        REQUIRE(Buildings(in.footprints).shared_sides() == 6);
        for (const Vec3& microphone : {Vec3(14, 6, 1.5), Vec3(15, 11, 1.5), Vec3(32, 7, 1.5)})
            REQUIRE(largest_difference(levels(in.footprints, Vec3(-60, 9, 5), microphone),
                            levels(straight, Vec3(-60, 9, 5), microphone))
                    < 0.5);
    }
}

// What is meant stays: an arc's vertices, a step of 20 cm, a scale model's
// corners, and a neighbor's corner on a longer wall.
TEST_CASE("cleaning footprints keeps their shape", "[building_input][solid]")
{
    House round {{}, 10.0};
    for (int i = 0; i < 24; i++)
        round.points.emplace_back(60.0 + 6.0 * std::cos(i * pi / 12.0), 6.0 * std::sin(i * pi / 12.0));
    const House step {{{0, 0}, {20, 0}, {20, 8}, {10, 8}, {10, 8.2}, {0, 8.2}}, 10.0};
    const House behind = box(4, 12, -8, 0, 8.0);
    const BuildingInput in = read({round, step, behind});
    REQUIRE(in.footprints[0].x.size() == 24);
    REQUIRE(in.footprints[1].x.size() == 6);
    REQUIRE(in.footprints[2].x.size() == 4);

    // At 1/50 a step of 20 cm is 4 mm, and two houses 30 cm apart stand 6 mm
    // apart.
    std::vector<House> model {step, box(4, 12, -8, -0.3, 8.0)};
    for (House& house : model)
    {
        house.top /= 50.0;
        for (auto& [x, y] : house.points)
        {
            x /= 50.0;
            y /= 50.0;
        }
    }
    const BuildingInput small = read(model);
    REQUIRE(small.footprints[0].x.size() == 6);
    REQUIRE(Buildings(small.footprints).shared_sides() == 0);

    // A fine arc sheds vertices, none of them farther than 5 cm from what is
    // left.
    House fine {{}, 10.0};
    for (int i = 0; i < 180; i++)
        fine.points.emplace_back(8.0 * std::cos(i * pi / 90.0), 8.0 * std::sin(i * pi / 90.0));
    const Footprint kept = read({fine}).footprints[0];
    REQUIRE(kept.x.size() < 60);
    for (const auto& [x, y] : fine.points)
    {
        double least = 1e9;
        for (std::size_t i = 0, n = kept.x.size(); i < n; i++)
        {
            const double ax = kept.x[i], ay = kept.y[i], dx = kept.x[(i + 1) % n] - ax, dy = kept.y[(i + 1) % n] - ay;
            const double t = std::clamp(((x - ax) * dx + (y - ay) * dy) / (dx * dx + dy * dy), 0.0, 1.0);
            least = std::min(least, std::hypot(x - ax - t * dx, y - ay - t * dy));
        }
        REQUIRE(least <= 0.05 + 1e-9);
    }
}

// The districts in the repository are clean already, and stay as they are.
TEST_CASE("the shipped districts are read as given", "[building_input][solid]")
{
    std::size_t read_any = 0;
    for (const auto& entry : std::filesystem::directory_iterator("tests/data"))
    {
        const std::string name = entry.path().filename().string();
        if (entry.path().extension() != ".csv")
            continue;
        const LabeledCsv csv = read_labeled_csv(entry.path().string());
        if (csv.column({"building"}) == LabeledCsv::npos || csv.column({"top", "top_ft", "top_m"}) == LabeledCsv::npos)
            continue;
        BuildingInputOptions options;
        options.units = "m"; // each as if in meters: only shapes matter here
        options.to_meters = 1.0;
        if (csv.column({"top_ft"}) != LabeledCsv::npos)
            options.units = "ft";
        INFO(name);
        BuildingInput in;
        try
        {
            in = read_buildings(entry.path().string(), options);
        }
        catch (const std::exception& e)
        {
            const std::string what = e.what();
            REQUIRE(what.find("overlap") == std::string::npos);
            continue;
        }
        REQUIRE(vertices(in) == csv.rows.size());
        read_any++;
    }
    REQUIRE(read_any >= 5);
}

// A building within another no lower adds nothing to the solid, but doubled
// its walls and edges.
TEST_CASE("a building within another is left out, and buildings that cross are refused", "[building_input][solid]")
{
    const House block = box(0, 20, 0, 12, 9), other = box(30, 40, 0, 12, 7);
    const Vec3 source(-50, 4, 3), microphone(25, 7, 1.5);
    const BuildingInput alone = read({block, other});
    REQUIRE(alone.footprints.size() == 2);
    const std::vector<double> clean = levels(alone.footprints, source, microphone);
    // Given twice; a part along one side, as high and lower; a part inside.
    for (const House& part : {block, box(0, 8, 0, 5, 9), box(0, 8, 0, 5, 6), box(3, 8, 2, 5, 6)})
    {
        const std::size_t before = Logger::instance().warning_count();
        const BuildingInput in = read({block, part, other});
        REQUIRE(in.ids == std::vector<std::string> {"1", "3"});
        REQUIRE(in.absorption.size() == 2);
        REQUIRE(in.relief.size() == 2);
        REQUIRE(largest_difference(levels(in.footprints, source, microphone), clean) < 1e-9);
        REQUIRE(Logger::instance().warning_count() == before + 1);
    }
    // The larger given last.
    REQUIRE(read({box(3, 8, 2, 5, 6), other, block}).ids == std::vector<std::string> {"2", "3"});

    using Catch::Matchers::ContainsSubstring;
    REQUIRE_THROWS_WITH(read({block, other, box(15, 25, 5, 20, 9)}), ContainsSubstring("building 1 with 3"));
    REQUIRE_THROWS_WITH(read({block, box(3, 8, 2, 5, 12)}), ContainsSubstring("building 1 with 2"));   // a tower
    REQUIRE_THROWS_WITH(read({block, box(20 - 0.04, 28, 0, 12, 9)}), ContainsSubstring("overlap")); // 4 cm
    // Touching at a side, a corner, or a hair apart is no overlap.
    REQUIRE(read({block, box(20, 28, 3, 15, 9), box(-9, 0, 12, 20, 5), box(20.005, 25, -8, 2.997, 4)}).ids.size() == 4);
}

TEST_CASE("a building far from every other draws a warning", "[building_input][solid]")
{
    const std::size_t before = Logger::instance().warning_count();
    REQUIRE(read({box(0, 10, 0, 10, 8)}).ids.size() == 1);
    REQUIRE(read({box(0, 10, 0, 10, 8), box(3000, 3010, 0, 10, 8)}).ids.size() == 2);
    REQUIRE(Logger::instance().warning_count() == before);
    REQUIRE(read({box(0, 10, 0, 10, 8), box(30, 40, 0, 10, 8), box(100000, 100010, 0, 10, 8)}).ids.size() == 3);
    REQUIRE(Logger::instance().warning_count() == before + 1);
}

// One item far from the rest: the cells grow, and memory does not.
TEST_CASE("the plan grid's cells are few however far its items lie", "[buildings][plan_grid]")
{
    std::vector<double> boxes;
    for (int i = 0; i < 5; i++)
    {
        const double at = i < 4 ? 20.0 * i : 30000.0;
        boxes.insert(boxes.end(), {at, at + 10.0, at, at + 10.0});
    }
    const PlanGrid grid(boxes, 15.0);
    REQUIRE(grid.cell_count() <= 4096);
    for (std::uint32_t i = 0; i < 5; i++)
    {
        bool found = false;
        grid.box(boxes[4 * i], boxes[4 * i + 1], boxes[4 * i + 2], boxes[4 * i + 3],
                [&](const std::uint32_t* first, const std::uint32_t* last) {
                    found = found || std::find(first, last, i) != last;
                });
        REQUIRE(found);
    }
    // Near one another, the cells asked for.
    boxes.resize(16);
    REQUIRE(PlanGrid(boxes, 15.0).cell_count() == 49);
}
