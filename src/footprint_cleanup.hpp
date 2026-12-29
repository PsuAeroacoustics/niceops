#pragma once

// Footprints as maps give them, made fit for one solid (buildings.hpp), which
// takes them to be disjoint and to share what they share exactly.  A map's
// rounding leaves neighbors' walls a centimeter apart or over each other,
// where sound would run between them, and vertices a centimeter out of a
// wall's line, where rays would diffract.

#include <cstddef>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

#include "buildings.hpp"

namespace niceops {

// Gives every vertex within `tolerance` (m) of an earlier building's vertex
// that vertex's coordinates, so that what two buildings share they share
// exactly; between small buildings, within `share` of the smaller one's shorter
// extent.  Two vertices of one building never go to the same one.  Returns how
// many moved by more than Buildings::contact.
std::size_t weld_vertices(std::vector<Footprint>& footprints, double tolerance,
        double share = std::numeric_limits<double>::infinity());

// How far apart two buildings' outlines are one (m), and how far off a wall's
// line its vertices are in it: both above the 1.2 cm of a map's seventh
// decimal of a degree, and never more than these shares of a building's
// shorter extent, for models built to a scale.
constexpr double weld_tolerance = 0.02, weld_share = 0.005;
constexpr double line_tolerance = 0.05, line_share = 0.01;

// Brings neighbors' vertices together (weld_vertices), then vertices onto the
// sides of others within the same distance, then the vertices along each wall
// onto its line, what touches it with it, and drops those a building does not
// need.  An arc keeps its shape: no vertex moves by more than the tolerance.
struct TidyCounts
{
    std::size_t welded = 0, straightened = 0; // moved by more than Buildings::contact
};
TidyCounts tidy_footprints(std::vector<Footprint>& footprints);

// Pairs of footprints over one another by a centimeter or more: `within`, the
// first inside the second and no higher, so that it adds nothing (of two alike
// the later is the first); `crossing`, any other.
struct Overlaps
{
    std::vector<std::pair<std::size_t, std::size_t>> within, crossing;
};
Overlaps overlapping_footprints(const std::vector<Footprint>& footprints);

// `f` without the ground under `by`: what is left of it in pieces, with holes
// where `by` stands inside it, each vertex on by's outline one of by's or on
// a side of its.  Pieces thinner than a wall's line_tolerance are dropped.
// Nothing where the outlines cannot be told apart cleanly, as where `by`
// touches f's outline from inside at one point.
std::optional<std::vector<Footprint>> cut_round(const Footprint& f, const Footprint& by);

// Cuts the lower of each of the `crossing` pairs round the higher, so that the
// ground under each building is its own and the solid is the same.  One is the
// higher if its roof is nowhere lower than the other's highest; of two flat
// roofs alike the earlier stands; and where neither is but they overlap by a
// strip, a map's error, the one with the higher top does.  `from` then gives
// each footprint's place in the list as it was, a building in pieces having
// several and one with nothing left none.
struct Cuts
{
    std::vector<std::pair<std::size_t, std::size_t>> cut, left; // the lower first; not told apart
    std::vector<std::size_t> from;
};
Cuts cut_overlaps(std::vector<Footprint>& footprints,
        const std::vector<std::pair<std::size_t, std::size_t>>& crossing);

// The footprints whose outer outline goes half round or more in bends of under
// 40 degrees each.
std::vector<std::size_t> round_footprints(const std::vector<Footprint>& footprints);

// The footprints not in `part` that those in `part` within them cover to nine
// tenths or more: a map's outline of a building it also gives by its parts.
std::vector<std::size_t> outlines_of_parts(const std::vector<Footprint>& footprints, const std::vector<char>& part);

// The footprints with no other within `distance` (m), where there are two or
// more in all.
std::vector<std::size_t> isolated_footprints(const std::vector<Footprint>& footprints, double distance);

} // namespace niceops
