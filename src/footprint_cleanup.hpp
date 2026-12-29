#pragma once

// Footprints as maps give them, made fit for one solid (buildings.hpp):
// neighbors whose shared vertices differ in their last digits brought
// together.

#include <vector>

#include "buildings.hpp"

namespace niceops {

// Gives every vertex within `tolerance` (m) of an earlier building's vertex
// that vertex's coordinates, so that what two buildings share they share
// exactly.  Two vertices of one building never go to the same one.  Returns
// how many moved.
std::size_t weld_vertices(std::vector<Footprint>& footprints, double tolerance);

} // namespace niceops
