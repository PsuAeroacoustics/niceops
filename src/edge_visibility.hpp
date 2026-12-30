#pragma once

// Which stretch of an edge can be seen from a point, along the folded path
// folded_path_open() (building_paths.hpp) checks one point of it at a time:
// for pruning the point-source search, where a point of an edge a source's or
// microphone's image cannot see diffracts nothing from it.
//
// The answer errs one way only.  Every point of the edge outside [from, to]
// is proved hidden, and false means every point is, so a pruned point is one
// folded_path_open would refuse.  The proof: unfolded, the
// path from the edge's point q to the end is the straight segment from q to
// the end's image (its mirror in the facade, and in the floor for a floor
// bounce); a building blocks the path's leg in front of the facade where that
// segment's front part passes through it, and the leg behind where its back
// part passes through the building's mirror.  For a convex building, the
// points q of the edge whose segment passes through it form one interval of
// the edge (a linear-fractional programme over the building's faces), so the
// hidden points are those the intervals of some buildings cover, and those
// outside the stretch whose path meets the facade at all; from and to are
// the first and last point left.  Buildings are shrunk by a margin
// first, which makes every such passage one blocked() counts; a footprint
// that is not convex goes in as its convex pieces (Buildings::convex_pieces),
// each under the building's own top and roof and so within its solid, and one
// with courtyards is left out, either of which can only leave a point
// visible.  For a chain of facades the path is not one segment, so the
// proof goes leg by leg in the real world instead: the leg to facade k lies on
// the line from q, mirrored in the facades after k, to the end's image through
// the facades up to k, and between the planes of the facades either side of
// it, in front of both.  Each facade's window is the one-facade window on its
// leg's line, and each leg's buildings are the real ones cut to that slab, so
// the intervals are found the same way.

#include <array>
#include <cstddef>
#include <vector>

#include "buildings.hpp"
#include "vec3.hpp"

namespace niceops {

// The planes n . x <= c, (nx, ny, nz, c), of a convex footprint's prism from
// z_low to its top, each moved in by the proof's margin; false for a footprint
// not convex or with holes.  `mirror`, when set, reflects it in that facade's
// vertical plane first.  Buildings::prism keeps the unmirrored ones.
bool prism_planes(const Footprint& f, double z_low, const Buildings::FacadeFrame* mirror,
        std::vector<std::array<double, 4>>& planes);

bool visible_stretch(const Buildings& buildings, const Edge& edge, const Vec3& end,
        const std::vector<std::size_t>& facades, bool below_floor, double& from, double& to);

// Whether the part [t0, t1] of facade `wall` can be the next reflection of a
// path that comes from `apex` -- a point, or its image through the facades met
// so far, `last` the latest of them (facades().size() for none).  It errs one
// way only, toward true: false means every leg from `last` (or the point) to
// that part passes through a building.  The proof is on the wall's top line.
// Among vertical walls a path's height falls to one horizontal bounce at most
// (the floor, a level roof) and rises from it, so on any leg it runs under the
// straight line from the apex to the wall's top in the same vertical plane;
// buildings being filled from the floor up, one that blocks the line blocks the
// path.  So the points of the top line a building hides are an interval, and
// the wall is out of sight where the intervals cover it.  `last` bounds the
// line as well: the path leaves it no higher than its top, so the line may come
// down to there, and from an apex above it the path has come down to the wall's
// top within a distance of it.  `slack` (m) lets a leg pass that far inside a
// building, for --fade.
bool wall_visible(const Buildings& buildings, Vec3 apex, std::size_t last, std::size_t wall, double t0, double t1,
        double slack = 0.0);

} // namespace niceops
