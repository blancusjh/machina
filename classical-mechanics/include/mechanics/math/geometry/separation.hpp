#pragma once

#include <mechanics/math/algebra/quaternion.hpp>
#include <mechanics/math/geometry/region.hpp>

namespace mechanics::math {

struct Pose {
    Vec3 position;
    Quaternion rotation;
};


// Affine motion over a unit interval, with a bound on the second derivative.
struct Motion {
    Vec3 pivot, linear, angular;
    double acceleration{}, span{};
};


// Separating-axis proof for two unions of closed convex prisms.
bool shapes_separated(const RegionShape &, const Pose &, const RegionShape &, const Pose &,
                      double allowance = 0, const Motion *first_motion = nullptr,
                      const Motion *second_motion = nullptr);


}
