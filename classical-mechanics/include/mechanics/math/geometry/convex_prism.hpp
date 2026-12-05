#pragma once

#include <vector>

#include <mechanics/math/algebra/quaternion.hpp>

namespace mechanics::math {

// Closed convex prisms, in the solid's local frame. A union represents bores,
// spokes and other nonconvex material without filling the empty space.
struct ConvexPrism {
    std::vector<math::Vec3> polygon; // counterclockwise, z=0
    double lower{}, upper{};
    math::Vec3 position{};
    math::Quaternion orientation{};
};


}
