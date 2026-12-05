#pragma once

#include <mechanics/math/geometry/region.hpp>

namespace mechanics::math {

struct RoundBore {
    Vec3 centre;
    double radius{};
};


RegionShape solid_perforated_plate(double width, double height, double depth,
                                   const std::vector<RoundBore> &holes);

}
