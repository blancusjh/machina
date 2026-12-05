#pragma once

#include <mechanics/math/algebra/tensor.hpp>
#include <mechanics/math/geometry/region.hpp>

namespace mechanics::math {

struct VolumeMoments {
    double volume{};
    Vec3 first;
    Tensor3 second;
};


VolumeMoments moments(const Region &region);

}
