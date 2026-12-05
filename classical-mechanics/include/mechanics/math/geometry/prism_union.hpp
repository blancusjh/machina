#pragma once

#include <mechanics/math/geometry/region.hpp>

namespace mechanics::math {

std::vector<ConvexPrism> disjoint_prisms(const Region &region);

}
