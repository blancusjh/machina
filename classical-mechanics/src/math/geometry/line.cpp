#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <mechanics/math/geometry/line.hpp>

namespace mechanics::math {

Line::Line(Vec3 point, Vec3 direction) : point_(point) {
    if (!finite(point) || !finite(direction))
        throw std::invalid_argument("a line requires a finite point and direction");
    const double scale =
        std::max({std::abs(direction.x), std::abs(direction.y), std::abs(direction.z)});
    if (!(scale > 0))
        throw std::invalid_argument("a line requires a nonzero direction");

    const Vec3 scaled{direction.x / scale, direction.y / scale, direction.z / scale};
    direction_ = scaled / norm(scaled);
}

}
