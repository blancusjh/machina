#include <cmath>
#include <limits>
#include <stdexcept>

#include <mechanics/physics/constraints/hinge.hpp>

namespace mechanics::constraints {

Hinge::Hinge(definitions::BodyId body, definitions::BodyId support, math::Vec3 point_on_axis,
             math::Vec3 axis_direction)
    : body_(body), support_(support), point_(point_on_axis), axis_(axis_direction) {
    constexpr double unit_axis_roundoff = 64 * std::numeric_limits<double>::epsilon();
    if (body == support)
        throw std::invalid_argument("a hinge requires distinct body and support");
    if (!math::finite(point_on_axis) || !math::finite(axis_direction) ||
        std::abs(math::dot(axis_direction, axis_direction) - 1) > unit_axis_roundoff)
        throw std::invalid_argument("a hinge requires a finite point and unit axis");
}

}
