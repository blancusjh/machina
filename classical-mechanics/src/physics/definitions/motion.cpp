#include <cmath>
#include <limits>
#include <stdexcept>

#include <mechanics/physics/definitions/motion.hpp>

namespace mechanics::definitions {

Configuration::Configuration(math::Vec3 position, math::Quaternion orientation)
    : position_(position), orientation_(orientation) {
    constexpr double unit_orientation_roundoff = 64 * std::numeric_limits<double>::epsilon();
    const double squared_norm = orientation.squared_norm();
    if (!math::finite(position) || !std::isfinite(squared_norm) ||
        std::abs(squared_norm - 1) > unit_orientation_roundoff)
        throw std::invalid_argument(
            "a configuration requires a finite position and unit orientation");
}


math::Vec3 Configuration::point_position(math::Vec3 reference_offset) const {
    if (!math::finite(reference_offset))
        throw std::invalid_argument("a point requires a finite offset from the reference");
    return position_ + orientation_.rotate(reference_offset);
}


QuantityOfMotion::QuantityOfMotion(math::Vec3 momentum, math::Vec3 angular_momentum)
    : momentum_(momentum), angular_momentum_(angular_momentum) {
    if (!math::finite(momentum) || !math::finite(angular_momentum))
        throw std::invalid_argument("quantities of motion must be finite");
}


math::Vec3 QuantityOfMotion::angular_momentum_about(math::Vec3 reference_point,
                                                    math::Vec3 centre_of_mass) const {
    if (!math::finite(reference_point) || !math::finite(centre_of_mass))
        throw std::invalid_argument("angular momentum requires finite reference points");
    return angular_momentum_ + math::cross(centre_of_mass - reference_point, momentum_);
}
}
