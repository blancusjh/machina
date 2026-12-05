#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include <mechanics/physics/definitions/solid.hpp>

namespace mechanics::definitions {

Solid::Solid(std::string name, math::RegionShape shape) {
    set_name(std::move(name));
    set_shape(std::move(shape));
}


void Solid::set_name(std::string name) {
    if (name.empty())
        throw std::invalid_argument("a solid requires a name");
    name_ = std::move(name);
}


void Solid::set_shape(math::RegionShape shape) {
    if (!shape)
        throw std::invalid_argument("a solid requires a region");
    shape_ = std::move(shape);
}


void Solid::set_rotor(BodyId rotor) {
    if (rigid_body_ && rotor != 0)
        throw std::invalid_argument("a solid has one body attachment");
    rotor_ = rotor;
}


void Solid::set_rigid_body(std::optional<BodyId> rigid_body) {
    if (rigid_body && (rotor_ != 0 || carrier_ != 0))
        throw std::invalid_argument("a solid has one body attachment");
    rigid_body_ = rigid_body;
}


void Solid::set_carrier(BodyId carrier) {
    if (rigid_body_ && carrier != 0)
        throw std::invalid_argument("a solid has one body attachment");
    carrier_ = carrier;
}


void Solid::set_centre(math::Vec3 centre) {
    if (!math::finite(centre))
        throw std::invalid_argument("a solid requires a finite centre");
    centre_ = centre;
}


void Solid::set_orbit_offset(math::Vec3 orbit_offset) {
    if (!math::finite(orbit_offset))
        throw std::invalid_argument("a solid requires a finite orbit offset");
    orbit_offset_ = orbit_offset;
}


void Solid::set_frame(math::Quaternion frame) {
    constexpr double orientation_norm_tolerance = 64 * std::numeric_limits<double>::epsilon();
    const double squared_norm = frame.squared_norm();

    if (!std::isfinite(squared_norm) || std::abs(squared_norm - 1) > orientation_norm_tolerance)
        throw std::invalid_argument("a solid frame is a unit orientation");
    frame_ = frame;
}


void Solid::set_orientation(double orientation) {
    if (!std::isfinite(orientation))
        throw std::invalid_argument("a solid requires a finite orientation angle");
    orientation_ = orientation;
}


void Solid::set_motion_sign(double motion_sign) {
    if (std::abs(motion_sign) != 1)
        throw std::invalid_argument("a solid's motion sign is +1 or −1");
    motion_sign_ = motion_sign;
}

}
