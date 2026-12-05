#include <cmath>
#include <stdexcept>

#include <mechanics/physics/interactions/uniform_gravity.hpp>

namespace mechanics::interactions {

UniformGravity::UniformGravity(math::Vec3 acceleration) : acceleration_(acceleration) {
    if (!math::finite(acceleration))
        throw std::invalid_argument("a uniform gravity field requires finite acceleration");
}


Vec3 gravitational_force(const UniformGravity &gravity, const RigidBody &body) {
    return body.mass() * gravity.acceleration();
}


}
